//! Hi-C contacts from aligned CRAM, decoding only flags, positions, mapping
//! quality, mate fields and the SA/MQ tags.
//!
//! Pairs: primary, mapped, both mates mapped, counted once (from read 1),
//! duplicates dropped unless asked, MAPQ (and the mate's, from `MQ:i` when
//! present) at least the minimum. Chimeric reads: an unpaired primary
//! record's `SA:Z` alignments each give a contact with it. ToL Hi-C CRAMs
//! from 2022 to mid-2025 hold read 1 only (bwa-mem2 `-p` with two FASTQs),
//! so there chimeric reads are the only contacts.

use crate::cram::{Container, Reader, Record, Want};
use crate::error::Result;
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::Read;

/// A Hi-C contact between two loci, as reference IDs and 1-based positions.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Contact {
    /// Reference ID of one end.
    pub r1: u32,
    /// 1-based leftmost positions
    pub p1: u32,
    /// Reference ID of the other end.
    pub r2: u32,
    /// Position of the other end (1-based).
    pub p2: u32,
}

/// Which records give contacts.
#[derive(Clone, Debug)]
pub struct ContactOptions {
    /// Minimum MAPQ for both ends (the mate's from `MQ:i` when present).
    pub min_mapq: u8,
    /// Keep records flagged as duplicates.
    pub keep_duplicates: bool,
    /// contacts from SA:Z of unpaired primary records
    pub chimeric: bool,
    /// containers decoded together
    pub batch: usize,
    /// Keep only reads with at most this many differences from the
    /// reference (`NM:i`), and take pair contacts from read 1 and read 2
    /// alike, each passing read giving its own. For hybrid samples mapped
    /// to one parent's assembly (a mule on donkey): the other parent's
    /// reads differ, and its centromeres sit elsewhere. Needs `NM:i` in
    /// the records (BAM and SAM from bwa have it; CRAM may not store it).
    pub max_nm: Option<u32>,
}

impl Default for ContactOptions {
    fn default() -> Self {
        Self { min_mapq: 10, keep_duplicates: false, chimeric: true, batch: 64, max_nm: None }
    }
}

/// Record and contact counts from [`contacts`].
#[derive(Clone, Debug, Default)]
pub struct ContactStats {
    /// Containers read.
    pub containers: u64,
    /// Records decoded.
    pub records: u64,
    /// Primary, mapped records.
    pub primary: u64,
    /// Of those, paired.
    pub paired: u64,
    /// Skipped as duplicates.
    pub duplicates: u64,
    /// Skipped for low MAPQ.
    pub low_mapq: u64,
    /// Contacts from read pairs.
    pub pair_contacts: u64,
    /// Contacts from chimeric (`SA:Z`) alignments.
    pub chimeric_contacts: u64,
}

impl ContactStats {
    fn add(&mut self, o: &ContactStats) {
        self.containers += o.containers;
        self.records += o.records;
        self.primary += o.primary;
        self.paired += o.paired;
        self.duplicates += o.duplicates;
        self.low_mapq += o.low_mapq;
        self.pair_contacts += o.pair_contacts;
        self.chimeric_contacts += o.chimeric_contacts;
    }
}

/// Integer value of a stored tag (BAM binary types c C s S i I).
pub fn tag_int(ty: u8, v: &[u8]) -> Option<i64> {
    Some(match (ty, v.len()) {
        (b'c', 1..) => v[0] as i8 as i64,
        (b'C', 1..) => v[0] as i64,
        (b's', 2..) => i16::from_le_bytes([v[0], v[1]]) as i64,
        (b'S', 2..) => u16::from_le_bytes([v[0], v[1]]) as i64,
        (b'i', 4..) => i32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i64,
        (b'I', 4..) => u32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i64,
        _ => return None,
    })
}

/// SA:Z entries: (reference name, 1-based position, mapping quality).
pub fn parse_sa(v: &[u8]) -> Vec<(&str, u32, u8)> {
    let s = std::str::from_utf8(v).unwrap_or("").trim_end_matches('\0');
    s.split(';')
        .filter(|e| !e.is_empty())
        .filter_map(|e| {
            let f: Vec<&str> = e.split(',').collect();
            if f.len() < 6 {
                return None;
            }
            Some((f[0], f[1].parse().ok()?, f[4].parse().ok()?))
        })
        .collect()
}

fn container_contacts(
    c: &Container,
    o: &ContactOptions,
    names: &HashMap<String, u32>,
) -> Result<(Vec<Contact>, ContactStats)> {
    let mut st = ContactStats { containers: 1, ..Default::default() };
    let mut out = Vec::new();
    if c.n_records <= 0 {
        return Ok((out, st));
    }
    let (ch, slices) = c.parse()?;
    let want = contact_want(o);
    thread_local! {
        static BUF: std::cell::RefCell<crate::cram::Records> = std::cell::RefCell::new(crate::cram::Records::new());
    }
    BUF.with(|b| -> Result<()> {
        let mut b = b.borrow_mut();
        for s in &slices {
            b.clear();
            crate::cram::decode_slice_into(&ch, s, &want, &crate::cram::Context::default(), &mut b)?;
            for r in b.iter() {
                st.records += 1;
                one(r, o, names, &mut st, &mut out);
            }
        }
        Ok(())
    })?;
    Ok((out, st))
}

/// The fields contacts read: flags, MAPQ, mates and the SA and MQ tags.
fn contact_want(o: &ContactOptions) -> Want {
    let mut tags = vec![*b"SA", *b"MQ"];
    if o.max_nm.is_some() {
        tags.push(*b"NM");
    }
    Want { mapq: true, mate: true, tags, ..Default::default() }
}

fn one(r: &Record, o: &ContactOptions, names: &HashMap<String, u32>, st: &mut ContactStats, out: &mut Vec<Contact>) {
    if r.flag & (0x4 | 0x100 | 0x800) != 0 || r.ref_id < 0 {
        return;
    }
    st.primary += 1;
    if r.flag & 0x400 != 0 && !o.keep_duplicates {
        st.duplicates += 1;
        return;
    }
    if r.mapq < o.min_mapq {
        st.low_mapq += 1;
        return;
    }
    if let Some(m) = o.max_nm
        && r.tag_int(b"NM").is_none_or(|nm| nm > m as i64)
    {
        return;
    }
    if r.flag & 0x1 != 0 {
        st.paired += 1;
        // one contact per pair, from read 1; with max_nm, from each read
        // that passes
        let from_this = r.flag & 0x40 != 0 || o.max_nm.is_some();
        if r.flag & 0x8 != 0 || !from_this || r.mate_ref < 0 {
            return;
        }
        if r.tag_int(b"MQ").is_some_and(|q| q < o.min_mapq as i64)
        {
            return;
        }
        out.push(Contact { r1: r.ref_id as u32, p1: r.pos as u32, r2: r.mate_ref as u32, p2: r.mate_pos as u32 });
        st.pair_contacts += 1;
    } else if o.chimeric
        && let Some(sa) = r.tag(b"SA")
    {
        for (name, pos, q) in parse_sa(sa) {
            if q < o.min_mapq {
                continue;
            }
            if let Some(&id) = names.get(name) {
                out.push(Contact { r1: r.ref_id as u32, p1: r.pos as u32, r2: id, p2: pos });
                st.chimeric_contacts += 1;
            }
        }
    }
}

/// Streams the contacts of a CRAM to `sink`, in file order, decoding
/// containers in parallel batches on rayon's pool.
pub fn contacts<R: Read + Send>(
    reader: &mut Reader<R>,
    o: &ContactOptions,
    mut sink: impl FnMut(&[Contact]),
) -> Result<ContactStats> {
    let names: HashMap<String, u32> =
        reader.header.refs.iter().enumerate().map(|(i, (n, _))| (n.clone(), i as u32)).collect();
    let bsz = o.batch.max(1);
    // a reader thread keeps two batches of containers ahead of decoding
    let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Vec<Container>>>(2);
    std::thread::scope(|sc| {
        sc.spawn(move || {
            loop {
                let mut batch = Vec::with_capacity(bsz);
                let mut end = false;
                while batch.len() < bsz {
                    match reader.next_container_for(&contact_want(o)) {
                        Ok(Some(c)) => batch.push(c),
                        Ok(None) => {
                            end = true;
                            break;
                        }
                        Err(e) => {
                            let _ = tx.send(Err(e));
                            return;
                        }
                    }
                }
                if !batch.is_empty() && tx.send(Ok(batch)).is_err() {
                    return;
                }
                if end {
                    return;
                }
            }
        });
        let mut total = ContactStats::default();
        for msg in rx {
            let batch = msg?;
            let res: Vec<Result<(Vec<Contact>, ContactStats)>> =
                batch.par_iter().map(|c| container_contacts(c, o, &names)).collect();
            for r in res {
                let (cs, st) = r?;
                sink(&cs);
                total.add(&st);
            }
        }
        Ok(total)
    })
}

/// [`contacts`] for any input ([`crate::Source`]: CRAM, BAM or SAM), chunks
/// decoded on rayon's pool. For BAM and SAM every byte is read; CRAM is
/// faster through [`contacts`], which reads only the blocks it needs.
pub fn contacts_any<S: crate::Source>(reader: &mut S, o: &ContactOptions, mut sink: impl FnMut(&[Contact])) -> Result<ContactStats> {
    let names: HashMap<String, u32> =
        reader.header().refs.iter().enumerate().map(|(i, (n, _))| (n.clone(), i as u32)).collect();
    let mut total = ContactStats::default();
    crate::par::for_each_container_with(
        reader,
        4 * rayon::current_num_threads(),
        &contact_want(o),
        &crate::cram::Context::default(),
        |_, recs| {
            let mut st = ContactStats { containers: 1, ..Default::default() };
            let mut out = Vec::new();
            for r in recs {
                st.records += 1;
                one(r, o, &names, &mut st, &mut out);
            }
            Ok((out, st))
        },
        |(cs, st): (Vec<Contact>, ContactStats)| {
            sink(&cs);
            total.add(&st);
            true
        },
    )?;
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sa_entries() {
        let v = b"chr2,1000,+,50M100S,60,0;chr3,5,-,20S80M,3,1;\0";
        assert_eq!(parse_sa(v), vec![("chr2", 1000, 60), ("chr3", 5, 3)]);
    }

    #[test]
    fn tag_ints() {
        assert_eq!(tag_int(b'C', &[200]), Some(200));
        assert_eq!(tag_int(b'c', &[0xFF]), Some(-1));
        assert_eq!(tag_int(b'i', &60i32.to_le_bytes()), Some(60));
    }
}
