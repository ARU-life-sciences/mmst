//! Reference sequences, for the bases of mapped reads (CRAM stores only
//! their differences from the reference) and for regenerating MD/NM.
//!
//! [`Fasta`] reads a FASTA file the way samtools does: plain or BGZF with a
//! `.fai` index (BGZF also through its `.gzi`, or by listing the blocks when
//! there is none). Without an index, or for plain gzip, the whole file is
//! read into memory once. Any other source (an in-memory assembly, a
//! remote store) can implement [`Reference`].
//!
//! A CRAM slice whose reads lie on several sequences (all of a file not
//! sorted by position, such as one in read-name or query order, and the
//! small sequences at the end of a sorted one) needs the whole of each
//! sequence. [`Fasta`] keeps every whole sequence it has loaded, so
//! reading such a file holds up to the whole reference in memory, as
//! samtools does.

use crate::error::{Error, Result, fmt_err};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// A source of reference bases.
pub trait Reference: Send + Sync {
    /// Appends bases `[start, end)` (0-based, half-open) of sequence `name`
    /// to `out`, upper-cased, without line breaks. `end` is clipped to the
    /// sequence's end. An unknown name is an error.
    fn fetch(&self, name: &str, start: u64, end: u64, out: &mut Vec<u8>) -> Result<()>;

    /// The whole of sequence `name` (`len` bases), for slices whose reads
    /// lie on several sequences. Readers and writers ask for each sequence
    /// once per slice; implementations should cache it, as [`Fasta`] and
    /// [`InMemory`] do, since a file not sorted by position asks for every
    /// sequence in every slice. The default fetches it every time.
    fn sequence(&self, name: &str, len: u64) -> Result<Arc<Vec<u8>>> {
        let mut v = Vec::with_capacity(len as usize);
        self.fetch(name, 0, len, &mut v)?;
        Ok(Arc::new(v))
    }
}

/// One `.fai` line.
#[derive(Clone, Debug)]
struct FaiEntry {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

enum Store {
    /// plain FASTA, read at offsets
    Plain(File),
    /// BGZF: (compressed offset, uncompressed offset) of every block
    Bgzf(File, Vec<(u64, u64)>),
    /// the whole file in memory (upper case, no line breaks)
    Memory(HashMap<String, Arc<Vec<u8>>>),
}

/// A FASTA reference; see the [module docs](self).
pub struct Fasta {
    fai: HashMap<String, FaiEntry>,
    store: Store,
    path: PathBuf,
    /// whole sequences loaded, each behind its own lock so that different
    /// sequences load at the same time and each loads once (UC-01: up to
    /// 0.2.6 only the last 4 were kept, and a CRAM in query order reloaded
    /// a whole sequence for nearly every read)
    cache: Mutex<HashMap<String, Slot>>,
}

/// One whole sequence in [`Fasta`]'s cache: empty until it is loaded.
type Slot = Arc<Mutex<Option<Arc<Vec<u8>>>>>;

impl Fasta {
    /// Opens `path`: through its `.fai` when there is one and the file is
    /// plain or BGZF, else by reading the whole file into memory.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let mut f = File::open(&path)?;
        let mut magic = [0u8; 18];
        let n = read_up_to(&mut f, &mut magic)?;
        let gz = n >= 2 && magic[0] == 0x1f && magic[1] == 0x8b;
        let bgzf = gz && n >= 18 && magic[3] & 4 != 0 && &magic[12..14] == b"BC";
        let fai_path = with_suffix(&path, ".fai");
        if (!gz || bgzf) && fai_path.exists() {
            let fai = read_fai(&fai_path)?;
            let store = if bgzf {
                let gzi = with_suffix(&path, ".gzi");
                let blocks = if gzi.exists() { read_gzi(&gzi)? } else { scan_bgzf(&path)? };
                Store::Bgzf(File::open(&path)?, blocks)
            } else {
                Store::Plain(File::open(&path)?)
            };
            return Ok(Self { fai, store, path, cache: Mutex::default() });
        }
        let r: Box<dyn Read> = if gz {
            Box::new(flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, File::open(&path)?)))
        } else {
            Box::new(File::open(&path)?)
        };
        let seqs: HashMap<String, Arc<Vec<u8>>> =
            read_all(BufReader::with_capacity(1 << 20, r))?.into_iter().map(|(k, v)| (k, Arc::new(v))).collect();
        let fai = seqs
            .iter()
            .map(|(k, v)| (k.clone(), FaiEntry { len: v.len() as u64, offset: 0, line_bases: 0, line_width: 0 }))
            .collect();
        Ok(Self { fai, store: Store::Memory(seqs), path, cache: Mutex::default() })
    }

    /// Length of sequence `name`.
    pub fn len(&self, name: &str) -> Option<u64> {
        self.fai.get(name).map(|e| e.len)
    }

    /// The file this reference was read from.
    pub fn path(&self) -> &Path {
        &self.path
    }

    fn unknown(&self, name: &str) -> Error {
        Error::Reference(format!("no sequence {name} in {}", self.path.display()))
    }
}

impl Reference for Fasta {
    fn sequence(&self, name: &str, len: u64) -> Result<Arc<Vec<u8>>> {
        if let Store::Memory(m) = &self.store {
            return m.get(name).cloned().ok_or_else(|| self.unknown(name));
        }
        let poisoned = || Error::Reference("reference cache lock poisoned".into());
        let slot = {
            let mut c = self.cache.lock().map_err(|_| poisoned())?;
            match c.get(name) {
                Some(s) => Arc::clone(s),
                None => Arc::clone(c.entry(name.to_string()).or_default()),
            }
        };
        // held while loading, so threads wanting the same sequence wait for
        // one load instead of each doing it; other sequences load meanwhile
        let mut s = slot.lock().map_err(|_| poisoned())?;
        if let Some(b) = &*s {
            return Ok(Arc::clone(b));
        }
        let mut v = Vec::with_capacity(self.len(name).unwrap_or(len) as usize);
        self.fetch(name, 0, len, &mut v)?;
        let b = Arc::new(v);
        *s = Some(Arc::clone(&b));
        Ok(b)
    }

    fn fetch(&self, name: &str, start: u64, end: u64, out: &mut Vec<u8>) -> Result<()> {
        let Some(e) = self.fai.get(name) else {
            return Err(self.unknown(name));
        };
        let end = end.min(e.len);
        if start >= end {
            return Ok(());
        }
        let raw;
        let bytes: &[u8] = match &self.store {
            Store::Memory(m) => {
                let s = &m[name];
                out.extend_from_slice(&s[start as usize..end as usize]);
                return Ok(());
            }
            Store::Plain(f) => {
                let (from, to) = file_span(e, start, end)?;
                let mut b = vec![0u8; (to - from) as usize];
                read_exact_at(f, &mut b, from)?;
                raw = b;
                &raw
            }
            Store::Bgzf(f, blocks) => {
                let (from, to) = file_span(e, start, end)?;
                raw = bgzf_read(f, blocks, from, to)?;
                &raw
            }
        };
        let before = out.len();
        out.reserve((end - start) as usize);
        for line in bytes.split(|&b| b == b'\n') {
            out.extend_from_slice(line.strip_suffix(b"\r").unwrap_or(line));
        }
        out[before..].make_ascii_uppercase();
        if (out.len() - before) as u64 != end - start {
            return fmt_err(format!("{}: .fai does not match the file around {name}", self.path.display()));
        }
        Ok(())
    }
}

/// Every sequence of a FASTA stream, upper-cased.
fn read_all(mut r: impl BufRead) -> Result<HashMap<String, Vec<u8>>> {
    let mut out = HashMap::new();
    let mut name: Option<String> = None;
    let mut seq = Vec::new();
    let mut line = Vec::new();
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        if line.first() == Some(&b'>') {
            if let Some(n) = name.take() {
                out.insert(n, std::mem::take(&mut seq));
            }
            let h = String::from_utf8_lossy(&line[1..]);
            name = Some(h.split_ascii_whitespace().next().unwrap_or("").to_string());
        } else {
            seq.extend(line.iter().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()));
        }
    }
    if let Some(n) = name {
        out.insert(n, seq);
    }
    Ok(out)
}

fn read_up_to(f: &mut File, buf: &mut [u8]) -> Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..])? {
            0 => break,
            k => n += k,
        }
    }
    Ok(n)
}

fn with_suffix(p: &Path, s: &str) -> PathBuf {
    let mut o = p.as_os_str().to_owned();
    o.push(s);
    PathBuf::from(o)
}

fn read_fai(p: &Path) -> Result<HashMap<String, FaiEntry>> {
    let mut out = HashMap::new();
    for line in BufReader::new(File::open(p)?).lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 {
            continue;
        }
        let num = |s: &str| s.parse::<u64>().map_err(|_| Error::Format(format!("bad .fai line: {line}")));
        out.insert(
            f[0].to_string(),
            FaiEntry { len: num(f[1])?, offset: num(f[2])?, line_bases: num(f[3])?, line_width: num(f[4])? },
        );
    }
    Ok(out)
}

/// Byte range in the (uncompressed) file holding bases `[start, end)`.
fn file_span(e: &FaiEntry, start: u64, end: u64) -> Result<(u64, u64)> {
    if e.line_bases == 0 {
        return fmt_err("bad .fai entry (no bases per line)");
    }
    let at = |p: u64| e.offset + (p / e.line_bases) * e.line_width + p % e.line_bases;
    Ok((at(start), at(end - 1) + 1))
}

#[cfg(unix)]
fn read_exact_at(f: &File, buf: &mut [u8], off: u64) -> Result<()> {
    use std::os::unix::fs::FileExt;
    f.read_exact_at(buf, off)?;
    Ok(())
}

#[cfg(not(unix))]
fn read_exact_at(f: &File, buf: &mut [u8], off: u64) -> Result<()> {
    use std::io::{Seek, SeekFrom};
    let mut f = f.try_clone()?;
    f.seek(SeekFrom::Start(off))?;
    f.read_exact(buf)?;
    Ok(())
}

fn read_gzi(p: &Path) -> Result<Vec<(u64, u64)>> {
    let mut b = Vec::new();
    File::open(p)?.read_to_end(&mut b)?;
    if b.len() < 8 {
        return fmt_err("truncated .gzi");
    }
    let n = u64::from_le_bytes(b[..8].try_into().expect("8 bytes")) as usize;
    if b.len() < 8 + n * 16 {
        return fmt_err("truncated .gzi");
    }
    let mut v = vec![(0, 0)];
    for i in 0..n {
        let o = 8 + i * 16;
        let c = u64::from_le_bytes(b[o..o + 8].try_into().expect("8 bytes"));
        let u = u64::from_le_bytes(b[o + 8..o + 16].try_into().expect("8 bytes"));
        v.push((c, u));
    }
    Ok(v)
}

/// Lists BGZF blocks from their headers (nothing is inflated).
fn scan_bgzf(p: &Path) -> Result<Vec<(u64, u64)>> {
    let f = File::open(p)?;
    let size = f.metadata()?.len();
    let (mut c, mut u) = (0u64, 0u64);
    let mut v = Vec::new();
    let mut h = [0u8; 18];
    while c + 18 <= size {
        read_exact_at(&f, &mut h, c)?;
        if h[0] != 0x1f || h[1] != 0x8b || &h[12..14] != b"BC" {
            return fmt_err("not BGZF (block header)");
        }
        let bsize = u16::from_le_bytes([h[16], h[17]]) as u64 + 1;
        let mut t = [0u8; 4];
        read_exact_at(&f, &mut t, c + bsize - 4)?;
        v.push((c, u));
        u += u32::from_le_bytes(t) as u64;
        c += bsize;
    }
    Ok(v)
}

/// The BGZF block at `at`, read into `comp` and inflated into `plain`.
fn bgzf_block(f: &File, at: u64, d: &mut zflate::Decompressor, comp: &mut Vec<u8>, plain: &mut Vec<u8>) -> Result<()> {
    let mut h = [0u8; 18];
    read_exact_at(f, &mut h, at)?;
    let bsize = u16::from_le_bytes([h[16], h[17]]) as usize + 1;
    comp.resize(bsize, 0);
    read_exact_at(f, comp, at)?;
    inflate_block(d, comp, plain)
}

/// Inflates one whole BGZF block into `plain`, checking its size and CRC, as for BAM.
fn inflate_block(d: &mut zflate::Decompressor, comp: &[u8], plain: &mut Vec<u8>) -> Result<()> {
    let n = comp.len();
    if n < 26 {
        return fmt_err("BGZF block shorter than its header and trailer");
    }
    let crc = u32::from_le_bytes(comp[n - 8..n - 4].try_into().expect("4 bytes"));
    let size = u32::from_le_bytes(comp[n - 4..].try_into().expect("4 bytes")) as usize;
    if size > 65536 {
        return fmt_err("BGZF block claims more than 64 KiB");
    }
    plain.clear();
    plain.resize(size, 0);
    let got = d
        .deflate_decompress(&comp[18..n - 8], plain)
        .map_err(|e| Error::Format(format!("BGZF block does not inflate: {e}")))?;
    if got != size {
        return fmt_err("BGZF block does not inflate to its stated size");
    }
    if zflate::crc32(0, plain) != crc {
        return fmt_err("BGZF block fails its CRC check");
    }
    Ok(())
}

/// Uncompressed bytes `[from, to)` of a BGZF file. Long ranges (a whole
/// chromosome) are inflated on several threads.
fn bgzf_read(f: &File, blocks: &[(u64, u64)], from: u64, to: u64) -> Result<Vec<u8>> {
    let mut i = match blocks.binary_search_by(|b| b.1.cmp(&from)) {
        Ok(i) => i,
        Err(i) => i.saturating_sub(1),
    };
    let last = match blocks.binary_search_by(|b| b.1.cmp(&to)) {
        Ok(k) | Err(k) => k.min(blocks.len()),
    };
    let n = last.saturating_sub(i);
    if n >= 256 {
        // plain threads, not rayon: this may run under the reference cache's
        // lock on a rayon worker, which must not pick up other work meanwhile
        let threads = std::thread::available_parallelism().map_or(4, |n| n.get()).min(16);
        let chunk = n.div_ceil(threads);
        let parts: Vec<Result<Vec<u8>>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..threads)
                .map(|t| {
                    let (a, b) = (i + t * chunk, (i + (t + 1) * chunk).min(last));
                    sc.spawn(move || -> Result<Vec<u8>> {
                        let mut out = Vec::new();
                        let mut d = zflate::Decompressor::new();
                        let (mut comp, mut plain) = (Vec::new(), Vec::new());
                        for &(c, _) in blocks.iter().take(b).skip(a) {
                            bgzf_block(f, c, &mut d, &mut comp, &mut plain)?;
                            out.extend_from_slice(&plain);
                        }
                        Ok(out)
                    })
                })
                .collect();
            hs.into_iter().map(|h| h.join().expect("BGZF thread")).collect()
        });
        let mut all = Vec::with_capacity((to - blocks[i].1) as usize + 65536);
        for p in parts {
            all.extend_from_slice(&p?);
        }
        let skip = (from - blocks[i].1) as usize;
        let want = (to - from) as usize;
        if all.len() < skip + want {
            return fmt_err("BGZF reference shorter than its index");
        }
        all.drain(..skip);
        all.truncate(want);
        return Ok(all);
    }
    let mut out = Vec::with_capacity((to - from) as usize);
    let mut skip = (from - blocks[i].1) as usize;
    let mut d = zflate::Decompressor::new();
    let (mut comp, mut plain) = (Vec::new(), Vec::new());
    while (out.len() as u64) < to - from {
        let Some(&(c, _)) = blocks.get(i) else {
            return fmt_err("BGZF reference shorter than its index");
        };
        bgzf_block(f, c, &mut d, &mut comp, &mut plain)?;
        let want = (to - from) as usize - out.len();
        let take = (plain.len().saturating_sub(skip)).min(want);
        out.extend_from_slice(&plain[skip.min(plain.len())..skip.min(plain.len()) + take]);
        skip = 0;
        i += 1;
    }
    Ok(out)
}

/// Sequences held in memory, by name (bases are upper-cased on insert).
#[derive(Default, Clone)]
pub struct InMemory(pub HashMap<String, Arc<Vec<u8>>>);

impl InMemory {
    /// Adds a sequence.
    pub fn insert(&mut self, name: impl Into<String>, mut bases: Vec<u8>) {
        bases.make_ascii_uppercase();
        self.0.insert(name.into(), Arc::new(bases));
    }
}

impl Reference for InMemory {
    fn sequence(&self, name: &str, _len: u64) -> Result<Arc<Vec<u8>>> {
        self.0.get(name).cloned().ok_or_else(|| Error::Reference(format!("no sequence {name} loaded")))
    }

    fn fetch(&self, name: &str, start: u64, end: u64, out: &mut Vec<u8>) -> Result<()> {
        let Some(s) = self.0.get(name) else {
            return Err(Error::Reference(format!("no sequence {name} loaded")));
        };
        let end = (end as usize).min(s.len());
        if (start as usize) < end {
            out.extend_from_slice(&s[start as usize..end]);
        }
        Ok(())
    }
}
