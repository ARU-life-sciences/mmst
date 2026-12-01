#!/usr/bin/env python3
"""Builds the test data: a random reference with N runs, reads covering
every CIGAR operation, mismatches (also against N), insertions, deletions,
skips, soft/hard clips, attached and detached mates, unmapped and
secondary/supplementary records, every tag type, and read groups.
samtools then writes CRAM 3.0 and the three 3.1 profiles, and its own
view/flagstat/idxstats/fastq outputs are the expected results.

    python3 make.py && sh make.sh     (needs samtools 1.20+)
"""
import random

rng = random.Random(7)
L = [6000, 4000]
names = ["chrA", "chrB"]
ref = {}
for n, l in zip(names, L):
    s = [rng.choice("ACGT") for _ in range(l)]
    for a, b in [(100, 140), (2500, 2510)]:
        if b < l:
            s[a:b] = "N" * (b - a)
    s[3000:3005] = list("acgtn")  # lowercase in the FASTA
    ref[n] = "".join(s)
with open("ref.fa", "w") as f:
    for n in names:
        f.write(f">{n} test sequence\n")
        s = ref[n]
        for i in range(0, len(s), 60):
            f.write(s[i : i + 60] + "\n")

comp = str.maketrans("ACGTN", "TGCAN")
def mutate(b):
    return rng.choice([x for x in "ACGT" if x != b.upper()])

def qual(n):
    return "".join(chr(33 + rng.randint(2, 40)) for _ in range(n))

def aligned(chrom, pos):
    """A read built from the reference with a random CIGAR."""
    r = ref[chrom].upper()
    p = pos - 1
    seq, cig = [], []
    def op(n, c):
        if cig and cig[-1][1] == c:
            cig[-1][0] += n
        else:
            cig.append([n, c])
    if rng.random() < 0.3:
        n = rng.randint(1, 20)
        seq += [rng.choice("ACGT") for _ in range(n)]
        op(n, "S")
    for _ in range(rng.randint(1, 5)):
        n = min(rng.randint(5, 40), len(r) - p - 250)
        if n <= 0:
            break
        for _ in range(n):
            b = r[p]
            seq.append(mutate(b) if rng.random() < 0.05 else (b if b != "N" or rng.random() < 0.5 else "A"))
            p += 1
        op(n, "M")
        k = rng.random()
        if k < 0.2:
            n = rng.randint(1, 6)
            seq += [rng.choice("ACGT") for _ in range(n)]
            op(n, "I")
        elif k < 0.4:
            n = rng.randint(1, 8)
            p += n
            op(n, "D")
        elif k < 0.45:
            n = rng.randint(20, 200)
            p += n
            op(n, "N")
    if rng.random() < 0.2:
        n = rng.randint(1, 15)
        seq += [rng.choice("ACGT") for _ in range(n)]
        op(n, "S")
    cigar = "".join(f"{n}{c}" for n, c in cig)
    if rng.random() < 0.1:
        cigar = f"{rng.randint(1,30)}H" + cigar
    return "".join(seq), cigar, p - (pos - 1)

def tags(i):
    t = [f"RG:Z:{'grp1' if i % 3 else 'grp2'}"]
    if i % 5 == 0:
        t.append(f"XI:i:{rng.randint(-100000, 100000)}")
    if i % 7 == 0:
        t.append(f"XF:f:{rng.uniform(-1000, 1000):.4f}")
    if i % 11 == 0:
        t.append("XB:B:s," + ",".join(str(rng.randint(-300, 300)) for _ in range(5)))
    if i % 13 == 0:
        t.append(f"XA:A:{rng.choice('xyz')}")
    if i % 17 == 0:
        t.append("XH:H:1AE301")
    if i % 19 == 0:
        t.append("XC:B:f," + ",".join(f"{rng.uniform(0, 1):.3f}" for _ in range(3)))
    return t

recs = []
n = 0
for chrom, l in zip(names, L):
    pos = 1
    while pos < l - 700:
        n += 1
        name = f"r{n:05d}"
        s1, c1, span1 = aligned(chrom, pos)
        mpos = pos + rng.randint(0, 300)
        s2, c2, span2 = aligned(chrom, mpos)
        kind = rng.random()
        if kind < 0.6:  # proper pair, both mapped
            tlen = max(pos + span1, mpos + span2) - pos
            recs.append((name, 99, chrom, pos, 60, c1, "=", mpos, tlen, s1, qual(len(s1)), tags(n)))
            recs.append((name, 147, chrom, mpos, 60, c2, "=", pos, -tlen, s2.translate(comp)[::-1][::-1], qual(len(s2)), tags(n)))
        elif kind < 0.7:  # mate unmapped
            recs.append((name, 73, chrom, pos, 30, c1, "=", pos, 0, s1, qual(len(s1)), tags(n)))
            recs.append((name, 133, chrom, pos, 0, "*", "=", pos, 0, s2, qual(len(s2)), tags(n)))
        elif kind < 0.8:  # single end, reverse, no quality
            recs.append((name, 16, chrom, pos, rng.randint(0, 60), c1, "*", 0, 0, s1, "*", tags(n)))
        elif kind < 0.9:  # secondary + supplementary
            recs.append((name, 256, chrom, pos, 0, c1, "*", 0, 0, "*", "*", tags(n)))
            recs.append((name, 2048, chrom, mpos, 5, c2, "*", 0, 0, s2, qual(len(s2)), tags(n)))
        else:  # duplicate, QC fail, mate on the other chromosome
            other = names[1 - names.index(chrom)]
            recs.append((name, 1 | 64 | 1024 | 512, chrom, pos, 20, c1, other, 50, 0, s1, qual(len(s1)), tags(n)))
        pos += rng.randint(5, 60)
for i in range(30):  # unplaced unmapped pairs
    name = f"u{i:03d}"
    a = "".join(rng.choice("ACGTN") for _ in range(50))
    b = "".join(rng.choice("ACGT") for _ in range(50))
    recs.append((name, 77, "*", 0, 0, "*", "*", 0, 0, a, qual(50), ["RG:Z:grp1"]))
    recs.append((name, 141, "*", 0, 0, "*", "*", 0, 0, b, qual(50), ["RG:Z:grp1"]))

def key(r):
    return (names.index(r[2]) if r[2] != "*" else 99, r[3])
recs.sort(key=key)
with open("reads.sam", "w") as f:
    f.write("@HD\tVN:1.6\tSO:coordinate\n")
    for nm, l in zip(names, L):
        f.write(f"@SQ\tSN:{nm}\tLN:{l}\n")
    f.write("@RG\tID:grp1\tSM:test\n@RG\tID:grp2\tSM:test\n")
    for r in recs:
        f.write("\t".join(str(x) for x in r[:11]) + ("\t" + "\t".join(r[11]) if r[11] else "") + "\n")
print(len(recs), "records")
