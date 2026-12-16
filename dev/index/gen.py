#!/usr/bin/env python3
"""Inputs for comparing mmst index and BAM region queries with samtools 1.20.

    python3 gen.py OUTDIR      then: bash compare.sh OUTDIR (needs samtools 1.20)

Writes SAM files (samtools view -b turns them into BAM in compare.sh), and
region lists. The cases:
  edge      bin boundaries (16k, 128k, 1M, 8M, 64M), long N skips, '*' CIGARs,
            CIGARs of only clips/insertions, unmapped reads placed with their
            mate, sequences without reads, 300 short sequences, unplaced reads
  dense     150,000 reads on 2 Mb: chunks that survive the 64 kb merge, a
            linear index with every window set
  long      a 600 Mb sequence (past BAI's 512 Mb: samtools index needs -c)
  cg        a read with 70,000 CIGAR operations (stored in a CG:B:I tag)
  empty     a header and no reads; unplaced: only unplaced unmapped reads;
  nosq      no @SQ lines and unplaced reads
  unsorted, unsorted_chrom, nocoor_mid: inputs samtools index refuses
reblock.py makes copies of the BAMs with other BGZF block layouts.
"""
import os
import random
import sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(11)


def seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def qual(n):
    return "".join(chr(33 + rng.randint(2, 40)) for _ in range(n))


def rec(name, flag, ref, pos, mapq, cigar, rnext="*", pnext=0, tlen=0, s=None, extra=""):
    if s is None:
        n = qlen(cigar) if cigar != "*" else 50
        s = seq(n)
    q = qual(len(s)) if s != "*" else "*"
    line = f"{name}\t{flag}\t{ref}\t{pos}\t{mapq}\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{s}\t{q}"
    return line + (("\t" + extra) if extra else "")


def qlen(cigar):
    n, num = 0, ""
    for c in cigar:
        if c.isdigit():
            num += c
        else:
            if c in "MIS=X":
                n += int(num)
            num = ""
    return n


def write(name, refs, lines, hd="@HD\tVN:1.6\tSO:coordinate"):
    with open(os.path.join(out, name + ".sam"), "w") as f:
        f.write(hd + "\n")
        for r, l in refs:
            f.write(f"@SQ\tSN:{r}\tLN:{l}\n")
        for l in lines:
            f.write(l + "\n")


def regions(name, refs, n, extra=()):
    """Random regions over `refs` (plus whole sequences, odd forms, and `extra`)."""
    regs = list(extra)
    for r, l in refs:
        regs.append(r)
    for _ in range(n):
        r, l = rng.choice(refs)
        kind = rng.random()
        if kind < 0.45:
            a = rng.randint(1, l)
            b = min(l, a + rng.choice([0, 1, 10, 100, 1000, 20000, 200000, 3000000]))
            regs.append(f"{r}:{a}-{b}")
        elif kind < 0.6:
            # around a bin boundary
            k = rng.choice([1 << 14, 1 << 17, 1 << 20, 1 << 23, 1 << 26])
            if k > l:
                k = 1 << 14
            a = max(1, k - rng.randint(0, 300))
            b = k + rng.randint(0, 300)
            regs.append(f"{r}:{a}-{b}")
        elif kind < 0.7:
            regs.append(f"{r}:{rng.randint(1, l)}")
        elif kind < 0.8:
            regs.append(f"{r}:-{rng.randint(1, l)}")
        elif kind < 0.85:
            a = rng.randint(1, l)
            regs.append(f"{r}:{a:,}-{a + rng.randint(0, 50000):,}")
        else:
            # past the end of the sequence
            a = l + rng.randint(-100, 1000)
            regs.append(f"{r}:{max(1, a)}-{a + 5000}")
    with open(os.path.join(out, name + ".regions"), "w") as f:
        for x in regs:
            f.write(x + "\n")


# --- edge ---
refs = [("c1", 70_000_000), ("c2", 1000), ("c3", 200_000), ("c4", 5000)]
refs += [(f"s{i}", rng.randint(1000, 5000)) for i in range(300)]
recs = []  # (ref index, pos, line)
k = 0


def add(ri, pos, line):
    recs.append((ri, pos, len(recs), line))


for b in [1 << 14, 1 << 17, 1 << 20, 1 << 23, 1 << 26]:
    for d in [-150, -100, -1, 0, 1, 50]:
        p = b + d
        for cig in ["100M", "60M", "1M", "30M2000N30M", "40M5D40M", "10S80M10S"]:
            k += 1
            add(0, p, rec(f"e{k}", 0, "c1", p, 60, cig))
# long skips over many bins
for p in [5000, 300_000, 9_000_000]:
    k += 1
    add(0, p, rec(f"e{k}", 16, "c1", p, 30, "50M3000000N50M"))
# '*' CIGAR, mapped; CIGARs with no reference length
for p in [20, 70_000, 9_999_999]:
    k += 1
    add(0, p, rec(f"e{k}", 0, "c1", p, 0, "*", s=seq(40)))
    k += 1
    add(0, p, rec(f"e{k}", 0, "c1", p, 0, "20S"))
    k += 1
    add(0, p, rec(f"e{k}", 0, "c1", p, 0, "5S10I5S"))
# pairs: one mapped, its mate unmapped and placed with it
for p in [1000, 16_380, 131_000, 65_000_000, 69_999_990]:
    k += 1
    add(0, p, rec(f"p{k}", 1 | 8 | 32 | 64, "c1", p, 60, "10M", "=", p))
    add(0, p, rec(f"p{k}", 1 | 4 | 128, "c1", p, 0, "*", "=", p))
# unmapped reads placed on c4 only (no mapped reads there)
for p in [1, 100, 4999]:
    k += 1
    add(3, p, rec(f"u{k}", 1 | 4 | 64, "c4", p, 0, "*", "=", p))
# c3: reads at the start and end, secondary and supplementary, many MAPQs
for p in [1, 2, 3, 16384, 16385, 199_900]:
    for fl in [0, 16, 256, 2048, 512, 1024]:
        k += 1
        add(2, p, rec(f"c{k}", fl, "c3", p, rng.randint(0, 60), "100M" if p < 199_900 else "50M"))
# a few short sequences with reads, most without
for i in range(0, 300, 7):
    r, l = refs[4 + i]
    for _ in range(rng.randint(1, 5)):
        p = rng.randint(1, l - 50)
        k += 1
        add(4 + i, p, rec(f"s{k}", rng.choice([0, 16, 4]), r, p, rng.randint(0, 60), "50M"))
recs.sort(key=lambda x: (x[0], x[1], x[2]))
lines = [x[3] for x in recs]
for i in range(20):
    lines.append(rec(f"un{i}", 4, "*", 0, 0, "*", s=seq(30)))
write("edge", refs, lines)
regions("edge", refs[:5] + refs[4:40], 300, extra=["*", ".", "zz", "c1:200-100", "c1:0-100", "c2", "c4", "c1:1,000-2,000", "c1:16384", "c1", "c1:1-1"])

# --- dense ---
refs_d = [("d1", 2_000_000), ("d2", 50_000)]
pos = sorted(rng.randint(1, 1_999_800) for _ in range(150_000))
lines = []
for i, p in enumerate(pos):
    fl = rng.choice([0, 16, 0, 16, 1024, 256])
    lines.append(rec(f"d{i}", fl, "d1", p, rng.randint(0, 60), "150M" if i % 50 else "70M500N80M"))
for i, p in enumerate(sorted(rng.randint(1, 49_000) for _ in range(500))):
    lines.append(rec(f"x{i}", 0, "d2", p, 10, "100M"))
for i in range(300):
    lines.append(rec(f"du{i}", 4, "*", 0, 0, "*", s=seq(100)))
write("dense", refs_d, lines)
regions("dense", refs_d, 400, extra=["*", ".", "d1:1-2000000", "d1:1000000-1000000", "d1:1-16384 d1:16385-32768"])

# --- long ---
refs_l = [("big", 600_000_000), ("small", 10_000)]
lines = []
for i, p in enumerate([1, 16_384, 300_000_000, 536_870_000, 536_870_900, 536_870_912, 599_999_000]):
    lines.append(rec(f"l{i}", 0, "big", p, 60, "100M"))
lines.append(rec("ls", 0, "small", 5, 60, "100M"))
write("long", refs_l, lines)
regions("long", refs_l, 60, extra=["big:536870000-536871000", "big:599999000-600000000", "big:536870913"])

# --- cg: a CIGAR of 70,000 operations (35,000 x 1M1I, then 1M) ---
n = 35_000
cig = "1M1I" * n + "1M"
refs_c = [("g1", 200_000)]
lines = [
    rec("before", 0, "g1", 10, 60, "100M"),
    rec("long", 0, "g1", 100, 60, cig, s=seq(2 * n + 1)),
    rec("after", 0, "g1", 30_000, 60, "100M"),
    rec("after2", 0, "g1", 40_000, 60, "100M"),
]
write("cg", refs_c, lines)
regions("cg", refs_c, 40, extra=["g1:35050-35100", "g1:35101-35200", "g1:20000-35000"])

# --- empty, unplaced, nosq ---
write("empty", [("e1", 1000), ("e2", 2000)], [])
regions("empty", [("e1", 1000), ("e2", 2000)], 5, extra=["*", "."])
write("unplaced", [("e1", 1000)], [rec(f"n{i}", 4, "*", 0, 0, "*", s=seq(20)) for i in range(50)])
regions("unplaced", [("e1", 1000)], 5, extra=["*", ".", "*", "."])
write("nosq", [], [rec(f"n{i}", 4, "*", 0, 0, "*", s=seq(20)) for i in range(10)], hd="@HD\tVN:1.6")

# --- inputs samtools index refuses ---
r2 = [("r1", 100_000), ("r2", 100_000)]
write("unsorted", r2, [rec("a", 0, "r1", 2000, 60, "10M"), rec("b", 0, "r1", 1000, 60, "10M")])
write("unsorted_chrom", r2, [rec("a", 0, "r1", 2000, 60, "10M"), rec("b", 0, "r2", 1000, 60, "10M"), rec("c", 0, "r1", 3000, 60, "10M")])
write("nocoor_mid", r2, [rec("a", 0, "r1", 2000, 60, "10M"), rec("u", 4, "*", 0, 0, "*", s=seq(10)), rec("c", 0, "r2", 3000, 60, "10M")])
print("wrote", out)
