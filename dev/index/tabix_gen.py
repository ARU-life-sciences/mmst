#!/usr/bin/env python3
"""Inputs for comparing mmst tabix with tabix 1.20 (tabix_compare.sh bgzips
them and runs both).

    python3 tabix_gen.py OUTDIR

Writes NAME.txt (to bgzip as NAME's file name in tabix_compare.sh), NAME.args
(tabix's indexing options) and NAME.regions. Cases: VCF with ##contig
lengths, END= tags (also before POS), symbolic alleles; BED with zero-length
intervals; GFF3; SAM (CIGARs with = and X, which tabix does not count); a
generic table with -s -b -e -S -c; CRLF lines and no final newline; header
and empty lines among the data; and inputs tabix refuses.
"""
import os
import random
import sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(5)
chroms = [("chr1", 3_000_000), ("chr2", 800_000), ("chrUn_1", 40_000), ("HLA:A*01", 20_000)]


def write(name, text, args="", regions=(), crlf=False, final_newline=True):
    with open(os.path.join(out, name + ".txt"), "w", newline="") as f:
        lines = text.split("\n")
        body = ("\r\n" if crlf else "\n").join(lines)
        if not final_newline:
            body = body.rstrip("\r\n")
        f.write(body)
    with open(os.path.join(out, name + ".args"), "w") as f:
        f.write(args + "\n")
    with open(os.path.join(out, name + ".regions"), "w") as f:
        for r in regions:
            f.write(r + "\n")


def rand_regions(names, n):
    regs = [".", "zz", "chr1:200-100", "chr1:0-100"]
    regs += [c for c, _ in names]
    for _ in range(n):
        c, l = rng.choice(names)
        a = rng.randint(1, l)
        kind = rng.random()
        if kind < 0.6:
            regs.append(f"{c}:{a}-{a + rng.choice([0, 1, 50, 1000, 20000, 300000])}")
        elif kind < 0.7:
            regs.append(f"{c}:{a}")
        elif kind < 0.8:
            k = rng.choice([1 << 14, 1 << 17, 1 << 20])
            regs.append(f"{c}:{max(1, k - 100)}-{k + 100}")
        elif kind < 0.9:
            regs.append(f"{c}:{a:,}-{a + 5000:,}")
        else:
            regs.append("{" + c + "}" + f":{a}-{a + 10000}")
    return regs


def bases(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


# --- VCF ---
lines = ["##fileformat=VCFv4.2"]
for c, l in chroms:
    lines.append(f"##contig=<ID={c},length={l}>")
lines.append('##INFO=<ID=END,Number=1,Type=Integer,Description="End">')
lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1")
for c, l in chroms:
    n = {"chr1": 30000, "chr2": 3000, "chrUn_1": 50, "HLA:A*01": 20}[c]
    pos = sorted(rng.randint(1, l - 2000) for _ in range(n))
    for p in pos:
        k = rng.random()
        if k < 0.7:
            ref, alt, info = bases(rng.choice([1, 1, 1, 2, 5, 30])), bases(1), "DP=10"
        elif k < 0.8:
            ref, alt, info = bases(1), "<DEL>", f"SVTYPE=DEL;END={p + rng.randint(1, 1500)}"
        elif k < 0.85:
            ref, alt, info = bases(1), "<DUP>", f"END={p + rng.randint(1, 900)};SVLEN=5"
        elif k < 0.87:
            ref, alt, info = bases(1), "<INV>", f"END={max(1, p - 10)}"
        elif k < 0.9:
            ref, alt, info = bases(1), "<CNV>", "SVEND=7;END=."
        else:
            ref, alt, info = bases(3), bases(2) + "," + bases(1), "."
        lines.append(f"{c}\t{p}\t.\t{ref}\t{alt}\t50\tPASS\t{info}\tGT\t0/1")
write("calls.vcf", "\n".join(lines), "", rand_regions(chroms, 250))
# the same as CSI (##contig lengths set the depth)
write("callsC.vcf", "\n".join(lines), "-C", rand_regions(chroms, 60))
write("callsM.vcf", "\n".join(lines), "-m 12", rand_regions(chroms, 60))

# --- BED (0-based; zero-length intervals) ---
lines = ["# a comment", "#chrom\tstart\tend"]
for c, l in chroms[:3]:
    starts = sorted(rng.randint(0, l - 5000) for _ in range(20000 if c == "chr1" else 500))
    for s in starts:
        e = s + rng.choice([0, 1, 10, 100, 3000])
        lines.append(f"{c}\t{s}\t{e}\tname{s}\t{rng.randint(0, 1000)}\t+")
write("peaks.bed", "\n".join(lines), "", rand_regions(chroms[:3], 200))
write("peaksC.bed", "\n".join(lines), "-C", rand_regions(chroms[:3], 50))

# --- GFF3 (sorted by start, as tabix needs; '###' lines kept in place) ---
lines = ["##gff-version 3", "##sequence-region chr1 1 3000000"]
for c, l in chroms[:2]:
    feats = []  # (start, order, line)
    p = 1
    while p < l - 20000:
        p += rng.randint(100, 30000)
        g = rng.randint(500, 15000)
        feats.append((p, len(feats), f"{c}\tsrc\tgene\t{p}\t{p + g}\t.\t+\t.\tID=g{p}"))
        feats.append((p, len(feats), f"{c}\tsrc\tmRNA\t{p}\t{p + g}\t.\t+\t.\tID=t{p};Parent=g{p}"))
        q = p
        while q < p + g - 100:
            e = min(p + g, q + rng.randint(50, 900))
            feats.append((q, len(feats), f"{c}\tsrc\texon\t{q}\t{e}\t.\t+\t.\tParent=t{p}"))
            q = e + rng.randint(50, 3000)
        if rng.random() < 0.05:
            feats.append((q, len(feats), "###"))
    lines += [f for _, _, f in sorted(feats)]
write("genes.gff", "\n".join(lines), "", rand_regions(chroms[:2], 200))
# CRLF line ends and no final newline
write("genescr.gff", "\n".join(lines[:3000]), "", rand_regions(chroms[:1], 60), crlf=True, final_newline=False)

# --- SAM (tabix -p sam): = and X are not counted ---
lines = ["@HD\tVN:1.6\tSO:coordinate"] + [f"@SQ\tSN:{c}\tLN:{l}" for c, l in chroms[:2]]
for c, l in chroms[:2]:
    for p in sorted(rng.randint(1, l - 1000) for _ in range(3000)):
        cig = rng.choice(["100M", "50=1X49=", "20M5D80M", "10S90M", "*", "30M1000N70M", "40m60m"])
        lines.append(f"r{p}\t0\t{c}\t{p}\t60\t{cig}\t*\t0\t0\t*\t*")
write("aln.sam", "\n".join(lines), "", rand_regions(chroms[:2], 120))

# --- a generic table: -s 2 -b 3 -e 4, one line skipped, '%' comments ---
lines = ["this line is skipped", "%comment"]
for c, l in chroms[:2]:
    for p in sorted(rng.randint(1, l - 1000) for _ in range(2000)):
        lines.append(f"x\t{c}\t{p}\t{p + rng.randint(0, 500)}\tv")
    lines.append("%a comment among the data")
write("table.tsv", "\n".join(lines), "-s 2 -b 3 -e 4 -S 1 -c %", rand_regions(chroms[:2], 100))
# -0: the generic table with 0-based starts
write("table0.tsv", "\n".join(lines), "-s 2 -b 3 -e 4 -S 1 -c % -0", rand_regions(chroms[:2], 50))
# empty lines and unparsable lines among the data (skipped when indexing)
lines = ["##gff-version 3"]
for p in range(1, 400_000, 997):
    lines.append(f"chr1\ts\tgene\t{p}\t{p + 50}\t.\t+\t.\tID={p}")
    if p % 13 == 0:
        lines.append("")
    if p % 17 == 0:
        lines.append("chr1\ts\tgene\tNaN\t5")
write("gaps.gff", "\n".join(lines), "", rand_regions(chroms[:1], 40))
# positions past 2^29: a .tbi cannot hold them, a .csi can
write("big.bed", "chrB\t10\t20\nchrB\t600000000\t600000100", "", ["chrB:600000000-600000200", "chrB"])
write("bigC.bed", "chrB\t10\t20\nchrB\t600000000\t600000100", "-C", ["chrB:600000000-600000200", "chrB"])
# only a header
write("onlyhead.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", "", ["chr1", "."])
# refused: unsorted, sequences apart
write("unsorted.bed", "c1\t100\t200\nc1\t50\t60", "", [])
write("apart.bed", "c1\t100\t200\nc2\t50\t60\nc1\t300\t400", "", [])
# region files for -R and -T
with open(os.path.join(out, "r.bed"), "w") as f:
    f.write("chr1\t1000\t50000\nchr2\t0\t100000\nchr1\t20000\t30000\nchr1\t1000000\t1000001\nchrX\t1\t5\n")
with open(os.path.join(out, "r.tab"), "w") as f:
    f.write("chr2\t500\t90000\nchr1\t70000\nchr1\t1,000-2,000\nchr1\n")
print("wrote", out)
