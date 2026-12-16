#!/usr/bin/env python3
"""SAM records that test BAM writing (make.sh gzips them to edge.sam.gz and has samtools
write expected.edge.bam): every tag type and B subtype, integers at the type boundaries, H
tags, tag types htslib takes beyond the spec (a, c, C, I, d, -0, B arrays retyped), '*'
fields, unmapped reads with and without a position, secondary and supplementary records,
no qualities, names of 254 characters, positions at bin boundaries, CIGARs of 65,535,
65,536 and 70,001 operations (CG tag in BAM) and a read of 300,000 bases."""
import random

rng = random.Random(7)
L = {"chr1": 2_000_000, "chr2": 50_000, "chrM": 16_000}
out = ["@HD\tVN:1.6\tSO:unsorted"]
out += [f"@SQ\tSN:{n}\tLN:{l}" for n, l in L.items()]
out += ["@RG\tID:rg1\tSM:x", "@PG\tID:edge\tPN:edge.py", "@CO\tedge cases for BAM writing"]


def add(*fields):
    out.append("\t".join(map(str, fields)))


def seq(n):
    return "".join(rng.choice("ACGTNacgtRYKMSWBDHVN=") for _ in range(n))


def qual(n):
    return "".join(chr(33 + rng.randint(0, 93)) for _ in range(n))


INTS = [0, 1, 127, 128, 255, 256, 32767, 32768, 65535, 65536, 2147483647, 2147483648, 4294967295,
        -1, -127, -128, -129, -32767, -32768, -32769, -2147483647, -2147483648]
FLOATS = ["0", "-0", "1.5", "3.14159265358979", "1e-30", "-2.5e10", "0.1", "16777217",
          "1.00000005960464477539063"]
RANGES = {"c": (-128, 127), "C": (0, 255), "s": (-32768, 32767), "S": (0, 65535),
          "i": (-2**31, 2**31 - 1), "I": (0, 2**32 - 1)}


def tags(i):
    t = [f"X{k}:i:{v}" for k, v in enumerate(rng.sample(INTS, 3))]
    t.append(f"XA:A:{rng.choice('ACGT!~')}")
    t.append("XZ:Z:" + "".join(rng.choice("abc def!@#") for _ in range(rng.randint(0, 12))))
    t.append(f"XH:H:{rng.choice(['', '00', 'DEADBEEF', '1a2B'])}")
    t.append(f"XF:f:{FLOATS[i % len(FLOATS)]}")
    sub = "cCsSiIf"[i % 7]
    n = rng.randint(0, 5)
    if sub == "f":
        vals = [str(rng.choice([0.5, -1.25, 1e-5, 123456.789, 0.1])) for _ in range(n)]
    else:
        lo, hi = RANGES[sub]
        vals = [str(rng.choice([lo, hi, 0, rng.randint(lo, hi)])) for _ in range(n)]
    t.append("XB:B:" + sub + "".join("," + v for v in vals))
    rng.shuffle(t)
    return t[: rng.randint(0, len(t))]


for i in range(150):
    chrom = rng.choice(list(L))
    pos = rng.randint(1, L[chrom] - 2000)
    kind = i % 10
    n = rng.randint(1, 60)
    if kind == 0:  # unmapped, no position
        add(f"u{i}", rng.choice([4, 77, 141]), "*", 0, 0, "*", "*", 0, 0, seq(n), rng.choice([qual(n), "*"]), *tags(i))
    elif kind == 1:  # unmapped, placed by its mate
        add(f"p{i}", 4 | 1 | 0x40 | 0x20 * (i % 2), chrom, pos, 0, "*", "=", pos, 0, seq(n), qual(n), *tags(i))
    elif kind == 2:  # no sequence, no qualities
        add(f"n{i}", [0, 16, 256, 2048][i % 4], chrom, pos, rng.randint(0, 255), f"{n}M", "*", 0, 0, "*", "*", *tags(i))
    else:
        ops, ql = [], 0
        if kind == 3:
            ops.append(f"{rng.randint(1, 30)}H")
        for _ in range(rng.randint(1, 6)):
            op = rng.choice("MMMIDNSP=X")
            k = rng.randint(1, 30)
            ops.append(f"{k}{op}")
            ql += k if op in "MIS=X" else 0
        if ql == 0:
            ops.append("5M")
            ql = 5
        flag = [0, 16, 256, 272, 2048, 2064, 99, 147, 83, 163, 512, 1024][i % 12]
        add(f"m{i}", flag, chrom, pos, rng.randint(0, 255), "".join(ops), rng.choice(["=", "*", "chr2"]),
            rng.randint(0, 1000), rng.randint(-500, 500), seq(ql), rng.choice([qual(ql), "*"]), *tags(i))
# CIGARs of more than 65,535 operations go into a CG tag in BAM; one just under
for k, nops in enumerate([65535, 65536, 70001]):
    ops = ["1M1I" if j % 2 == 0 else "1M1D" for j in range(nops // 2)] + (["1M"] if nops % 2 else [])
    ql = (nops // 2 + 1) // 2 * 2 + (nops // 2) // 2 + nops % 2
    add(f"longcigar{k}", 0, "chr1", 1000, 60, "".join(ops), "*", 0, 0, "ACGT" * (ql // 4) + "A" * (ql % 4),
        "I" * ql, "NM:i:5", "RG:Z:rg1")
add("longread", 0, "chr1", 5, 60, "300000M", "*", 0, 0, "ACGTTGCA" * 37500, "5" * 300000, "XL:i:1")
add("*", 4, "*", 0, 0, "*", "*", 0, 0, "ACGT", "IIII")
add("q" * 254, 4, "*", 0, 0, "*", "*", 0, 0, "AC", "II")
for p in [1, 16384, 16385, 131072, 1048576, 1999990]:
    add(f"edge{p}", 0, "chr1", p, 30, "10M", "*", 0, 0, "ACGTACGTAC", "IIIIIIIIII")
# what htslib's SAM reader takes beyond the spec (BW-02, BW-03)
for k, t in enumerate(["XA:a:x", "XC:c:y", "XD:C:z", "XI:I:5", "XE:d:3.25", "XN:i:-0", "XP:i:+7",
                       "B0:B:c,200", "B1:B:c,255", "B2:B:C,-1", "B3:B:S,-1,70000", "B4:B:c,1,,2",
                       "B5:B:c,", "B6:B:i,3000000000", "B7:B:c", "B8:B:s,-40000,5",
                       "BA:B:f,,1e-50,1.00000005960464477539063"]):
    add(f"lenient{k}", 4, "*", 0, 0, "*", "*", 0, 0, "AC", "II", t)
print("\n".join(out))
