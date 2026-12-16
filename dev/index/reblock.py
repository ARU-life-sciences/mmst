#!/usr/bin/env python3
"""Rewrites a BGZF file (BAM, or bgzipped text) with another block layout,
for testing virtual offsets: the same bytes, inflated, in blocks no writer
of ours makes.

    python3 reblock.py IN OUT LAYOUT [SEED]

LAYOUT:
  tiny     blocks of 1 to 300 bytes (records and the header span many blocks)
  empty    65,280-byte blocks with empty blocks among them
  noeof    65,280-byte blocks, no end-of-file block
  records  (BAM) the header in its own blocks, then one record per block,
           with an empty block after every third record
"""
import random
import struct
import sys
import zlib


def blocks_of(path):
    data = open(path, "rb").read()
    at, out = 0, []
    while at < len(data):
        bsize = struct.unpack("<H", data[at + 16 : at + 18])[0] + 1
        cdata = data[at + 18 : at + bsize - 8]
        out.append(zlib.decompress(cdata, -15))
        at += bsize
    return b"".join(out)


def block(raw):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    cdata = c.compress(raw) + c.flush()
    head = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
    head += struct.pack("<H", len(cdata) + 25)
    return head + cdata + struct.pack("<II", zlib.crc32(raw) & 0xFFFFFFFF, len(raw))


EOF = block(b"")


def main():
    src, dst, layout = sys.argv[1], sys.argv[2], sys.argv[3]
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
    data = blocks_of(src)
    parts = []
    if layout == "tiny":
        at = 0
        while at < len(data):
            n = rng.randint(1, 300)
            parts.append(data[at : at + n])
            at += n
    elif layout in ("empty", "noeof"):
        for at in range(0, len(data), 65280):
            parts.append(data[at : at + 65280])
            if layout == "empty" and rng.random() < 0.3:
                parts.append(b"")
    elif layout == "records":
        # BAM: magic, l_text, text, n_ref, refs
        l_text = struct.unpack("<i", data[4:8])[0]
        at = 8 + l_text
        n_ref = struct.unpack("<i", data[at : at + 4])[0]
        at += 4
        for _ in range(n_ref):
            l_name = struct.unpack("<i", data[at : at + 4])[0]
            at += 4 + l_name + 4
        for h in range(0, at, 65280):
            parts.append(data[h : min(at, h + 65280)])
        k = 0
        while at < len(data):
            n = struct.unpack("<i", data[at : at + 4])[0] + 4
            # a record longer than a block goes into several
            for s in range(at, at + n, 65280):
                parts.append(data[s : min(at + n, s + 65280)])
            at += n
            k += 1
            if k % 3 == 0:
                parts.append(b"")
    else:
        sys.exit(f"unknown layout {layout}")
    with open(dst, "wb") as f:
        for p in parts:
            f.write(block(p))
        if layout != "noeof":
            f.write(EOF)


main()
