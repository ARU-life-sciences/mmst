#!/bin/bash
# The fixtures in tests/data/index (for tests/index.rs), made with samtools and tabix 1.20 from
# the inputs gen.py and tabix_gen.py write:
#
#   python3 gen.py G && python3 tabix_gen.py T && bash fixtures.sh G T [WORK]
#
# Needs samtools, tabix and bgzip 1.20 on PATH (module load samtools/1.20--h50ea8bc_0). Paths
# are absolute, as containerised samtools may not see the working directory; if it cannot see
# tests/data either, give a WORK folder it can see: the files are made there and copied in.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
dest=$(cd "$here/../../tests/data" && pwd)/index
out=${3:-$dest}
g=$(cd "$1" && pwd)
t=$(cd "$2" && pwd)
mkdir -p "$out"
out=$(cd "$out" && pwd)
cd "$out"

# BAM: the edge cases, also one record per BGZF block; a 600 Mb sequence; an unsorted file
samtools view -b --no-PG -o "$out/edge.bam" "$g/edge.sam"
python3 "$here/reblock.py" "$out/edge.bam" "$out/edge.records.bam" records
samtools index -o "$out/edge.bam.bai" "$out/edge.bam"
samtools index -c -o "$out/edge.bam.csi" "$out/edge.bam"
samtools index -m 12 -o "$out/edge.m12.csi" "$out/edge.bam"
samtools index -o "$out/edge.records.bam.bai" "$out/edge.records.bam"
samtools view -b --no-PG -o "$out/long.bam" "$g/long.sam"
samtools index -c -o "$out/long.bam.csi" "$out/long.bam"
samtools view -b --no-PG -o "$out/unsorted.bam" "$g/unsorted.sam"
# view --write-index, with stored blocks (-u: the same bytes whatever the libdeflate, so the same
# index): a .bai named with ##idx##, and the .csi it writes by default; the BAMs are not kept
samtools view -u --no-PG --write-index -o "$out/edge.u.bam##idx##$out/edge.u.bai" "$out/edge.bam"
samtools view -u --no-PG --write-index -o "$out/edge.u.bam" "$out/edge.bam"
rm "$out/edge.u.bam"
# regions: odd forms, then the random ones with a colon (whole sequences make the output long)
{
    printf '%s\n' '*' zz c1:200-100 c1:0-100 c2 c4 c1:1,000-2,000 c1:16300-16400 c1:1-1 'c1:-100' '{c3}:1-20000'
    grep ':' "$g/edge.regions" | grep -v -- '-$' | sed -n '12,70p'
} > "$out/edge.regions"
mapfile -t regs < "$out/edge.regions"
samtools view "$out/edge.bam" "${regs[@]}" > "$out/edge.regions.sam" 2> /dev/null
samtools view -c -F 4 -q 1 "$out/edge.bam" "${regs[@]}" > "$out/edge.count" 2> /dev/null

# tabix: every 20th line of the VCF (with its header) as .tbi, every 15th of the BED as .csi
awk '/^#/ || NR % 20 == 0' "$t/calls.vcf.txt" | bgzip > "$out/calls.vcf.gz"
tabix "$out/calls.vcf.gz"
grep ':' "$t/calls.vcf.regions" | head -40 > "$out/calls.regions"
mapfile -t regs < "$out/calls.regions"
tabix -h "$out/calls.vcf.gz" "${regs[@]}" > "$out/calls.regions.out"
awk '/^#/ || NR % 15 == 0' "$t/peaks.bed.txt" | bgzip > "$out/peaks.bed.gz"
tabix -C "$out/peaks.bed.gz"
grep ':' "$t/peaks.bed.regions" | head -40 > "$out/peaks.regions"
mapfile -t regs < "$out/peaks.regions"
tabix -h "$out/peaks.bed.gz" "${regs[@]}" > "$out/peaks.regions.out"
[ "$out" = "$dest" ] || { mkdir -p "$dest"; cp "$out"/* "$dest"/; }
ls -la "$dest"
