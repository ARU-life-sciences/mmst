#!/bin/sh
# CRAMs and expected outputs from reads.sam (made by make.py) with samtools;
# absolute paths, as containerised samtools may not see the working directory
set -eu
d=$(cd "$(dirname "$0")" && pwd)
samtools faidx $d/ref.fa
samtools calmd -b $d/reads.sam $d/ref.fa 2>/dev/null > $d/md.bam
samtools view -C -T $d/ref.fa -O cram,version=3.0 -o $d/v30.cram $d/md.bam
for p in normal small archive; do
  samtools view -C -T $d/ref.fa -O cram,version=3.1,$p -o $d/v31_$p.cram $d/md.bam
done
samtools view -T $d/ref.fa --no-PG -h $d/v30.cram > $d/expected.sam
samtools flagstat $d/v30.cram > $d/expected.flagstat
samtools idxstats $d/v30.cram > $d/expected.idxstats
samtools fastq --reference $d/ref.fa $d/v30.cram 2>/dev/null > $d/expected.fq
samtools index $d/v30.cram
samtools view -T $d/ref.fa --no-PG $d/v30.cram chrA:2000-2600 > $d/expected.region.sam
# regions as htslib reads them: unplaced reads, unknown and invalid regions (warned about and
# skipped), {NAME}, NAME:-END, NAME:START, commas
samtools view -T $d/ref.fa --no-PG $d/v30.cram '*' zz 'chrA:200-100' 'chrA:0-100' 'chrB:1-500' \
  'chrA:1,000-1,200' 'chrA:-100' '{chrA}:5900-6000' 'chrA:5950' 'chrA:x-y' 'chrA:1-1' > $d/expected.regions.sam
printf 'chrA\t0\t3000\nchrA\t3000\t6000\nchrB\t0\t4000\n' > $d/windows.bed
samtools bedcov -j $d/windows.bed $d/v30.cram > $d/expected.bedcov
rm $d/md.bam
# BAM writing: samtools' BAM of the CRAM, and of SAM edge cases (edge.py)
samtools view -b --no-PG -T $d/ref.fa -o $d/expected.bam $d/v30.cram
python3 $d/edge.py | gzip -9n > $d/edge.sam.gz
samtools view -b --no-PG -o $d/expected.edge.bam $d/edge.sam.gz
