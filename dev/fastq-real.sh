#!/bin/bash
# Real ToL files through `fastq`, comparing an old and a new mmst with samtools 1.20 on one
# node: the old and new are timed twice each, alternating, with the file already read into
# the page cache and output thrown away; then each tool's output is hashed. A SAM cut from the
# Hi-C CRAM also goes through view -h, flagstat and fastq, for the SAM reader.
#
# Usage: fastq-real.sh OLD_MMST NEW_MMST OUT.tsv WORKDIR    (WORKDIR on Lustre: the samtools
# container must see the SAM made there)
set -uo pipefail
# outputs are compared byte for byte (with samtools --no-PG, or another build): no provenance
export MM_NO_PROVENANCE=1
# and no run log on stderr (mm-io 0.2): quiet, which shows only warnings and errors
export MM_LOG=quiet
OLD=$(realpath "$1"); NEW=$(realpath "$2"); OUT=$3; W=$4; T=4
export TMPDIR=/tmp
source /etc/profile.d/modules.sh
module load samtools/1.20--h50ea8bc_0
D=/lustre/scratch122/tol/data
RAWHIC="$D/e/5/3/2/5/e/Pholiota_gummosa/genomic_data/gfPhoGumm1/hic-arima2/53249_6#15.cram"
HIC=$D/0/8/1/a/f/d/Impatiens_glandulifera/analysis/dImpGla2.1/read_mapping/hic/GCA_907164915.1.unmasked.hic.dImpGla2.cram
HICREF=$D/0/8/1/a/f/d/Impatiens_glandulifera/assembly/release/GCA_907164915.1/insdc/GCA_907164915.1.fa.gz
PB=$D/7/5/e/1/5/c/Vespertilio_murinus/analysis/GCA_963924515.1/read_mapping/pacbio/GCA_963924515.1.unmasked.pacbio.mVesMur1.cram
PBREF=$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz
HIFI=$D/d/8/7/6/7/4/Malva_sylvestris/genomic_data/ddMalSylv1/pacbio/m84047_250109_115558_s1.ccs.bc2026.bam
mkdir -p "$W"; tm=$(mktemp)
trap 'rm -f "$tm" "$W/hic.sam"' EXIT
echo "host $(hostname), $T threads"
printf 'input\tcmd\ttool\trun\tseconds\tmaxrss_kb\texit\tmd5\n' > "$OUT"

# label cmd tool run: times "${CMD[@]}", hashing its output when run is "md5"
go() {
  local md5=-
  if [ "$4" = md5 ]; then
    md5=$(/usr/bin/time -q -f '%e\t%M\t%x' -o "$tm" "${CMD[@]}" 2> /dev/null | md5sum | cut -d' ' -f1)
  else
    /usr/bin/time -q -f '%e\t%M\t%x' -o "$tm" "${CMD[@]}" > /dev/null 2> /dev/null
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "$4" "$(cat "$tm")" "$md5" >> "$OUT"
}

# label cmd file ref mmst-args... : old/new timed twice, then all three hashed
compare() {
  local label=$1 cmd=$2 f=$3 ref=$4; shift 4
  local mr=() sr=()
  [ -n "$ref" ] && mr=(-T "$ref") && sr=(--reference "$ref")
  cat "$f" > /dev/null
  for run in 1 2; do
    CMD=("$OLD" "$cmd" -j $T "${mr[@]}" "$@" "$f"); go "$label" "$cmd" old $run
    CMD=("$NEW" "$cmd" -j $T "${mr[@]}" "$@" "$f"); go "$label" "$cmd" new $run
  done
  CMD=("$OLD" "$cmd" -j $T "${mr[@]}" "$@" "$f"); go "$label" "$cmd" old md5
  CMD=("$NEW" "$cmd" -j $T "${mr[@]}" "$@" "$f"); go "$label" "$cmd" new md5
  local st=(samtools "$cmd" -@ $T "${sr[@]}")
  [ "$cmd" = view ] && st+=(--no-PG)
  CMD=("${st[@]}" "$@" "$f"); go "$label" "$cmd" samtools md5
}

compare rawhic_cram fastq "$RAWHIC" ""
compare hic_cram fastq "$HIC" "$HICREF"
compare pacbio_cram fastq "$PB" "$PBREF"
compare hifi_bam fastq "$HIFI" ""

# SAM: the first 2 million records of the Hi-C CRAM
samtools view -h --no-PG --reference "$HICREF" "$HIC" 2> /dev/null | awk '/^@/ || n++ < 2000000' > "$W/hic.sam"
compare hic_sam view "$W/hic.sam" "" -h
compare hic_sam flagstat "$W/hic.sam" ""
compare hic_sam fastq "$W/hic.sam" ""

echo "output identical (md5): old=new, new=samtools"
awk -F'\t' 'NR>1 && $4=="md5" {m[$1"\t"$2"\t"$3]=$8; k[$1"\t"$2]=1}
  END {for (x in k) print x "\t" (m[x"\told"]==m[x"\tnew"] ? "yes" : "NO") "\t" (m[x"\tnew"]==m[x"\tsamtools"] ? "yes" : "NO")}' "$OUT" | sort
