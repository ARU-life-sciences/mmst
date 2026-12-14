#!/bin/bash
# BAM reading, two mmst builds (and ntools, for reference): flagstat and fastq on warm files,
# T threads, ABBA order (3 pairs), output to /dev/null; then one run each into md5sum to check
# the outputs agree. Peak memory is in the maxrss column.
#
# Usage: bam-time.sh OLD_MMST NEW_MMST NTOOLS OUT.tsv WORKDIR THREADS  (WORKDIR on Lustre)
set -uo pipefail
# outputs are compared byte for byte (with samtools --no-PG, or another build): no provenance
export MM_NO_PROVENANCE=1
# and no run log on stderr (mm-io 0.2): quiet, which shows only warnings and errors
export MM_LOG=quiet
O=$(realpath "$1"); N=$(realpath "$2"); NT=$3; R=$4; W=$5; T=$6
export TMPDIR=/tmp
source /etc/profile.d/modules.sh; module load samtools/1.20--h50ea8bc_0
HIFI=/lustre/scratch122/tol/data/d/8/7/6/7/4/Malva_sylvestris/genomic_data/ddMalSylv1/pacbio/m84047_250109_115558_s1.ccs.bc2026.bam
HICBAM=/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/hic_downloads/donkey/hiC.Donkey-T2T_v2.sorted.bam
mkdir -p "$W"; tm=$(mktemp); trap 'rm -f "$tm" "$W/hic_sub.bam"' EXIT
echo "host $(hostname), $T threads, load $(cut -d' ' -f1-3 /proc/loadavg)"
# the donkey Hi-C subset of cdet's benchmark (first two chromosomes, about 12 GB)
samtools view -@ $T -b --output-fmt-option level=1 -o "$W/hic_sub.bam" $HICBAM NC_091790.1 NC_091791.1
printf 'input\tcmd\ttool\trun\tseconds\tcpu\tmaxrss_kb\texit\tmd5\n' > "$R"
go() {  # input cmd tool run (run "md5" hashes the output)
  local b md5=- args
  case $3 in old) b=$O;; new) b=$N;; ntools) b=$NT;; esac
  if [ $3 = ntools ]; then args=(-@ $T); else args=(-j $T); fi
  if [ $4 = md5 ]; then
    md5=$(/usr/bin/time -q -f '%e\t%P\t%M\t%x' -o "$tm" "$b" $2 "${args[@]}" "$F" 2> /dev/null | md5sum | cut -d' ' -f1)
  else
    /usr/bin/time -q -f '%e\t%P\t%M\t%x' -o "$tm" "$b" $2 "${args[@]}" "$F" > /dev/null 2> /dev/null
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$1" $2 $3 $4 "$(cat "$tm")" $md5 >> "$R"
}
for input in hifi hic; do
  F=$HIFI; [ $input = hic ] && F=$W/hic_sub.bam
  cat "$F" > /dev/null
  for cmd in flagstat fastq; do
    for run in 1 2 3; do
      go $input $cmd old $run; go $input $cmd new $run; go $input $cmd ntools $run
      go $input $cmd new $((run + 3)); go $input $cmd old $((run + 3))
    done
    for t in old new ntools; do go $input $cmd $t md5; done
  done
done
echo "medians (s), cpu, max rss (MB); md5 old=new, new=ntools"
awk -F'\t' 'NR > 1 {k = $1 " " $2 " " $3; if ($4 == "md5") m[k] = $9; else {s[k] = s[k] " " $5; c[k] = $6; if ($7 > r[k]) r[k] = $7}}
  END {for (k in s) print k, s[k], c[k], int(r[k] / 1024) "MB", m[k]}' "$R" | sort
