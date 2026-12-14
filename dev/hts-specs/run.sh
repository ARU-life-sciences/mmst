#!/bin/bash
# mmst against samtools 1.20 on the hts-specs test files: SAM (passed/ and failed/), BAM,
# CRAM 3.0 and 3.1, and the SAMtags examples. For each file it runs view -h, flagstat and
# fastq through both tools and compares standard output byte for byte, plus the exit status.
# For CRAMs that come with the SAM they should decode to, it also compares mmst's records
# with that SAM.
#
# Usage: run.sh HTS_SPECS_TEST_DIR MMST_BINARY OUT.tsv [PARALLEL]
#   HTS_SPECS_TEST_DIR  the test/ folder of github.com/samtools/hts-specs, on Lustre (the
#                       samtools container only sees /data, /lustre and /nfs)
#   MMST_BINARY         a frozen copy of the binary under test
# Verdicts: same, DIFF (both succeed, outputs differ), both_fail, mmst_fails (samtools
# succeeds), samtools_fails (mmst succeeds), PANIC, TIMEOUT, OOM (mmst over 4 GB).
# Only standard output and success/failure are compared; error messages are recorded.
set -uo pipefail
# outputs are compared byte for byte (with samtools --no-PG, or another build): no provenance
export MM_NO_PROVENANCE=1
# and no run log on stderr (mm-io 0.2): quiet, which shows only warnings and errors
export MM_LOG=quiet
T=$(realpath "$1"); M=$(realpath "$2"); OUT=$3; P=${4:-4}
source /etc/profile.d/modules.sh
module load samtools/1.20--h50ea8bc_0
REF=$T/cram/ce.fa
w=$(mktemp -d); trap 'rm -rf "$w"' EXIT
export T M REF w

one() {
  local f=$1 rel=${1#$T/} cmd d mrc src v diffl mx sx spec
  # the reference only for CRAM: given one, samtools adds @SQ lines from its .fai to a SAM
  # that has none
  local mr=() sr=()
  [[ $f == *.cram ]] && mr=(-T "$REF") && sr=(--reference "$REF")
  for cmd in view flagstat fastq; do
    case $cmd in
      view)     mc=("$M" view -h -j 2 "${mr[@]}" "$f");  sc=(samtools view -h --no-PG "${sr[@]}" "$f") ;;
      flagstat) mc=("$M" flagstat -j 2 "$f");          sc=(samtools flagstat "$f") ;;
      fastq)    mc=("$M" fastq -j 2 "${mr[@]}" "$f");  sc=(samtools fastq "${sr[@]}" "$f") ;;
    esac
    d=$(mktemp -d -p "$w")
    (ulimit -v 4000000; exec timeout 60 "${mc[@]}") > "$d/m" 2> "$d/m.err"; mrc=$?
    timeout 120 "${sc[@]}" > "$d/s" 2> "$d/s.err"; src=$?
    if grep -q 'panicked' "$d/m.err" || [ $mrc -eq 101 ]; then v=PANIC
    elif [ $mrc -eq 124 ]; then v=TIMEOUT
    elif grep -qE 'memory allocation of|capacity overflow' "$d/m.err" || [ $mrc -eq 134 ]; then v=OOM
    elif [ $mrc -eq 0 ] && [ $src -eq 0 ]; then cmp -s "$d/m" "$d/s" && v=same || v=DIFF
    elif [ $mrc -ne 0 ] && [ $src -ne 0 ]; then v=both_fail
    elif [ $mrc -ne 0 ]; then v=mmst_fails
    else v=samtools_fails
    fi
    diffl=""
    [ $v = DIFF ] && diffl=$(diff "$d/m" "$d/s" | head -4 | cut -c1-200 | tr '\t\n' ' |')
    # the expected SAM shipped beside a CRAM: records only (headers differ in @PG and order)
    spec=""
    if [ $cmd = view ] && [[ $f == *.cram ]] && [ -f "${f%.cram}.sam" ]; then
      if [ $mrc -ne 0 ]; then spec=mmst_failed
      elif cmp -s <(grep -v '^@' "$d/m") <(grep -v '^@' "${f%.cram}.sam"); then spec=same
      else spec=DIFF
      fi
    fi
    mx=$(grep -v -e '^\s*$' -e '^mmst failed after ' "$d/m.err" | head -1 | cut -c1-160 | tr '\t' ' ')
    sx=$(grep -v '^\[M::' "$d/s.err" | grep -v '^\s*$' | head -1 | cut -c1-160 | tr '\t' ' ')
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$rel" "$cmd" "$v" "$mrc" "$src" "$spec" "$mx" "$sx" "$diffl"
    rm -rf "$d"
  done
}
export -f one

{
  printf 'file\tcmd\tverdict\tmmst_rc\tsamtools_rc\tvs_spec_sam\tmmst_stderr\tsamtools_stderr\tfirst_diff\n'
  if [ -n "${ONLY:-}" ]; then printf '%s\n' $ONLY; else  # ONLY="file ..." runs just those
    ls "$T"/sam/passed/*.sam "$T"/sam/failed/*.sam "$T"/bam/passed/*.bam "$T"/SAMtags/*.sam \
       "$T"/cram/3.0/passed/*.cram "$T"/cram/3.0/failed/*.cram "$T"/cram/3.1/passed/*.cram
  fi |
    xargs -P "$P" -I{} bash -c 'one "$1"' _ {} | sort -t$'\t' -k1,1 -k2,2
} > "$OUT"
echo "$(tail -n +2 "$OUT" | wc -l) comparisons:"
tail -n +2 "$OUT" | cut -f3 | sort | uniq -c
