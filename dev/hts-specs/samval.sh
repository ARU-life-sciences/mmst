#!/bin/bash
# CRAM written by mmst, checked by samval (github.com/jkbonfield/sam_validator). Every
# hts-specs file mmst reads (SAM passed/, SAMtags, BAM, CRAM 3.0/3.1 passed/) is written as
# CRAM 3.1 and 3.0 by mmst and validated. When mmst's file fails, samtools 1.20 writes the
# same input as a control, since samval also objects to some of samtools' own output.
# Each written file is also decoded by samtools and compared with samtools' decoding of the
# input, so a file can be valid and still wrong.
#
# Usage: samval.sh HTS_SPECS_TEST_DIR MMST_BINARY SAMVAL_BINARY OUT.tsv
set -uo pipefail
# outputs are compared byte for byte (with samtools --no-PG, or another build): no provenance
export MM_NO_PROVENANCE=1
# and no run log on stderr (mm-io 0.2): quiet, which shows only warnings and errors
export MM_LOG=quiet
T=$(realpath "$1"); M=$(realpath "$2"); SV=$(realpath "$3"); OUT=$4
source /etc/profile.d/modules.sh
module load samtools/1.20--h50ea8bc_0
REF=$T/cram/ce.fa
w=$(mktemp -d -p "${SCRATCH_DIR:-/lustre/scratch122/tol/teams/blaxter/users/mb39/mmst/samval}"); trap 'rm -rf "$w"' EXIT

verdict() {  # samval's summary for one file: OK, or the failing codes
  local s
  s=$("$SV" -q -s "$1" 2>&1)
  case $? in
    0) echo OK ;;
    1) echo "$s" | awk '/^  (SYNTAX|DOMAIN|SEMANTIC) /{printf "%s%s:%s", sep, $2, $3; sep=","}' ;;
    *) echo "error: $(echo "$s" | head -1 | cut -c1-120)" ;;
  esac
}

printf 'file\tversion\tmmst_write\tsamval_mmst\tdecodes_same\tsamval_samtools\n' > "$OUT"
for f in "$T"/sam/passed/*.sam "$T"/SAMtags/*.sam "$T"/bam/passed/*.bam "$T"/cram/3.0/passed/*.cram "$T"/cram/3.1/passed/*.cram; do
  rel=${f#$T/}
  samtools view --no-PG --reference "$REF" "$f" > "$w/in.sam" 2>/dev/null || continue  # samtools can't read it
  for v in 3.1 3.0; do
    if ! "$M" view -j 2 -T "$REF" "$f" -o "$w/m.cram" --cram-version $v > /dev/null 2> "$w/m.err"; then
      printf '%s\t%s\tfails: %s\t\t\t\n' "$rel" $v "$(head -1 "$w/m.err" | cut -c1-120)" >> "$OUT"
      continue
    fi
    sm=$(verdict "$w/m.cram")
    same=no
    samtools view --no-PG --reference "$REF" "$w/m.cram" 2>/dev/null | cmp -s - "$w/in.sam" && same=yes
    st=""
    if [ "$sm" != OK ]; then
      samtools view --no-PG -C --reference "$REF" --output-fmt-option version=$v -o "$w/s.cram" "$f" 2>/dev/null &&
        st=$(verdict "$w/s.cram")
    fi
    printf '%s\t%s\tok\t%s\t%s\t%s\n' "$rel" $v "$sm" $same "$st" >> "$OUT"
  done
done
echo "$(tail -n +2 "$OUT" | wc -l) files written:"
tail -n +2 "$OUT" | awk -F'\t' '{print $3=="ok" ? "samval " ($4=="OK" ? "OK" : "flags") ", decodes same as input: " $5 : "mmst write fails"}' | sort | uniq -c
