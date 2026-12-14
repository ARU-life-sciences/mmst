#!/bin/bash
# Reading speed, two mmst builds: flagstat and fastq on each input (warm), THREADS threads,
# ABBA order (3 pairs), output to /dev/null; then one run each into md5sum to check the
# builds agree. Inputs are LABEL=FILE, or LABEL=FILE@REF.fa for CRAM that needs a reference.
#
# Usage: read-time.sh OLD_MMST NEW_MMST OUT.tsv THREADS LABEL=FILE[@REF] ...
set -uo pipefail
# outputs are compared byte for byte (with samtools --no-PG, or another build): no provenance
export MM_NO_PROVENANCE=1
# and no run log on stderr (mm-io 0.2): quiet, which shows only warnings and errors
export MM_LOG=quiet
O=$(realpath "$1"); N=$(realpath "$2"); R=$3; T=$4; shift 4
tm=$(mktemp); trap 'rm -f "$tm"' EXIT
echo "host $(hostname), $T threads, load $(cut -d' ' -f1-3 /proc/loadavg)"
printf 'input\tcmd\ttool\trun\tseconds\tcpu\tmaxrss_kb\texit\tmd5\n' > "$R"
go() {  # input cmd tool run (run "md5" hashes the output)
  local b=$O md5=-
  [ $3 = new ] && b=$N
  if [ $4 = md5 ]; then
    md5=$(/usr/bin/time -q -f '%e\t%P\t%M\t%x' -o "$tm" "$b" $2 -j $T "${ref[@]}" "$F" 2> /dev/null | md5sum | cut -d' ' -f1)
  else
    /usr/bin/time -q -f '%e\t%P\t%M\t%x' -o "$tm" "$b" $2 -j $T "${ref[@]}" "$F" > /dev/null 2> /dev/null
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$1" $2 $3 $4 "$(cat "$tm")" $md5 >> "$R"
}
for spec in "$@"; do
  label=${spec%%=*}; F=${spec#*=}; ref=()
  case $F in *@*) ref=(-T "${F#*@}"); F=${F%@*};; esac
  cat "$F" > /dev/null
  for cmd in flagstat fastq; do
    r=(); [ $cmd = fastq ] && r=("${ref[@]}")
    ref_save=("${ref[@]}"); ref=("${r[@]}")
    for run in 1 2 3; do
      go $label $cmd old $run; go $label $cmd new $run
      go $label $cmd new $((run + 3)); go $label $cmd old $((run + 3))
    done
    go $label $cmd old md5; go $label $cmd new md5
    ref=("${ref_save[@]}")
  done
done
