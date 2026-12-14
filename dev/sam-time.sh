#!/bin/bash
# Single-threaded SAM reading, two mmst builds: user time for fastq, view and flagstat, in ABBA
# order (8 pairs), so neither build always runs first. Run it as a one-core job on a compute
# node; agentic1 is too loaded for differences of 10%.
#
# Usage: sam-time.sh OLD_MMST NEW_MMST FILE.sam > times.tsv
set -uo pipefail
# outputs are compared byte for byte (with samtools --no-PG, or another build): no provenance
export MM_NO_PROVENANCE=1
# and no run log on stderr (mm-io 0.2): quiet, which shows only warnings and errors
export MM_LOG=quiet
O=$(realpath "$1"); N=$(realpath "$2"); F=$3
tm=$(mktemp); trap 'rm -f "$tm"' EXIT
cat "$F" > /dev/null
echo "# host $(hostname); load $(cut -d' ' -f1-3 /proc/loadavg)" >&2
printf 'cmd\ttool\trun\tuser\tsys\telapsed\n'
for cmd in fastq view flagstat; do
  for run in 1 2 3 4 5 6 7 8; do
    if [ $((run % 2)) = 1 ]; then order="old new"; else order="new old"; fi
    for t in $order; do
      b=$O; [ $t = new ] && b=$N
      /usr/bin/time -f '%U\t%S\t%e' -o "$tm" "$b" $cmd -j 1 "$F" > /dev/null 2>&1
      printf '%s\t%s\t%s\t%s\n' $cmd $t $run "$(cat "$tm")"
    done
  done
done
