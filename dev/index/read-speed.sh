#!/bin/bash
# Did tracking virtual offsets slow BAM reading? flagstat with the binary before and after,
# alternating, three times each (the first pass also warms the cache).
#
#   bash read-speed.sh OLD_MMST NEW_MMST IN.bam THREADS
set -uo pipefail
old=$1 new=$2 in=$3 threads=$4
export TMPDIR=/tmp MM_NO_PROVENANCE=1
cat "$in" > /dev/null
for i in 1 2 3; do
    for b in "$old" "$new"; do
        /usr/bin/time -f "$(basename "$b") %e s %U user %M kB" "$b" flagstat "$in" -j "$threads" --quiet 2>&1 > /dev/null | tail -1
    done
done
