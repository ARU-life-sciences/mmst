#!/bin/bash
# mmst index and BAM region queries against samtools 1.20 on a real BAM: the .bai and .csi
# (time and memory with the same threads), then random regions (output md5 and -c counts).
#
#   bash real-bam.sh MMST IN.bam OUTDIR THREADS NREGIONS [COUNT_FILTERS (default "-F 0x904 -q 10")]
#
# The BAM is only read: the indexes go to OUTDIR, beside a symlink to it. Needs samtools and
# bgzip 1.20 on PATH; run as an LSF job (bq -l 'samtools/1.20--h50ea8bc_0').
set -uo pipefail
mmst=$1 in=$2 out=$3 threads=$4 nreg=$5
read -r -a filter <<< "${6--F 0x904 -q 10}"
export TMPDIR=/tmp MM_NO_PROVENANCE=1
mkdir -p "$out"
cd "$out" || exit 2
ln -sf "$in" data.bam
rm -f data.bam.bai data.bam.csi
bad=0
differ() { echo "DIFFER: $*"; bad=$((bad + 1)); }
t() { # label, command...: wall seconds and max RSS
    local label=$1
    shift
    /usr/bin/time -f "$label %e s %M kB" "$@" 2>> times.txt > /dev/null
}
: > times.txt
t "samtools index (bai)" samtools index -@ "$threads" -o s.bai data.bam
t "mmst index (bai)" "$mmst" index data.bam -j "$threads" -o m.bai --quiet
cmp s.bai m.bai && echo "BAI identical ($(stat -c %s s.bai) bytes)" || differ ".bai"
t "samtools index -c" samtools index -c -@ "$threads" -o s.csi data.bam
t "mmst index -c" "$mmst" index data.bam -c -j "$threads" -o m.csi --quiet
cmp <(bgzip -dc s.csi) <(bgzip -dc m.csi) && echo "CSI identical inflated" || differ ".csi"
cat times.txt
# random regions from the header (sizes 1 bp to 2 Mb), '*', and whole short sequences
samtools view -H data.bam | awk -v n="$nreg" -v seed=7 '
    $1 == "@SQ" { for (i = 2; i <= NF; i++) { if ($i ~ /^SN:/) name = substr($i, 4); if ($i ~ /^LN:/) len = substr($i, 4) }
                  names[++k] = name; lens[k] = len }
    END { srand(seed)
          for (i = 0; k > 0 && i < n; i++) { j = int(rand() * k) + 1; a = int(rand() * lens[j]) + 1
                                             w = int(10 ^ (rand() * 6.3)); print names[j] ":" a "-" a + w }
          print "*"; print "."; for (j = k; j > k - 3 && j > 0; j--) print names[j] }' > regions.txt
nrand=$(grep -c ':' regions.txt)
cp s.bai data.bam.bai
nq=0
while read -r reg; do
    nq=$((nq + 1))
    a=$(samtools view data.bam "$reg" 2> /dev/null | md5sum)
    b=$("$mmst" view data.bam "$reg" --quiet 2> /dev/null | md5sum)
    [ "$a" = "$b" ] || differ "view $reg"
done < <(head -"$((nrand / 2))" regions.txt)
# the first 100,000 records of '*' (unplaced reads, at the end) and '.' (from the start)
for reg in '*' .; do
    nq=$((nq + 1))
    a=$(samtools view data.bam "$reg" 2> /dev/null | head -100000 | md5sum)
    b=$("$mmst" view data.bam "$reg" --quiet 2> /dev/null | head -100000 | md5sum)
    [ "$a" = "$b" ] || differ "view $reg (first 100,000)"
done
# the rest as counts, with filters, all in one call each ('*' and '.' among them)
mapfile -t regs < <(tail -n +"$((nrand / 2 + 1))" regions.txt)
a=$(samtools view -@ "$threads" -c ${filter[@]+"${filter[@]}"} data.bam "${regs[@]}" 2> /dev/null)
b=$("$mmst" view -j "$threads" -c ${filter[@]+"${filter[@]}"} data.bam "${regs[@]}" --quiet 2> /dev/null)
[ "$a" = "$b" ] || differ "view -c ($a against $b)"
echo "count over ${#regs[@]} regions: $a"
# and through the .csi
rm -f data.bam.bai
cp s.csi data.bam.csi
a=$(samtools view -c data.bam "${regs[@]:0:50}" 2> /dev/null)
b=$("$mmst" view -c data.bam "${regs[@]:0:50}" --quiet 2> /dev/null)
[ "$a" = "$b" ] || differ "view -c with the .csi ($a against $b)"
rm -f data.bam.csi data.bam
echo "regions: $nq single-region views, ${#regs[@]} + 50 counted; $bad differ"
