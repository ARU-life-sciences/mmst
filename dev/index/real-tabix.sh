#!/bin/bash
# mmst tabix against tabix 1.20 on a real annotation (GFF3) or variant file (VCF), gzipped.
#
#   bash real-tabix.sh MMST IN.gz OUTDIR NREGIONS PRESET
#
# Writes into OUTDIR: the file as given, recompressed with bgzip (tabix refuses it when it is
# not sorted, and so should mmst), and sorted by sequence and start, which both index as .tbi
# and .csi; then NREGIONS random regions, one call each, and all of them in one call with -h,
# -l and -R. Needs tabix and bgzip 1.20 on PATH; run as an LSF job.
set -uo pipefail
mmst=$1 in=$2 out=$3 nreg=$4 preset=$5
export TMPDIR=/tmp MM_NO_PROVENANCE=1 LC_ALL=C
mkdir -p "$out/s" "$out/m"
cd "$out" || exit 2
bad=0
differ() { echo "DIFFER: $*"; bad=$((bad + 1)); }
zcat "$in" | bgzip > s/asis.gz
col=4; [ "$preset" = vcf ] && col=2
(zcat "$in" | grep '^#'; zcat "$in" | grep -v '^#' | sort -t "$(printf '\t')" -k1,1 -k"$col,${col}n") | bgzip > s/sorted.gz
cp s/asis.gz s/sorted.gz m/
echo "$(zcat s/sorted.gz | grep -vc '^#') lines, $(stat -c %s s/sorted.gz) bytes compressed"
tabix -p "$preset" s/asis.gz 2> s.err; se=$?
"$mmst" tabix -p "$preset" m/asis.gz 2> m.err; me=$?
echo "as given: tabix exit $se ($(head -1 s.err)), mmst exit $me ($(tail -1 m.err))"
[ $((se != 0)) -eq $((me != 0)) ] || differ "as given: exit $se against $me"
for kind in tbi csi; do
    opt=; [ $kind = csi ] && opt=-C
    rm -f s/sorted.gz.$kind m/sorted.gz.$kind
    /usr/bin/time -f "tabix $kind %e s %M kB" tabix -f $opt -p "$preset" s/sorted.gz 2>> times.txt
    /usr/bin/time -f "mmst $kind %e s %M kB" "$mmst" tabix -f $opt -p "$preset" m/sorted.gz --quiet 2>> times.txt
    cmp <(bgzip -dc s/sorted.gz.$kind) <(bgzip -dc m/sorted.gz.$kind) && echo "$kind identical inflated" || differ ".$kind"
done
cat times.txt
rm -f s/sorted.gz.csi m/sorted.gz.csi
# random regions over the sequences with records (1 bp to 1 Mb), '.', and a few names
zcat s/sorted.gz | grep -v '^#' | awk -F'\t' -v p="$preset" '{ e = (p == "vcf") ? $2 : $5; if (e > len[$1]) len[$1] = e }
    END { for (c in len) print c "\t" len[c] }' | sort > seqs.txt
awk -v n="$nreg" -v seed=11 '{ names[++k] = $1; lens[k] = $2 }
    END { srand(seed)
          for (i = 0; i < n; i++) { j = int(rand() * k) + 1; a = int(rand() * lens[j]) + 1
                                    print names[j] ":" a "-" a + int(10 ^ (rand() * 6)) }
          print "."; for (j = 1; j <= 3 && j <= k; j++) print names[j] }' seqs.txt > regions.txt
awk -v seed=12 'BEGIN { srand(seed) } NR % 3 == 0 { a = int(rand() * $2); print $1 "\t" a "\t" a + 50000 }' seqs.txt > r.bed
nq=0
while read -r reg; do
    nq=$((nq + 1))
    a=$(tabix s/sorted.gz "$reg" 2> /dev/null | md5sum)
    b=$("$mmst" tabix m/sorted.gz "$reg" --quiet 2> /dev/null | md5sum)
    [ "$a" = "$b" ] || differ "$reg"
done < regions.txt
mapfile -t regs < <(grep ':' regions.txt)
for args in "-h" "-l" "-R r.bed" "-H"; do
    nq=$((nq + 1))
    a=$(tabix $args s/sorted.gz "${regs[@]}" 2> /dev/null | md5sum)
    b=$("$mmst" tabix $args m/sorted.gz "${regs[@]}" --quiet 2> /dev/null | md5sum)
    [ "$a" = "$b" ] || differ "tabix $args with ${#regs[@]} regions"
done
echo "$nq query calls ($(wc -l < regions.txt) single regions, then ${#regs[@]} at once with -h, -l, -R ($(wc -l < r.bed) BED lines), -H); $bad differ"
rm -f s/asis.gz m/asis.gz
