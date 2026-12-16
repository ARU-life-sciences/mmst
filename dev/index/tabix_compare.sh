#!/bin/bash
# Compares mmst tabix with tabix 1.20 on the inputs tabix_gen.py writes.
#
#   python3 tabix_gen.py DIR && MMST=/path/to/mmst bash tabix_compare.sh DIR
#
# Needs tabix and bgzip 1.20 on PATH. Prints one line per difference and a
# count at the end; exit 1 if any differ.
set -u
dir=$1
mmst=${MMST:-mmst}
cd "$dir" || exit 2
mkdir -p s m
nfiles=0 ncalls=0 nreg=0 bad=0
differ() { echo "DIFFER: $*"; bad=$((bad + 1)); }
# both exit 0 and print the same, or both fail
same() { # label, then two status/output pairs written by run
    local label=$1
    if [ "$se" -ne 0 ] || [ "$me" -ne 0 ]; then
        [ $((se != 0)) -eq $((me != 0)) ] || differ "$label: tabix exit $se, mmst exit $me"
        [ "$se" -ne 0 ] && [ "$me" -ne 0 ] && return
    fi
    cmp -s s.out m.out || differ "$label"
}

for t in *.txt; do
    name=${t%.txt}
    bgzip -c "$t" > "s/$name.gz"
    cp "s/$name.gz" "m/$name.gz"
    read -r -a args < "$name.args"
    nfiles=$((nfiles + 1))
    tabix "${args[@]}" "s/$name.gz" 2> s.err
    se=$?
    "$mmst" tabix "${args[@]}" "m/$name.gz" --quiet 2> m.err
    me=$?
    if [ $se -ne 0 ] || [ $me -ne 0 ]; then
        [ $((se != 0)) -eq $((me != 0)) ] || differ "index $name: tabix exit $se, mmst exit $me"
        continue
    fi
    ext=tbi
    [ -f "s/$name.gz.csi" ] && ext=csi
    cmp -s <(bgzip -dc "s/$name.gz.$ext") <(bgzip -dc "m/$name.gz.$ext") || differ "index $name ($ext)"
    mapfile -t regs < "$name.regions"
    [ ${#regs[@]} -gt 0 ] || continue
    # all regions in one call; with the header; separate; only the header; the list
    for extra in "" "-h" "--separate-regions"; do
        tabix $extra "s/$name.gz" "${regs[@]}" > s.out 2> /dev/null; se=$?
        "$mmst" tabix $extra "m/$name.gz" "${regs[@]}" --quiet > m.out 2> /dev/null; me=$?
        ncalls=$((ncalls + 1)); nreg=$((nreg + ${#regs[@]}))
        same "query $extra $name (${#regs[@]} regions)"
    done
    for extra in "-H" "-l" "-R r.bed" "-R r.tab" "-T r.bed ." "-R r.bed chr2:1-1000" "-h ."; do
        tabix $extra "s/$name.gz" > s.out 2> /dev/null; se=$?
        "$mmst" tabix $extra "m/$name.gz" --quiet > m.out 2> /dev/null; me=$?
        ncalls=$((ncalls + 1)); nreg=$((nreg + 1))
        same "query $extra $name"
    done
    # one region per call
    for reg in "${regs[@]:0:40}"; do
        tabix "s/$name.gz" "$reg" > s.out 2> /dev/null; se=$?
        "$mmst" tabix "m/$name.gz" "$reg" --quiet > m.out 2> /dev/null; me=$?
        ncalls=$((ncalls + 1)); nreg=$((nreg + 1))
        same "query $name $reg"
    done
done
# refused: plain gzip, plain text, an index that exists (without -f)
gzip -c calls.vcf.txt > s/plain.vcf.gz; cp s/plain.vcf.gz m/
cp calls.vcf.txt s/text.vcf; cp calls.vcf.txt m/text.vcf
for f in plain.vcf.gz text.vcf calls.vcf.gz; do
    tabix "s/$f" 2> /dev/null; se=$?
    "$mmst" tabix "m/$f" --quiet 2> /dev/null; me=$?
    nfiles=$((nfiles + 1))
    [ $((se != 0)) -eq $((me != 0)) ] || differ "refuse $f: tabix exit $se, mmst exit $me"
    [ $se -ne 0 ] || differ "tabix did not refuse $f"
done
echo "$nfiles files indexed, $ncalls query calls with $nreg regions compared; $bad differ"
[ $bad -eq 0 ]
