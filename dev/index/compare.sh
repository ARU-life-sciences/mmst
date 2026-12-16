#!/bin/bash
# Compares mmst index and BAM region queries with samtools 1.20 on the inputs
# gen.py writes (and reblock.py copies of them).
#
#   python3 gen.py DIR && MMST=/path/to/mmst bash compare.sh DIR
#
# Needs samtools and bgzip 1.20 on PATH (module load samtools/1.20--h50ea8bc_0).
# Prints one line per difference and a count at the end; exit 1 if any differ.
set -u
dir=$1
here=$(cd "$(dirname "$0")" && pwd)
mmst=${MMST:-mmst}
export MM_NO_PROVENANCE=1
cd "$dir" || exit 2
nfiles=0 nidx=0 nreg=0 ncalls=0 bad=0
differ() { echo "DIFFER: $*"; bad=$((bad + 1)); }

for s in *.sam; do
    samtools view -b --no-PG -o "${s%.sam}.bam" "$s"
done
# other block layouts of the same records
python3 "$here/reblock.py" edge.bam edge.tiny.bam tiny 1
python3 "$here/reblock.py" edge.bam edge.records.bam records
python3 "$here/reblock.py" edge.bam edge.empty.bam empty 2
python3 "$here/reblock.py" dense.bam dense.empty.bam empty 3
python3 "$here/reblock.py" dense.bam dense.noeof.bam noeof
python3 "$here/reblock.py" dense.bam dense.tiny.bam tiny 4
python3 "$here/reblock.py" cg.bam cg.records.bam records
python3 "$here/reblock.py" cg.bam cg.tiny.bam tiny 5
python3 "$here/reblock.py" unplaced.bam unplaced.tiny.bam tiny 6
python3 "$here/reblock.py" empty.bam empty.tiny.bam tiny 7

# --- indexes: .bai byte for byte, .csi inflated; failures: exit status ---
for b in *.bam; do
    nfiles=$((nfiles + 1))
    for mode in bai csi m12 m16 m20; do
        case $mode in
            bai) so=(); ext=bai ;;
            csi) so=(-c); ext=csi ;;
            m*) so=(-m "${mode#m}"); ext=csi ;;
        esac
        samtools index "${so[@]}" -o "s.$b.$mode.$ext" "$b" 2> "s.$b.$mode.err"
        se=$?
        "$mmst" index "$b" "${so[@]}" -o "m.$b.$mode.$ext" --quiet 2> "m.$b.$mode.err"
        me=$?
        nidx=$((nidx + 1))
        if [ $se -ne 0 ] || [ $me -ne 0 ]; then
            if [ $((se != 0)) -ne $((me != 0)) ]; then
                differ "index $mode $b: samtools exit $se, mmst exit $me"
            fi
            continue
        fi
        if [ $ext = bai ]; then
            cmp -s "s.$b.$mode.$ext" "m.$b.$mode.$ext" || differ "index $mode $b"
        else
            cmp -s <(bgzip -dc "s.$b.$mode.$ext") <(bgzip -dc "m.$b.$mode.$ext") || differ "index $mode $b"
        fi
    done
done

# --- region queries: all regions in one call, then one call per region ---
query() { # BAM, index kind (bai or csi file to use), extra args...
    local b=$1 idx=$2
    shift 2
    local base=${b%%.*}
    [ -f "$base.regions" ] || return
    mapfile -t regs < <(tr ' ' '\n' < "$base.regions")
    rm -f "$b.bai" "$b.csi"
    cp "s.$b.$idx" "$b.${idx##*.}"
    samtools view "$@" "$b" "${regs[@]}" > s.out 2> /dev/null
    "$mmst" view "$@" "$b" "${regs[@]}" --quiet > m.out 2> /dev/null
    ncalls=$((ncalls + 1))
    nreg=$((nreg + ${#regs[@]}))
    cmp -s s.out m.out || differ "view $* $b (${#regs[@]} regions, $idx index)"
}
for b in *.bam; do
    case $b in unsorted* | nocoor* | nosq*) continue ;; esac
    [ -f "s.$b.bai.bai" ] && query "$b" bai.bai
    query "$b" csi.csi
    query "$b" m12.csi
    query "$b" m20.csi -c
    [ -f "s.$b.bai.bai" ] && query "$b" bai.bai -f 16 -F 1024 -q 20
    [ -f "s.$b.bai.bai" ] && query "$b" bai.bai -c -F 4
done
# one region at a time (each call separately), on two layouts
for b in edge.bam edge.tiny.bam dense.bam dense.empty.bam long.bam cg.records.bam; do
    base=${b%%.*}
    idx=bai.bai
    [ -f "s.$b.bai.bai" ] || idx=csi.csi
    rm -f "$b.bai" "$b.csi"
    cp "s.$b.$idx" "$b.${idx##*.}"
    while read -r reg; do
        samtools view "$b" $reg > s.out 2> /dev/null
        "$mmst" view "$b" $reg --quiet > m.out 2> /dev/null
        ncalls=$((ncalls + 1))
        nreg=$((nreg + 1))
        cmp -s s.out m.out || differ "view $b $reg"
    done < <(head -120 "$base.regions")
done
# the header with -h, and missing indexes
samtools view -h --no-PG edge.bam c1:16000-17000 > s.out
"$mmst" view -h --no-PG edge.bam c1:16000-17000 --quiet > m.out
ncalls=$((ncalls + 1)); nreg=$((nreg + 1))
cmp -s s.out m.out || differ "view -h"
echo "$nfiles BAM files, $nidx index builds, $ncalls view calls with $nreg regions compared; $bad differ"
[ $bad -eq 0 ]
