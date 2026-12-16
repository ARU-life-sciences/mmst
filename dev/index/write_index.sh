#!/bin/bash
# Compares mmst view --write-index (BAM out, with its .csi or .bai) and BAM region queries
# written as BAM with samtools 1.20, on the inputs gen.py writes.
#
#   python3 gen.py DIR && MMST=/path/to/mmst bash write_index.sh DIR
#
# Needs samtools and bgzip 1.20 on PATH. For each input (the SAM files and their BAMs, and
# BAMs with other block layouts), as samtools view --write-index:
#   - OUT.bam (a .csi), OUT.bam##idx##OUT.bai and ##idx##OUT.csi; -u, -1 and the default level;
#     mmst on 1 and 4 threads, samtools on 1 and 4;
#   - the BAM inflated, and the index (.bai byte for byte, .csi inflated) when the BAMs are the
#     same compressed bytes (stored blocks with -u always are; other levels are when both
#     libdeflate versions compress alike);
#   - the index against samtools index of mmst's BAM (as samtools' --write-index gives it);
#   - regions to BAM (-b) through the .bai: up to 200 in one call (also with -F 4 -q 20 and
#     -n 500), and 40 one per call with --write-index.
# Inputs samtools cannot index (unsorted) must fail in both. Prints one line per difference and
# the counts; exit 1 if any differ.
set -u
dir=$1
here=$(cd "$(dirname "$0")" && pwd)
mmst=${MMST:-mmst}
export MM_NO_PROVENANCE=1
cd "$dir" || exit 2
n=0 nidx=0 nreg=0 bad=0 same_z=0 diff_z=0
differ() { echo "DIFFER: $*"; bad=$((bad + 1)); }
inflated() { bgzip -dc "$1" | md5sum | cut -c1-32; }
same_index() { # A B: .bai byte for byte, .csi inflated
    case $1 in
        *.bai) cmp -s "$1" "$2" ;;
        *) cmp -s <(bgzip -dc "$1") <(bgzip -dc "$2") ;;
    esac
}

for s in *.sam; do
    [ -f "${s%.sam}.bam" ] || samtools view -b --no-PG -o "${s%.sam}.bam" "$s"
done
[ -f edge.tiny.bam ] || python3 "$here/reblock.py" edge.bam edge.tiny.bam tiny 1
[ -f dense.empty.bam ] || python3 "$here/reblock.py" dense.bam dense.empty.bam empty 3

for in in *.sam *.bam; do
    case $in in s.* | m.*) continue ;; esac
    for lvl in u 1 d; do
        case $lvl in u) lo=(-u) ;; 1) lo=(-1) ;; d) lo=(-b) ;; esac
        for ix in csi bai name; do
            n=$((n + 1))
            sb="s.$in.$lvl.$ix.bam" mb="m.$in.$lvl.$ix.bam"
            case $ix in
                name) so="$sb" mo="$mb" si="$sb.csi" mi="$mb.csi" ;;
                *) so="$sb##idx##$sb.$ix" mo="$mb##idx##$mb.$ix" si="$sb.$ix" mi="$mb.$ix" ;;
            esac
            samtools view --no-PG "${lo[@]}" --write-index -o "$so" "$in" 2> s.err
            se=$?
            "$mmst" view --no-PG "${lo[@]}" --write-index -o "$mo" "$in" -j 4 --quiet 2> m.err
            me=$?
            if [ $se -ne 0 ] || [ $me -ne 0 ]; then
                [ $((se != 0)) -eq $((me != 0)) ] || differ "$in $lvl $ix: samtools exit $se, mmst exit $me: $(head -c 300 m.err)"
                [ $me -ne 0 ] && [ -e "$mi" ] && differ "$in $lvl $ix: mmst failed but wrote $mi"
                continue
            fi
            [ -f "$mi" ] || { differ "$in $lvl $ix: no $mi"; continue; }
            [ "$(inflated "$sb")" = "$(inflated "$mb")" ] || differ "$in $lvl $ix: BAM records"
            if cmp -s "$sb" "$mb"; then
                same_z=$((same_z + 1)) nidx=$((nidx + 1))
                same_index "$si" "$mi" || differ "$in $lvl $ix: index differs from samtools --write-index"
            else
                diff_z=$((diff_z + 1))
                [ $lvl = u ] && differ "$in $lvl $ix: -u BAM bytes differ"
            fi
            # samtools index of mmst's BAM
            case $ix in bai) io=() ;; *) io=(-c) ;; esac
            samtools index "${io[@]}" -o "x.$ix" "$mb" 2> /dev/null && nidx=$((nidx + 1)) &&
                { same_index "x.$ix" "$mi" || differ "$in $lvl $ix: index differs from samtools index of mmst's BAM"; }
            # mmst on one thread, samtools on four: the same files
            if [ $ix = csi ]; then
                "$mmst" view --no-PG "${lo[@]}" --write-index -o "m1.bam##idx##m1.csi" "$in" -j 1 --quiet 2> /dev/null
                cmp -s m1.bam "$mb" && cmp -s m1.csi "$mi" || differ "$in $lvl: -j 1 and -j 4 differ"
                samtools view --no-PG "${lo[@]}" -@ 4 --write-index -o "s4.bam##idx##s4.csi" "$in" 2> /dev/null
                if cmp -s s4.bam "$sb"; then same_index s4.csi "$si" || echo "NOTE: samtools -@ 4 gives another index for $in $lvl"; fi
                rm -f m1.bam m1.csi s4.bam s4.csi
            fi
            rm -f "$sb" "$mb" "$si" "$mi" "x.$ix"
        done
    done
done

# regions written as BAM, through the input's .bai (or .csi)
for in in *.bam; do
    case $in in s.* | m.* | unsorted* | nocoor* | nosq* | long*) continue ;; esac
    base=${in%%.*}
    [ -f "$base.regions" ] || continue
    mapfile -t regs < <(tr ' ' '\n' < "$base.regions" | head -200)
    rm -f "$in.bai" "$in.csi"
    samtools index "$in" 2> /dev/null || continue
    # all regions in one call (records), then one region per call with --write-index
    for f in "" "-F 4 -q 20"; do
        n=$((n + 1)) nreg=$((nreg + ${#regs[@]}))
        rm -f s.r.bam m.r.bam
        # shellcheck disable=SC2086
        samtools view --no-PG -b $f -o s.r.bam "$in" "${regs[@]}" 2> /dev/null || differ "regions $f $in: samtools failed"
        # shellcheck disable=SC2086
        "$mmst" view --no-PG -b $f -o m.r.bam "$in" "${regs[@]}" --quiet 2> /dev/null || differ "regions $f $in: mmst failed"
        [ "$(inflated s.r.bam)" = "$(inflated m.r.bam)" ] || differ "regions $f $in: BAM records"
    done
    # mmst's -n (samtools view has none): the first 500 records samtools prints
    n=$((n + 1)) nreg=$((nreg + ${#regs[@]}))
    rm -f m.r.bam
    "$mmst" view --no-PG -b -n 500 -o m.r.bam "$in" "${regs[@]}" --quiet 2> /dev/null || differ "regions -n 500 $in: mmst failed"
    cmp -s <(samtools view "$in" "${regs[@]}" 2> /dev/null | head -500) <(samtools view m.r.bam) || differ "regions -n 500 $in: records"
    for reg in "${regs[@]:0:40}"; do
        n=$((n + 1)) nreg=$((nreg + 1))
        rm -f s.r.bam s.r.bai m.r.bam m.r.bai
        samtools view --no-PG -b -F 4 --write-index -o "s.r.bam##idx##s.r.bai" "$in" "$reg" 2> /dev/null
        se=$?
        "$mmst" view --no-PG -b -F 4 --write-index -o "m.r.bam##idx##m.r.bai" "$in" "$reg" --quiet 2> /dev/null
        me=$?
        if [ $se -ne 0 ] || [ $me -ne 0 ]; then
            [ $((se != 0)) -eq $((me != 0)) ] || differ "region $reg $in: samtools exit $se, mmst exit $me"
            continue
        fi
        [ "$(inflated s.r.bam)" = "$(inflated m.r.bam)" ] || differ "region $reg $in: BAM records"
        if cmp -s s.r.bam m.r.bam; then
            nidx=$((nidx + 1))
            cmp -s s.r.bai m.r.bai || differ "region $reg $in: index"
        fi
    done
    rm -f "$in.bai" s.r.bam s.r.bai m.r.bam m.r.bai
done
rm -f s.err m.err
echo "$n writes compared ($same_z with the same compressed BAM, $diff_z not), $nidx indexes, $nreg regions; $bad differ"
[ $bad -eq 0 ]
