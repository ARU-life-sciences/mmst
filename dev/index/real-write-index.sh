#!/bin/bash
# mmst view --write-index (BAM with its .csi or .bai) against samtools 1.20 view --write-index
# on whole ToL files, and BAM written from regions of a BAM and of a CRAM.
#
#   bash real-write-index.sh MMST OUTDIR THREADS
#
# Per case: both tools' exit status (an unsorted input must fail in both), the BAM (compressed
# bytes, else inflated), the index when the BAMs are the same bytes, and the index against
# samtools index of mmst's BAM; wall time and memory in times.tsv. Outputs are deleted after
# each case. Needs samtools and bgzip 1.20 on PATH (module load badger/samtools/1.20); run as an
# LSF job.
set -uo pipefail
mmst=$1 out=$2 T=$3
D=/lustre/scratch122/tol/data
HIC=$D/0/8/1/a/f/d/Impatiens_glandulifera/analysis/dImpGla2.1/read_mapping/hic/GCA_907164915.1.unmasked.hic.dImpGla2.cram
HICREF=$D/0/8/1/a/f/d/Impatiens_glandulifera/assembly/release/GCA_907164915.1/insdc/GCA_907164915.1.fa.gz
PB=$D/7/5/e/1/5/c/Vespertilio_murinus/analysis/GCA_963924515.1/read_mapping/pacbio/GCA_963924515.1.unmasked.pacbio.mVesMur1.cram
PBREF=$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz
HIFI=$D/d/8/7/6/7/4/Malva_sylvestris/genomic_data/ddMalSylv1/pacbio/m84047_250109_115558_s1.ccs.bc2026.bam
HICBAM=/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/hic_downloads/donkey/hiC.Donkey-T2T_v2.sorted.bam
U=/lustre/scratch122/tol/teams/blaxter/users/mb39/mmst/unsorted
export TMPDIR=/tmp MM_NO_PROVENANCE=1
mkdir -p "$out"
cd "$out" || exit 2
echo "host $(hostname), $T threads, load $(cut -d' ' -f1-3 /proc/loadavg), $(samtools --version | head -1), $("$mmst" --version)"
bad=0
differ() { echo "DIFFER: $*"; bad=$((bad + 1)); }
same_index() { # A B: .bai byte for byte, .csi inflated
    case $1 in
        *.bai) cmp -s "$1" "$2" ;;
        *) cmp -s <(bgzip -dc "$1") <(bgzip -dc "$2") ;;
    esac
}
printf 'case\ttool\tseconds\tmax_kB\texit\n' > times.tsv
t() { # case, tool, command...
    local c=$1 tool=$2
    shift 2
    /usr/bin/time -f "$c	$tool	%e	%M	%x" -a -o times.tsv "$@"
}
# case, index kind (csi or bai), view arguments...
write() {
    local c=$1 ix=$2
    shift 2
    rm -f s.bam m.bam "s.$ix" "m.$ix" x.idx
    t "$c" samtools samtools view -@ "$T" --no-PG --write-index -o "s.bam##idx##s.$ix" "$@" 2> s.err
    local se=$?
    t "$c" mmst "$mmst" view -j "$T" --no-PG --write-index -o "m.bam##idx##m.$ix" "$@" --quiet 2> m.err
    local me=$?
    if [ $se -ne 0 ] || [ $me -ne 0 ]; then
        echo "$c: samtools exit $se ($(grep -v '^\[W' s.err | head -2 | tr '\n' ' ')), mmst exit $me ($(head -2 m.err | tr '\n' ' '))"
        [ $((se != 0)) -eq $((me != 0)) ] || differ "$c: exit status"
        [ $me -ne 0 ] && [ -e "m.$ix" ] && differ "$c: mmst failed but wrote m.$ix"
        rm -f s.bam m.bam "s.$ix" "m.$ix"
        return
    fi
    local how
    if cmp -s s.bam m.bam; then
        how="BAM the same bytes ($(stat -c %s m.bam) bytes)"
        same_index "s.$ix" "m.$ix" && how="$how, $ix the same ($(stat -c %s "m.$ix") bytes)" || differ "$c: $ix"
    else
        how="BAM compressed differently ($(stat -c %s s.bam) and $(stat -c %s m.bam) bytes)"
        cmp -s <(bgzip -dc s.bam) <(bgzip -dc m.bam) && how="$how, inflated the same" || differ "$c: BAM records"
    fi
    case $ix in bai) io=() ;; *) io=(-c) ;; esac
    samtools index "${io[@]}" -@ "$T" -o x.idx m.bam && same_index x.idx "m.$ix" &&
        how="$how; = samtools index of mmst's BAM" || differ "$c: $ix against samtools index of mmst's BAM"
    echo "$c: $how"
    rm -f s.bam m.bam "s.$ix" "m.$ix" x.idx
}

write hic_cram csi -T "$HICREF" "$HIC"
write hic_cram_l1 bai -1 -T "$HICREF" "$HIC"
write hifi_bam csi "$HIFI"
write hifi_bam_u bai -u "$HIFI"
# regions: of a CRAM (through its .crai), and of a BAM (through its .bai)
write pb_cram_region csi -T "$PBREF" "$PB" OZ004705.1
write hic_bam_region bai "$HICBAM" NC_091790.1:20000000-60000000
write hic_bam_regions_q csi -F 0x904 -q 10 "$HICBAM" NC_091791.1 NC_091792.1:1-30000000
# not sorted by position: both must stop
write unsorted_cram csi -T "$U/pieris/ref.fa" "$U/pieris/x.cram"
echo "--- times"
cat times.tsv
echo "$bad differ"
[ $bad -eq 0 ]
