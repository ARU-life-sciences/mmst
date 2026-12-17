#!/bin/bash
# Whole ToL files: memory and time of the BAM reader and writer, and CRAM written through
# write::stream (regions and whole files), against mmst 0.3.0 and samtools 1.20; every output
# compared (BAM and index bytes, CRAM as the records samtools decodes from it).
# Usage: whole.sh NEW_MMST OLD_MMST OUTDIR THREADS   (as an LSF job: bq -m 16G -n 8 -t 4h)
#        CASES=4567 whole.sh ...   runs only those cases (default all, 1 to 7)
set -uo pipefail
new=$1 old=$2 out=$3 T=$4
CASES=${CASES:-1234567}
want() { [[ $CASES == *$1* ]]; }
D=/lustre/scratch122/tol/data
DONKEY=/lustre/scratch122/tol/teams/blaxter/users/mb39/cdet/hic_downloads/donkey/hiC.Donkey-T2T_v2.sorted.bam
HIFI=$D/d/8/7/6/7/4/Malva_sylvestris/genomic_data/ddMalSylv1/pacbio/m84047_250109_115558_s1.ccs.bc2026.bam
HIC=$D/0/8/1/a/f/d/Impatiens_glandulifera/analysis/dImpGla2.1/read_mapping/hic/GCA_907164915.1.unmasked.hic.dImpGla2.cram
HICREF=$D/0/8/1/a/f/d/Impatiens_glandulifera/assembly/release/GCA_907164915.1/insdc/GCA_907164915.1.fa.gz
PB=$D/7/5/e/1/5/c/Vespertilio_murinus/analysis/GCA_963924515.1/read_mapping/pacbio/GCA_963924515.1.unmasked.pacbio.mVesMur1.cram
PBREF=$D/7/5/e/1/5/c/Vespertilio_murinus/assembly/release/GCA_963924515.1/insdc/GCA_963924515.1.fa.gz
export TMPDIR=/tmp MM_NO_PROVENANCE=1 MM_LOG=quiet
source /etc/profile.d/modules.sh
module load badger/samtools/1.20 > /dev/null 2>&1
mkdir -p "$out" && cd "$out" || exit 1
bad=0
differ() { echo "DIFFER: $*"; bad=$((bad + 1)); }
printf 'case\ttool\tsecs\tmaxrss_mb\n'
t() { # case tool command...
    local c=$1 tool=$2
    shift 2
    /usr/bin/time -o time.txt -f '%e %M' "$@" > /dev/null 2> err.txt || { echo "# $c $tool failed: $(tail -2 err.txt)"; bad=$((bad + 1)); }
    local r
    r=$(tail -1 time.txt)
    printf '%s\t%s\t%s\t%s\n' "$c" "$tool" "${r% *}" "$(( ${r#* } / 1024 ))"
}
same() { cmp -s "$2" "$3" && echo "# $1: same bytes" || differ "$1: $2 $3"; }
# the records samtools reads from a file, as one checksum
recs() { samtools view --no-PG -@ "$T" ${2:+-T "$2"} "$1" | md5sum | cut -c1-32; }
same_recs() { # case ref file...
    local c=$1 ref=$2 first n=$bad
    shift 2
    first=$(recs "$1" "$ref")
    for f in "${@:2}"; do
        [ "$(recs "$f" "$ref")" = "$first" ] || differ "$c: $1 $f decode differently"
    done
    [ $n = $bad ] && echo "# $c: the same records ($first) in $*"
}

# 1. the 70 GB Hi-C BAM's .bai on 4 threads (0.3.0: 0.85 GB, samtools 62 MB)
if want 1; then
    t donkey_index samtools samtools index -@ 4 -o s.bai "$DONKEY"
    t donkey_index old "$old" index -j 4 -o o.bai "$DONKEY"
    t donkey_index new "$new" index -j 4 -o n.bai "$DONKEY"
    same donkey_index s.bai o.bai
    same donkey_index s.bai n.bai
    rm -f s.bai o.bai n.bai
fi
# 2. flagstat of it
if want 2; then
    t donkey_flagstat old sh -c "'$old' flagstat -j $T '$DONKEY' > o.txt"
    t donkey_flagstat new sh -c "'$new' flagstat -j $T '$DONKEY' > n.txt"
    same donkey_flagstat o.txt n.txt
fi
# 3. HiFi BAM (9 GB) written as BAM (0.3.0: 1.3 GB, samtools 17 MB)
if want 3; then
    t hifi_view_b samtools samtools view -@ "$T" --no-PG -b -o s.bam "$HIFI"
    t hifi_view_b old "$old" view -j "$T" --no-PG -o o.bam "$HIFI"
    t hifi_view_b new "$new" view -j "$T" --no-PG -o n.bam "$HIFI"
    same hifi_view_b s.bam o.bam
    same hifi_view_b s.bam n.bam
    rm -f s.bam o.bam n.bam
fi
# 4. HiFi BAM written as CRAM (unaligned: no reference); containers as samtools cuts them
if want 4; then
    t hifi_cram samtools samtools view -@ "$T" --no-PG -C -o s.cram "$HIFI"
    t hifi_cram old "$old" view -j "$T" --no-PG -o o.cram "$HIFI"
    t hifi_cram new "$new" view -j "$T" --no-PG -o n.cram "$HIFI"
    ls -l s.cram o.cram n.cram | awk '{print "# hifi_cram size", $NF, $5}'
    # the three CRAMs alike; the BAM as CRAM gives it back: unmapped reads' MAPQ (255 here)
    # is not stored in CRAM, and reads back as 0, from samtools' file too
    same_recs hifi_cram "" s.cram o.cram n.cram
    [ "$(samtools view --no-PG -@ "$T" "$HIFI" | awk 'BEGIN {OFS = "\t"} and($2, 4) {$5 = 0} 1' | md5sum | cut -c1-32)" = "$(recs n.cram)" ] \
        && echo "# hifi_cram: = the BAM with unmapped reads' MAPQ 0" || differ "hifi_cram: BAM and n.cram"
    rm -f s.cram o.cram n.cram
fi
# 5. the Hi-C CRAM (4.4 GB) written as CRAM again
if want 5; then
    t hic_cram_cram samtools samtools view -@ "$T" --no-PG -C -T "$HICREF" -o s.cram "$HIC"
    t hic_cram_cram old "$old" view -j "$T" --no-PG -T "$HICREF" -o o.cram "$HIC"
    t hic_cram_cram new "$new" view -j "$T" --no-PG -T "$HICREF" -o n.cram "$HIC"
    ls -l s.cram o.cram n.cram | awk '{print "# hic_cram_cram size", $NF, $5}'
    same_recs hic_cram_cram "$HICREF" "$HIC" s.cram o.cram n.cram
    rm -f s.cram o.cram n.cram
fi
# 6. regions written to CRAM (0.3.0 refused): of a CRAM through its .crai, with --write-index
if want 6; then
    seq1=$("$new" view -H "$HIC" | awk -F'\t' '$1 == "@SQ" {sub("SN:", "", $2); print $2; exit}')
    for c in "hic_region:$HIC:$HICREF:$seq1:20000000-60000000 $seq1:1-1000000" "pb_region:$PB:$PBREF:OZ004705.1"; do
        # the regions (last field) keep their colons
        IFS=: read -r name inp ref regs <<< "$c"
        read -ra r <<< "$regs"
        t "$name" samtools samtools view -@ "$T" --no-PG -C -T "$ref" --write-index -o s.cram "$inp" "${r[@]}"
        t "$name" new "$new" view -j "$T" --no-PG -T "$ref" --write-index -o n.cram "$inp" "${r[@]}"
        same_recs "$name" "$ref" s.cram n.cram
        [ "$(samtools view -c -T "$ref" "$inp" "${r[@]}")" = "$(samtools view -c -T "$ref" n.cram)" ] || differ "$name: record count"
        # the containers' references and spans, as samtools view --write-index gives them (the
        # offsets differ with the bytes); hic_region's regions are out of order, which samtools
        # index refuses ("not sorted") but view --write-index indexes, as mmst does
        cmp -s <(gzip -dc s.cram.crai | cut -f1-3) <(gzip -dc n.cram.crai | cut -f1-3) && echo "# $name: .crai spans = samtools view --write-index" || differ "$name: crai spans"
        if cp n.cram k.cram && samtools index k.cram 2>/dev/null; then
            cmp -s <(gzip -dc k.cram.crai) <(gzip -dc n.cram.crai) && echo "# $name: .crai = samtools index" || differ "$name: crai"
        else
            echo "# $name: not sorted, so no samtools index to compare"
        fi
        rm -f s.cram s.cram.crai n.cram n.cram.crai k.cram k.cram.crai
    done
fi
# 7. regions of a BAM (through its .bai) written to CRAM, with filters
if want 7; then
    "$new" view -j "$T" --no-PG -T "$PBREF" --write-index -o 'pb.bam##idx##pb.bam.bai' "$PB" OZ004705.1
    r=(OZ004705.1:1-30000000 OZ004705.1:20000000-50000000 nosuch)
    t pb_bam_regions samtools samtools view -@ "$T" --no-PG -C -T "$PBREF" -F 0x900 -q 5 -o s.cram pb.bam "${r[@]}"
    t pb_bam_regions new "$new" view -j "$T" --no-PG -T "$PBREF" -F 0x900 -q 5 -o n.cram pb.bam "${r[@]}"
    same_recs pb_bam_regions "$PBREF" s.cram n.cram
    rm -f s.cram n.cram pb.bam pb.bam.bai
fi
rm -f o.txt n.txt err.txt time.txt
echo "# $bad differences or failures"
