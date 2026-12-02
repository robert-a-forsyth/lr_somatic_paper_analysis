#!/usr/bin/env bash
# Run from inside Fig6/
# Requires: conda env 'methylartist' with methylartist installed
#
# Override defaults:
#   DATA_DIR=../Run/out
#   REF=../Run/data/Homo_sapiens_assembly38_masked_noALT.fasta
#   GTF=../Run/data/gencode.v46.basic.annotation.sorted.gtf.gz

# NOTE: the 6mA calls need --infer_implicit/--force_implicit, which exist only in the
# fork at github.com/robert-a-forsyth/methylartist (both are absent from released
# methylartist, incl. the bioconda 1.5.3 build, which also reports version 1.5.3).
# Without them every m6A call is masked and the 6mA panels come out empty.

set -euo pipefail

: "${DATA_DIR:=../Run/out}"
: "${REF:=../Run/data/Homo_sapiens_assembly38_masked_noALT.fasta}"
: "${GTF:=../Run/data/gencode.v46.basic.annotation.sorted.gtf.gz}"

PB_BAM="${DATA_DIR}/CCS15-PB/bamfiles/CCS15-PB_tumor.bam"

# methylartist draws its panels with matplotlib, whose default face is DejaVu Sans.
# Point it at Helvetica so the panels match the labels make_figure6.R adds. There is no
# true Helvetica here -- both fontconfig and matplotlib resolve the request to Nimbus
# Sans, URW's metric-compatible Helvetica clone -- so naming it explicitly keeps
# matplotlib from silently falling back to DejaVu.
MPL_DIR="$(pwd)/.mplconfig"
mkdir -p "$MPL_DIR"
cat > "$MPL_DIR/matplotlibrc" <<'RC'
font.family: sans-serif
font.sans-serif: Helvetica, Nimbus Sans, Arial, Liberation Sans, DejaVu Sans
RC
export MATPLOTLIBRC="$MPL_DIR/matplotlibrc"

# 1.5 kb windows, equal width so the two panels stay directly comparable.
# TERT is centred on the somatic promoter mutation chr5:1,299,593 G>A.
# FAM50B is centred on the haplotype-specific FIRE element chr6:3,849,078-3,849,514
# (midpoint 3,849,296), i.e. on the 6mA change itself.
TERT_LOCUS="chr5:1298850-1300350"
FAM50B_LOCUS="chr6:3848550-3850050"

# Haplotype-specific FIRE peak shaded on the FAM50B 6mA panel.
FAM50B_FIRE_PEAK="3849078-3849514"

# Variant ticks on the TERT reads, sized to match the methylation glyphs: the read
# panel draws those at --readmarkersize (default 2.0 pt), while --variantsize defaults
# to 6, i.e. three times larger. Subset to the promoter mutation alone so the
# marker is unambiguous -- the phased somatic call set also carries chr5:1,299,641 T>C
# inside this window, which would otherwise be ticked too.
SOMATIC_VCF="${DATA_DIR}/CCS15-PB/variants/phased/somatic_smallvariants.vcf.gz"
TERT_VARIANT_VCF="CCS15-PB_TERT_promoter_variant.vcf.gz"
: "${BGZIP:=/staging/leuven/stg_00096/home/rforsyth/LRSomatic/CCS15_LRSomatic_Testing/out/analysis/intermediate/conda-envs/9009b6ea9020a0c243d555630591eafe_/bin/bgzip}"
: "${TABIX:=/staging/leuven/stg_00096/home/rforsyth/LRSomatic/CCS15_LRSomatic_Testing/out/analysis/intermediate/conda-envs/9009b6ea9020a0c243d555630591eafe_/bin/tabix}"

{
  zcat "$SOMATIC_VCF" | grep "^#"
  zcat "$SOMATIC_VCF" | awk -F'\t' -v OFS='\t' '$1 == "chr5" && $2 == 1299593'
} | "$BGZIP" -c > "$TERT_VARIANT_VCF"
"$TABIX" -f -p vcf "$TERT_VARIANT_VCF"

if [ "$(zcat "$TERT_VARIANT_VCF" | grep -vc "^#")" -ne 1 ]; then
  echo "ERROR: expected exactly one variant record at chr5:1,299,593" >&2
  exit 1
fi

# 5mC TERT phased SVG
conda run -n methylartist methylartist locus \
  -b "$PB_BAM" \
  -i "$TERT_LOCUS" \
  -r "$REF" \
  -g "$GTF" \
  --variants "$TERT_VARIANT_VCF" --variantsize 2 \
  -n CG --motifsize 2 -m m --phased --svg \
  --width 8.27 --height 2.92 \
  -o CCS15-PB_TERT_5mC_CG_locus_phased.svg

# 6mA TERT phased SVG
conda run -n methylartist methylartist locus \
  -b "$PB_BAM" \
  -i "$TERT_LOCUS" \
  -r "$REF" \
  -g "$GTF" \
  --variants "$TERT_VARIANT_VCF" --variantsize 2 \
  -n A --motifsize 1 -m a --infer_implicit --force_implicit --phased --svg \
  --width 8.27 --height 2.92 \
  -o CCS15-PB_TERT_6mA_A_locus_phased.svg

# 5mC FAM50B phased SVG
conda run -n methylartist methylartist locus \
  -b "$PB_BAM" \
  -i "$FAM50B_LOCUS" \
  -r "$REF" \
  -g "$GTF" \
  -n CG --motifsize 2 -m m --phased --svg \
  --width 8.27 --height 2.92 \
  -o CCS15-PB_FAM50B_5mC_CG_locus_phased.svg

# 6mA FAM50B phased SVG
conda run -n methylartist methylartist locus \
  -b "$PB_BAM" \
  -i "$FAM50B_LOCUS" \
  -r "$REF" \
  -g "$GTF" \
  -n A --motifsize 1 -m a --infer_implicit --force_implicit --phased --svg \
  --highlight "$FAM50B_FIRE_PEAK" --highlight_alpha 0.25 \
  --width 8.27 --height 2.92 \
  -o CCS15-PB_FAM50B_6mA_A_locus_phased.svg
