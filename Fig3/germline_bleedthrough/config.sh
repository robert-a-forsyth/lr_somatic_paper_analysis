#!/usr/bin/env bash
# Shared configuration for the germline-bleedthrough analysis.
# Sourced by every script in this directory.
#
# Overridable via environment:
#   DATA_DIR         pipeline output root            (default ../../Run/out)
#   REF              reference FASTA
#   BCFTOOLS         bcftools binary
#   HG008_BENCH_DIR  GIAB HG008 somatic smvar benchmark files
#   WORKDIR          scratch for intermediates       (default ./work)
#   OUTDIR           results                         (default ./results)

: "${DATA_DIR:=../../Run/out}"
: "${REF:=/staging/leuven/stg_00096/references/GRCh38.alt-masked-V2-noALT/fasta/Homo_sapiens_assembly38_masked_noALT.fasta}"
: "${HG008_BENCH_DIR:=/staging/leuven/stg_00096/home/rforsyth/LRSomatic/CCS15_LRSomatic_Testing/gr38_CCS15/small_variant_benchmarking/hg008}"
: "${WORKDIR:=work}"
: "${OUTDIR:=results}"

# `module load BCFtools` does not populate PATH in this environment; fall back to the
# conda env that ships a working bcftools.
if [[ -z "${BCFTOOLS:-}" ]]; then
    if command -v bcftools >/dev/null 2>&1; then
        BCFTOOLS=$(command -v bcftools)
    else
        BCFTOOLS=/staging/leuven/stg_00096/home/rforsyth/miniconda3/envs/wakhan/bin/bcftools
    fi
fi
export BCFTOOLS

# COLO829 truth set, bundled in the repo one level up.
: "${COLO829_TRUTH:=../COLO-829--COLO-829BL.snv.indel.final.v6.annotated.final.vcf.gz}"

# ClairS / ClairS-TO QUAL threshold. Matches Fig3/benchmark_colo829.sh.
: "${CLAIRS_QUAL:=8}"

bt() { "$BCFTOOLS" "$@"; }

die() { echo "ERROR: $*" >&2; exit 1; }

check_inputs() {
    [[ -x "$BCFTOOLS" || -n "$(command -v "$BCFTOOLS")" ]] || die "bcftools not found at $BCFTOOLS"
    [[ -f "$REF" ]]      || die "reference not found: $REF"
    [[ -d "$DATA_DIR" ]] || die "DATA_DIR not found: $DATA_DIR"
}
