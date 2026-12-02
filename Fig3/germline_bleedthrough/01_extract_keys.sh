#!/usr/bin/env bash
# ==============================================================
# Extract variant keys (CHROM POS REF ALT [QUAL]) as flat TSVs for:
#   - the somatic truth sets            (used exactly as published)
#   - the somatic calls, per sample/caller
#   - the matched-normal germline calls (Clair3 on the normal BAM)
#   - ClairS-TO's own germline classification, for tumour-only runs
#
# Everything streams; no VCF intermediates are written.
#
# Output: $WORKDIR/keys/*.tsv.gz
# ==============================================================
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"
source ./config.sh
check_inputs

KEYS="$WORKDIR/keys"
mkdir -p "$KEYS"

# Normalise then emit keys. Multi-allelic records are split so that each ALT
# becomes its own key, matching what `bcftools isec` compares.
#   $1 output name  $2 vcf  $3 extra bcftools view args (may be empty)
emit_keys() {
    local name="$1" vcf="$2"; shift 2
    local out="$KEYS/${name}.tsv.gz"
    if [[ -s "$out" ]]; then echo "    [cached] $name"; return; fi
    echo "    $name"
    bt view "$@" "$vcf" \
        | bt norm -m -any -c w -f "$REF" 2>/dev/null \
        | bt query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\n' \
        | gzip -c > "${out}.part"
    mv "${out}.part" "$out"
}

# Same, but also carrying the normal sample's genotype evidence.
emit_germline_keys() {
    local name="$1" vcf="$2"
    local out="$KEYS/${name}.tsv.gz"
    if [[ -s "$out" ]]; then echo "    [cached] $name"; return; fi
    echo "    $name"
    bt view -f 'PASS' "$vcf" \
        | bt norm -m -any -c w -f "$REF" 2>/dev/null \
        | bt query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\t[%DP]\t[%AF]\n' \
        | gzip -c > "${out}.part"
    mv "${out}.part" "$out"
}

# --------------------------------------------------------------
echo "==> Truth sets"

# COLO829 — bundled curated consensus, filtered exactly as benchmark_colo829.sh does.
emit_keys truth_COLO829 "$COLO829_TRUTH" \
    -i 'INFO/HighConfidence=1 && INFO/num_callers >= 2 && FORMAT/AF[1:0]>=0.05 && FORMAT/DP[0]>4 && FORMAT/DP[1]>4'

# HG008 — GIAB draft benchmark, restricted to each published confidence BED.
HG008_TRUTH_RAW="$HG008_BENCH_DIR/HG008-T_somatic_smvar_benchmark_v0.3_tumorvariants.vcf.gz"
HG008_TIERS=()
if [[ -f "$HG008_TRUTH_RAW" ]]; then
    for tier in all nogermlineinterference; do
        BED="$HG008_BENCH_DIR/HG008-T_somatic_smvar_benchmark_v0.3_${tier}.bed"
        [[ -f "$BED" ]] || continue
        HG008_TIERS+=("$tier")
        emit_keys "truth_HG008_${tier}" "$HG008_TRUTH_RAW" -R "$BED"
    done
else
    echo "WARNING: HG008 benchmark not found at $HG008_BENCH_DIR" >&2
fi

# --------------------------------------------------------------
echo "==> Somatic calls"
for sample in COLO829-PB COLO829-ONT HG008-PB HG008-ONT; do
    sdir="$DATA_DIR/$sample/variants"
    [[ -d "$sdir" ]] || { echo "    skip $sample (missing)"; continue; }

    # Paired: ClairS publishes SNVs and indels separately.
    for part in snvs indel; do
        emit_keys "calls_${sample}_clairs_${part}" "$sdir/clairs/${part}.vcf.gz" -f 'PASS,.'
    done
    emit_keys "calls_${sample}_deepsomatic" "$sdir/deepsomatic/${sample}.vcf.gz" -f 'PASS,.'

    # Tumour-only counterpart.
    to="${sample}-TO"
    tdir="$DATA_DIR/$to/variants"
    [[ -d "$tdir" ]] || { echo "    skip $to (missing)"; continue; }
    emit_keys "calls_${to}_clairsto"    "$tdir/clairsto/somatic.vcf.gz" -f 'PASS,.'
    emit_keys "calls_${to}_deepsomatic" "$tdir/deepsomatic/${to}.vcf.gz" -f 'PASS,.'

    # ClairS-TO's own germline classification of the same tumour BAM.
    # Informational: shows what the tumour-only caller already knew.
    emit_keys "clairsto_germline_${to}" "$tdir/clairsto/germline.vcf.gz" -f 'PASS,.'
done

# --------------------------------------------------------------
echo "==> Matched-normal germline calls (Clair3 on the normal BAM)"
for sample in COLO829-PB COLO829-ONT HG008-PB HG008-ONT; do
    g="$DATA_DIR/$sample/variants/clair3/merge_output.vcf.gz"
    [[ -f "$g" ]] || { echo "    skip $sample (no clair3)"; continue; }
    emit_germline_keys "germline_${sample}" "$g"
done

echo ""
echo "==> Keys written to $KEYS"
ls -la "$KEYS"
