# Germline bleedthrough vs. artefact in tumour-only somatic calls

Tumour-only (TO) somatic calling makes far more false positives than tumour-normal
(paired) calling. This analysis splits those false positives into two causes:

* **germline bleedthrough** — the variant is a real germline variant of the patient.
  The paired run removes it using the matched normal; the tumour-only run cannot see it.
* **artefact** — everything else.

## What counts as what

**Somatic truth sets are fixed inputs.** They are used exactly as the existing
benchmark scripts use them, purely to define which calls are false positives:

| Cohort | Truth set |
|---|---|
| COLO829 | `../COLO-829--COLO-829BL.snv.indel.final.v6.annotated.final.vcf.gz`, filtered as in `../benchmark_colo829.sh` |
| HG008 small variants | GIAB `HG008-T_somatic_smvar_benchmark_v0.3`, restricted to each published confidence BED |
| SVs | the existing minda tables in `../sv_benchmarking/*/minda_out/` |

**Germline status comes from the tumour-normal run of the same sample and platform**,
and from nothing else — no population panel, no gnomAD, no VAF heuristic:

* small variants — `<paired sample>/variants/clair3/merge_output.vcf.gz`, PASS records.
  This is Clair3 run on the **normal** BAM (the VCF header records
  `--bam_fn=<sample>_normal_mapped.bam`).
* SVs — the paired run's `severus/all_SVs/severus_all.vcf.gz`, which carries a normal
  sample column. A record is germline if its **normal-column VAF** is >= 0.1, matching
  minda's own `--vaf 0.1`. Normal `DV` is not usable: ~99% of records have `DV>=2`, so
  it separates nothing.

So `COLO829-PB-TO` is judged against `COLO829-PB`, `HG008-ONT-TO` against `HG008-ONT`,
and so on.

## Matching

Deliberately simple.

* Small variants — exact `CHROM:POS:REF:ALT` after `bcftools norm -m -any`. Both sides
  come out of the same left-alignment machinery against the same reference, so there is
  no representation ambiguity to chase.
* SVs — same `SVTYPE`, breakpoint within 500 bp (minda's `--tolerance`), and a length
  ratio within 0.5-2x. An FP is matched to its single **best** counterpart (nearest
  position, then nearest length) and *that* record's normal VAF decides germline status.
  Ranking candidates by normal VAF instead lets a neighbouring germline SV shadow the
  FP's own record — several distinct SVs can sit at one locus.
  Insertions need the length ratio because minda's `POS_y` for an INS is `POS_x + SVLEN`,
  an arithmetic artefact rather than a real second breakpoint.

## Running

```bash
cd Fig3/germline_bleedthrough
DATA_DIR=/path/to/pipeline/out bash run_all.sh
```

| Variable | Default | Purpose |
|---|---|---|
| `DATA_DIR` | `../../Run/out` | pipeline output root |
| `REF` | GRCh38 alt-masked noALT on staging | reference FASTA |
| `BCFTOOLS` | `bcftools` on PATH, else the `wakhan` conda env | `module load BCFtools` does not populate PATH on this system |
| `HG008_BENCH_DIR` | staging path | GIAB HG008 somatic small-variant benchmark; HG008 is skipped if absent |
| `WORKDIR` / `OUTDIR` | `work` / `results` | intermediates / results |

`01_extract_keys.sh` caches: delete `work/keys` to force a rebuild.

## Outputs

* `results/smallvar_summary.tsv`, `results/sv_summary.tsv`
* `results/smallvar_fp_annotated/*.tsv.gz` — every FP with its germline flag and the
  matched normal's GT/DP/AF
* `results/sv_fp_annotated/*.tsv` — every FP SV with its germline flag and normal VAF

## Checks built in

* Regenerated FP counts reproduce all 24 COLO829 rows of `../benchmarking_results.tsv`
  exactly, and the SV FP counts reproduce `minda_out/results/overall.tsv` exactly.
* The paired runs are processed too, as a negative control. Paired callers already
  subtract the normal, so their FPs should be near-zero germline — they are
  (SV: 0/25, 0/30, 0/117, 2/24).

## Caveats

* **The committed SV minda tables predate the current pipeline run.** They were built
  from a Severus run that is no longer on disk (129 somatic SVs for COLO829-ONT vs 189
  in the current `out/`), so SV false positives and the germline reference come from
  different runs and are matched by coordinate rather than by record. The small-variant
  arm does not have this problem — calls and germline both come from the current `out/`.
* HG008 small variants use the `../benchmark_colo829.sh` QUAL threshold of 8 for
  ClairS/ClairS-TO, not the 10/14 used by the older external HG008 script. Paired FP
  counts here are therefore higher than in that script's tables and are not comparable
  to them; the TO-vs-paired contrast within this analysis is self-consistent.
* The two GIAB confidence tiers cover almost identical territory (2807.9 vs 2807.4 Mb)
  and give near-identical FP counts. They differ mainly in FN, so the tier comparison is
  a weak cross-check here.
