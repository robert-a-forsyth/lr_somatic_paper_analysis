#!/usr/bin/env python3
"""
Classify tumour-only somatic SV false positives as germline bleedthrough or artefact.

False positives come from the existing minda benchmark tables under
Fig3/sv_benchmarking/<cohort>/minda_out/ — the SV truth sets are fixed inputs and are
not re-run.

Germline status comes solely from the matched-normal evidence already carried in the
paired run's Severus all_SVs VCF, which has a normal sample column. The discriminating
field is the normal column's VAF at 0.1, matching minda's own --vaf 0.1. Normal DV is
not usable: ~99% of records have DV>=2, so it separates nothing.

Matching is deliberately simple: same SVTYPE, breakpoint within 500 bp (minda's own
--tolerance), plus a length-ratio check for insertions. Insertions need the ratio
because minda's POS_y for an INS is POS_x + SVLEN, not a real second breakpoint.

Writes $OUTDIR/sv_summary.tsv and $OUTDIR/sv_fp_annotated/<sample>.tsv
"""
import csv
import os
import subprocess
import sys

DATA_DIR = os.environ.get("DATA_DIR", "../../Run/out")
OUTDIR = os.environ.get("OUTDIR", "results")
BCFTOOLS = os.environ.get("BCFTOOLS", "bcftools")
SVBENCH = os.environ.get("SVBENCH_DIR", "../sv_benchmarking")

TOLERANCE = 500      # bp, matches minda --tolerance 500
MIN_SIZE = 50        # bp, matches minda --min_size 50
NORMAL_VAF = 0.1     # matches minda --vaf 0.1

# minda --vcfs order per cohort, read off minda_out/minda.log
COHORTS = {
    "COLO829": ["severus_pb_external", "COLO829-ONT", "COLO829-ONT-TO",
                "COLO829-PB", "COLO829-PB-TO"],
    "HG008": ["HG008-ONT", "HG008-ONT-TO", "HG008-PB", "HG008-PB-TO"],
}


def valid_callers(minda_out):
    """Caller labels listed in results/overall.tsv.

    The COLO829 directory also holds stale *_fp.tsv files from an earlier run whose
    labels are absent here; globbing without this check double-counts them.
    """
    with open(os.path.join(minda_out, "results", "overall.tsv")) as fh:
        return [row["Caller"] for row in csv.DictReader(fh, delimiter="\t")]


def load_germline_svs(sample):
    """SVs in the paired run's Severus all_SVs with normal-column VAF >= NORMAL_VAF."""
    vcf = os.path.join(DATA_DIR, sample, "variants", "severus",
                       "all_SVs", "severus_all.vcf.gz")
    if not os.path.exists(vcf):
        return None
    fmt = "%CHROM\t%POS\t%INFO/SVTYPE\t%INFO/SVLEN\t[%VAF\t]\n"
    p = subprocess.run([BCFTOOLS, "query", "-f", fmt, vcf],
                       capture_output=True, text=True, check=True)
    idx = {}
    for line in p.stdout.splitlines():
        f = line.rstrip("\t").split("\t")
        if len(f) < 6:
            continue
        # Two sample columns: tumour first, normal second (see VCF header).
        try:
            normal_vaf = float(f[5])
        except ValueError:
            continue
        try:
            svlen = abs(int(f[3]))
        except ValueError:
            svlen = 0
        svtype = f[2]
        if svtype != "BND" and svlen and svlen < MIN_SIZE:
            continue
        idx.setdefault(f[0], []).append(
            dict(pos=int(f[1]), svtype=svtype, svlen=svlen, normal_vaf=normal_vaf))
    return idx


def match_score(fp, g):
    """None if the records cannot be the same SV, else a (worse = larger) score.

    Several distinct SVs can sit at one locus, so the FP is matched to its single
    best counterpart and that record's normal VAF decides germline status. Ranking
    by normal VAF instead would let a neighbouring germline SV shadow the FP's own
    record.
    """
    if fp["svtype"] != g["svtype"]:
        return None
    dpos = abs(fp["pos"] - g["pos"])
    if dpos > TOLERANCE:
        return None
    dlen = 0
    if fp["svlen"] and g["svlen"]:
        ratio = float(fp["svlen"]) / g["svlen"]
        if not 0.5 <= ratio <= 2.0:
            return None
        dlen = abs(fp["svlen"] - g["svlen"])
    return (dpos, dlen)


def load_fp_table(path):
    rows = []
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            try:
                pos = int(row["POS_x"])
            except (TypeError, ValueError, KeyError):
                continue
            try:
                svlen = abs(int(row.get("SVLEN") or 0))
            except ValueError:
                svlen = 0
            rows.append(dict(chrom=row["#CHROM_x"], pos=pos,
                             svtype=row.get("SVTYPE_x") or "",
                             svlen=svlen, sv_id=row.get("ID_x", "")))
    return rows


def main():
    ann_dir = os.path.join(OUTDIR, "sv_fp_annotated")
    os.makedirs(ann_dir, exist_ok=True)

    summary = []
    for cohort, order in COHORTS.items():
        minda_out = os.path.join(SVBENCH, cohort, "minda_out")
        if not os.path.isdir(minda_out):
            print("skip %s: no minda_out" % cohort, file=sys.stderr)
            continue
        lmap = {chr(ord("A") + i): s for i, s in enumerate(order)}

        germ_cache = {}
        for label in valid_callers(minda_out):
            sample = lmap.get(label.split("_", 1)[0])
            if sample is None or sample == "severus_pb_external":
                continue
            fp_path = os.path.join(minda_out, "None_%s_fp.tsv" % label)
            if not os.path.exists(fp_path):
                continue

            mode = "tumor_only" if sample.endswith("-TO") else "paired"
            paired = sample[:-3] if mode == "tumor_only" else sample
            tech = "ONT" if "-ONT" in sample else "PacBio"

            if paired not in germ_cache:
                germ_cache[paired] = load_germline_svs(paired)
                if germ_cache[paired] is None:
                    print("skip %s: no paired severus_all" % sample, file=sys.stderr)
            gidx = germ_cache[paired]
            if gidx is None:
                continue

            fps = load_fp_table(fp_path)
            n_g = 0
            with open(os.path.join(ann_dir, "%s_severus.tsv" % sample), "w") as fh:
                fh.write("chrom\tpos\tsvtype\tsvlen\tsv_id\tgermline\tnormal_vaf\n")
                for fp in fps:
                    hit, best = None, None
                    for g in gidx.get(fp["chrom"], ()):
                        sc = match_score(fp, g)
                        if sc is not None and (best is None or sc < best):
                            hit, best = g, sc
                    is_g = hit is not None and hit["normal_vaf"] >= NORMAL_VAF
                    n_g += is_g
                    fh.write("%s\t%d\t%s\t%d\t%s\t%s\t%s\n" % (
                        fp["chrom"], fp["pos"], fp["svtype"], fp["svlen"],
                        fp["sv_id"], is_g,
                        "%.3f" % hit["normal_vaf"] if hit else "."))

            n = len(fps)
            summary.append(dict(
                cohort=cohort, sample=sample, technology=tech, mode=mode,
                caller="severus", fp=n, germline=n_g, artefact=n - n_g,
                pct_germline="%.2f" % (100.0 * n_g / n) if n else "0.00"))
            print("  %-16s %-11s FP=%4d germline=%4d (%5.1f%%)" % (
                sample, mode, n, n_g, 100.0 * n_g / n if n else 0.0))

    cols = list(summary[0].keys()) if summary else []
    out = os.path.join(OUTDIR, "sv_summary.tsv")
    os.makedirs(OUTDIR, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in summary:
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")
    print("\nWrote %s (%d rows)" % (out, len(summary)))


if __name__ == "__main__":
    main()
