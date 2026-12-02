#!/usr/bin/env python3
"""
Classify tumour-only somatic false positives as germline bleedthrough or artefact.

The somatic truth sets are fixed inputs: they define TP/FP and nothing else.
Germline status is decided solely by the matched-normal Clair3 call set from the
corresponding tumour-normal run of the same sample and platform.

Two independent binary flags are recorded per false positive; they are NOT
collapsed into an ordered taxonomy, because they are orthogonal:

    germline    the variant is a PASS call in the matched normal
    shared      the same variant is also a false positive in the paired run

Reads  $WORKDIR/keys/*.tsv.gz  (written by 01_extract_keys.sh)
Writes $OUTDIR/smallvar_summary.tsv
       $OUTDIR/smallvar_fp_annotated/<sample>_<caller>_<vtype>.tsv.gz
"""
import gzip
import os
import sys
from collections import defaultdict

WORKDIR = os.environ.get("WORKDIR", "work")
OUTDIR = os.environ.get("OUTDIR", "results")
KEYS = os.path.join(WORKDIR, "keys")

CLAIRS_QUAL = float(os.environ.get("CLAIRS_QUAL", "8"))


def vtype_of(ref, alt):
    if alt in (".", "*") or "<" in alt:
        return "other"
    if len(ref) == 1 and len(alt) == 1:
        return "snv"
    return "indel"


def load(name, cols=4):
    """Yield tuples from a key file; returns [] if the file is absent."""
    path = os.path.join(KEYS, name + ".tsv.gz")
    if not os.path.exists(path):
        return None
    out = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out.append(f)
    return out


def keyset(rows):
    return {(r[0], r[1], r[2], r[3]) for r in rows} if rows else set()


def load_calls(names, qual_filter=False):
    """Union of one or more call key files, optionally QUAL-filtered."""
    rows = []
    for n in names:
        r = load(n)
        if r is None:
            return None
        rows.extend(r)
    if qual_filter:
        kept = []
        for r in rows:
            try:
                q = float(r[4])
            except (IndexError, ValueError):
                q = float("inf")  # missing QUAL: keep, as bcftools would
            if q >= CLAIRS_QUAL:
                kept.append(r)
        rows = kept
    return rows


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    ann_dir = os.path.join(OUTDIR, "smallvar_fp_annotated")
    os.makedirs(ann_dir, exist_ok=True)

    cohorts = [
        ("COLO829", "COLO829-PB", "PacBio", ["truth_COLO829"], "wgs"),
        ("COLO829", "COLO829-ONT", "ONT", ["truth_COLO829"], "wgs"),
    ]
    for tier in ("all", "nogermlineinterference"):
        if os.path.exists(os.path.join(KEYS, "truth_HG008_%s.tsv.gz" % tier)):
            cohorts.append(("HG008", "HG008-PB", "PacBio", ["truth_HG008_" + tier], tier))
            cohorts.append(("HG008", "HG008-ONT", "ONT", ["truth_HG008_" + tier], tier))

    summary = []

    for cohort, paired, tech, truth_names, tier in cohorts:
        to = paired + "-TO"

        truth_rows = load(truth_names[0])
        if truth_rows is None:
            print("skip %s/%s: no truth keys" % (cohort, paired), file=sys.stderr)
            continue
        truth = keyset(truth_rows)

        germ_rows = load("germline_" + paired)
        if germ_rows is None:
            print("skip %s: no germline keys" % paired, file=sys.stderr)
            continue
        # key -> (GT, DP, AF) from the matched normal
        germline = {(r[0], r[1], r[2], r[3]): (r[4], r[5], r[6]) for r in germ_rows}

        # Caller pairs: (paired label, paired key files, TO label, TO key files, qual)
        arms = [
            ("clairs", ["calls_%s_clairs_snvs" % paired, "calls_%s_clairs_indel" % paired],
             "clairsto", ["calls_%s_clairsto" % to], True),
            ("deepsomatic", ["calls_%s_deepsomatic" % paired],
             "deepsomatic", ["calls_%s_deepsomatic" % to], False),
        ]

        for p_label, p_files, t_label, t_files, qual in arms:
            p_rows = load_calls(p_files, qual)
            t_rows = load_calls(t_files, qual)
            if p_rows is None or t_rows is None:
                print("skip %s %s: missing calls" % (paired, p_label), file=sys.stderr)
                continue

            p_fp = {(r[0], r[1], r[2], r[3]) for r in p_rows} - truth

            # Deduplicate TO calls by key, keeping the first record seen.
            seen = {}
            for r in t_rows:
                k = (r[0], r[1], r[2], r[3])
                if k not in seen:
                    seen[k] = r

            fps = [(k, r) for k, r in seen.items() if k not in truth]

            # Per variant-type tallies
            tally = defaultdict(lambda: defaultdict(int))
            out_path = os.path.join(
                ann_dir, "%s_%s_%s.tsv.gz" % (to, t_label, tier))
            with gzip.open(out_path, "wt") as fh:
                fh.write("chrom\tpos\tref\talt\tqual\tvtype\tgermline\t"
                         "normal_GT\tnormal_DP\tnormal_AF\tshared_with_paired\n")
                for k, r in sorted(fps, key=lambda x: (x[0][0], int(x[0][1]))):
                    vt = vtype_of(k[2], k[3])
                    g = germline.get(k)
                    is_g = g is not None
                    shared = k in p_fp
                    fh.write("%s\t%s\t%s\t%s\t%s\t%s\t%d\t%s\t%s\t%s\t%d\n" % (
                        k[0], k[1], k[2], k[3], r[4] if len(r) > 4 else ".", vt,
                        is_g,
                        g[0] if g else ".", g[1] if g else ".", g[2] if g else ".",
                        shared))
                    for scope in (vt, "all"):
                        t = tally[scope]
                        t["fp"] += 1
                        t["germline"] += is_g
                        t["shared"] += shared
                        t["shared_germline"] += (shared and is_g)
                        t["to_only"] += (not shared)
                        t["to_only_germline"] += ((not shared) and is_g)

            # Paired-side FP counts, for context
            p_tally = defaultdict(int)
            for k in p_fp:
                p_tally[vtype_of(k[2], k[3])] += 1
                p_tally["all"] += 1

            for scope in ("snv", "indel", "all"):
                t = tally.get(scope)
                if not t:
                    continue
                fp = t["fp"]
                to_only = t["to_only"]
                summary.append(dict(
                    cohort=cohort, tier=tier, sample=to, technology=tech,
                    caller=t_label, paired_caller=p_label, variant_type=scope,
                    fp_tumor_only=fp,
                    fp_paired=p_tally.get(scope, 0),
                    germline=t["germline"],
                    artefact=fp - t["germline"],
                    to_only_fp=to_only,
                    to_only_germline=t["to_only_germline"],
                    to_only_artefact=to_only - t["to_only_germline"],
                    shared_fp=t["shared"],
                    shared_germline=t["shared_germline"],
                    pct_germline_of_to_fp=pct(t["germline"], fp),
                    pct_germline_of_to_only_fp=pct(t["to_only_germline"], to_only),
                ))
            print("  %-18s %-12s %-6s FP=%d germline=%d (%.1f%%)" % (
                to, t_label, tier[:6], tally["all"]["fp"], tally["all"]["germline"],
                float(pct(tally["all"]["germline"], tally["all"]["fp"]))))

    cols = list(summary[0].keys()) if summary else []
    out = os.path.join(OUTDIR, "smallvar_summary.tsv")
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in summary:
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")
    print("\nWrote %s (%d rows)" % (out, len(summary)))
    print("Wrote per-variant tables to %s" % ann_dir)


def pct(a, b):
    return "%.2f" % (100.0 * a / b) if b else "0.00"


if __name__ == "__main__":
    main()
