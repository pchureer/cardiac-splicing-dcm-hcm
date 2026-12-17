#!/usr/bin/env python3
"""
phase2_diffsplice_v2.py -- drop-in replacement for phase2_diffsplice.py.

Same model (PSI ~ disease + sex + age + RIN, numpy OLS, BH-FDR) and same output
column names, so replication_concordance.py and lvef_correlation.py keep working.

Fixes / additions over v1:
  1. WORKS FOR ALL 5 EVENT TYPES. v1 hard-codes row["exonStart_0base"] and raises
     KeyError on MXE/A3SS/A5SS/RI (verified). Coordinate columns are now detected
     from the file; `exonStart`/`exonEnd` in the output carry that type's primary
     exon so downstream scripts are unchanged, and a full `key` column carries the
     complete coordinate tuple.
  2. Coordinate dedup of multi-transcript duplicate rows (keeps highest coverage).
  3. PSI-variance filter (--min-psi-sd) replacing `nunique()<3`, and per-sample
     coverage masking (--min-reads) -- the two filters that stop constant/near-
     constant PSI from producing nan correlations downstream.
  4. SKIP ACCOUNTING. v1 silently `continue`s on singular designs, so you never
     learn how many events were dropped or why. This prints a full tally.
  5. --adjust-pool adds MAGNet pool as fixed effects (sensitivity analysis).
  6. --legacy reproduces v1 numbers exactly (no dedup, no coverage/variance
     filters) so you can confirm the two agree before switching.

Usage:
  python phase2_diffsplice_v2.py --mats rmats_magnet/SE.MATS.JCEC.txt \
      --b1 dcm_bams.txt --b2 nf_bams.txt --cov magnet_covariates.tsv \
      --min-samples 20 --out SE_adjusted_v2
  # HCM: --b1 hcm_bams.txt --group1 HCM --min-samples 15
"""
import argparse
import re
import sys
from collections import Counter

import numpy as np
import pandas as pd
from scipy import stats

# primary (start,end) used for the back-compatible exonStart/exonEnd columns,
# then the full coordinate tuple used for dedup
PRIMARY = {
    "SE":   ("exonStart_0base", "exonEnd"),
    "MXE":  ("1stExonStart_0base", "1stExonEnd"),
    "A3SS": ("longExonStart_0base", "longExonEnd"),
    "A5SS": ("longExonStart_0base", "longExonEnd"),
    "RI":   ("riExonStart_0base", "riExonEnd"),
}
FULL = {
    "SE":   ["exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
             "downstreamES", "downstreamEE"],
    "MXE":  ["1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd",
             "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
    "A3SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"],
    "A5SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"],
    "RI":   ["riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE",
             "downstreamES", "downstreamEE"],
}


def detect_event_type(cols):
    if "1stExonStart_0base" in cols:
        return "MXE"
    if "riExonStart_0base" in cols:
        return "RI"
    if "longExonStart_0base" in cols:
        return "A3SS/A5SS"      # identical columns; resolved by --event-type
    if "exonStart_0base" in cols:
        return "SE"
    return None


def parse_list(s, n=None):
    vals = [np.nan if x in ("NA", "", "nan") else float(x) for x in str(s).split(",")]
    return vals


def ids_from_bamlist(path):
    txt = open(path).read().strip()
    out = []
    for p in re.split(r"[,\n]", txt):
        p = p.strip()
        if not p:
            continue
        m = re.search(r"(SRR\d+|ERR\d+|SAMEA\d+|SAMN\d+)", p)
        out.append(m.group(1) if m else p)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mats", required=True)
    ap.add_argument("--b1", required=True)
    ap.add_argument("--b2", required=True)
    ap.add_argument("--cov", required=True)
    ap.add_argument("--event-type", default=None,
                    choices=["SE", "MXE", "A3SS", "A5SS", "RI"],
                    help="auto-detected from columns; required only for A3SS vs A5SS")
    ap.add_argument("--min-samples", type=int, default=20)
    ap.add_argument("--group1", default="DCM")
    ap.add_argument("--group2", default="NF")
    ap.add_argument("--min-reads", type=int, default=10,
                    help="mask a sample's PSI when IJC+SJC < this (0 disables)")
    ap.add_argument("--min-psi-sd", type=float, default=0.02,
                    help="drop events whose PSI barely varies (0 disables)")
    ap.add_argument("--adjust-pool", action="store_true")
    ap.add_argument("--extra-cov-file", default=None,
                    help="per-sample TSV with a header whose first column is the "
                         "sample id, e.g. magnet_expr.per_sample.tsv")
    ap.add_argument("--extra-cov", default=None,
                    help="comma-separated numeric columns from --extra-cov-file to add "
                         "to the model, e.g. CM_score,FB_score or "
                         "CM_score,FB_score,log10_libsize,TIN")
    ap.add_argument("--exclude", default=None,
                    help="file of sample ids to drop (one per line). PSI is per-sample, "
                         "so exclusions are applied to the existing rMATS output -- no "
                         "rMATS rerun needed for sensitivity analyses.")
    ap.add_argument("--legacy", action="store_true",
                    help="reproduce phase2_diffsplice.py v1 exactly")
    ap.add_argument("--no-covariates", action="store_true",
                    help="fit PSI ~ group only. For cohorts with no age/sex/RIN "
                         "metadata (e.g. Colorado). Keeps the dedup, coverage and "
                         "PSI-variance filters, which rMATS itself does not apply.")
    ap.add_argument("--out", default="adjusted")
    a = ap.parse_args()

    if a.legacy:
        a.min_reads = 0
        a.min_psi_sd = 0.0

    order = ids_from_bamlist(a.b1) + ids_from_bamlist(a.b2)
    n1 = len(ids_from_bamlist(a.b1))

    drop = set()
    if a.exclude:
        drop = {s.strip() for s in open(a.exclude) if s.strip()}
        missing = drop - set(order)
        print(f"[info] excluding {len(drop)} samples "
              f"({len(drop & set(order))} of them present in the bam lists)",
              file=sys.stderr)
        if missing:
            print(f"[warn] {len(missing)} excluded ids are not in the bam lists, "
                  f"e.g. {sorted(missing)[:5]}", file=sys.stderr)

    first = open(a.cov).readline().rstrip("\n").split("\t")
    if re.match(r"^(SRR|ERR|SAMEA|SAMN)\d+", first[0].strip()):
        cov = pd.read_csv(a.cov, sep="\t", header=None,
                          names=["sample", "disease", "sex", "age", "RIN", "pool"][:len(first)])
    else:
        cov = pd.read_csv(a.cov, sep="\t")
        cov.columns = [c.strip() for c in cov.columns]
        cov = cov.rename(columns={cov.columns[0]: "sample"})
    cov = cov.set_index("sample")
    for c in ("age", "RIN"):
        if c in cov:
            cov[c] = pd.to_numeric(cov[c], errors="coerce")
        elif not a.no_covariates:
            sys.exit(f"[fatal] covariate file has no '{c}' column. Use --no-covariates "
                     "if this cohort has no clinical metadata.")
        else:
            cov[c] = np.nan
    if "pool" not in cov.columns:
        cov["pool"] = "one"
    if "sex" not in cov.columns:
        if not a.no_covariates:
            sys.exit("[fatal] covariate file has no 'sex' column. Use "
                     "--no-covariates if this cohort has no metadata.")
        cov["sex"] = "NA"

    extra = []
    if a.extra_cov:
        if not a.extra_cov_file:
            sys.exit("[fatal] --extra-cov needs --extra-cov-file")
        ex = pd.read_csv(a.extra_cov_file, sep="\t")
        ex = ex.rename(columns={ex.columns[0]: "sample"}).set_index("sample")
        want = [c.strip() for c in a.extra_cov.split(",") if c.strip()]
        miss = [c for c in want if c not in ex.columns]
        if miss:
            sys.exit(f"[fatal] --extra-cov columns not in {a.extra_cov_file}: {miss}\n"
                     f"        available: {list(ex.columns)}")
        for c in want:
            cov[c] = pd.to_numeric(ex[c], errors="coerce").reindex(cov.index)
            n_na = int(cov[c].isna().sum())
            print(f"[info] extra covariate {c}: {n_na} samples missing", file=sys.stderr)
        extra = want
        print(f"[info] extra covariates added to every model: {extra}", file=sys.stderr)

    mats = pd.read_csv(a.mats, sep="\t")
    et = a.event_type or detect_event_type(mats.columns)
    if et == "A3SS/A5SS":
        sys.exit("[fatal] A3SS and A5SS share column names -- pass --event-type")
    if et not in PRIMARY:
        sys.exit(f"[fatal] could not determine event type from columns: {list(mats.columns)[:12]}")
    ps, pe = PRIMARY[et]
    print(f"[info] event type {et}; {len(mats)} rows; {len(order)} samples "
          f"(group1 n={n1})", file=sys.stderr)

    # --- dedup by full coordinate, keep highest total coverage -----------
    cnt_cols = ["IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2"]
    have_counts = all(c in mats.columns for c in cnt_cols)
    mats["key"] = mats[["chr"] + FULL[et]].astype(str).agg(":".join, axis=1)
    if not a.legacy:
        if have_counts:
            mats["_tot"] = sum(
                mats[c].map(lambda s: np.nansum(parse_list(s))) for c in cnt_cols)
        else:
            mats["_tot"] = 0.0
        before = len(mats)
        mats = (mats.sort_values("_tot", ascending=False)
                    .drop_duplicates("key", keep="first"))
        print(f"[info] dedup: {before} -> {len(mats)} unique events", file=sys.stderr)

    skips = Counter()
    rows = []
    for _, row in mats.iterrows():
        psi = np.array(parse_list(row["IncLevel1"]) + parse_list(row["IncLevel2"]),
                       dtype=float)
        if len(psi) != len(order):
            skips["length mismatch IncLevel vs bam lists"] += 1
            continue
        if a.min_reads > 0 and have_counts:
            tot = np.array(
                parse_list(row["IJC_SAMPLE_1"]) + parse_list(row["IJC_SAMPLE_2"]),
                dtype=float) + np.array(
                parse_list(row["SJC_SAMPLE_1"]) + parse_list(row["SJC_SAMPLE_2"]),
                dtype=float)
            psi = np.where(tot >= a.min_reads, psi, np.nan)

        d = pd.DataFrame({"PSI": psi}, index=order).join(cov)
        if drop:
            d = d[~d.index.isin(drop)]
        d = d[d.disease.isin([a.group1, a.group2])]
        need_cols = ["PSI", "disease"] if a.no_covariates else \
                    ["PSI", "age", "RIN", "sex", "disease"]
        d = d.dropna(subset=need_cols + extra)
        ng1 = int((d.disease == a.group1).sum())
        ng2 = int((d.disease == a.group2).sum())
        if ng1 < a.min_samples or ng2 < a.min_samples:
            skips[f"fewer than --min-samples in a group"] += 1
            continue
        if a.legacy:
            if d["PSI"].nunique() < 3:
                skips["constant PSI (legacy nunique<3)"] += 1
                continue
        elif d["PSI"].std() < a.min_psi_sd:
            skips[f"PSI sd < {a.min_psi_sd}"] += 1
            continue

        dis = (d.disease == a.group1).astype(float).values
        sexm = (d.sex.astype(str).str.startswith("M").astype(float).values
                if "sex" in d.columns else np.zeros(len(d)))
        if a.no_covariates:
            cols = [np.ones(len(d)), dis]
            names = ["Intercept", "disease"]
        else:
            cols = [np.ones(len(d)), dis, sexm, d.age.values.astype(float),
                    d.RIN.values.astype(float)]
            names = ["Intercept", "disease", "sexM", "age", "RIN"]
        for c in extra:
            cols.append(d[c].values.astype(float))
            names.append(c)
        if a.adjust_pool:
            dum = pd.get_dummies(d.pool.astype(str), prefix="pool",
                                 drop_first=True, dtype=float)
            for c in dum.columns:
                cols.append(dum[c].values)
                names.append(c)
        X = np.column_stack(cols)
        keep = [0] + [i for i in range(1, X.shape[1]) if np.std(X[:, i]) > 1e-9]
        X = X[:, keep]
        names = [names[i] for i in keep]
        if "disease" not in names:
            skips["disease constant after filtering"] += 1
            continue
        dof = len(d) - X.shape[1]
        if dof <= 0:
            skips["no residual degrees of freedom"] += 1
            continue
        if np.linalg.matrix_rank(X) < X.shape[1]:
            skips["singular design (collinear covariates)"] += 1
            continue
        y = d.PSI.values.astype(float)
        XtXinv = np.linalg.pinv(X.T @ X)
        beta = XtXinv @ X.T @ y
        resid = y - X @ beta
        s2 = float(resid @ resid) / dof
        if not np.isfinite(s2) or s2 <= 0:
            skips["zero residual variance"] += 1
            continue
        se = np.sqrt(np.maximum(np.diag(s2 * XtXinv), 0))
        j = names.index("disease")
        if se[j] <= 0:
            skips["zero standard error"] += 1
            continue
        t = beta[j] / se[j]
        p = 2 * stats.t.sf(abs(t), dof)
        dpsi_raw = (d.loc[d.disease == a.group1, "PSI"].mean()
                    - d.loc[d.disease == a.group2, "PSI"].mean())
        rows.append((row["GeneID"], row["geneSymbol"], et, row["chr"], row.get("strand", "."),
                     int(row[ps]), int(row[pe]), row["key"], len(d), ng1, ng2,
                     float(d.PSI.mean()), float(d.PSI.std()),
                     dpsi_raw, beta[j], se[j], dof, p))

    res = pd.DataFrame(rows, columns=["GeneID", "gene", "event_type", "chr", "strand",
                                      "exonStart", "exonEnd", "key", "n", "n_g1", "n_g2",
                                      "mean_psi", "sd_psi", "dPSI_raw", "dPSI_adj",
                                      "se_adj", "dof", "pvalue"])
    # minimum effect this cohort could have detected at alpha=0.05, 80% power
    res["mde80"] = 2.802 * res["se_adj"]
    if len(res) == 0:
        # [105-patch] tally-before-exit
        print("\nevents NOT tested:", file=sys.stderr)
        for _k, _v in skips.most_common():
            print(f"  {_v:>7}  {_k}", file=sys.stderr)
        try:
            _present = sorted(str(x) for x in cov["disease"].dropna().unique())
        except Exception:
            _present = ["<no 'disease' column in covariate file>"]
        print(f"[hint] --group1={a.group1!r} --group2={a.group2!r}", file=sys.stderr)
        print(f"[hint] disease labels present in {a.cov}: {_present[:10]}",
              file=sys.stderr)
        if a.group1 not in _present or a.group2 not in _present:
            print("[hint] a requested group label is ABSENT from the covariate "
                  "file -- every event will fail --min-samples. Pass the right "
                  "--group1/--group2.", file=sys.stderr)
        sys.exit("[fatal] no events tested -- tally above")
    res = res.sort_values("pvalue").reset_index(drop=True)
    m = len(res)
    res["FDR"] = (res["pvalue"] * m / (res.index + 1)).clip(upper=1.0)
    res["FDR"] = res["FDR"][::-1].cummin()[::-1]
    res.to_csv(f"{a.out}.all_events.tsv", sep="\t", index=False)

    print("=" * 64)
    print(f"model: PSI ~ {a.group1}vs{a.group2}"
          + ("" if a.no_covariates else " + sex + age + RIN")
          + ("".join(f" + {c}" for c in extra))
          + (" + pool" if a.adjust_pool else "")
          + ("   [LEGACY MODE]" if a.legacy else ""))
    print(f"events tested: {len(res)}")
    if skips:
        print("\nevents NOT tested:")
        for k, v in skips.most_common():
            print(f"  {v:>7}  {k}")
    sig = res[res.FDR < 0.05]
    print(f"\nsig FDR<0.05: {len(sig)}   "
          f"(|adj dPSI|>=0.10: {(sig.dPSI_adj.abs() >= 0.10).sum()})")
    print("\n--- top 20 ---")
    print(res.head(20)[["gene", "chr", "exonStart", "dPSI_raw", "dPSI_adj",
                        "pvalue", "FDR"]].to_string(index=False))
    rbm20 = ["TTN", "CAMK2D", "LDB3", "LMO7", "PDLIM3", "CACNA1C", "TNNT2", "FHOD3",
             "MLIP", "IMMT", "CAMK2G", "OBSCN", "DTNA", "NEXN", "SORBS1", "SPEN",
             "RYR2", "TPM1"]
    print("\n--- RBM20-target genes ---")
    print(res[res.gene.isin(rbm20)].sort_values("pvalue").head(25)
          [["gene", "chr", "exonStart", "dPSI_adj", "pvalue", "FDR"]].to_string(index=False))
    print(f"\nTTN: {(res.gene == 'TTN').sum()} tested, "
          f"{((res.gene == 'TTN') & (res.FDR < 0.05)).sum()} sig")
    print(f"wrote {a.out}.all_events.tsv")
    print("=" * 64)


if __name__ == "__main__":
    main()
