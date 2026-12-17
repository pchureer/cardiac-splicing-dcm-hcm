#!/usr/bin/env python3
"""
188_b5_b6_facts.py -- B5 and B6 of the manuscript list. Reads only; prints.

B5  Power of the MAGNet DCM-vs-HCM null.
    The Colorado null has Figure 3B ("95% of the 441 DCM-vs-NF events measurable in
    DCM vs ICM could have detected the median effect"). The MAGNet DCM-vs-HCM null
    (0 of 38,273) has only its positive control. This computes the same figure for
    MAGNet: of the 813 discovery skipped exons measurable in DCM vs HCM, the share
    whose minimum detectable effect at 80% power (mde80 = 2.802 x SE in that contrast)
    is at or below the discovery median |dPSI|.

B6  Overlap of the two signatures against non-failing myocardium.
    Of the 431 HCM-vs-NF skipped exons, how many are among the 813 DCM-vs-NF events,
    and how many of those agree in direction; and the reverse view, of the 813 how
    many are measurable in HCM vs NF, significant there, and concordant.

Both use the paper's convention: collapse rMATS rows to the exon (first three key
fields), keep the lowest-FDR row, then FDR < 0.05 and |dPSI| >= 0.10. The script
refuses to go on if the collapse does not reproduce 813 and 431, because then it is
not reading the tables the paper reports.

    python 188_b5_b6_facts.py        # from /data/project/chureeratp/RNA/HEART
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = "/data/project/chureeratp/RNA/HEART"
os.chdir(ROOT)

DCM_NF = "SE_v2filtered_rl125.all_events.tsv"     # discovery, 813 / 53,456
HCM_NF = "SE_HCMvsNF_rl125.all_events.tsv"        # positive control, 431 / 39,607
DCM_HCM = "SE_DCMvsHCM_rl125.all_events.tsv"      # the null, 0 / 38,273
EXPECT = {DCM_NF: (813, 53456), HCM_NF: (431, 39607), DCM_HCM: (0, 38273)}
MDE_K = 2.802          # (z_0.975 + z_0.80) as used in the Methods


def load(path):
    if not os.path.isfile(path):
        sys.exit(f"[fail] {path} missing")
    t = pd.read_csv(path, sep="\t", low_memory=False)
    d = next((c for c in ("dPSI_adj", "dPSI_raw", "dPSI", "dPSI_DCMvsHCM", "IncLevelDifference") if c in t.columns), None)
    if d is None or "FDR" not in t.columns or "key" not in t.columns:
        sys.exit(f"[fail] {path}: need key, FDR and a dPSI column; have {list(t.columns)}")
    t["dPSI"] = pd.to_numeric(t[d], errors="coerce")
    t["FDR"] = pd.to_numeric(t["FDR"], errors="coerce")
    t["ekey"] = [":".join(str(k).split(":")[:3]) for k in t["key"]]
    ex = t.sort_values("FDR", kind="mergesort").drop_duplicates("ekey").set_index("ekey")
    ex["sig"] = (ex.FDR < 0.05) & (ex.dPSI.abs() >= 0.10)
    n_sig, n_tested = int(ex.sig.sum()), len(ex)
    e_sig, e_tested = EXPECT[path]
    flag = "ok" if (n_sig, n_tested) == (e_sig, e_tested) else "MISMATCH"
    print(f"  [{flag:<8}] {path}: {n_sig} significant of {n_tested} exon-level "
          f"(record {e_sig} / {e_tested:,}); dPSI column {d!r}")
    if flag != "ok":
        sys.exit("  refusing: this is not the table the paper reports. Check the file name / suffix.")
    return ex


def se_column(ex, label):
    """Per-event standard error of dPSI, from a column if present, else from t or P."""
    for c in ("se_adj", "SE_adj", "dPSI_se", "se_dPSI", "se", "SE", "stderr", "std_err"):
        if c in ex.columns:
            s = pd.to_numeric(ex[c], errors="coerce")
            print(f"  {label}: SE taken from column {c!r}")
            return s
    for c in ("t_adj", "t", "tstat", "t_value"):
        if c in ex.columns:
            tt = pd.to_numeric(ex[c], errors="coerce")
            print(f"  {label}: SE derived as |dPSI / {c}|")
            return (ex.dPSI / tt).abs()
    for c in ("P", "PValue", "p", "pvalue", "P_adj", "p_adj"):
        if c in ex.columns:
            p = pd.to_numeric(ex[c], errors="coerce").clip(1e-300, 1 - 1e-12)
            z = norm.ppf(1 - p / 2)
            print(f"  {label}: SE approximated as |dPSI| / z(P) from column {c!r} "
                  f"(normal approximation; say so if quoted)")
            return (ex.dPSI.abs() / z).replace([np.inf, -np.inf], np.nan)
    sys.exit(f"[fail] {label}: no SE, t or P column; columns are {list(ex.columns)}")


print("##### tables, under the paper's exon-level convention")
dn = load(DCM_NF)
hn = load(HCM_NF)
dh = load(DCM_HCM)
disc = dn[dn.sig]
print(f"\ndiscovery significant exons: {len(disc)}; median |dPSI| = {disc.dPSI.abs().median():.3f}; "
      f"IQR {disc.dPSI.abs().quantile(.25):.3f}-{disc.dPSI.abs().quantile(.75):.3f}")

# ------------------------------------------------------------------ B5
print("\n##### B5  power of the DCM-vs-HCM null on the discovery events")
med = disc.dPSI.abs().median()
in_dh = disc.index.intersection(dh.index)
print(f"  of the {len(disc)} discovery exons, {len(in_dh)} are measurable in DCM vs HCM "
      f"({100 * len(in_dh) / len(disc):.1f}%)")
se = se_column(dh, "DCM vs HCM")
mde = (MDE_K * se.loc[in_dh]).dropna()
if "mde80" in dh.columns:
    own = pd.to_numeric(dh.loc[in_dh, "mde80"], errors="coerce").dropna()
    diff = (own - mde.reindex(own.index)).abs().max()
    print(f"  table carries its own mde80 column; max |own - {MDE_K} x se| = {diff:.4f} "
          f"({'same definition' if diff < 1e-3 else 'DIFFERENT definition: quote the table column'})")
    mde = own
ok = int((mde <= med).sum())
print(f"  mde80 = {MDE_K} x SE: median {mde.median():.3f}, IQR {mde.quantile(.25):.3f}-{mde.quantile(.75):.3f}")
print(f"  events whose mde80 <= discovery median |dPSI| ({med:.3f}): {ok} of {len(mde)} "
      f"= {100 * ok / len(mde):.1f}%")
for thr in (0.10, 0.15, 0.20):
    print(f"    could detect |dPSI| = {thr:.2f}:  {100 * (mde <= thr).mean():.1f}%")
# what did those events actually do in DCM vs HCM?
obs = dh.loc[in_dh]
print(f"  observed in DCM vs HCM on those events: median |dPSI| {obs.dPSI.abs().median():.3f}; "
      f"|dPSI| >= 0.10 in {int((obs.dPSI.abs() >= 0.10).sum())}; FDR < 0.05 in {int((obs.FDR < 0.05).sum())}")
print("  SENTENCE: 'Of the 813 discovery events, N were measurable in DCM versus HCM and P% of them could have "
      "detected the discovery median effect (|dPSI| = M) at 80% power; none did.'")

# ------------------------------------------------------------------ B6
print("\n##### B6  overlap of the DCM-vs-NF and HCM-vs-NF signatures")
hs = hn[hn.sig]
both = hs.index.intersection(disc.index)
agree = int((np.sign(hs.loc[both].dPSI) == np.sign(disc.loc[both].dPSI)).sum())
print(f"  of the {len(hs)} HCM-vs-NF exons, {len(both)} are among the {len(disc)} DCM-vs-NF exons "
      f"({100 * len(both) / len(hs):.1f}%), {agree} in the same direction")
meas = disc.index.intersection(hn.index)
conc = int((np.sign(hn.loc[meas].dPSI) == np.sign(disc.loc[meas].dPSI)).sum())
sig_in_h = int(hn.loc[meas].sig.sum())
print(f"  of the {len(disc)} DCM-vs-NF exons, {len(meas)} are measurable in HCM vs NF; "
      f"{conc} ({100 * conc / len(meas):.1f}%) same direction; {sig_in_h} also significant there")
# Deming-free check against Figure 3C (n = 658, 92% same direction)
print(f"  Figure 3C says n = 658 measurable in both, 92% same direction: here n = {len(meas)}, "
      f"{100 * conc / len(meas):.0f}%  -> {'consistent' if abs(len(meas) - 658) <= 5 else 'CHECK: differs'}")
union = len(set(hs.index) | set(disc.index))
print(f"  Jaccard of the two significant sets: {len(both)}/{union} = {len(both) / union:.3f}")
print("  SENTENCE: 'Of the 431, N are among the 813 dilated-versus-non-failing events, M of them in the same "
      "direction; across all K discovery events measurable in the hypertrophic contrast, C% agree in direction.'")
print("\n[done]")
