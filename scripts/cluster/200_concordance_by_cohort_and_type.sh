#!/usr/bin/env bash
# 200_concordance_by_cohort_and_type.sh
# Direction concordance for every replication cohort x event type (the "14 of 18 combinations" sentence in the Results).
# The manuscript cites Figure 4 for it, but Figure 4 shows skipped exons only and no supplementary table holds the
# other event types. This script writes that table from the same code that produces Table 2 (45_cohort_slopes.py).
#
# READ-ONLY apart from two small output files. Runs in seconds on the login node; no queue needed.
#   cd /data/project/chureeratp/RNA/HEART
#   bash 200_concordance_by_cohort_and_type.sh 2>&1 | tee concordance_by_type.log
# Then paste concordance_by_type_REPORT.txt
#
# It stops before printing anything new unless it first reproduces Table 2 exactly (gate 1).
# Gate 2 compares the result with the six counts already printed in the manuscript. A mismatch is reported, not hidden.

export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TBL_SUFFIX="${TBL_SUFFIX:-_rl125}"          # the 125 bp discovery tables, as in Table 2
ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
die() { echo "!! $*"; exit 1; }
cd "$ROOT" || die "cannot cd to $ROOT"
for f in 45_cohort_slopes.py "SE_v2filtered${TBL_SUFFIX}.all_events.tsv"; do [ -s "$f" ] || die "missing $f"; done

python3 - <<'PY' | tee concordance_by_type_REPORT.txt
import importlib.util, math, sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest

spec = importlib.util.spec_from_file_location("cs45", "45_cohort_slopes.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
SUF = m.SUF; FDR, MIN, ALPHA = 0.05, 0.10, 0.05
INDEP = ["Brigham", "Colorado", "Stanford", "Fuwai"]            # LBNL is not independent and is not counted
EXCLUDED = {("Colorado", "MXE"), ("Fuwai", "MXE")}              # excluded in the paper on reverse-replication grounds
print("DIRECTION CONCORDANCE BY COHORT AND EVENT TYPE")
print(f"discovery tables: *_v2filtered{SUF}; selection FDR < {FDR} and |dPSI| >= {MIN}; loader and collapse of 45_cohort_slopes.py")

def disc_sig(et):
    d, p = m.load(f"{et}_v2filtered" + SUF, et)
    if d is None: return None
    s = d[(d.FDR < FDR) & (d.dpsi.abs() >= MIN)]
    return s[["ekey", "dpsi"]].rename(columns={"dpsi": "x"})
def merged(D, base, et):
    T, p = m.load(base, et)
    if T is None: return None
    return D.merge(T[["ekey", "dpsi"]].rename(columns={"dpsi": "y"}), on="ekey")
def wilson(k, n, z=1.959964):
    if n == 0: return (float("nan"), float("nan"))
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100 * (c - h), 100 * (c + h))

D = {et: disc_sig(et) for et in m.TYPES}
if D.get("SE") is None:
    print("*** discovery SE table not found"); sys.exit(0)
print("discovery-significant events:", {et: (len(D[et]) if D[et] is not None else None) for et in m.TYPES},
      " (published: SE 813, MXE 229, A3SS 87, A5SS 74, RI 91)")
PAT = {coh: pat for coh, pat in m.REPL}
missing = [c for c in INDEP if c not in PAT]
if missing:
    print("*** cohorts not in 45's REPL list:", missing, "| REPL has:", list(PAT)); sys.exit(0)

# ---------------- GATE 1: Table 2 (skipped exons) must be reproduced exactly
want = {"Brigham": (298, 364), "Colorado": (311, 385), "Stanford": (345, 455), "Fuwai": (422, 596)}
ok = len(D["SE"]) == 813
print("\nGATE 1  Table 2, skipped exons")
for coh in INDEP:
    mm = merged(D["SE"], PAT[coh].format(ET="SE"), "SE")
    if mm is None:
        print(f"        {coh:<9} table not found"); ok = False; continue
    k = int((np.sign(mm.x) == np.sign(mm.y)).sum()); n = len(mm); good = (k, n) == want[coh]; ok &= good
    print(f"        {coh:<9} {k}/{n}   published {want[coh][0]}/{want[coh][1]}   {'exact' if good else '*** MISMATCH'}")
if not ok:
    print("\n*** GATE 1 FAILED: this code does not reproduce Table 2, so nothing further is printed. Paste this file."); sys.exit(0)
print("        PASS")

# ---------------- the table
rows = []
for coh in INDEP:
    for et in m.TYPES:
        excl = (coh, et) in EXCLUDED
        if D[et] is None:
            rows.append(dict(cohort=coh, event_type=et, measurable=None, significant=False, excluded_in_paper=excl, note="discovery table not found")); continue
        mm = merged(D[et], PAT[coh].format(ET=et), et)
        if mm is None:
            rows.append(dict(cohort=coh, event_type=et, measurable=None, significant=False, excluded_in_paper=excl, note="cohort table not found")); continue
        n = len(mm); k = int((np.sign(mm.x) == np.sign(mm.y)).sum()); lo, hi = wilson(k, n)
        p = binomtest(k, n, 0.5, alternative="greater").pvalue if n else float("nan")
        rows.append(dict(cohort=coh, event_type=et, discovery_events=len(D[et]), measurable=n, same_direction=k,
                         pct=round(100 * k / n, 1) if n else float("nan"), wilson_lo=round(lo, 1), wilson_hi=round(hi, 1),
                         p_one_sided=p, significant=bool(n and p < ALPHA), excluded_in_paper=excl,
                         note="excluded: mutually exclusive exons of this cohort" if excl else ""))
R = pd.DataFrame(rows)
R.to_csv("concordance_by_cohort_and_type.tsv", sep="\t", index=False)
print("\nTABLE  (one-sided exact binomial against 50%; Wilson 95% interval)")
print("        cohort     type   measurable  same   pct    Wilson 95%      P            significant")
for r in R.itertuples():
    if pd.isna(r.measurable):
        print(f"        {r.cohort:<10} {r.event_type:<5}  {r.note}"); continue
    flag = "EXCLUDED IN PAPER" if r.excluded_in_paper else ("yes" if r.significant else "NO")
    print(f"        {r.cohort:<10} {r.event_type:<5}  {int(r.measurable):>6}     {int(r.same_direction):>4}  {r.pct:5.1f}%  {r.wilson_lo:5.1f}-{r.wilson_hi:5.1f}%  {r.p_one_sided:10.3g}   {flag}")

C = R[(~R.excluded_in_paper.astype(bool)) & R.measurable.notna()]
n_cells = len(C); n_sig = int(C.significant.astype(bool).sum()) if n_cells else 0
print(f"\nSUMMARY  combinations counted: {n_cells} (manuscript: 18);  individually significant: {n_sig} (manuscript: 14)")

# ---------------- GATE 2: the six counts printed in the manuscript text
text = {("Fuwai", "A3SS"): (40, 67, False), ("Stanford", "A5SS"): (20, 32, False), ("Brigham", "A5SS"): (16, 25, False),
        ("Brigham", "RI"): (21, 32, False), ("Fuwai", "RI"): (51, 80, True), ("Fuwai", "A5SS"): (36, 55, True)}
print("\nGATE 2  counts already in the manuscript text")
allok = (n_cells == 18 and n_sig == 14)
for (coh, et), (k0, n0, sig0) in text.items():
    q = C[(C.cohort == coh) & (C.event_type == et)]
    if not len(q):
        print(f"        {coh} {et}: not computed"); allok = False; continue
    k, n, s = int(q.same_direction.iloc[0]), int(q.measurable.iloc[0]), bool(q.significant.iloc[0])
    good = (k, n, s) == (k0, n0, sig0); allok &= good
    print(f"        {coh:<9} {et:<5} {k}/{n} significant={s}   manuscript {k0}/{n0} significant={sig0}   {'exact' if good else '*** DIFFERENT'}")
print("\nRESULT:", "ALL AGREE WITH THE MANUSCRIPT - the table can go into the supplement as it is." if allok else
      "*** SOMETHING DIFFERS FROM THE MANUSCRIPT. Do not edit anything; paste this file.")
print("[write] concordance_by_cohort_and_type.tsv")
PY
echo "report: $ROOT/concordance_by_type_REPORT.txt"
