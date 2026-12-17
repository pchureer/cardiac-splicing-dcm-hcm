#!/usr/bin/env bash
#SBATCH -J smallcoh_phase2
#SBATCH -p cpu
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH --qos=ngs16
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#
# 199_small_cohorts_phase2.sbatch
# Differential splicing and the pre-specified readout for Amsterdam (PRJNA533243), Naples (PRJNA291619)
# and GSE89714 (PRJNA352990, added to the plan on 21 Nov before any of its results existed). Plan: PLAN_amsterdam_naples_small_cohorts_prespecified_20nov.md, fixed before any
# result existed. This job runs ONE analysis and prints all of it; there is nothing to choose afterwards.
#
# WHAT IS REUSED UNCHANGED
#   phase 2      phase2_diffsplice_v2.py, called exactly as 15b calls it for Brigham / Fuwai / Stanford:
#                --no-covariates, group1 = disease, group2 = control
#   concordance  the functions of 45_cohort_slopes.py (its loader with the exon-level collapse, its
#                selection FDR < 0.05 and |dPSI| >= 0.10 on the 125 bp discovery table, its Deming).
#                45 is imported, not copied, so this is the Table 2 statistic by construction.
#
# WHAT WAS FIXED IN ADVANCE
#   --min-samples   = size of the smaller group: 3 (Amsterdam), 2 (Naples), 4 (GSE89714)
#   primary readout = direction concordance of discovery-significant SKIPPED EXONS measurable in the
#                     cohort, one-sided exact binomial against 50%, Wilson 95% interval
#   all nine Amsterdam libraries are kept, including the two with ~17% uniquely mapped reads
#   the result is not added to the pooled 1,376 / 1,800
#
# GATES
#   1  screen_ext/SCREEN_EXT_OK must exist (198): no contrast is read before the identity screen.
#   2  before any new number is printed, the same code must reproduce the four published SE
#      concordances exactly: Brigham 298/364, Colorado 311/385, Stanford 345/455, Fuwai 422/596.
#
# RUN (after 194 has finished all five tasks and 198 has written SCREEN_EXT_OK):
#     cd /data/project/chureeratp/RNA/HEART
#     TEST=1 bash 199_small_cohorts_phase2.sbatch      # test one: Naples, skipped exons only, then stops
#     sbatch 199_small_cohorts_phase2.sbatch           # everything (or: nohup bash 199_... > smallcoh_phase2.log 2>&1 &)
# Then paste small_cohorts_REPORT.txt

export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TBL_SUFFIX="${TBL_SUFFIX:-_rl125}"          # the discovery table is the 125 bp one
ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
TEST="${TEST:-0}"; FORCE="${FORCE:-0}"
die() { echo "!! $*"; exit 1; }
cd "$ROOT" || die "cannot cd to $ROOT"

# ------------------------------------------------------------------ gate 1 and inputs
[ -s screen_ext/SCREEN_EXT_OK ] || die "screen_ext/SCREEN_EXT_OK not found - run 198 first; phase 2 is not read before the identity screen"
for f in phase2_diffsplice_v2.py 45_cohort_slopes.py "SE_v2filtered${TBL_SUFFIX}.all_events.tsv"; do [ -s "$f" ] || die "missing $f"; done

# tag | group1 label | group2 label | min-samples | runs of group1 | runs of group2
CONTRASTS="Naples_DCMvsCTRL|DCM|CTRL|2|SRR2138387 SRR2138388|SRR2138381 SRR2138382 SRR2138383 SRR2138384
Amsterdam_DCMvsCTRL|DCM|CTRL|3|SRR9002792 SRR9002798 SRR9002799|SRR9002793 SRR9002794 SRR9002795
Amsterdam_HCMvsCTRL|HCM|CTRL|3|SRR9002796 SRR9002797 SRR9002800|SRR9002793 SRR9002794 SRR9002795
Amsterdam_DCMvsHCM|DCM|HCM|3|SRR9002792 SRR9002798 SRR9002799|SRR9002796 SRR9002797 SRR9002800
GSE89714_HCMvsCTRL|HCM|CTRL|4|SRR5008356 SRR5008357 SRR5008358 SRR5008359 SRR5008360|SRR5008361 SRR5008362 SRR5008363 SRR5008364"
TYPES="SE MXE A3SS A5SS RI"
[ "$TEST" = "1" ] && { CONTRASTS=$(echo "$CONTRASTS" | head -1); TYPES="SE"; echo "TEST MODE: Naples, skipped exons only"; }

# ------------------------------------------------------------------ phase 2 (15b's call)
echo "$CONTRASTS" | while IFS='|' read -r TAG G1 G2 MINS R1 R2; do
  B1="${TAG}_b1_bams.txt"; B2="${TAG}_b2_bams.txt"
  [ -s "$B1" ] && [ -s "$B2" ] || die "missing $B1 / $B2 - they are written by 194"
  # the BAM lists must hold exactly the runs named here, in rMATS order
  for pair in "$B1|$R1" "$B2|$R2"; do
    lst=${pair%%|*}; want=${pair#*|}
    got=$(tr ',' '\n' < "$lst" | sed -E 's#.*/([^/.]+)\.[^/]*$#\1#' | tr '\n' ' ' | sed 's/ $//')
    [ "$got" = "$want" ] || die "$lst holds [$got], expected [$want]"
  done
  : > "${TAG}.cov"
  for r in $R1; do printf '%s\t%s\n' "$r" "$G1" >> "${TAG}.cov"; done
  for r in $R2; do printf '%s\t%s\n' "$r" "$G2" >> "${TAG}.cov"; done
  for ET in $TYPES; do
    M="rmats_${TAG}/${ET}.MATS.JCEC.txt"
    [ -s "$M" ] || die "missing $M - 194 has not finished $TAG"
    O="${ET}_${TAG}"
    if [ -s "${O}.all_events.tsv" ] && [ "$FORCE" != "1" ]; then echo "----- $TAG $ET : exists, kept (FORCE=1 to redo)"; continue; fi
    echo; echo "----- $TAG $ET : $G1 vs $G2   min-samples $MINS   $(date)"
    python phase2_diffsplice_v2.py \
      --mats "$M" --event-type "$ET" \
      --b1 "$B1" --b2 "$B2" \
      --cov "${TAG}.cov" --group1 "$G1" --group2 "$G2" \
      --min-samples "$MINS" --no-covariates \
      --out "$O" || die "phase 2 failed for $TAG $ET"
    [ -s "${O}.all_events.tsv" ] || die "phase 2 wrote no ${O}.all_events.tsv"
    echo "      rows: $(( $(wc -l < "${O}.all_events.tsv") - 1 ))"
  done
done || exit 1

if [ "$TEST" = "1" ]; then
  f=SE_Naples_DCMvsCTRL.all_events.tsv
  echo; echo "TEST: $f written, $(( $(wc -l < "$f") - 1 )) rows; columns: $(head -1 "$f" | tr '\t' ' ')"
  echo "TEST: group sizes seen by phase 2 (n_g1 / n_g2, most common): $(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next}{k[$(c["n_g1"])"/"$(c["n_g2"])]++}END{b="";m=0;for(x in k)if(k[x]>m){m=k[x];b=x}print b" in "m" rows"}' "$f")"
  echo "TEST passed structurally. No result is printed in test mode. Next: sbatch 199_small_cohorts_phase2.sbatch"
  exit 0
fi

# ------------------------------------------------------------------ readout (45's functions) with gate 2
python3 - <<'PY' | tee small_cohorts_REPORT.txt
import importlib.util, math, os, sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest

spec = importlib.util.spec_from_file_location("cs45", "45_cohort_slopes.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
SUF = m.SUF
FDR, MIN = 0.05, 0.10
print("ADDITIONAL COHORTS - Amsterdam (PRJNA533243), Naples (PRJNA291619), GSE89714 (PRJNA352990)")
print(f"discovery tables: *_v2filtered{SUF}; selection FDR < {FDR} and |dPSI| >= {MIN}; exon-level collapse as in 45_cohort_slopes.py")

def disc_sig(et):
    d, p = m.load(f"{et}_v2filtered" + SUF, et)
    if d is None:
        return None
    s = d[(d.FDR < FDR) & (d.dpsi.abs() >= MIN)]
    return s[["ekey", "dpsi", "se_adj"]].rename(columns={"dpsi": "x", "se_adj": "sx"})

def merged(D, base, et):
    T, p = m.load(base, et)
    if T is None:
        return None, None
    return D.merge(T[["ekey", "dpsi", "se_adj"]].rename(columns={"dpsi": "y", "se_adj": "sy"}), on="ekey"), T

def wilson(k, n, z=1.959964):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (100 * (c - h), 100 * (c + h))

D = {et: disc_sig(et) for et in m.TYPES}
if D["SE"] is None:
    print("*** discovery SE table not found"); sys.exit(0)
print(f"discovery-significant skipped exons: {len(D['SE'])} (published: 813); median |dPSI| {D['SE'].x.abs().median():.3f}")

# ---------------- GATE 2: reproduce Table 2 with this code before reading anything new
want = {"Brigham": (298, 364), "Colorado": (311, 385), "Stanford": (345, 455), "Fuwai": (422, 596)}
ok = len(D["SE"]) == 813
print("\nGATE 2  the published skipped-exon concordances, recomputed here")
for coh, pat in m.REPL:
    if coh not in want:
        continue
    mm, _ = merged(D["SE"], pat.format(ET="SE"), "SE")
    if mm is None:
        print(f"        {coh:<9} table not found"); ok = False; continue
    k = int((np.sign(mm.x) == np.sign(mm.y)).sum()); n = len(mm)
    good = (k, n) == want[coh]; ok &= good
    print(f"        {coh:<9} {k}/{n}   published {want[coh][0]}/{want[coh][1]}   {'exact' if good else '*** MISMATCH'}")
if not ok:
    print("\n*** GATE 2 FAILED: this code does not reproduce Table 2, so the new numbers are withheld. Paste this file.")
    sys.exit(0)
print("        PASS - the code reproduces Table 2; the numbers below are the same statistic")

# ---------------- primary readout
PRIMARY = [("Amsterdam", "DCM vs control", "3 v 3", "{ET}_Amsterdam_DCMvsCTRL"),
           ("Amsterdam", "HCM vs control", "3 v 3", "{ET}_Amsterdam_HCMvsCTRL"),
           ("Naples",    "DCM vs control", "2 v 4", "{ET}_Naples_DCMvsCTRL"),
           ("GSE89714",  "HCM vs control", "5 v 4", "{ET}_GSE89714_HCMvsCTRL")]
rows = []
print("\nPRIMARY (pre-specified): direction concordance with the discovery contrast, skipped exons")
print("        cohort     contrast         n      tested  measurable  same  pct    Wilson 95%      P(one-sided, vs 50%)   Deming   r")
for coh, con, nn, pat in PRIMARY:
    for et in m.TYPES:
        if D[et] is None:
            continue
        mm, T = merged(D[et], pat.format(ET=et), et)
        if mm is None:
            if et == "SE":
                print(f"        {coh:<10} {con:<16} table not found")
            continue
        n = len(mm); k = int((np.sign(mm.x) == np.sign(mm.y)).sum())
        lo, hi = wilson(k, n)
        p = binomtest(k, n, 0.5, alternative="greater").pvalue if n else float("nan")
        sl = m.deming(mm.x.values, mm.y.values, mm.sx.values, mm.sy.values) if n else float("nan")
        r = float(np.corrcoef(mm.x, mm.y)[0, 1]) if n > 2 else float("nan")
        rows.append(dict(cohort=coh, contrast=con, groups=nn, event_type=et, events_tested=len(T), discovery_events=len(D[et]),
                         measurable=n, same_direction=k, pct=round(100 * k / n, 2) if n else float("nan"),
                         wilson_lo=round(lo, 1), wilson_hi=round(hi, 1), p_one_sided=p, deming=sl, pearson_r=r))
        if et == "SE":
            print(f"        {coh:<10} {con:<16} {nn:<6} {len(T):>6}  {n:>5}/{len(D[et])}  {k:>4}  {100*k/n if n else float('nan'):5.1f}%  "
                  f"{lo:5.1f}-{hi:5.1f}%   {p:10.3g}             {sl:6.3f}  {r:5.2f}")
R = pd.DataFrame(rows)
R.to_csv("small_cohorts_concordance.tsv", sep="\t", index=False)
print("        (for scale: the four published cohorts are 70.8-81.9% on 364-596 measurable events)")
print("\n        other event classes, same statistic (descriptive)")
for r in R[R.event_type != "SE"].itertuples():
    print(f"        {r.cohort:<10} {r.contrast:<16} {r.event_type:<5} {r.same_direction:>4}/{r.measurable:<4} {r.pct:5.1f}%  P {r.p_one_sided:.3g}")

# ---------------- secondary 1: the within-batch DCM vs HCM contrast, with its power shown
print("\nSECONDARY 1: Amsterdam DCM vs HCM, skipped exons (3 v 3; NOT a test of the null - see the power line)")
T, _ = m.load("SE_Amsterdam_DCMvsHCM", "SE")
if T is None:
    print("        table not found")
else:
    T = T.assign(mde80=2.802 * T.se_adj)
    n_f = int((T.FDR < FDR).sum()); n_s = int(((T.FDR < FDR) & (T.dpsi.abs() >= MIN)).sum())
    print(f"        tested {len(T):,}; FDR < 0.05: {n_f}; FDR < 0.05 and |dPSI| >= 0.10: {n_s}")
    mm = D["SE"].merge(T[["ekey", "dpsi", "mde80"]], on="ekey")
    med = D["SE"].x.abs().median()
    if len(mm):
        q = mm.mde80.quantile([0.1, 0.5, 0.9]).values
        print(f"        power: of {len(D['SE'])} discovery exons, {len(mm)} measurable here; minimum detectable |dPSI| at 80% power: "
              f"median {q[1]:.2f} (10th-90th percentile {q[0]:.2f}-{q[2]:.2f});")
        print(f"               {int((mm.mde80 <= med).sum())} of {len(mm)} ({100*(mm.mde80 <= med).mean():.0f}%) could have detected the discovery median effect of {med:.2f}"
              f"   [MAGNet DCM vs HCM: 74%, median 0.09]")
        print(f"               observed median |dPSI| on those exons: {mm.dpsi.abs().median():.3f}")

# ---------------- secondary 2: do the two Amsterdam disease contrasts agree? (shared controls)
print("\nSECONDARY 2: Amsterdam DCM-vs-control against HCM-vs-control on discovery exons")
a, _ = merged(D["SE"], "SE_Amsterdam_DCMvsCTRL", "SE"); b, _ = merged(D["SE"], "SE_Amsterdam_HCMvsCTRL", "SE")
if a is not None and b is not None:
    ab = a[["ekey", "y"]].merge(b[["ekey", "y"]], on="ekey", suffixes=("_dcm", "_hcm"))
    if len(ab):
        k = int((np.sign(ab.y_dcm) == np.sign(ab.y_hcm)).sum())
        print(f"        same direction in {k}/{len(ab)} = {100*k/len(ab):.1f}%")
        print("        NULL BASELINE IS 66.7%, NOT 50%: both contrasts share the same 3 controls (null correlation 0.50).")
        print("        Only the excess over 66.7% is evidence of agreement between the two diseases.")

print("\nNOT DONE BY DESIGN: no pooling with the four published cohorts; no sample excluded; no covariates.")
print("[write] small_cohorts_concordance.tsv")
PY
echo "report: $ROOT/small_cohorts_REPORT.txt"
