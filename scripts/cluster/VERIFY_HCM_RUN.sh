#!/usr/bin/env bash
# VERIFY_HCM_RUN.sh -- run this on the login node BEFORE using the HCM output.
# Two of the failure modes in your gotchas list are silent: a wrong -t gives
# USED: 0, and a missing BAM silently shrinks the group. Both produce output
# files that look fine.

set -uo pipefail
ROOT=/data/project/chureeratp/RNA/HEART
cd "$ROOT"

echo "=== 1. Did the HCM group actually get 28 samples? ==="
n_hcm=$(tr ',' '\n' < hcm_bams.txt | grep -c .)
n_ids=$(grep -c . HCM_MAGNet.ids)
echo "HCM_MAGNet.ids : $n_ids"
echo "hcm_bams.txt   : $n_hcm"
if [ "$n_hcm" -ne "$n_ids" ]; then
  echo "  *** MISMATCH: $((n_ids - n_hcm)) sample(s) had no BAM and were dropped silently."
  echo "  offending ids:"
  for s in $(cat HCM_MAGNet.ids); do
    grep -q "/$s/" hcm_bams.txt || echo "    $s"
  done
else
  echo "  OK"
fi
echo "NF reused from discovery: $(tr ',' '\n' < nf_bams.txt | grep -c .)"

echo
echo "=== 2. Did rMATS actually pair the reads? (the -t single/paired trap) ==="
# rMATS writes these counts to its log; grab whichever log the run produced
for f in rmats_HCMvsNF/summary.txt rmats_HCMvsNF_tmp/*.rmats *_*.out; do :; done
grep -h -E "USED|NOT_PAIRED|Total|read outcome" run_hcm_rmats*.out 2>/dev/null | head -20
echo "(want USED to be large and NOT_PAIRED small. USED: 0 = wrong -t)"

echo
echo "=== 3. Are the output tables non-empty? ==="
for ET in SE MXE A3SS A5SS RI; do
  for J in JC JCEC; do
    f=rmats_HCMvsNF/${ET}.MATS.${J}.txt
    if [ -s "$f" ]; then
      printf "  %-32s %s rows\n" "$ET.MATS.$J.txt" "$(( $(wc -l < "$f") - 1 ))"
    else
      printf "  %-32s MISSING/EMPTY\n" "$ET.MATS.$J.txt"
    fi
  done
done
echo "(compare against your discovery run: rmats_magnet/SE.MATS.JCEC.txt)"
echo -n "  discovery SE.MATS.JCEC rows: "
[ -s rmats_magnet/SE.MATS.JCEC.txt ] && echo $(( $(wc -l < rmats_magnet/SE.MATS.JCEC.txt) - 1 )) || echo "missing"

echo
echo "=== 4. Are the PSI columns the right width? ==="
# IncLevel1 must have one value per HCM sample, IncLevel2 one per NF sample
f=rmats_HCMvsNF/SE.MATS.JCEC.txt
if [ -s "$f" ]; then
  python - "$f" "$n_hcm" <<'PY'
import sys, csv
f, n_hcm = sys.argv[1], int(sys.argv[2])
r = next(csv.DictReader(open(f), delimiter="\t"))
n1 = len(r["IncLevel1"].split(",")); n2 = len(r["IncLevel2"].split(","))
print(f"  IncLevel1 (HCM): {n1}   IncLevel2 (NF): {n2}")
print("  OK" if n1 == n_hcm else f"  *** IncLevel1 width {n1} != {n_hcm} HCM bams")
na1 = r["IncLevel1"].split(",").count("NA")
print(f"  NA in first event, HCM: {na1}/{n1}")
PY
fi

echo
echo "=== 5. Do you have an HCM covariate file? ==="
if [ -s hcm_nf_covariates.tsv ]; then
  echo "  rows: $(wc -l < hcm_nf_covariates.tsv)  (expect 28 HCM + 166 NF = 194)"
  cut -f2 hcm_nf_covariates.tsv | sort | uniq -c | sed 's/^/    /'
else
  echo "  *** hcm_nf_covariates.tsv NOT FOUND."
  echo "  magnet_covariates.tsv holds only 166 DCM + 166 NF -- no HCM rows."
  echo "  You need one file with the 28 HCM samples plus the 166 NF samples,"
  echo "  same 6 columns, disease reading HCM or NF."
fi
