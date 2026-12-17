#!/usr/bin/env bash
#SBATCH -J smallcoh_rmats
#SBATCH -p cpu
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH --qos=ngs16
#SBATCH --array=1
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#
# 194_small_cohorts_rmats.sbatch
# rMATS quantification of the cohorts that were retrieved and aligned but never analysed:
#   Amsterdam PRJNA533243  3 DCM, 3 HCM, 3 control   paired, 101 bp
#   Naples    PRJNA291619  2 DCM, 4 control (2 RCM not used)   paired, 99 bp
#   GSE89714  PRJNA352990  5 HCM (septal myectomy), 4 donor control   single, 49 bp   (task 5, added 21 Nov)
# Pre-specified in PLAN_amsterdam_naples_small_cohorts_prespecified_20nov.md, written before
# any splicing result from either cohort existed.
#
# The rmats.py call is the one in 15b_hcm_cohorts_rmats.sbatch (same options, same GTF variable);
# only the BAM lists and --readLength differ. Nothing is tuned here.
#
# QUANTIFICATION ONLY. This job reports structural checks (files present, sample widths, non-zero
# counts). It prints no significance count. The differential-splicing step (phase 2) comes in a
# separate job, after the identity screen has been extended to all 17 runs.
#
# HOW TO RUN (from /data/project/chureeratp/RNA/HEART)
#   1. preflight on the login node, no compute:      bash 194_small_cohorts_rmats.sbatch check
#   2. TEST ONE: Naples only (6 BAMs, the smallest): sbatch 194_small_cohorts_rmats.sbatch
#   3. when task 1 ends with "ALL CHECKS PASSED":    sbatch --array=2-4 194_small_cohorts_rmats.sbatch
#
#   task 1  Naples_DCMvsCTRL       task 3  Amsterdam_HCMvsCTRL     task 5  GSE89714_HCMvsCTRL
#   task 2  Amsterdam_DCMvsCTRL    task 4  Amsterdam_DCMvsHCM
#   Tasks 1-4 are unchanged from the first version of this file; jobs already queued are not affected.
#   Task 5:  sbatch --array=5 194_small_cohorts_rmats.sbatch
# In every task --b1 is the first-named group and --b2 the second (as in 15b: case first, control second).

ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
GTF="${GTF:-/data/project/chureeratp/hg38/ref/gencode.v49.annotation.gtf}"   # the GTF variable of 15b
ENVNAME="${ENVNAME:-rnaseq_tools}"
NTHREAD="${SLURM_CPUS_PER_TASK:-16}"
FORCE="${FORCE:-0}"

# run accessions and groups from the ENA metadata (PRJNA533243, PRJNA291619)
AMS_DCM="SRR9002792 SRR9002798 SRR9002799"
AMS_HCM="SRR9002796 SRR9002797 SRR9002800"
AMS_CTL="SRR9002793 SRR9002794 SRR9002795"
NAP_DCM="SRR2138387 SRR2138388"
NAP_CTL="SRR2138381 SRR2138382 SRR2138383 SRR2138384"
G89_HCM="SRR5008356 SRR5008357 SRR5008358 SRR5008359 SRR5008360"      # HY1 HY2 HY4 HY5 HY6
G89_CTL="SRR5008361 SRR5008362 SRR5008363 SRR5008364"                 # NH1 NH2 NH4 NH6

define() {  # sets TAG G1 G2 RL LAY for task $1
  LAY=paired
  case "$1" in
    1) TAG=Naples_DCMvsCTRL;    G1="$NAP_DCM"; G2="$NAP_CTL"; RL=99  ;;
    2) TAG=Amsterdam_DCMvsCTRL; G1="$AMS_DCM"; G2="$AMS_CTL"; RL=101 ;;
    3) TAG=Amsterdam_HCMvsCTRL; G1="$AMS_HCM"; G2="$AMS_CTL"; RL=101 ;;
    4) TAG=Amsterdam_DCMvsHCM;  G1="$AMS_DCM"; G2="$AMS_HCM"; RL=101 ;;
    5) TAG=GSE89714_HCMvsCTRL;  G1="$G89_HCM"; G2="$G89_CTL"; RL=49; LAY=single ;;
    *) echo "!! unknown task '$1' (valid: 1-5)"; return 1 ;;
  esac
}
bam_of() {  # the STAR BAM of a run (v46-guided for the 2024 alignments, v49-guided for the 2026 ones)
  local b; b=$(ls "$ROOT/$1/$1".gencode.v4[69]Aligned.sortedByCoord.out.bam 2>/dev/null | head -1)
  echo "${b:-$ROOT/$1/$1.gencode.v46Aligned.sortedByCoord.out.bam}"; }
die() { echo "!! $*"; exit 1; }

preflight() {  # checks one task; returns non-zero on any problem
  local bad=0 id b
  define "$1" || return 1
  echo "--- task $1  $TAG   -t $LAY --readLength $RL   b1: $(echo $G1 | wc -w) BAMs   b2: $(echo $G2 | wc -w) BAMs"
  for id in $G1 $G2; do
    b=$(bam_of "$id")
    if [ -s "$b" ]; then printf '    ok  %s  %s\n' "$(du -h "$b" | cut -f1)" "$b"; else echo "    MISSING  $b"; bad=1; fi
  done
  if [ -e "$ROOT/rmats_$TAG" ] && [ -n "$(ls -A "$ROOT/rmats_$TAG" 2>/dev/null)" ]; then
    if [ "$FORCE" = "1" ]; then echo "    note: $ROOT/rmats_$TAG exists and FORCE=1"; else echo "    EXISTS: $ROOT/rmats_$TAG is not empty (set FORCE=1 to overwrite)"; bad=1; fi
  fi
  return $bad
}

# ------------------------------------------------------------------ environment
if ! command -v rmats.py >/dev/null 2>&1; then
  if command -v conda >/dev/null 2>&1; then
    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh" 2>/dev/null && conda activate "$ENVNAME"
  fi
fi
command -v rmats.py >/dev/null 2>&1 || die "rmats.py not on PATH - activate $ENVNAME before submitting"
RV=$(rmats.py --version 2>&1 | tail -1)
echo "rMATS reports: $RV"
echo "$RV" | grep -q '4\.3\.0' || die "expected rMATS v4.3.0 (the version of every other cohort), found: $RV"
[ -s "$GTF" ] || die "GTF not found: $GTF"
cd "$ROOT" || die "cannot cd to $ROOT"

# ------------------------------------------------------------------ check mode (login node)
if [ "${1:-}" = "check" ] || [ -z "${SLURM_ARRAY_TASK_ID:-}" ]; then
  echo "PREFLIGHT ONLY - nothing is run"
  echo "GTF: $GTF"
  echo "--- GTF lines of 15b, for the record (this job must use the same file Fuwai's rMATS used)"
  grep -n -E '^[[:space:]]*GTF=|gencode\.v[0-9]+\.annotation' 15b_hcm_cohorts_rmats.sbatch 2>/dev/null | cut -c1-160 || echo "    (15b not found here)"
  rc=0
  for t in 1 2 3 4 5; do preflight "$t" || rc=1; done
  if [ $rc -eq 0 ]; then
    echo "PREFLIGHT PASSED. Next:  sbatch 194_small_cohorts_rmats.sbatch     (task 1 only, the test)"
  else
    echo "PREFLIGHT FAILED - fix the lines marked MISSING / EXISTS above before submitting"
  fi
  exit $rc
fi

# ------------------------------------------------------------------ one array task
T="$SLURM_ARRAY_TASK_ID"
preflight "$T" || die "preflight failed for task $T"
N1=$(echo $G1 | wc -w); N2=$(echo $G2 | wc -w)
B1="${TAG}_b1_bams.txt"; B2="${TAG}_b2_bams.txt"
for id in $G1; do bam_of "$id"; done | paste -sd, - > "$B1"
for id in $G2; do bam_of "$id"; done | paste -sd, - > "$B2"
echo "b1 list: $B1"; tr ',' '\n' < "$B1" | sed 's/^/    /'
echo "b2 list: $B2"; tr ',' '\n' < "$B2" | sed 's/^/    /'
OD="$ROOT/rmats_$TAG"; TMP="$ROOT/rmats_${TAG}_tmp"
[ "$FORCE" = "1" ] && rm -rf "$OD" "$TMP"

echo "START $(date)   task $T   $TAG   threads $NTHREAD"
set -x
rmats.py \
  --b1 "$B1" --b2 "$B2" \
  --gtf "$GTF" \
  -t "$LAY" --readLength "$RL" --variable-read-length --nthread "$NTHREAD" \
  --od "$OD" \
  --tmp "$TMP"
RC=$?
set +x
echo "END $(date)   rmats.py exit status $RC"
[ $RC -eq 0 ] || die "rmats.py failed"

# ------------------------------------------------------------------ structural checks (no statistics)
fail=0
for ET in SE MXE A3SS A5SS RI; do
  f="$OD/$ET.MATS.JCEC.txt"
  if [ ! -s "$f" ]; then echo "CHECK FAIL  $ET: $f missing or empty"; fail=1; continue; fi
  awk -F'\t' -v et="$ET" -v n1="$N1" -v n2="$N2" '
    NR==1 { for(i=1;i<=NF;i++) c[$i]=i
            if(!("IJC_SAMPLE_1" in c) || !("IJC_SAMPLE_2" in c) || !("SJC_SAMPLE_1" in c)) { print "CHECK FAIL  " et ": count columns not found"; bad=1; exit }
            next }
    { rows++
      w1=split($(c["IJC_SAMPLE_1"]),a,","); w2=split($(c["IJC_SAMPLE_2"]),b,",")
      if(w1!=n1 || w2!=n2) wrong++
      for(k=1;k<=w1;k++) tot+=a[k]; for(k=1;k<=w2;k++) tot+=b[k]
      split($(c["SJC_SAMPLE_1"]),s,","); for(k in s) tot+=s[k] }
    END { if(bad) exit 1
          printf "%-5s rows %8d   rows with wrong sample width %d (expected %d,%d)   summed junction counts %.0f\n", et, rows, wrong, n1, n2, tot
          if(rows==0 || wrong>0 || tot==0) { print "CHECK FAIL  " et ": zero rows, wrong widths, or zero counts"; exit 1 } }' "$f" || fail=1
done
if [ $fail -eq 0 ]; then
  echo "ALL CHECKS PASSED for $TAG"
  [ "$T" = "1" ] && echo "Test task done. Next:  sbatch --array=2-4 194_small_cohorts_rmats.sbatch"
  exit 0          # explicit: without it the line above made every task except 1 end with status 1
else
  die "structural checks failed for $TAG - do not use this output"
fi
