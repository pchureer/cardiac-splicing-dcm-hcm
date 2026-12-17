#!/usr/bin/env bash
# 194s_split_rmats.sh
# The same rMATS quantification as 194_small_cohorts_rmats.sbatch, cut into pieces small enough for an
# interactive session of 1 CPU / 4 GB / 2 hours. rMATS documents this split itself
# ("Running prep and post separately"): `--task prep` turns each BAM into a .rmats file, `--task post`
# detects and counts events from those files. Options are unchanged from 194 (same GTF, -t, --readLength,
# --variable-read-length); only --nthread is 1.
#
# WHY IT IS SAFE TO USE: step A below re-does the cohort that has ALREADY been quantified in one piece
# (task 5, GSE89714) in split mode and compares the two outputs. The Amsterdam/Naples part refuses to
# run until that comparison has passed on this machine.
#
# RESUMABLE: every BAM is prepared once and marked done; a piece cut off by the session limit is redone
# next time. Each Amsterdam BAM is prepared ONCE and reused by its three contrasts (9 preps, not 18).
# Just run the same command again in each new session until it prints ALL DONE.
#
#   cd /data/project/chureeratp/RNA/HEART && mamba activate rnaseq_tools
#   bash 194s_split_rmats.sh 2>&1 | tee -a smallcoh_split.log
#
# It prints how long each BAM took, and stops starting pieces that cannot finish in the time left.

ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
GTF="${GTF:-/data/project/chureeratp/hg38/ref/gencode.v49.annotation.gtf}"
TASKS="${TASKS:-1 2 3 4}"
SP="split_rmats"                      # working area for the split run
die() { echo "!! $*"; exit 1; }
cd "$ROOT" || die "cannot cd to $ROOT"
command -v rmats.py >/dev/null 2>&1 || die "rmats.py not on PATH - activate rnaseq_tools first"
rmats.py --version 2>&1 | tail -1 | grep -q '4\.3\.0' || die "expected rMATS v4.3.0"
[ -s "$GTF" ] || die "GTF not found: $GTF"
mkdir -p "$SP/prep" "$SP/od" "$SP/lists"

# ---- identical to 194
AMS_DCM="SRR9002792 SRR9002798 SRR9002799"; AMS_HCM="SRR9002796 SRR9002797 SRR9002800"; AMS_CTL="SRR9002793 SRR9002794 SRR9002795"
NAP_DCM="SRR2138387 SRR2138388";            NAP_CTL="SRR2138381 SRR2138382 SRR2138383 SRR2138384"
G89_HCM="SRR5008356 SRR5008357 SRR5008358 SRR5008359 SRR5008360"; G89_CTL="SRR5008361 SRR5008362 SRR5008363 SRR5008364"
define() {
  LAY=paired
  case "$1" in
    1) TAG=Naples_DCMvsCTRL;    G1="$NAP_DCM"; G2="$NAP_CTL"; RL=99  ;;
    2) TAG=Amsterdam_DCMvsCTRL; G1="$AMS_DCM"; G2="$AMS_CTL"; RL=101 ;;
    3) TAG=Amsterdam_HCMvsCTRL; G1="$AMS_HCM"; G2="$AMS_CTL"; RL=101 ;;
    4) TAG=Amsterdam_DCMvsHCM;  G1="$AMS_DCM"; G2="$AMS_HCM"; RL=101 ;;
    5) TAG=GSE89714_HCMvsCTRL;  G1="$G89_HCM"; G2="$G89_CTL"; RL=49; LAY=single ;;
    *) return 1 ;;
  esac
}
bam_of() { local b; b=$(ls "$ROOT/$1/$1".gencode.v4[69]Aligned.sortedByCoord.out.bam 2>/dev/null | head -1)
           echo "${b:-$ROOT/$1/$1.gencode.v46Aligned.sortedByCoord.out.bam}"; }

# ---- time left in this session, in minutes (99999 outside SLURM)
remaining_min() {
  [ -n "${SLURM_JOB_ID:-}" ] || { echo 99999; return; }
  squeue -h -j "$SLURM_JOB_ID" -o %L 2>/dev/null | awk '
    { L=$1; d=0; if (L !~ /^[0-9:-]+$/) { print 99999; f=1; exit }
      if (split(L,a,"-")==2) { d=a[1]; L=a[2] }
      n=split(L,b,":"); s=(n==3)?b[1]*3600+b[2]*60+b[3]:(n==2)?b[1]*60+b[2]:b[1]
      print int((d*86400+s)/60); f=1 }
    END { if(!f) print 99999 }'
}
# ---- minutes per GB of BAM measured so far on this machine (largest observed; 3.0 until something is measured)
# (BAMs under 3 GB are ignored: their time is mostly start-up and would overstate the rate)
rate() { awk '$1>=3 { r=$2/$1; if(r>m) m=r } END { printf "%.2f", (m>0?m:3.0) }' "$SP/rate.txt" 2>/dev/null || echo 3.0; }

# ---- prep one BAM (once). returns 0 done, 1 failed, 2 postponed for lack of time
prep_one() {
  local id=$1 rl=$2 lay=$3 b gb est left t0 t1 rc
  [ -e "$SP/prep/$id/.done" ] && return 0
  b=$(bam_of "$id"); [ -s "$b" ] || { echo "   MISSING $b"; return 1; }
  gb=$(du -BM "$b" | awk '{printf "%.1f", $1/1024}')
  est=$(awk -v g="$gb" -v r="$(rate)" 'BEGIN{printf "%d", g*r*1.3+3}'); left=$(remaining_min)
  if [ "$est" -gt "$left" ] && [ "$left" -lt 105 ]; then
    echo "   postponed  $id  (${gb} GB, estimated ${est} min, ${left} min left) - run again in a fresh session"; return 2
  fi
  [ "$est" -gt "$left" ] && echo "   WARNING    $id estimated ${est} min exceeds the ${left} min of a fresh session; trying anyway"
  rm -rf "$SP/prep/$id" "$SP/od/$id"; mkdir -p "$SP/prep/$id" "$SP/od/$id"
  echo "$b" > "$SP/lists/$id.txt"
  t0=$(date +%s)
  rmats.py --b1 "$SP/lists/$id.txt" --gtf "$GTF" \
    -t "$lay" --readLength "$rl" --variable-read-length --nthread 1 \
    --od "$SP/od/$id" --tmp "$SP/prep/$id" --task prep > "$SP/prep/$id.log" 2>&1
  rc=$?; t1=$(date +%s)
  if [ $rc -ne 0 ] || [ -z "$(ls "$SP/prep/$id"/*.rmats 2>/dev/null)" ]; then
    echo "   FAILED     $id  (exit $rc; see $SP/prep/$id.log)"; tail -3 "$SP/prep/$id.log" | sed 's/^/      /'; return 1
  fi
  awk -v g="$gb" -v s=$((t1-t0)) 'BEGIN{printf "%s %.1f\n", g, s/60}' >> "$SP/rate.txt"
  printf '%s\t%s\t%s\t%s\n' "$rl" "$lay" "$gb" "$(( (t1-t0)/60 ))" > "$SP/prep/$id/.done"
  echo "   prepared   $id  ${gb} GB in $(( (t1-t0)/60 )) min"
  return 0
}

# ---- post for one contrast into directory $2 (default rmats_$TAG). needs define() done. 0 ok, 1 fail, 2 postponed
post_one() {
  local od=${1:-rmats_$TAG} tmp id left rc n1 n2 fail=0
  tmp="$SP/post_tmp/$(basename "$od")"
  left=$(remaining_min)
  [ "$left" -lt 25 ] && { echo "   postponed  post of $TAG (${left} min left)"; return 2; }
  rm -rf "$od" "$tmp"; mkdir -p "$tmp"
  for id in $G1 $G2; do
    for f in "$SP/prep/$id"/*.rmats; do cp "$f" "$tmp/${id}_$(basename "$f")"; done   # what cp_with_prefix.py does
  done
  B1="${TAG}_b1_bams.txt"; B2="${TAG}_b2_bams.txt"
  for id in $G1; do bam_of "$id"; done | paste -sd, - > "$B1"
  for id in $G2; do bam_of "$id"; done | paste -sd, - > "$B2"
  n1=$(echo $G1 | wc -w); n2=$(echo $G2 | wc -w)
  rmats.py --b1 "$B1" --b2 "$B2" --gtf "$GTF" \
    -t "$LAY" --readLength "$RL" --variable-read-length --nthread 1 \
    --od "$od" --tmp "$tmp" --task post > "$SP/post_$(basename "$od").log" 2>&1
  rc=$?
  [ $rc -eq 0 ] || { echo "   FAILED     post of $TAG (exit $rc; see $SP/post_$(basename "$od").log)"; tail -3 "$SP/post_$(basename "$od").log" | sed 's/^/      /'; return 1; }
  for ET in SE MXE A3SS A5SS RI; do            # the structural checks of 194
    f="$od/$ET.MATS.JCEC.txt"
    [ -s "$f" ] || { echo "   CHECK FAIL $ET: $f missing"; fail=1; continue; }
    awk -F'\t' -v et="$ET" -v n1="$n1" -v n2="$n2" '
      NR==1 { for(i=1;i<=NF;i++) c[$i]=i; next }
      { rows++; w1=split($(c["IJC_SAMPLE_1"]),a,","); w2=split($(c["IJC_SAMPLE_2"]),b,",")
        if(w1!=n1 || w2!=n2) wrong++
        for(k=1;k<=w1;k++) tot+=a[k]; for(k=1;k<=w2;k++) tot+=b[k]; split($(c["SJC_SAMPLE_1"]),s,","); for(k in s) tot+=s[k] }
      END { printf "   %-5s rows %8d   wrong sample width %d (expected %d,%d)   summed junction counts %.0f\n", et, rows, wrong, n1, n2, tot
            if(rows==0 || wrong>0 || tot==0) exit 1 }' "$f" || fail=1
  done
  [ $fail -eq 0 ] || { echo "   CHECK FAIL for $TAG - output not usable"; return 1; }
  return 0
}

echo "host $(hostname)   $(date)   time left in this session: $(remaining_min) min   measured rate: $(rate) min/GB"
PENDING=0

# =========================================================== A. equivalence check on the finished cohort
if [ ! -s "$SP/SPLIT_EQUIVALENT_OK" ]; then
  echo "=== A. does split mode reproduce the one-piece run? (GSE89714, already quantified by 194)"
  define 5; REF="rmats_$TAG"
  [ -s "$REF/SE.MATS.JCEC.txt" ] || die "$REF/SE.MATS.JCEC.txt not found - task 5 of 194 must have finished first"
  st=0
  for id in $G1 $G2; do prep_one "$id" "$RL" "$LAY"; r=$?; [ $r -eq 1 ] && die "prep failed"; [ $r -eq 2 ] && st=2; done
  [ $st -eq 2 ] && { echo "=== A not finished in this session - run the same command again"; exit 0; }
  keepB1=$(cat "${TAG}_b1_bams.txt" 2>/dev/null); keepB2=$(cat "${TAG}_b2_bams.txt" 2>/dev/null)
  post_one "${REF}_SPLITCHECK"; r=$?
  [ $r -eq 2 ] && { echo "=== A not finished in this session - run the same command again"; exit 0; }
  [ $r -eq 0 ] || die "split-mode post failed on the check cohort"
  [ "$keepB1" = "$(cat "${TAG}_b1_bams.txt")" ] && [ "$keepB2" = "$(cat "${TAG}_b2_bams.txt")" ] || die "BAM lists differ from the ones 194 wrote for $TAG"
  ident=0; counts=0; nfile=0; bad=0
  for f in "$REF"/*.MATS.JC.txt "$REF"/*.MATS.JCEC.txt; do
    g="${REF}_SPLITCHECK/$(basename "$f")"; nfile=$((nfile+1))
    if cmp -s "$f" "$g"; then ident=$((ident+1)); counts=$((counts+1)); continue; fi
    # not byte-identical: compare everything phase 2 reads (coordinates, counts, form lengths), order-free
    key='NR==1{for(i=1;i<=NF;i++)c[$i]=i;next}{o="";for(i=1;i<=NF;i++) if(i!=c["ID"] && i!=c["PValue"] && i!=c["FDR"] && i!=c["IncLevelDifference"] && i!=1) o=o"\t"$i; print o}'
    if cmp -s <(awk -F'\t' "$key" "$f" | sort) <(awk -F'\t' "$key" "$g" | sort); then counts=$((counts+1))
    else bad=$((bad+1)); echo "   DIFFERENT  $(basename "$f"): $(wc -l < "$f") vs $(wc -l < "$g") lines; rows not shared: $(comm -3 <(awk -F'\t' "$key" "$f" | sort) <(awk -F'\t' "$key" "$g" | sort) | wc -l)"; fi
  done
  echo "   files compared: $nfile   byte-identical: $ident   identical in coordinates, counts and form lengths: $counts   different: $bad"
  [ "$nfile" -ge 10 ] || die "expected 10 MATS files in $REF, found $nfile"
  if [ $bad -eq 0 ]; then
    echo "split mode = one-piece run on GSE89714: $nfile files, $ident byte-identical, $counts identical in everything phase 2 reads  ($(date))" > "$SP/SPLIT_EQUIVALENT_OK"
    echo "=== A PASSED: split mode reproduces the one-piece output. $([ $ident -eq $nfile ] && echo 'All files byte-identical.' || echo 'Counts identical; only rMATS own P values / row order differ, which phase 2 does not read.')"
    rm -rf "${REF}_SPLITCHECK" "$SP/post_tmp/${TAG}_SPLITCHECK"
  else
    die "A FAILED: split mode does not reproduce the one-piece output. Do not use it; paste this log."
  fi
else
  echo "=== A. equivalence already established: $(cat "$SP/SPLIT_EQUIVALENT_OK")"
fi

# =========================================================== B. the remaining contrasts
for t in $TASKS; do
  define "$t" || die "unknown task $t"
  if [ -s "rmats_$TAG/SE.MATS.JCEC.txt" ] && { [ -e "rmats_$TAG/SPLIT_DONE" ] || grep -q "ALL CHECKS PASSED for $TAG" "smallcoh_task${t}.log" 2>/dev/null; }; then
    echo "=== task $t  $TAG: already complete - skipped"; continue
  fi
  echo "=== task $t  $TAG   (-t $LAY --readLength $RL)   $(date)   ${left:-$(remaining_min)} min left"
  st=0
  for id in $(for x in $G1 $G2; do printf '%s %s\n' "$(du -BM "$(bam_of "$x")" 2>/dev/null | cut -f1 | tr -d M)" "$x"; done | sort -n | awk '{print $2}'); do
    prep_one "$id" "$RL" "$LAY"; r=$?
    [ $r -eq 1 ] && die "prep failed for $id"
    [ $r -eq 2 ] && st=2
  done
  if [ $st -eq 2 ]; then echo "    $TAG: some BAMs still to prepare"; PENDING=1; continue; fi
  if [ -e "rmats_$TAG" ] && [ ! -e "rmats_$TAG/SPLIT_DONE" ]; then echo "    removing the incomplete one-piece output of an earlier attempt"; rm -rf "rmats_$TAG" "rmats_${TAG}_tmp"; fi
  post_one; r=$?
  [ $r -eq 2 ] && { PENDING=1; continue; }
  [ $r -eq 0 ] || die "post failed for $TAG"
  date > "rmats_$TAG/SPLIT_DONE"
  echo "    ALL CHECKS PASSED for $TAG (split mode)"
done

echo
if [ $PENDING -eq 1 ]; then
  echo "NOT FINISHED: pieces were postponed for lack of session time. Open a new session and run the same command again."
else
  echo "ALL DONE ($TASKS)   $(date)   Next: TEST=1 bash 199_small_cohorts_phase2.sbatch"
fi
