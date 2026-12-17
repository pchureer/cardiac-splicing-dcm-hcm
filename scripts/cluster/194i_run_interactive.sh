#!/usr/bin/env bash
# 194i_run_interactive.sh
# Runs the tasks of 194_small_cohorts_rmats.sbatch one after another OUTSIDE the queue, for when the
# queue is blocked. Same script, same rMATS call; only the launch differs. Thread count does not change
# rMATS results.
#
#   cd /data/project/chureeratp/RNA/HEART && mamba activate rnaseq_tools
#   scancel <the queued 194 job ids>                 # so a queued copy cannot start on the same output
#   nohup bash 194i_run_interactive.sh > smallcoh_all.log 2>&1 &
#   tail -f smallcoh_all.log                         # Ctrl-C stops the tail, not the job
#
# Order: task 5 first (nine 700 MB BAMs, minutes) as the test; the chain stops at the first failure.
#   TASKS="5"  bash 194i_run_interactive.sh          # test only
#   THREADS=6 TASKS="1 2 3 4" nohup bash 194i_run_interactive.sh > smallcoh_all.log 2>&1 &

ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
THREADS="${THREADS:-4}"
TASKS="${TASKS:-5 1 2 3 4}"
cd "$ROOT" || { echo "!! cannot cd to $ROOT"; exit 1; }
command -v rmats.py >/dev/null 2>&1 || { echo "!! rmats.py not on PATH - activate rnaseq_tools first"; exit 1; }
echo "host $(hostname)   threads $THREADS   tasks: $TASKS   $(date)"
for t in $TASKS; do
  log="smallcoh_task${t}.log"
  echo "=== task $t  start $(date)   log: $log"
  SLURM_ARRAY_TASK_ID=$t SLURM_CPUS_PER_TASK=$THREADS nice -n 10 bash 194_small_cohorts_rmats.sbatch > "$log" 2>&1
  rc=$?
  grep -E '^(START|END)|rows +[0-9]|ALL CHECKS PASSED|CHECK FAIL|^!!' "$log" | cut -c1-160
  if [ $rc -ne 0 ] || ! grep -q 'ALL CHECKS PASSED' "$log"; then
    echo "=== task $t FAILED (exit $rc) - stopping here; later tasks were not started. See $log"
    exit 1
  fi
  echo "=== task $t  done  $(date)"
done
echo "ALL TASKS DONE ($TASKS)   $(date)"
