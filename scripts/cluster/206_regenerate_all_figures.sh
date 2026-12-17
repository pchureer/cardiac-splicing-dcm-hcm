#!/usr/bin/env bash
# 206_regenerate_all_figures.sh -- regenerate every figure in one run, exactly as the verification spec defines it.
#
# For each figure it takes BOTH the command (column 4) and the settings (column 5) from that figure's row of
# verify_spec.tsv. Nothing is typed by hand, so the 125 bp settings of Figure 5 cannot be lost. Only figures are
# rebuilt: no table is touched (the three LVEF tables in particular are left alone).
#
#   cd /data/project/chureeratp/RNA/HEART
#   ONLY=F4 bash 206_regenerate_all_figures.sh              # test one figure first
#   bash 206_regenerate_all_figures.sh 2>&1 | tee figures_regenerate.log   # all seven
#   ONLY="F1 F5" bash 206_regenerate_all_figures.sh         # any subset: F1 F2 F3 F4 F5 F6 S2
#
# Safety: the current files are copied to figures_backup_<time>/ first. A figure is kept only if its command ends
# without error, its files were really rewritten, and the lines that identify the 125 bp result are in its output.
# Otherwise the previous files are put back and the figure is reported as FAILED.
# Supplementary Figure 1 (kinship) is not in verify_spec.tsv and is not rebuilt here.

ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
SPEC="${SPEC:-verify_spec.tsv}"
export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
die() { echo "!! $*"; exit 1; }
cd "$ROOT" || die "cannot cd to $ROOT"
[ -s "$SPEC" ] || die "missing $SPEC"
python3 -c "import matplotlib, pandas" 2>/dev/null || die "matplotlib/pandas not importable - wrong environment"

declare -A FILE EXPECT
FILE[F1]=F1_design_rl125.png;      FILE[F2]=F2_discovery_rl125.png;  FILE[F3]=F3_etiology_rl125.png
FILE[F4]=F4_replication_rl125.png; FILE[F5]=f5_rl125.png;            FILE[F6]=F6_enrichment_rl125.png
FILE[S2]=SuppFig2_matched_panel_rl125.png
# lines that must appear in the console output (extended regex; several are separated by |||)
EXPECT[F2]='heatmap: 25 events x 332 samples'
EXPECT[F3]='contrast returns 813|||etiology contrast returns 0'
EXPECT[F4]='pooled \(LBNL excluded\): 1,376/1,800 = 76\.4%'
EXPECT[F5]='^signature_rbp_margins_rl125\.tsv:|||^rbm20_margin_resolve_rl125\.tsv:|||SE +-0\.051 \(-0\.159, \+0\.047\)|||MXE +-0\.019 \(-0\.108, \+0\.072\)|||SE \(641 events\), 39 for MXE \(1,399\)|||SE +PTBP1 +\+0\.062 \(-0\.025, \+0\.122\)|||G3 PASS'
EXPECT[S2]='A = 0\.6896 +B = 0\.9680 +product = 0\.668'
ORDER="F1 F2 F3 F4 F5 F6 S2"
ONLY="${ONLY:-$ORDER}"

TS=$(date +%Y%m%d_%H%M%S); BK="figures_backup_$TS"; mkdir -p "$BK/logs" || die "cannot create $BK"
echo "backup of the current files: $ROOT/$BK"
declare -A STATUS
for k in $ORDER; do
  case " $ONLY " in *" $k "*) ;; *) continue ;; esac
  base="${FILE[$k]}"
  NROW=$(awk -F'\t' -v b="$base" '{n=split($1,a,"/"); if(a[n]==b) c++} END{print c+0}' "$SPEC")
  if [ "$NROW" != "1" ]; then STATUS[$k]="SKIPPED (found $NROW rows for $base in $SPEC)"; echo "== $k: ${STATUS[$k]}"; continue; fi
  CMD=$(awk  -F'\t' -v b="$base" '{n=split($1,a,"/"); if(a[n]==b) print $4}' "$SPEC")
  ENVS=$(awk -F'\t' -v b="$base" '{n=split($1,a,"/"); if(a[n]==b) print $5}' "$SPEC")
  OUTS=$(awk -F'\t' -v b="$base" '{n=split($1,a,"/"); if(a[n]==b) print $7}' "$SPEC")
  PNG=$(awk  -F'\t' -v b="$base" '{n=split($1,a,"/"); if(a[n]==b) print $1}' "$SPEC")
  [ -n "$CMD" ] || { STATUS[$k]="SKIPPED (no command in the spec row)"; continue; }
  echo; echo "== $k  $base"
  echo "   command : $CMD"
  echo "   settings: ${ENVS:-(none)}"
  IFS=',' read -ra OUTARR <<< "$OUTS"
  for f in "${OUTARR[@]}"; do [ -e "$f" ] && cp -p "$f" "$BK/$(basename "$f")"; done
  MD5_BEFORE=$( [ -e "$PNG" ] && md5sum "$PNG" | cut -d' ' -f1 )
  MARK="$BK/.mark_$k"; touch "$MARK"; sleep 1
  LOG="$BK/logs/$k.log"
  (
    if [ -n "$ENVS" ]; then
      IFS=';' read -ra KV <<< "$ENVS"
      for kv in "${KV[@]}"; do case "$kv" in [A-Za-z_]*=*) export "$kv" ;; *) echo "bad setting '$kv'"; exit 97 ;; esac; done
    fi
    bash -c "$CMD"
  ) > "$LOG" 2>&1
  RC=$?
  ok=1; why=""
  [ $RC -eq 0 ] || { ok=0; why="exit status $RC"; }
  for f in "${OUTARR[@]}"; do
    if [ ! -s "$f" ] || [ ! "$f" -nt "$MARK" ]; then ok=0; why="$why; $(basename "$f") was not rewritten"; fi
  done
  if [ -n "${EXPECT[$k]:-}" ]; then
    pats="${EXPECT[$k]}"
    while [ -n "$pats" ]; do
      p="${pats%%|||*}"; [ "$pats" = "$p" ] && pats="" || pats="${pats#*|||}"
      grep -Eq -- "$p" "$LOG" || { ok=0; why="$why; expected line not in the output: $p"; }
    done
    checked="output checked"
  else
    checked="no content check exists for this figure (exit status and files only)"
  fi
  if [ $ok -eq 1 ]; then
    MD5_AFTER=$(md5sum "$PNG" | cut -d' ' -f1)
    [ "$MD5_BEFORE" = "$MD5_AFTER" ] && same="picture identical to the one that was on disk" || same="picture CHANGED from the one that was on disk"
    STATUS[$k]="OK      $same; $checked"
  else
    for f in "${OUTARR[@]}"; do b="$BK/$(basename "$f")"; [ -e "$b" ] && cp -p "$b" "$f"; done
    STATUS[$k]="FAILED  previous files put back (${why#; })"
    echo "   last lines of the output:"; tail -6 "$LOG" | sed 's/^/     | /'
  fi
  echo "   ${STATUS[$k]}"
done

echo; echo "================================ SUMMARY ================================"
nfail=0
for k in $ORDER; do
  [ -n "${STATUS[$k]:-}" ] || continue
  printf '  %-3s %-34s %s\n' "$k" "${FILE[$k]}" "${STATUS[$k]}"
  case "${STATUS[$k]}" in OK*) ;; *) nfail=$((nfail+1)) ;; esac
done
echo "full console output of each figure: $ROOT/$BK/logs/"
[ $nfail -eq 0 ] && echo "ALL REQUESTED FIGURES REGENERATED." || echo "*** $nfail figure(s) not regenerated - paste this summary."
