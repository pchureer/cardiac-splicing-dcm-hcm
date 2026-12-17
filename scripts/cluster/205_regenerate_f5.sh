#!/usr/bin/env bash
# 205_regenerate_f5.sh -- regenerate Figure 5 (125 bp) with exactly the settings the verification spec holds.
#
# 90_build_f5.py takes its 125 bp inputs from nine F5_* environment variables. Without them it silently falls back
# to the 50 bp tables and its own gates still pass. This script reads the variables from the Figure 5 row of
# verify_spec.tsv (nothing is typed by hand), builds the figure under a TEST name, and copies it to
# legend_check/f5_rl125.png/.pdf ONLY if the console output proves it is the 125 bp figure.
#
#   cd /data/project/chureeratp/RNA/HEART
#   bash 205_regenerate_f5.sh 2>&1 | tee f5_regenerate.log
ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
SPEC="${SPEC:-verify_spec.tsv}"
export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
die() { echo "!! $*"; exit 1; }
cd "$ROOT" || die "cannot cd to $ROOT"
[ -s "$SPEC" ] || die "missing $SPEC"; [ -s 90_build_f5.py ] || die "missing 90_build_f5.py"

ENVSTR=$(awk -F'\t' '$1 ~ /legend_check\/f5_rl125\.png$/ {print $5}' "$SPEC")
NROW=$(awk -F'\t' '$1 ~ /legend_check\/f5_rl125\.png$/' "$SPEC" | wc -l)
[ "$NROW" = "1" ] || die "expected exactly one Figure 5 row in $SPEC, found $NROW"
[ -n "$ENVSTR" ] || die "the Figure 5 row has an empty settings column"
echo "settings read from $SPEC:"
IFS=';' read -ra KV <<< "$ENVSTR"
for kv in "${KV[@]}"; do
  case "$kv" in F5_*=*) export "$kv"; echo "    $kv" ;; *) die "unexpected setting '$kv'" ;; esac
done
[ "${#KV[@]}" -ge 9 ] || die "expected nine F5_* settings, found ${#KV[@]}"

OUT=$(mktemp)
python3 90_build_f5.py --out legend_check/f5_TEST --model 'DCM/cell' --matching '3-D match (+|disease beta|)' \
        --expr-model composition --b1 dcm_bams.txt --b2 nf_bams.txt > "$OUT" 2>&1
RC=$?
cat "$OUT"
echo
echo "=============================== ACCEPTANCE CHECK ==============================="
ok=1
chk() { if grep -Eq -- "$2" "$OUT"; then echo "  ok      $1"; else echo "  MISSING $1"; ok=0; fi; }
[ $RC -eq 0 ] && echo "  ok      the script ended without error" || { echo "  FAILED  exit status $RC"; ok=0; }
chk "reads signature_rbp_margins_rl125.tsv"                 '^signature_rbp_margins_rl125\.tsv:'
chk "reads rbm20_margin_resolve_rl125.tsv"                  '^rbm20_margin_resolve_rl125\.tsv:'
chk "forward test, skipped exons: -0.051 (-0.159, +0.047)"  'SE +-0\.051 \(-0\.159, \+0\.047\)'
chk "forward test, mutually exclusive: -0.019 (-0.108, +0.072)" 'MXE +-0\.019 \(-0\.108, \+0\.072\)'
chk "panel B: 641 and 1,399 target events"                  'SE \(641 events\), 39 for MXE \(1,399\)'
chk "largest margin is PTBP1 +0.062 in skipped exons"       'SE +PTBP1 +\+0\.062 \(-0\.025, \+0\.122\)'
chk "G3 PASS"                                               'G3 PASS'
if grep -Eq 'signature_rbp_margins\.tsv:|rbm20_margin_resolve\.tsv:' "$OUT"; then echo "  WRONG   a 50 bp table was read"; ok=0; fi
if [ $ok -eq 1 ] && [ -s legend_check/f5_TEST.png ] && [ -s legend_check/f5_TEST.pdf ]; then
  cp -p legend_check/f5_TEST.png legend_check/f5_rl125.png && cp -p legend_check/f5_TEST.pdf legend_check/f5_rl125.pdf \
    && echo "ACCEPTED: this is the 125 bp figure. Copied to legend_check/f5_rl125.png and .pdf"
else
  echo "REJECTED: nothing was copied; legend_check/f5_rl125.* is unchanged. Paste this output."
fi
rm -f "$OUT"
