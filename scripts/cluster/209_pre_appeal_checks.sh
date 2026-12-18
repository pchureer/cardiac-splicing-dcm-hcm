#!/usr/bin/env bash
# 209_pre_appeal_checks.sh
# READ-ONLY. Four checks that back sentences in the manuscript and supplement. Nothing is written except the report
# in the current directory. No genotype file is opened.
#
#   cd /data/project/chureeratp/RNA/HEART
#   bash 209_pre_appeal_checks.sh
#   then paste the file it names on its last line
#
# 1. the adapter file: Supplement M1 says "md5 bc8695df12649aa8dc45b784a3e4bddc, 158 sequences, deposited with the code"
# 2. Table S13 (a, b) against what script 199 wrote
# 3. Table S13 (c): STAR mapping figures of the nine Amsterdam libraries
# 4. the eleven runs of the MAGNet and LBNL projects that were not used: what the archive says they are

ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
PKG="${PKG:-$ROOT/deposit_pkg}"
OUT="$PWD/pre_appeal_checks_$(date +%Y%m%d_%H%M%S).txt"
WANT_MD5=bc8695df12649aa8dc45b784a3e4bddc
exec > >(tee "$OUT") 2>&1
sec() { printf '\n==================== %s ====================\n' "$1"; }
cd "$ROOT" || { echo "cannot cd to $ROOT"; exit 1; }
date; hostname

sec "1. adapter file"
echo "--- is an adapter file in the deposit (git, tag v1.1)?"
if [ -d "$PKG/.git" ]; then
  n=$(cd "$PKG" && git ls-files | grep -i -c -E 'adapt|\.fa$|\.fasta$')
  echo "files in the deposit whose name contains 'adapt' or ends in .fa/.fasta: $n"
  (cd "$PKG" && git ls-files | grep -i -E 'adapt|\.fa$|\.fasta$' | head -10)
else
  echo "deposit tree $PKG not found"
fi
echo
echo "--- what the per-sample scripts name (one 2024 script, one 2026 script)"
S24=$(ls -1 /data/home/chureeratp/run/RNA/torunSTARhg38gencode46_*.sh 2>/dev/null | head -1)
S26=$(ls -1 /data/home/chureeratp/run/RNA/torunSTARhg38gencode49_*.sh 2>/dev/null | head -1)
for s in "$S24" "$S26"; do
  [ -n "$s" ] || { echo "(no per-sample script found for one of the two years)"; continue; }
  echo "script: $s   ($(date -r "$s" +%F))"
  grep -n -o -E 'ILLUMINACLIP:[^ ]+' "$s" | head -2
  grep -n -E '^[[:space:]]*cd ' "$s" | head -3
done
echo
echo "--- every file named like an adapter file (md5, number of sequences, size, date)"
found=0
while IFS= read -r f; do
  [ -f "$f" ] || continue
  found=$((found + 1))
  m=$(md5sum "$f" | cut -d' ' -f1)
  mark="different"; [ "$m" = "$WANT_MD5" ] && mark="= the md5 in Supplement M1"
  printf '%s  %4s sequences  %8s bytes  %s  %s   [%s]\n' "$m" "$(grep -c '^>' "$f")" "$(stat -c %s "$f")" "$(date -r "$f" +%F)" "$f" "$mark"
done < <( { find /data/home/chureeratp/run /data/home/chureeratp/fastq "$ROOT" -maxdepth 3 \( -iname 'adapters*.fa' -o -iname 'adapter*.fa' -o -iname 'adapters*.fasta' \) 2>/dev/null; } | sort -u | head -40)
echo "adapter-like files found: $found"
[ "$found" -eq 0 ] && echo "*** none found: this check examined nothing and is NOT a pass"

sec "2. Table S13 (a, b): what script 199 wrote"
for f in small_cohorts_concordance.tsv small_cohorts_REPORT.txt; do
  echo "--- $f   ($( [ -f "$f" ] && date -r "$f" '+%F %R' || echo MISSING ), $( [ -f "$f" ] && wc -l < "$f" || echo 0 ) lines)"
  [ -f "$f" ] && cat "$f"
  echo
done
echo "--- the same two files in the deposit are identical to these?"
for f in small_cohorts_concordance.tsv small_cohorts_REPORT.txt; do
  if [ -f "$PKG/tables/$f" ] && cmp -s "$f" "$PKG/tables/$f"; then echo "$f: identical"; else echo "$f: DIFFERENT or missing in the deposit"; fi
done

sec "3. Table S13 (c): STAR figures of the nine Amsterdam libraries"
printf '%-12s %16s %12s %12s   %s\n' run input_reads unique_pct multi_pct log
for r in SRR9002792 SRR9002798 SRR9002799 SRR9002796 SRR9002797 SRR9002800 SRR9002793 SRR9002794 SRR9002795; do
  L=$(ls -1 "$ROOT/$r"/*Log.final.out 2>/dev/null | head -1)
  if [ -z "$L" ]; then printf '%-12s %s\n' "$r" "no Log.final.out found"; continue; fi
  inp=$(grep 'Number of input reads' "$L" | awk -F'|' '{gsub(/[ \t]/,"",$2); print $2}')
  uni=$(grep 'Uniquely mapped reads %' "$L" | awk -F'|' '{gsub(/[ \t%]/,"",$2); print $2}')
  mul=$(grep '% of reads mapped to multiple loci' "$L" | awk -F'|' '{gsub(/[ \t%]/,"",$2); print $2}')
  printf '%-12s %16s %12s %12s   %s\n' "$r" "$inp" "$uni" "$mul" "$(basename "$L")"
done

sec "4. the eleven unused runs: what the archive says"
RUNS="SRR10676841 SRR10676842 SRR10676862 SRR10676986 SRR10677014 SRR10677031 SRR8575333 SRR8575334 SRR8575335 SRR8575336 SRR8575337"
for prj in PRJNA595151 PRJNA522417; do
  T=$(mktemp)
  url="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${prj}&result=read_run&fields=run_accession,sample_alias,sample_title,library_layout&format=tsv"
  if curl -s -S -m 120 -o "$T" "$url" && [ -s "$T" ] && head -1 "$T" | grep -q run_accession; then
    echo "--- $prj: $(( $(wc -l < "$T") - 1 )) runs in the archive"
    hit=0
    for r in $RUNS; do
      line=$(grep -m1 "^$r	" "$T" || grep -m1 -w "$r" "$T")
      [ -n "$line" ] && { echo "   $line" | cut -c1-220; hit=$((hit + 1)); }
    done
    echo "   of the eleven runs, found in this project: $hit"
  else
    echo "--- $prj: the archive could not be reached from this node (no answer in 120 s)"
  fi
  rm -f "$T"
done
echo
echo "--- the same runs in metadata files in the project directory (public run metadata only)"
n=0
for f in $(ls -1 *.tsv *.txt *.csv 2>/dev/null | grep -v -i -E 'geno|kinship|snv|carrier|ase|identity|gt\.txt|all_events|pre_appeal_checks' | head -400); do
  [ "$(stat -c %s "$f")" -lt 20000000 ] || continue
  if grep -q -w -e SRR10676841 -e SRR8575333 "$f" 2>/dev/null; then
    n=$((n + 1)); [ "$n" -le 4 ] || continue
    echo "file: $f"
    for r in $RUNS; do grep -m1 -w "$r" "$f" | cut -c1-200 | sed 's/^/   /'; done
  fi
done
echo "metadata files that mention these runs: $n (the first 4 are shown)"

echo
echo "report written to: $OUT"
