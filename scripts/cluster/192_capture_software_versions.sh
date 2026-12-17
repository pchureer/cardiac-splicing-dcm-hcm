#!/usr/bin/env bash
# 192_capture_software_versions.sh
# Read-only. Captures the software versions behind the Methods "Software" paragraph,
# from three sources: (1) the conda environment, (2) the binaries on PATH,
# (3) what the run-time outputs themselves record (STAR logs, BAM @PG lines, VCF headers).
# Where (2) and (3) disagree, (3) is what the paper must report.
#
# Usage (login node is fine; nothing is written except the report in the current directory):
#     bash 192_capture_software_versions.sh                 # quick: one example file per type
#     FULL=1 bash 192_capture_software_versions.sh          # also tallies STAR versions over every Log.out
#     ROOT=/some/other/path ENVNAME=rnaseq_tools bash 192_capture_software_versions.sh
#
# Then paste back the file it names on its last line.
# No genotype is read: VCFs are opened for their ## header lines only.

ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
ENVNAME="${ENVNAME:-rnaseq_tools}"
FULL="${FULL:-0}"
DEPTH="${DEPTH:-7}"
OUT="$PWD/software_versions_$(date +%Y%m%d_%H%M%S).txt"

# no `set -e`: every section must run even if one tool is missing
exec > >(tee "$OUT") 2>&1

sec() { printf '\n==================== %s ====================\n' "$1"; }
have() { command -v "$1" >/dev/null 2>&1; }
first() { timeout 180 find "$ROOT" -maxdepth "$DEPTH" "$@" -print -quit 2>/dev/null; }

sec "0. context"
date
echo "host: $(hostname)"
echo "ROOT=$ROOT"
[ -d "$ROOT" ] || echo "!! ROOT does not exist on this machine - set ROOT=... and re-run"
echo "ENVNAME=$ENVNAME   FULL=$FULL   DEPTH=$DEPTH"

sec "1. conda / mamba environment"
if have mamba; then CM=mamba; elif have conda; then CM=conda; else CM=""; fi
echo "manager: ${CM:-NONE FOUND}"
echo "active env: ${CONDA_DEFAULT_ENV:-<none active>}"
if [ -n "$CM" ]; then
  $CM env list 2>/dev/null | grep -v '^#' | sed '/^$/d'
  echo "--- packages of interest in env '$ENVNAME' (name / version / build / channel)"
  $CM list -n "$ENVNAME" 2>/dev/null | grep -i -E \
    '^(python|pandas|numpy|scipy|matplotlib|matplotlib-base|statsmodels|scikit-learn|seaborn|trimmomatic|star|samtools|htslib|bcftools|gatk4?|rmats|rmats-turbo|openjdk|gprofiler-official|requests|pysam|plink2?|king) ' \
    || echo "!! could not list env '$ENVNAME' (wrong name? see env list above)"
  echo "--- the same tools in any OTHER env (GATK and rMATS often live in their own)"
  for e in $($CM env list 2>/dev/null | grep -v '^#' | awk 'NF{print $1}'); do
    [ "$e" = "$ENVNAME" ] && continue
    hit=$($CM list -n "$e" 2>/dev/null | grep -i -E '^(trimmomatic|star|samtools|bcftools|gatk4?|rmats|rmats-turbo) ')
    [ -n "$hit" ] && { echo "[env $e]"; echo "$hit"; }
  done
fi

sec "2. binaries on PATH (run this with the env activated)"
for t in python trimmomatic STAR samtools bcftools gatk rmats.py java; do
  printf '%-12s -> %s\n' "$t" "$(command -v "$t" 2>/dev/null || echo 'NOT ON PATH')"
done
echo "--- versions"
have python      && python --version
have trimmomatic && { printf 'trimmomatic '; trimmomatic -version 2>&1 | tail -1; }
have STAR        && { printf 'STAR '; STAR --version 2>&1 | head -1; }
have samtools    && samtools --version 2>&1 | head -2
have bcftools    && bcftools --version 2>&1 | head -2
have gatk        && gatk --version 2>&1 | grep -i -E 'genome analysis toolkit|htsjdk|picard'
have rmats.py    && { printf 'rMATS '; rmats.py --version 2>&1 | tail -1; }
have java        && java -version 2>&1 | grep -i -m1 'version'

sec "3. python packages (as imported, not as listed)"
if have python; then
python - <<'PY'
import importlib, sys
print("python", sys.version.split()[0], "|", sys.executable)
for m in ("pandas", "numpy", "scipy", "matplotlib", "statsmodels", "sklearn", "seaborn", "pysam", "gprofiler"):
    try:
        mod = importlib.import_module(m)
        print(f"{m:12s} {getattr(mod, '__version__', '?')}")
    except Exception as e:
        print(f"{m:12s} NOT INSTALLED ({type(e).__name__})")
PY
fi
echo "--- do any project scripts import statsmodels / sklearn? (expected: none)"
timeout 180 grep -rlE --include='*.py' '^\s*(import|from)\s+(statsmodels|sklearn)' "$ROOT" 2>/dev/null | head -20
echo "(end of list)"

sec "4. versions recorded by the runs themselves"
echo "--- STAR: one Log.out"
L=$(first -name 'Log.out')
if [ -n "$L" ]; then
  echo "file: $L"
  grep -m1 -i -E 'versionGenome|STAR version|^STAR' "$L"
  grep -m1 -E 'sjdbGTFfile' "$L"
else echo "!! no Log.out found within depth $DEPTH"; fi
if [ "$FULL" = "1" ]; then
  echo "--- STAR: tally over every Log.out under ROOT (may take a few minutes)"
  timeout 900 find "$ROOT" -name 'Log.out' 2>/dev/null \
    | xargs -r grep -h -m1 -o -E 'STAR version=[^ ]+' 2>/dev/null | sort | uniq -c
fi

echo "--- BAM header @PG lines: one STAR BAM (program / version only)"
B=$(first -name '*Aligned.sortedByCoord.out.bam')
[ -z "$B" ] && B=$(first -name '*.bam')
if [ -n "$B" ] && have samtools; then
  echo "file: $B"
  samtools view -H "$B" 2>/dev/null | grep '^@PG' \
    | awk -F'\t' '{o=""; for(i=1;i<=NF;i++) if($i ~ /^(ID|PN|VN):/) o=o" "$i; print o}' | sort | uniq -c
else echo "!! no BAM found (or samtools missing)"; fi

echo "--- recalibrated BAM (GATK path), if one exists"
R=$(first \( -name '*recal*.bam' -o -name '*bqsr*.bam' \))
if [ -n "$R" ] && have samtools; then
  echo "file: $R"
  samtools view -H "$R" 2>/dev/null | grep '^@PG' \
    | awk -F'\t' '{o=""; for(i=1;i<=NF;i++) if($i ~ /^(ID|PN|VN):/) o=o" "$i; print o}' | sort | uniq -c
else echo "(none found within depth $DEPTH)"; fi

echo "--- VCF header only (## lines; no genotype is read)"
for pat in '*panel*.vcf.gz' '*.vcf.gz' '*.bcf'; do
  V=$(first -name "$pat"); [ -n "$V" ] && break
done
if [ -n "$V" ] && have bcftools; then
  echo "file: $V"
  bcftools view -h "$V" 2>/dev/null | grep -E '^##(bcftools[A-Za-z_]*Version|source|GATKCommandLine=<ID=[A-Za-z]+)' | cut -c1-160
else echo "!! no VCF/BCF found (or bcftools missing)"; fi

echo "--- rMATS: version strings in run logs / scripts"
timeout 180 grep -rhoE --include='*.log' --include='*.out' --include='*.err' --include='*.sh' --include='*.sbatch' \
  -i 'rmats[-_ ]?(turbo)?[ _v-]*4\.[0-9]+\.[0-9]+' "$ROOT" 2>/dev/null | sort | uniq -c | head -10
echo "--- Trimmomatic: jar / version strings in scripts and logs"
timeout 180 grep -rhoE --include='*.log' --include='*.out' --include='*.err' --include='*.sh' --include='*.sbatch' \
  -i 'trimmomatic[-_ ]?[0-9]+\.[0-9]+(\.jar)?' "$ROOT" 2>/dev/null | sort | uniq -c | head -10
echo "--- GATK: version line in run logs"
timeout 180 grep -rhoE --include='*.log' --include='*.out' --include='*.err' \
  'The Genome Analysis Toolkit \(GATK\) v[0-9.]+' "$ROOT" 2>/dev/null | sort | uniq -c | head -10

sec "5. --readLength actually passed to rMATS"
timeout 180 grep -rhoE --include='*.sh' --include='*.sbatch' -- '--readLength[ =]+[0-9]+' "$ROOT" 2>/dev/null | sort | uniq -c
echo "--- which script sets which value"
timeout 180 grep -rlE --include='*.sh' --include='*.sbatch' -- '--readLength' "$ROOT" 2>/dev/null | while read -r f; do
  printf '%s : %s\n' "$f" "$(grep -oE -- '--readLength[ =]+[0-9$A-Za-z_{}]+' "$f" | sort -u | tr '\n' ' ')"
done | head -40

sec "6. g:Profiler release recorded with the enrichment output"
timeout 180 grep -rhoE --include='*.tsv' --include='*.txt' --include='*.json' --include='*.md' --include='*.log' --include='*.py' \
  'e[0-9]{3}_eg[0-9]+_p[0-9]+_[0-9a-f]{6,}' "$ROOT" 2>/dev/null | sort | uniq -c
timeout 180 grep -rlE --include='*.tsv' --include='*.txt' --include='*.json' --include='*.md' --include='*.log' \
  'e[0-9]{3}_eg[0-9]+_p[0-9]+_[0-9a-f]{6,}' "$ROOT" 2>/dev/null | head -10

sec "7. stale label in Table S8(a) source"
timeout 180 grep -rl --include='*.tsv' --include='*.py' 'colorado_mxe_reverse_replication_slope_0.061' "$ROOT" 2>/dev/null | head -10
echo "(end of list)"

sec "8. Amsterdam (PRJNA533243) and Naples (PRJNA291619): which runs are on disk"
echo "Table S9a implies 3 Amsterdam and 2 Naples samples entered the 670-sample screen; the BioProjects hold 9 and 8."
for id in SRR9002792 SRR9002793 SRR9002794 SRR9002795 SRR9002796 SRR9002797 SRR9002798 SRR9002799 SRR9002800 \
          SRR2138381 SRR2138382 SRR2138383 SRR2138384 SRR2138385 SRR2138386 SRR2138387 SRR2138388; do
  d=$(first -name "${id}*")
  if [ -n "$d" ]; then
    bam=$(timeout 60 find "$d" "$(dirname "$d")" -maxdepth 3 -name '*.bam' -path "*${id}*" -print -quit 2>/dev/null)
    printf '%s  present: %s   bam: %s\n' "$id" "$d" "${bam:-none}"
  else
    printf '%s  not found within depth %s\n' "$id" "$DEPTH"
  fi
done
echo "--- sample lists / genotype sample sheets that name these projects (file names only)"
timeout 180 grep -rlE --include='*.tsv' --include='*.txt' --include='*.csv' 'SRR90027|SRR21383|Amsterdam|Naples' "$ROOT" 2>/dev/null | head -20

sec "done"
echo "report written to: $OUT"
