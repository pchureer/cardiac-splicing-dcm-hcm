#!/usr/bin/env bash
# 193_provenance_and_small_cohort_inventory.sh
# Read-only follow-up to 192. Two questions:
#   A. Which versions of samtools / Trimmomatic / bcftools / KING did the runs actually use?
#      (192 showed the BAMs were written by STAR 2.5.2b and GATK 4.5.0.0 although the env now
#       holds STAR 2.7.11b and GATK 4.6.2.0, so the env is not the record. samtools "1.6" was
#       found nowhere; Trimmomatic is 0.40 in rnaseq_tools but 0.39 in base, where STAR 2.5.2b lives.)
#   B. Which Amsterdam (PRJNA533243) and Naples (PRJNA291619) runs entered the identity screen,
#      and what are their layout and read length?
#
# Test first, then scale:
#     bash 193_provenance_and_small_cohort_inventory.sh            # TEST: headers of 5 BAMs only
#     ALL=1 bash 193_provenance_and_small_cohort_inventory.sh      # every sample BAM (headers only, ~minutes)
# Paste back the file named on the last line.
# No genotype is read: VCF/BCF files are opened for ## header lines only; BAMs for @PG lines
# and for the lengths/flags of their first reads.

ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
ENVNAME="${ENVNAME:-rnaseq_tools}"
ALL="${ALL:-0}"
NTEST="${NTEST:-5}"
OUT="$PWD/provenance_inventory_$(date +%Y%m%d_%H%M%S).txt"
exec > >(tee "$OUT") 2>&1

sec() { printf '\n==================== %s ====================\n' "$1"; }
have() { command -v "$1" >/dev/null 2>&1; }
# --no-PG: without it samtools adds its OWN @PG line to what it prints, which is the reader, not the writer
pg() { samtools view -H --no-PG "$1" 2>/dev/null | grep '^@PG' \
       | awk -F'\t' '{id="";vn="";pn=""; for(i=1;i<=NF;i++){ if($i~/^PN:/)pn=substr($i,4); if($i~/^VN:/)vn=substr($i,4); if($i~/^ID:/)id=substr($i,4)}; if(pn=="")pn=id; sub(/^Version:/,"",vn); print pn"="vn}' | sort -u; }

sec "0. context"
date; echo "host: $(hostname)"; echo "ROOT=$ROOT  ALL=$ALL  NTEST=$NTEST"
have samtools || echo "!! samtools not on PATH - activate $ENVNAME first"

# ------------------------------------------------------------------ A1
sec "A1. program versions written into the STAR BAM headers (@PG)"
LIST=$(mktemp)
timeout 600 find "$ROOT" -maxdepth 2 -name '*Aligned.sortedByCoord.out.bam' 2>/dev/null | sort > "$LIST"
NB=$(wc -l < "$LIST")
echo "STAR BAMs found (one level below ROOT): $NB"
if [ "$ALL" != "1" ]; then echo "TEST MODE: first $NTEST only - re-run with ALL=1 once this looks right"; head -n "$NTEST" "$LIST" > "$LIST.use"; else cp "$LIST" "$LIST.use"; fi
TALLY=$(mktemp)
while read -r b; do
  s=$(basename "$(dirname "$b")")
  pg "$b" | while read -r kv; do printf '%s\t%s\n' "$kv" "$s"; done
done < "$LIST.use" > "$TALLY"
echo "--- tally: n_samples  program=version"
cut -f1 "$TALLY" | sort | uniq -c | sort -k1,1nr
echo "--- for any program with more than one version: up to 8 samples per version"
cut -f1 "$TALLY" | sort -u | cut -d= -f1 | sort | uniq -d | while read -r prog; do
  grep -P "^${prog}=" "$TALLY" | cut -f1 | sort -u | while read -r kv; do
    printf '%s : %s\n' "$kv" "$(grep -F -- "$kv	" "$TALLY" | cut -f2 | head -8 | tr '\n' ' ')"
  done
done

sec "A2. the same for the recalibrated (GATK-path) BAMs"
timeout 600 find "$ROOT" -maxdepth 2 -name '*bqsr.bam' 2>/dev/null | sort > "$LIST.bq"
echo "bqsr BAMs found: $(wc -l < "$LIST.bq")"
if [ "$ALL" != "1" ]; then head -n "$NTEST" "$LIST.bq" > "$LIST.bq.use"; else cp "$LIST.bq" "$LIST.bq.use"; fi
while read -r b; do pg "$b"; done < "$LIST.bq.use" | sort | uniq -c | sort -k1,1nr

sec "A3. STAR version from the run logs (*Log.out)"
timeout 600 find "$ROOT" -maxdepth 2 -name '*Log.out' 2>/dev/null > "$LIST.log"
echo "Log.out files: $(wc -l < "$LIST.log")"
if [ "$ALL" != "1" ]; then head -n "$NTEST" "$LIST.log"; else cat "$LIST.log"; fi \
  | xargs -r grep -h -m1 -o -E 'STAR version=[^ ]+|versionGenome[ =]+[^ ]+' 2>/dev/null | sort | uniq -c

sec "A4. when were the alignments made, and when was each tool installed?"
echo "--- STAR BAM modification month (n files)"
xargs -r -a "$LIST" stat -c '%y' 2>/dev/null | cut -c1-7 | sort | uniq -c
echo "--- package install dates (conda-meta json mtime) in $ENVNAME and base"
for pfx in "$(dirname "$(dirname "$(command -v python)")")" "${CONDA_PREFIX_1:-}" /data/apps/anaconda3/envs/mamba; do
  [ -d "$pfx/conda-meta" ] || continue
  echo "[$pfx]"
  ls -l --time-style=long-iso "$pfx"/conda-meta/ 2>/dev/null \
    | grep -E ' (trimmomatic|samtools|htslib|bcftools|star|gatk4|rmats|king|plink2)-[0-9]' | awk '{print $6, $7, $8}'
done | awk '!seen[$0]++'
echo "--- revision history of $ENVNAME for these tools"
if have mamba || have conda; then
  CM=$(have mamba && echo mamba || echo conda)
  $CM list -n "$ENVNAME" --revisions 2>/dev/null \
    | grep -E '^[0-9]{4}-[0-9]{2}-[0-9]{2}|[+-](trimmomatic|samtools|htslib|bcftools|star|gatk4|rmats|king|plink2)-' | tail -60
fi

sec "A5. Trimmomatic: how was it called?"
for d in "$ROOT" "$(dirname "$ROOT")"; do
  timeout 120 grep -l -i -E 'trimmomatic' "$d"/*.sh "$d"/*.sbatch "$d"/*.slurm "$d"/*/*.sh "$d"/*/*.sbatch 2>/dev/null
done | grep -v -E '/19[23]_' | sort -u | head -12 | while read -r f; do
  echo "### $f   (modified $(stat -c '%y' "$f" | cut -c1-10))"
  grep -n -i -E 'trimmomatic|conda activate|mamba activate|source activate|module load|export PATH' "$f" | cut -c1-200 | head -12
done
echo "--- system / module copies"
ls -1 /usr/bin/samtools /usr/local/bin/samtools 2>/dev/null
[ -x /usr/bin/samtools ] && /usr/bin/samtools --version 2>/dev/null | head -1
type module >/dev/null 2>&1 && module -t avail 2>&1 | grep -i -E 'samtools|trimmomatic|gatk|star' | head -20

sec "A6. where did 'samtools 1.6' in the Methods record come from?"
timeout 120 grep -n -H -E 'samtools[^0-9]{0,25}1\.6([^0-9]|$)' "$ROOT"/*.sh "$ROOT"/*.txt "$ROOT"/*.md "$ROOT"/*.log "$ROOT"/*.out 2>/dev/null | cut -c1-220 | head -10
echo "(end of list)"

sec "A7. bcftools version in the identity-screen genotype files (header lines only)"
timeout 300 find "$ROOT" -maxdepth 3 \( -ipath '*geno*' -o -ipath '*kin*' -o -ipath '*ident*' -o -ipath '*panel*' \) \
     \( -name '*.vcf.gz' -o -name '*.bcf' \) 2>/dev/null | grep -v -E '/(SAMEA|SRR|ERR)[0-9]+/' | head -3 > "$LIST.vcf"
[ -s "$LIST.vcf" ] || timeout 300 find "$ROOT" -maxdepth 2 -name '*panel*.vcf.gz' 2>/dev/null | head -2 > "$LIST.vcf"
while read -r v; do
  echo "file: $v"
  bcftools view -h "$v" 2>/dev/null | grep -o -E '^##bcftools_[A-Za-z]+Version=[^ ]+|^##bcftoolsVersion=[^ ]+|^##source=[^ ]+' | sort | uniq -c
done < "$LIST.vcf"
[ -s "$LIST.vcf" ] || echo "!! no genotype VCF/BCF located - tell me the directory of the screen's merged calls"

sec "A8. which program computed KING-robust kinship?"
timeout 120 grep -n -H -i -E '(^|[^a-z_])(king|plink2?)([^a-z_]|$).*(--kinship|--make-king|--related|--ibs|-b )|--make-king|king_robust|KING-robust' \
  "$ROOT"/*.sh "$ROOT"/*.sbatch "$ROOT"/*.py 2>/dev/null | grep -v -E '/19[23]_' | cut -c1-220 | head -15
echo "(end of list)"

# ------------------------------------------------------------------ B
sec "B1. small text files that name the Amsterdam / Naples runs (count of the 17 run IDs in each)"
IDS='SRR9002792|SRR9002793|SRR9002794|SRR9002795|SRR9002796|SRR9002797|SRR9002798|SRR9002799|SRR9002800|SRR2138381|SRR2138382|SRR2138383|SRR2138384|SRR2138385|SRR2138386|SRR2138387|SRR2138388'
timeout 300 find "$ROOT" -maxdepth 3 -type f -size -20M \
   \( -name '*.tsv' -o -name '*.txt' -o -name '*.csv' -o -name '*.list' -o -name '*.psam' -o -name '*.fam' -o -name '*.samples' -o -name '*.tab' \) 2>/dev/null \
  | grep -v -E '/(SAMEA|SRR|ERR)[0-9]+/|provenance_inventory_|software_versions_' \
  | while read -r f; do
      n=$(grep -o -E "$IDS" "$f" 2>/dev/null | sort -u | wc -l)
      [ "$n" -gt 0 ] && printf '%2d of 17   %s\n' "$n" "$f"
    done | sort -k1,1n | head -40
echo "--- rows of the pair-census table (S9a) for these two cohorts"
timeout 60 find "$ROOT" -maxdepth 3 -name 'S9a*.tsv' 2>/dev/null | head -2 | while read -r f; do
  echo "file: $f"; head -1 "$f"; grep -E 'Amsterdam|Naples' "$f"
done

sec "B2. per-run inventory"
printf '%-11s %-10s %-8s %-5s %-5s %-6s %-7s %s\n' run cohort group STAR bqsr panel layout 'modal_read_length (n of first 20000)'
inv() {
  id=$1; coh=$2; grp=$3; d="$ROOT/$id"
  sb=$(ls "$d"/*Aligned.sortedByCoord.out.bam 2>/dev/null | head -1)
  bq=$(ls "$d"/*bqsr.bam 2>/dev/null | head -1)
  pv=$(ls "$d"/*panel*.vcf.gz 2>/dev/null | head -1)
  lay="-"; rl="-"
  if [ -n "$sb" ] && have samtools; then
    lay=$(samtools view "$sb" 2>/dev/null | head -2000 | awk '{if(int($2)%2==1)p++} END{print (p>0?"paired":"single")}')
    rl=$(samtools view -F 0x900 "$sb" 2>/dev/null | head -20000 | awk '{print length($10)}' | sort -n | uniq -c | sort -k1,1nr | head -1 | awk '{print $2" bp ("$1")"}')
  fi
  printf '%-11s %-10s %-8s %-5s %-5s %-6s %-7s %s\n' "$id" "$coh" "$grp" \
    "$([ -n "$sb" ] && echo yes || echo NO)" "$([ -n "$bq" ] && echo yes || echo NO)" "$([ -n "$pv" ] && echo yes || echo NO)" "$lay" "$rl"
}
# groups from the ENA metadata you pasted on 20 Nov
inv SRR9002792 Amsterdam DCM
inv SRR9002798 Amsterdam DCM
inv SRR9002799 Amsterdam DCM
inv SRR9002796 Amsterdam HCM
inv SRR9002797 Amsterdam HCM
inv SRR9002800 Amsterdam HCM
inv SRR9002793 Amsterdam control
inv SRR9002794 Amsterdam control
inv SRR9002795 Amsterdam control
inv SRR2138387 Naples DCM
inv SRR2138388 Naples DCM
inv SRR2138385 Naples RCM
inv SRR2138386 Naples RCM
inv SRR2138381 Naples control
inv SRR2138382 Naples control
inv SRR2138383 Naples control
inv SRR2138384 Naples control

rm -f "$LIST" "$LIST".* "$TALLY"
sec "done"
echo "report written to: $OUT"
