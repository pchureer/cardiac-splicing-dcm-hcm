#!/usr/bin/env bash
# 195_remaining_facts.sh
# Read-only, login node, seconds to a few minutes. Collects in ONE report everything still open
# after 192/193/194-check, so nothing has to be pasted piecemeal:
#   1. Trimmomatic: which version trimmed the reads (0.39 in base, 0.40 in rnaseq_tools)?
#   2. Aligned samples that never entered the identity screen (715 aligned, 670 screened).
#   3. Amsterdam: why three BAMs are 2-4x larger than their read counts explain.
#   4. Interfaces needed to write the screen extension and the phase-2 job.
#   5. Which GTF Fuwai's rMATS used.
#
#     bash 195_remaining_facts.sh        # then paste back the file named on the last line
#
# Prints sample names, labels, paths and counts only. It does not open geno/gt.txt,
# identity_metrics, concordance, ASE or SNV tables.

ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
OUT="$PWD/remaining_facts_$(date +%Y%m%d_%H%M%S).txt"
exec > >(tee "$OUT") 2>&1
sec() { printf '\n==================== %s ====================\n' "$1"; }
cd "$ROOT" || { echo "!! cannot cd to $ROOT"; exit 1; }
date; echo "host: $(hostname)   ROOT=$ROOT"

# ------------------------------------------------------------------ 1
sec "1a. Trimmomatic in the 2 Oct provenance reports"
for f in provenance_report2.txt provenance_report.txt; do
  [ -s "$f" ] || continue
  echo "### $f ($(stat -c '%y' "$f" | cut -c1-10))"
  grep -n -i -B2 -A10 'trimmomatic' "$f" | cut -c1-220 | head -70
  break
done

sec "1b. STAR command line and input FASTQ of the oldest and the newest alignment"
ls -t */*Log.out 2>/dev/null > .logs195.tmp
for f in "$(tail -1 .logs195.tmp)" "$(head -1 .logs195.tmp)"; do
  [ -s "$f" ] || continue
  echo "== $f   ($(stat -c '%y' "$f" | cut -c1-10))"
  grep -m1 -A1 '##### Command Line' "$f" | cut -c1-400
  fq=$(grep -m1 -E '^readFilesIn' "$f" | awk '{print $2}' | cut -d, -f1)
  echo "readFilesIn (first file): $fq"
  d=$(dirname "$fq" 2>/dev/null)
  if [ -d "$d" ]; then
    echo "that directory holds: $(ls "$d" 2>/dev/null | wc -l) files; trimming logs / scripts there:"
    ls -la --time-style=long-iso "$d" 2>/dev/null | grep -i -E 'trim|\.log|\.err|\.out|\.sh|\.sbatch' | awk '{print $6, $7, $8}' | head -8
  else
    echo "(input directory no longer exists: $d)"
  fi
done
rm -f .logs195.tmp

sec "1c. where is the trimming + alignment pipeline? (scripts that call trimmomatic, outside HEART/)"
for base in /data/home/chureeratp /data/project/chureeratp; do
  timeout 240 find "$base" -maxdepth 4 -type f \
      \( -name '*.sh' -o -name '*.sbatch' -o -name '*.slurm' -o -name '*.smk' -o -name 'Snakefile*' -o -name '*.nf' -o -name '*.py' \) \
      -size -2M -not -path "$ROOT/*" -not -path '*/.conda/*' -not -path '*/envs/*' -not -path '*/site-packages/*' 2>/dev/null \
    | xargs -r grep -l -i 'trimmomatic' 2>/dev/null
done | sort -u | head -12 | while read -r f; do
  echo "### $f   (modified $(stat -c '%y' "$f" | cut -c1-10))"
  grep -n -i -E 'trimmomatic|conda activate|mamba activate|source activate|module load|\.jar|STAR( |$)|gatk' "$f" | cut -c1-220 | head -14
done
echo "(end of list)"

sec "1d. Trimmomatic jars and GATK 4.5.0.0 installs on disk"
timeout 180 find /data/apps /data/home/chureeratp -maxdepth 6 \( -iname 'trimmomatic*.jar' -o -iname 'gatk-4.5*' -o -iname 'gatk-package-4.5*' \) 2>/dev/null | head -12
echo "--- last trimmomatic commands in shell history (command text only)"
grep -i 'trimmomatic' ~/.bash_history 2>/dev/null | grep -v -E '19[2-5]_|grep|find ' | cut -c1-220 | tail -6

# ------------------------------------------------------------------ 2
sec "2. aligned samples that are not in the identity screen"
for b in */*Aligned.sortedByCoord.out.bam; do s=${b%%/*}; grep -q -w -- "$s" geno/all_bams.txt 2>/dev/null || echo "$s"; done | sort -u > .notscreened195.tmp
echo "aligned sample directories:        $(ls -d */ | while read -r d; do ls "$d"*Aligned.sortedByCoord.out.bam >/dev/null 2>&1 && echo x; done | wc -l)"
echo "BAMs listed in geno/all_bams.txt:  $(wc -l < geno/all_bams.txt 2>/dev/null)"
echo "aligned but NOT in the screen:     $(wc -l < .notscreened195.tmp)   (expected 12 Amsterdam/Naples; 715 - 670 = 45 would leave 33 unexplained)"
echo "--- by accession prefix"
sed -E 's/[0-9]+$//' .notscreened195.tmp | sort | uniq -c
echo "--- how annotation_census.tsv labels them (header, then label counts, then up to 45 rows)"
if [ -s annotation_census.tsv ]; then
  head -1 annotation_census.tsv
  grep -w -F -f .notscreened195.tmp annotation_census.tsv | awk -F'\t' '{print $2 "\t" $NF}' | sort | uniq -c | sort -k1,1nr | head -20
  grep -w -F -f .notscreened195.tmp annotation_census.tsv | cut -c1-200 | head -45
else
  cat .notscreened195.tmp
fi
rm -f .notscreened195.tmp

# ------------------------------------------------------------------ 3
sec "3. Amsterdam and Naples: STAR input reads and mapping classes (Log.final.out)"
echo "ENA read pairs (M): 792 86.4 | 793 72.3 | 794 100.8 | 795 76.7 | 796 94.8 | 797 108.7 | 798 96.0 | 799 127.8 | 800 99.1"
echo "ENA read pairs (M): 381 48.5 | 382 51.6 | 383 46.7 | 384 40.2 | 385 56.8 | 386 48.4 | 387 48.0 | 388 42.4"
printf '%-11s %12s %8s %8s %8s %8s %8s\n' run input_reads unique multi toomany unmapped BAM_GB
for id in SRR9002792 SRR9002793 SRR9002794 SRR9002795 SRR9002796 SRR9002797 SRR9002798 SRR9002799 SRR9002800 \
          SRR2138381 SRR2138382 SRR2138383 SRR2138384 SRR2138385 SRR2138386 SRR2138387 SRR2138388; do
  f=$(ls "$id"/*Log.final.out 2>/dev/null | head -1)
  b=$(ls "$id"/*Aligned.sortedByCoord.out.bam 2>/dev/null | head -1)
  [ -s "$f" ] || { echo "$id  no Log.final.out"; continue; }
  g() { grep -m1 "$1" "$f" | awk -F'|' '{gsub(/^[ \t]+|[ \t]+$/,"",$2); print $2}'; }
  um=$(grep -E '% of reads unmapped' "$f" | awk -F'|' '{gsub(/[ \t%]/,"",$2); s+=$2} END{printf "%.2f%%", s}')
  printf '%-11s %12s %8s %8s %8s %8s %8s\n' "$id" "$(g 'Number of input reads')" "$(g 'Uniquely mapped reads %')" \
    "$(g '% of reads mapped to multiple loci')" "$(g '% of reads mapped to too many loci')" "$um" \
    "$(du -BG "$b" 2>/dev/null | cut -f1)"
done
echo "--- STAR output options that change BAM size, from one small and one large Amsterdam run"
for id in SRR9002792 SRR9002794; do
  f=$(ls "$id"/*Log.out 2>/dev/null | head -1)
  echo "== $id"; grep -E '^(outSAMunmapped|outSAMmultNmax|outBAMcompression|outSAMattributes|outFilterMultimapNmax|limitBAMsortRAM|outSAMprimaryFlag)' "$f" | awk '{print $1, $2, $3}' | sort -u
done

# ------------------------------------------------------------------ 4
sec "4a. 27_genotype_concordance.sbatch: header, inputs and bcftools calls"
if [ -s 27_genotype_concordance.sbatch ]; then
  echo "lines: $(wc -l < 27_genotype_concordance.sbatch)"
  grep -n -E '^#SBATCH|bcftools +(mpileup|call|merge|view|index|query)|all_bams|all_names|samples\.tsv|panel|gt\.samples|28_identity|^ *(ROOT|REF|FASTA|PANEL|OUT|CHUNK|NCHUNK|MINDP)[A-Za-z_]*=|split |--array|^usage|^# *usage|^# *[0-9]\.' \
    27_genotype_concordance.sbatch | cut -c1-230 | head -110
else echo "!! 27_genotype_concordance.sbatch not found"; fi

sec "4b. the screen's sample lists (names and labels only)"
for f in geno/samples.tsv geno/all_bams.txt geno/all_names.txt geno/gt.samples; do
  [ -s "$f" ] || { echo "!! missing $f"; continue; }
  echo "### $f   lines: $(wc -l < "$f")"; head -3 "$f" | cut -c1-200
  echo "   rows naming Amsterdam/Naples runs:"; grep -E 'SRR90027|SRR9002800|SRR21383' "$f" | cut -c1-200
done
echo "--- cohort labels in geno/samples.tsv (count per value of each of the first four columns after the name)"
awk -F'\t' 'NR>1{for(i=2;i<=5&&i<=NF;i++) c[i"\t"$i]++} END{for(k in c) if(c[k]>1) print c[k]"\tcol"k}' geno/samples.tsv 2>/dev/null | sort -t$'\t' -k2,2 -k1,1nr | head -40
echo "--- panel file"
ls -la --time-style=long-iso geno/panel.bed geno/*.bed 2>/dev/null | awk '{print $5, $6, $8}'

sec "4c. phase2_diffsplice_v2.py arguments and a covariate file"
if command -v python >/dev/null 2>&1 && [ -s phase2_diffsplice_v2.py ]; then python phase2_diffsplice_v2.py --help 2>&1 | head -70; else echo "!! python or phase2_diffsplice_v2.py missing (activate rnaseq_tools)"; fi
for f in Brigham.cov Stanford.cov colorado_dcm_nf.cov; do
  [ -s "$f" ] && { echo "### $f   lines: $(wc -l < "$f")"; head -3 "$f"; }
done
echo "--- 21_replication_v2.py and 45_cohort_slopes.py arguments"
for s in 21_replication_v2.py 45_cohort_slopes.py; do
  [ -s "$s" ] && { echo "### $s"; grep -n -E 'add_argument|^REPL|^ *\("' "$s" | cut -c1-200 | head -30; }
done

# ------------------------------------------------------------------ 5
sec "5. which GTF did Fuwai's rMATS use?"
grep -n -E 'GTF|gencode\.v[0-9]+' 15b_hcm_cohorts_rmats.sbatch 2>/dev/null | cut -c1-200
echo "--- SLURM logs of that job that echo the rmats.py command"
grep -l -E 'rmats\.py|--gtf' 15b*.out 15b*.err *hcm_cohorts*.out *hcm_cohorts*.err 2>/dev/null | head -3 | while read -r f; do
  echo "### $f"; grep -n -o -E -- '--gtf +[^ ]+' "$f" | sort | uniq -c | head -5
done
ls -d rmats_Fuwai rmats_Brigham rmats_Stanford 2>/dev/null

sec "done"
echo "report written to: $OUT"
