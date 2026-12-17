#!/usr/bin/env bash
# 196_trimming_record_and_interfaces.sh
# Read-only, login node, a few minutes. Follows 195, which showed:
#   - the 2024 trimming scripts (~/fastq/run/EBIFastqManager*.sh) use PE 5:20/5/5/50 and SE 4:15/3/3/36,
#     while the supplement (M1) states PE 4:15/3/3/36 and SE 4:10/2/2/25;
#   - 195's script list was cut at 12 files, so the pipeline that trimmed the 2026 cohorts was not shown;
#   - 33 aligned samples in four accession ranges belong to no named cohort.
# This collects:
#   1. every script that calls Trimmomatic, with its step string and environment line
#   2. the Trimmomatic logs themselves (they record the arguments actually used)
#   3. an EMPIRICAL check: the shortest read in two BAMs per cohort (MINLEN leaves a floor)
#   4. what the four unnamed accession ranges are (from the *.metadata.tsv files)
#   5. the code I need to see to write the screen extension and the phase-2 job
#
#     mamba activate rnaseq_tools
#     bash 196_trimming_record_and_interfaces.sh      # then paste back the file named on the last line
#
# Prints paths, parameters, read lengths, sample labels and script text only. No genotype file is opened.

ROOT="${ROOT:-/data/project/chureeratp/RNA/HEART}"
HOMEFQ="${HOMEFQ:-/data/home/chureeratp/fastq}"
PROJ="${PROJ:-/data/project/chureeratp}"
NREADS="${NREADS:-1000000}"
OUT="$PWD/trimming_record_$(date +%Y%m%d_%H%M%S).txt"
exec > >(tee "$OUT") 2>&1
sec() { printf '\n==================== %s ====================\n' "$1"; }
have() { command -v "$1" >/dev/null 2>&1; }
steps() { grep -o -E 'ILLUMINACLIP:[^ "\\]+|SLIDINGWINDOW:[0-9]+:[0-9]+|LEADING:[0-9]+|TRAILING:[0-9]+|MINLEN:[0-9]+|HEADCROP:[0-9]+|CROP:[0-9]+' \
          | sed -E 's#ILLUMINACLIP:[^:]*/#ILLUMINACLIP:#' | tr '\n' ' '; }
cd "$ROOT" || { echo "!! cannot cd to $ROOT"; exit 1; }
date; echo "host: $(hostname)   ROOT=$ROOT"
have samtools || echo "!! samtools not on PATH - activate rnaseq_tools first (section 3 needs it)"

# ------------------------------------------------------------------ 1
sec "1. every script that calls Trimmomatic (no truncation), newest last"
TMP=$(mktemp)
for base in "$HOMEFQ" /data/home/chureeratp "$PROJ"; do
  timeout 300 find "$base" -maxdepth 5 -type f -size -2M \
      \( -name '*.sh' -o -name '*.sbatch' -o -name '*.slurm' -o -name '*.smk' -o -name 'Snakefile*' -o -name '*.nf' \) \
      -not -path '*/.conda/*' -not -path '*/envs/*' -not -path '*/site-packages/*' -not -path '*/deposit_pkg/*' 2>/dev/null \
    | xargs -r grep -l -E 'trimmomatic +(PE|SE)|trimmomatic_cmd|trimmomatic.*\.jar' 2>/dev/null
done | sort -u | grep -v -E '/(48_provenance_versions|186_b1_b2_facts|19[2-6]_)' > "$TMP"
echo "scripts found: $(wc -l < "$TMP")"
while read -r f; do printf '%s\t%s\n' "$(stat -c '%y' "$f" | cut -c1-10)" "$f"; done < "$TMP" | sort > "$TMP.d"
while IFS=$'\t' read -r d f; do
  echo "### $d  $f"
  grep -n -E 'SLIDINGWINDOW|MINLEN' "$f" | while IFS= read -r line; do
    n=${line%%:*}; lay=$(sed -n "$((n>2?n-2:1)),${n}p" "$f" | grep -o -E 'trimmomatic[_a-z]* +(PE|SE)|(PE|SE) +-threads| (PE|SE) ' | head -1 | grep -o -E 'PE|SE')
    printf '    line %-4s %-3s %s\n' "$n" "${lay:-?}" "$(echo "$line" | steps)"
  done | sort -u -k3 | head -6
  grep -n -E 'conda activate|mamba activate|source activate|module load|trimmomatic[^ ]*\.jar|^[[:space:]]*STAR[[:space:]]|[[:space:]]STAR --' "$f" | cut -c1-170 | head -4
done < "$TMP.d"
rm -f "$TMP" "$TMP.d"

# ------------------------------------------------------------------ 2
sec "2. Trimmomatic logs: the arguments each run actually received"
LG=$(mktemp)
for base in "$HOMEFQ" "$PROJ"; do
  timeout 300 find "$base" -maxdepth 7 -type f \( -iname '*trimmomatic*.log' -o -iname '*trimmomatic*.err' -o -iname '*trim*.log' \) -size -5M 2>/dev/null
done | sort -u > "$LG"
echo "log files found: $(wc -l < "$LG")"
SIG=$(mktemp)
while read -r f; do
  head -c 4000 "$f" 2>/dev/null | tr '\n' ' ' > "$SIG.one"
  grep -q -E 'Trimmomatic(PE|SE)' "$SIG.one" || continue
  lay=$(grep -o -E 'Trimmomatic(PE|SE)' "$SIG.one" | head -1)
  printf '%s %s\t%s\t%s\n' "$lay" "$(steps < "$SIG.one")" "$(stat -c '%y' "$f" | cut -c1-7)" "$f"
done < "$LG" > "$SIG"
echo "--- tally: n_logs | layout and steps"
cut -f1 "$SIG" | sort | uniq -c | sort -k1,1nr
echo "--- per signature: months seen, and up to 4 example logs"
cut -f1 "$SIG" | sort -u | while IFS= read -r s; do
  echo "[$s]"
  awk -F'\t' -v s="$s" '$1==s{print $2}' "$SIG" | sort | uniq -c | tr '\n' ';'; echo
  awk -F'\t' -v s="$s" '$1==s{print "    " $3}' "$SIG" | head -4
done
rm -f "$LG" "$SIG" "$SIG.one"

# ------------------------------------------------------------------ 3
sec "3. EMPIRICAL: shortest read in two STAR BAMs per cohort (first $NREADS primary alignments)"
echo "MINLEN leaves a floor: no read shorter than 50 => MINLEN:50; reads of 36-49 present => MINLEN:36; 25-35 present => MINLEN:25"
printf '%-10s %-13s %-7s %6s %6s %8s %8s %8s  %s\n' cohort sample layout min p01 '%<36' '%<50' modal bam_month
if have samtools && [ -s geno/samples.tsv ]; then
  awk -F'\t' 'NR>1 && n[$2]++<2 {print $2"\t"$1}' geno/samples.tsv | sort > .pick196.tmp
  # the unscreened groups too, two each
  for id in SRR9002793 SRR9002794 SRR2138381 SRR2138382 SRR10676841 SRR10676842 SRR19859180 SRR19859181 SRR5008356 SRR5008357 SRR8575333 SRR8575334; do
    printf 'unscreened\t%s\n' "$id" >> .pick196.tmp
  done
  while IFS=$'\t' read -r coh s; do
    b=$(ls "$s"/*Aligned.sortedByCoord.out.bam 2>/dev/null | head -1)
    [ -s "$b" ] || { printf '%-10s %-13s no STAR BAM\n' "$coh" "$s"; continue; }
    samtools view -F 0x900 "$b" 2>/dev/null | head -n "$NREADS" | awk -v c="$coh" -v s="$s" -v m="$(stat -c '%y' "$b" | cut -c1-7)" '
      { l=length($10); h[l]++; n++; if(int($2)%2==1) p++ }
      END { if(n==0){print c, s, "no reads"; exit}
            min=1e9; mode=0; mc=0; lt36=0; lt50=0
            for(l in h){ L=l+0; if(L<min)min=L; if(h[l]>mc){mc=h[l];mode=L}; if(L<36)lt36+=h[l]; if(L<50)lt50+=h[l] }
            # 1st percentile
            cum=0; p01=min; for(L=min; L<=1000; L++){ cum+=h[L]; if(cum>=0.01*n){p01=L; break} }
            printf "%-10s %-13s %-7s %6d %6d %7.2f%% %7.2f%% %8d  %s\n", c, s, (p>0?"paired":"single"), min, p01, 100*lt36/n, 100*lt50/n, mode, m }'
  done < .pick196.tmp
  rm -f .pick196.tmp
else echo "!! samtools or geno/samples.tsv missing"; fi

# ------------------------------------------------------------------ 4
sec "4. what are the four unnamed accession ranges? (from *.metadata.tsv)"
MD=$(mktemp)
for base in "$ROOT" "$HOMEFQ" "$(dirname "$ROOT")"; do timeout 120 find "$base" -maxdepth 3 -name '*.metadata.tsv' 2>/dev/null; done | sort -u > "$MD"
echo "metadata files found: $(wc -l < "$MD")"
for id in SRR10676841 SRR19859180 SRR5008356 SRR8575333; do
  f=$(xargs -r grep -l -w "$id" < "$MD" 2>/dev/null | head -1)
  if [ -z "$f" ]; then echo "== $id : not in any metadata file found"; continue; fi
  echo "== $id is in $f   ($(( $(wc -l < "$f") - 1 )) runs)"
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next}
              NR==2{print "   bioproject: " $(c["bioproject"]) "   study: " substr($(c["study_title"]),1,110)}' "$f"
done
echo "--- label of every unscreened run in those four ranges (run | bioproject | experiment title | other label columns)"
for pat in 'SRR1067(68|69|70)' 'SRR198591' 'SRR50083' 'SRR85753'; do
  while read -r f; do
    awk -F'\t' -v pat="$pat" '
      NR==1{for(i=1;i<=NF;i++){c[$i]=i; if($i ~ /^(source_name|tissue|diagnosis|disease|etiology|phenotype|sample_title|isolate|cell_type|treatment|genotype)$/) extra[i]=$i}; next}
      $1 ~ pat { s=""; for(i in extra) s=s " | " extra[i] "=" substr($i,1,40); print $1 " | " $(c["bioproject"]) " | " substr($(c["experiment_title"]),1,70) s }' "$f"
  done < "$MD"
done | sort -u > "$MD.rows"
for d in SRR10676841 SRR10676842 SRR10676862 SRR10676986 SRR10677014 SRR10677031 \
         $(seq -f 'SRR%.0f' 19859180 19859192) $(seq -f 'SRR%.0f' 5008356 5008364) $(seq -f 'SRR%.0f' 8575333 8575337); do
  grep -m1 "^$d " "$MD.rows" || echo "$d | (no metadata row found)"
done
echo "--- for context: label counts over the whole of each of those metadata files"
for pat in SRR10676841 SRR19859180 SRR5008356 SRR8575333; do
  f=$(xargs -r grep -l -w "$pat" < "$MD" 2>/dev/null | head -1); [ -n "$f" ] || continue
  echo "[$(basename "$f")]"
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i ~ /^(diagnosis|disease|etiology|phenotype|source_name|tissue)$/) k[i]=$i; next}
              {for(i in k) n[k[i]"="substr($i,1,45)]++} END{for(x in n) print "   " n[x] "  " x}' "$f" | sort -k1,1nr | head -12
done
rm -f "$MD" "$MD.rows"

# ------------------------------------------------------------------ 5
sec "5a. 27_genotype_concordance.sbatch: settings, chunked mpileup/call, merge (lines 76-100, 286-380)"
sed -n '76,100p;286,380p' 27_genotype_concordance.sbatch 2>/dev/null | cut -c1-240
sec "5b. how the ten-sample rescue was merged in (file names and dates only; script lines)"
ls -la --time-style=long-iso geno/*.vcf.gz 2>/dev/null | awk '{print $5, $6, $7, $8}'
grep -l -E 'preRescue|rescue\.vcf' ./*.sh ./*.sbatch ./*.py 2>/dev/null | grep -v -E '19[2-6]_' | head -3 | while read -r f; do
  echo "### $f"; grep -n -E 'bcftools|preRescue|rescue|raw alignments|sortedByCoord' "$f" | cut -c1-230 | head -30
done
sec "5c. 15b_hcm_cohorts_rmats.sbatch, lines 40-125 (the phase-2 loop)"
sed -n '40,125p' 15b_hcm_cohorts_rmats.sbatch 2>/dev/null | cut -c1-230
sec "5d. 45_cohort_slopes.py (whole file: it owns the Table 2 concordance)"
wc -l 45_cohort_slopes.py 2>/dev/null
cut -c1-230 45_cohort_slopes.py 2>/dev/null
sec "5e. table names on disk that 45 reads (names only) and one header"
ls -1 Brigham_SE_HCM* SE_Colorado_DCMvsNF* SE_v2filtered_rl125* Fuwai_SE_HCM* 2>/dev/null | head -20
f=$(ls Brigham_SE_HCM*.all_events.tsv 2>/dev/null | head -1)
[ -s "$f" ] && { echo "header of $f:"; head -1 "$f" | tr '\t' '\n' | nl | tr '\n' ' '; echo; echo "rows: $(wc -l < "$f")"; }

sec "done"
echo "report written to: $OUT"
