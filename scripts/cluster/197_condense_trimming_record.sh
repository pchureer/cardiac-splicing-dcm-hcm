#!/usr/bin/env bash
# 197_condense_trimming_record.sh
# Reads the report that 196 already wrote (nothing is re-run) and splits it into two small files:
#   part A  = section 1 condensed to one row per cohort and parameter set, then sections 2-4 as written
#   part B  = section 5 (the script excerpts)
# Section 1 of 196 listed every per-sample script, which made the report too long to paste. My mistake.
#
#     cd /data/project/chureeratp/RNA/HEART && bash 197_condense_trimming_record.sh
#     then paste part A, and part B in a second message (or attach both files)

cd "${ROOT:-/data/project/chureeratp/RNA/HEART}" || exit 1
f="${1:-$(ls -t trimming_record_*.txt 2>/dev/null | grep -v -E '_part[AB]\.txt$' | head -1)}"
[ -s "$f" ] || { echo "!! no trimming_record_*.txt found here"; exit 1; }
A="${f%.txt}_partA.txt"; B="${f%.txt}_partB.txt"
{
  echo "source report: $f   ($(wc -l < "$f") lines)"
  echo
  echo "==================== 1 (condensed). n scripts | cohort | layout | Trimmomatic steps | script months ===================="
  awk 'NR==FNR { split($0,t,"\t"); if (FNR>1) coh[t[1]]=t[2]; next }
       /^==================== 2\./ { exit }
       /^### / { n=split($3,a,"/"); s=a[n]; sub(/\.sh$/,"",s); sub(/\.sbatch$/,"",s); id=s; sub(/^.*_/,"",id)
                 c = (id in coh) ? coh[id] : ((id ~ /^(SRR|ERR|SAMEA)[0-9]+$/) ? "not screened" : "shared script: " s)
                 d=substr($2,1,7); dirn=$3; sub(/\/[^\/]*$/,"",dirn); dirs[dirn]++; next }
       /^    line/ { lay=$3; st=$0; sub(/^ +line +[0-9]+ +[A-Z?]+ +/,"",st); k=c " | " lay " | " st
                   if (!((k,id) in seen)) { seen[k,id]=1; n_[k]++ }
                   if (!(k in lo) || d<lo[k]) lo[k]=d; if (d>hi[k]) hi[k]=d; next }
       END { for (k in n_) printf "%5d  %s | %s..%s\n", n_[k], k, lo[k], hi[k]
             for (x in dirs) printf "DIR %5d scripts in %s\n", dirs[x], x }' geno/samples.tsv "$f" | sort -t'|' -k1.8,1 -k2,2
  echo "scripts in which STAR runs in the same file as the trimming step: $(awk '/^==================== 2\./{exit} /^[0-9]+:[[:space:]]*STAR/{n++} END{print n+0}' "$f")"
  echo "scripts with an environment line (activate / module load / .jar):   $(awk '/^==================== 2\./{exit} /^[0-9]+:.*(activate|module load|\.jar)/{n++} END{print n+0}' "$f")"
  echo "--- the distinct environment lines, if any"
  awk '/^==================== 2\./{exit} /^[0-9]+:.*(activate|module load|\.jar)/{sub(/^[0-9]+:[[:space:]]*/,""); print}' "$f" | cut -c1-160 | sort | uniq -c | head -8
  echo
  awk '/^==================== 2\./{p=1} /^==================== 5a\./{exit} p' "$f"
} > "$A"
awk '/^==================== 5a\./{p=1} p' "$f" > "$B"
printf 'part A: %s  (%s lines)\npart B: %s  (%s lines)\n' "$A" "$(wc -l < "$A")" "$B" "$(wc -l < "$B")"
