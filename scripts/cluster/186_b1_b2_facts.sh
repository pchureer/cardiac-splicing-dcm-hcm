#!/bin/bash
# 186_b1_b2_facts.sh -- two facts for the manuscript B-list (27 Oct 2026).
#   B1  size of the deposited event tables (Data availability says "approximately 550 MB")
#   B2  Trimmomatic version actually installed (Methods says v0.40; last public release is 0.39)
# Reads only; writes 186_b1_b2_facts.txt in the project root.
#   bash 186_b1_b2_facts.sh

cd /data/project/chureeratp/RNA/HEART || exit 2
OUT=186_b1_b2_facts.txt
: > "$OUT"
say () { echo "$*" | tee -a "$OUT"; }

say "##### B1  event tables"
say "uncompressed, as deposited:   $(du -sh --apparent-size deposit_pkg/events | cut -f1)   ($(find deposit_pkg/events -type f | wc -l) files)"
say "  of which events/large_tables: $(du -sh --apparent-size deposit_pkg/events/large_tables 2>/dev/null | cut -f1)"
say "compressed, as uploaded:      $(ls -lh events-v1.0.zip | awk '{print $5}')   events-v1.0.zip"
say "git-tree archive:             $(ls -lh cardiac-splicing-dcm-hcm-v1.0.zip | awk '{print $5}')   cardiac-splicing-dcm-hcm-v1.0.zip"
say "bytes (for the text):         $(du -sb deposit_pkg/events | cut -f1) uncompressed, $(stat -c %s events-v1.0.zip) compressed"
say ""
say "where '550 MB' is written now:"
grep -n "550" deposit_pkg/README.md deposit_pkg/DATA_AVAILABILITY.md deposit_docs/*.md 2>/dev/null | tee -a "$OUT"

say ""
say "##### B2  Trimmomatic version"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate rnaseq_tools
say "conda package:   $(conda list trimmomatic 2>/dev/null | grep -i '^trimmomatic' || echo 'not a conda package in rnaseq_tools')"
say "trimmomatic -version:   $(trimmomatic -version 2>&1 | head -1 || echo 'no trimmomatic wrapper on PATH')"
JAR=$(ls "$CONDA_PREFIX"/share/trimmomatic*/trimmomatic*.jar 2>/dev/null | head -1)
[ -n "$JAR" ] && say "jar:   $JAR   ->   $(java -jar "$JAR" -version 2>&1 | head -1)"
say ""
say "version string used by the pipeline scripts and the provenance record:"
grep -n -i "trimmomatic" 48_provenance_versions.sh deposit_pkg/PROVENANCE.md 2>/dev/null | grep -i -E "0\.[0-9]{2}|version" | tee -a "$OUT"
grep -rn -i -o "trimmomatic[-_ ]\?v\?0\.[0-9][0-9]" --include=*.sbatch --include=*.sh --include=*.py --include=*.md . 2>/dev/null | grep -v deposit_pkg | sort -u | head -20 | tee -a "$OUT"
say ""
say "[done] $OUT"
