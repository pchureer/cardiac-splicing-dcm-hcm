#!/bin/bash
#SBATCH -p cpu
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH --qos=ngs16
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
date
export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
ROOT=/data/project/chureeratp/RNA/HEART
GTF=/data/project/chureeratp/hg38/ref/gencode.v49.annotation.gtf
cd "$ROOT"

build_list () {  # $1=idlist $2=outfile
  > "$2"
  for s in $(cat "$1"); do
    ls "$ROOT/$s/"*Aligned.sortedByCoord.out.bam 2>/dev/null | head -1
  done | paste -sd, > "$2"
}

# per-cohort read length (LBNL=50, Colorado=51), both SINGLE-end
declare -A RL=( [LBNL]=50 [Colorado]=51 )

for coh in LBNL Colorado; do
  echo "=================== rMATS: $coh (single-end, readLength ${RL[$coh]}) ==================="
  build_list DCM_${coh}.ids  ${coh}_dcm_bams.txt
  build_list NF_${coh}.ids   ${coh}_nf_bams.txt
  echo "$coh: DCM=$(tr ',' '\n' < ${coh}_dcm_bams.txt | grep -c .)  NF=$(tr ',' '\n' < ${coh}_nf_bams.txt | grep -c .)"

  rm -rf ${ROOT}/rmats_${coh} ${ROOT}/rmats_${coh}_tmp   # clear the empty prior run
  rmats.py \
    --b1 ${coh}_dcm_bams.txt --b2 ${coh}_nf_bams.txt \
    --gtf "$GTF" \
    -t single --readLength ${RL[$coh]} --variable-read-length --nthread 16 \
    --od ${ROOT}/rmats_${coh} \
    --tmp ${ROOT}/rmats_${coh}_tmp
  echo "$coh done"
done
date
