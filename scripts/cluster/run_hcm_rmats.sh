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

# HCM BAM list (MAGNet, paired-end 50bp — same as discovery)
> hcm_bams.txt
for s in $(cat HCM_MAGNet.ids); do
  ls "$ROOT/$s/"*Aligned.sortedByCoord.out.bam 2>/dev/null | head -1
done | paste -sd, > hcm_bams.txt
echo "HCM: $(tr ',' '\n' < hcm_bams.txt | grep -c .)  NF: $(tr ',' '\n' < nf_bams.txt | grep -c .)"

# reuse the SAME nf_bams.txt from discovery as the control group (--b2)
rmats.py \
  --b1 hcm_bams.txt --b2 nf_bams.txt \
  --gtf "$GTF" \
  -t paired --readLength 50 --variable-read-length --nthread 16 \
  --od ${ROOT}/rmats_HCMvsNF \
  --tmp ${ROOT}/rmats_HCMvsNF_tmp
echo "HCM-vs-NF done"
date
