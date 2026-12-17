#!/bin/bash
#SBATCH -p cpu
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH --qos=ngs16
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
date
export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
cd /data/project/chureeratp/RNA/HEART

# index any raw BAMs missing an index (parallel, uses the 16 cores)
echo "indexing missing BAMs..."
cat dcm_bams.txt nf_bams.txt | tr ',' '\n' | while read b; do
  [ -f "$b.bai" ] || echo "$b"
done | xargs -P 16 -I{} samtools index {}
echo "indexing done"

rmats.py \
  --b1 dcm_bams.txt --b2 nf_bams.txt \
  --gtf /data/project/chureeratp/hg38/ref/gencode.v49.annotation.gtf \
  -t paired --readLength 50 --variable-read-length --nthread 16 \
  --od /data/project/chureeratp/RNA/HEART/rmats_magnet \
  --tmp /data/project/chureeratp/RNA/HEART/rmats_magnet_tmp
date
