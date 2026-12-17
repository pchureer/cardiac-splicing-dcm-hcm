#!/bin/bash
#SBATCH -p cpu -c 4 --mem 32G --qos ngs16
#SBATCH --output=%x_%j.out --error=%x_%j.err
date
export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
cd /data/project/chureeratp/RNA/HEART
for ev in MXE A3SS A5SS RI; do
  echo "=== $ev ==="
  python3 phase2_diffsplice.py --mats rmats_magnet/${ev}.MATS.JCEC.txt \
    --b1 dcm_bams.txt --b2 nf_bams.txt --cov magnet_covariates.tsv \
    --min-samples 20 --out ${ev}_adjusted
done
date
