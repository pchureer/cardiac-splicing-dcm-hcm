#!/bin/bash
#SBATCH -p cpu
#SBATCH -c 16
#SBATCH --mem=16G
#SBATCH --qos=ngs16
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
date
export PATH=/data/apps/anaconda3/envs/mamba/envs/rnaseq_tools/bin:$PATH
ROOT=/data/project/chureeratp/RNA/HEART
cd "$ROOT"

{
  for idlist in DCM_Heinig.ids DCM_Colorado.ids DCM_LBNL.ids NF_Colorado.ids NF_LBNL.ids; do
    [ -f "$idlist" ] || { echo "WARN: $idlist not found, skipping" >&2; continue; }
    for s in $(cat "$idlist"); do
      b=$(ls "$ROOT/$s/"*Aligned.sortedByCoord.out.bam 2>/dev/null | head -1)
      [ -n "$b" ] && [ ! -f "$b.bai" ] && echo "$b"
    done
  done
} | sort -u > /tmp/to_index_$$.txt

n=$(wc -l < /tmp/to_index_$$.txt)
echo "BAMs needing index: $n"
[ "$n" -gt 0 ] && xargs -P 16 -I{} samtools index {} < /tmp/to_index_$$.txt
rm -f /tmp/to_index_$$.txt
echo "done indexing"
date
