#!/bin/bash
# Rebuild the JKD6159 short-read assembly graph WITHOUT SPAdes' repeat resolution,
# which consumes the repeat structure we want to resolve with a guide.
#   bcalm  : pure unitig compaction, no simplification, no repeat resolution
#   spades : single k, --only-assembler, for comparison against the multi-k run
set -uo pipefail
source /home/kagaram2/miniconda3/etc/profile.d/conda.sh
conda activate cs466
cd /data01/kagaram2/Documents/misc/cs466/genome-reconstruction
R=$PWD/bench/jkd6159/reads
O=bench/jkd6159/out
for K in 55 77; do
  D=$O/bcalm_k${K}_a3
  mkdir -p "$D"
  printf '%s\n%s\n' "$R/ill50_1.fq.gz" "$R/ill50_2.fq.gz" > "$D/list.txt"
  ( cd "$D" && bcalm -in list.txt -kmer-size $K -abundance-min 3 \
      -nb-cores 32 -out ill50_k${K} > bcalm.log 2>&1 ) && echo "bcalm k=$K ok"
done
spades.py --only-assembler -k 55 --isolate \
  -1 bench/jkd6159/reads/ill50_1.fq.gz -2 bench/jkd6159/reads/ill50_2.fq.gz \
  -o $O/spades_k55_raw -t 32 -m 64 > $O/spades_k55_raw.stdout 2>&1 \
  && echo "spades k=55 ok"
echo GRAPHS_DONE
