#!/bin/bash
# diag_own_anchor.py on every v9 case, in parallel; then checks the replay reproduces v9's joins.
cd "$(dirname "$0")/../.."
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
O=bench/final/out/own_anchor; mkdir -p $O
( grep -E ' v8 ' bench/graph_method/out/score_v2_jobs.txt
  echo "chr11_rat v8 - - 0 bench/heldout_chr11/out/spades bench/heldout_chr11/ref/guides/rat.fa" ) |
while read -r c m p t circ sp g; do
  mkdir -p $O/$c
  ( python bench/final/diag_own_anchor.py $sp/assembly_graph_with_scaffolds.gfa $sp/contigs.paths $g \
      bench/graph_method/out/v9/$c/graph.stretches.gaf $O/$c/graph > $O/$c/log.txt 2>&1
    cmp -s $O/$c/graph.joins.tsv bench/graph_method/out/v9/$c/graph.joins.tsv && echo "$c replay identical" || echo "$c REPLAY DIFFERS" ) &
done; wait
echo OWN_DONE
