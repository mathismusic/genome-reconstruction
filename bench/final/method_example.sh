#!/bin/bash
# method_example_state.py on the three human runs with the chimp guide, in parallel; checks the replay reproduces v8's joins.
cd "$(dirname "$0")/../.."
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
O=bench/final/out/method_example; mkdir -p $O
grep -E '^(hs6|chr2|chr11)_chimp v8 ' bench/graph_method/out/score_v2_jobs.txt |
while read -r c m p t circ sp g; do
  mkdir -p $O/$c; V=bench/graph_method/out/v81_check/v8_$c
  ( python bench/final/method_example_state.py $sp/assembly_graph_with_scaffolds.gfa $sp/contigs.paths $g $V/graph.stretches.gaf $O/$c/graph > $O/$c/log.txt 2>&1
    cmp -s $O/$c/graph.joins.tsv $V/graph.joins.tsv && echo "$c replay identical" || echo "$c REPLAY DIFFERS" ) &
done; wait
echo STATE_DONE
