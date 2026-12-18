#!/bin/bash
# Frozen v8 (bench/graph_method/graph_resolve_v8.py, chosen by the rule pre-registered in claude_log/2026-12-18.html,
# jill-t33) on the held-out chr2 case: joins and QUAST per guide. Refuses any other version.
set -euo pipefail
cd "$(dirname "$0")"
FROZEN=0661d84c4581b0df764f73e21b849a47
S=../graph_method/graph_resolve_v8.py
[ "$(md5sum < $S | cut -d' ' -f1)" = $FROZEN ] || { echo "graph_resolve_v8.py is not the frozen v8"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
W=ref/hs2_33_38.fa; G=out/spades/assembly_graph_with_scaffolds.gfa
for g in rat orangutan chimp oracle; do
  ( mkdir -p out/v8_$g
    python $S $G out/spades/contigs.paths ref/guides/$g.fa out/v8_$g/graph > out/v8_$g/log.txt 2>&1 || echo "v8 $g FAILED"
    python ../graph_method/score_graph_joins.py $W out/v8_$g/graph 0 > out/v8_$g/joins_score.txt 2>&1
    ~/miniconda3/envs/cs466/bin/quast.py -r $W -o out/v8_$g/quast -t 8 out/v8_$g/graph.fasta > /dev/null 2>&1 ) &
done
wait
for g in rat orangutan chimp oracle; do echo "v8_$g $(tail -1 out/v8_$g/joins_score.txt) | $(grep reciprocal out/v8_$g/log.txt)"; done | tee out/v8_joins.txt
echo V8_DONE
