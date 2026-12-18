#!/bin/bash
# The frozen method on the held-out Drosophila case (after build.sh), then one QUAST run over SPAdes, every
# baseline and ours. Refuses anything but frozen v7 (bench/graph_method/graph_resolve_v7_after.py; scripts/graph_resolve.py is now v8).
set -euo pipefail
cd "$(dirname "$0")"
FROZEN=1a59fcd35bed13402c9a69b9a007364b
S=../graph_method/graph_resolve_v7_after.py
[ "$(md5sum < $S | cut -d' ' -f1)" = $FROZEN ] || { echo "graph_resolve_v7_after.py is not frozen v7"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh
T=32; W=ref/window.fa; G=out/spades/assembly_graph_with_scaffolds.gfa; GUIDES="dyak dsim oracle"
conda activate cs466-guide
for g in $GUIDES; do
  ( mkdir -p out/ours_$g
    python $S $G out/spades/contigs.paths ref/$g.fa out/ours_$g/graph > out/ours_$g/log.txt 2>&1 || echo "ours $g FAILED"
    python ../graph_method/score_graph_joins.py $W out/ours_$g/graph 0 > out/ours_$g/joins_score.txt 2>&1 ) &
done
wait
conda activate cs466
L=spades; F=out/spades/contigs.fasta
for g in $GUIDES; do for c in default xs; do L="$L,ragtag_${g}_$c"; F="$F out/ragtag_${g}_$c/ragtag.scaffold.fasta"; done; done
for g in dsim dyak; do L="$L,untrusted_$g"; F="$F out/spades_untrusted_$g/contigs.fasta"; done
for g in $GUIDES; do L="$L,graphaligner_$g"; F="$F out/ga_$g.fasta"; done
for g in $GUIDES; do L="$L,ours_$g"; F="$F out/ours_$g/graph.fasta"; done
quast.py -r $W -o out/quast_all -t $T -l "$L" $F > out/quast_all.log 2>&1
{ for g in $GUIDES; do echo "graphaligner_$g $(tail -1 out/ga_$g.score.txt) | $(grep -o 'consistent joins [0-9]*' out/ga_$g.joins.log)"; done
  for g in $GUIDES; do echo "ours_$g $(tail -1 out/ours_$g/joins_score.txt) | $(grep 'reciprocal' out/ours_$g/log.txt)"; done; } | tee out/method_joins.txt
echo METHOD_DONE
