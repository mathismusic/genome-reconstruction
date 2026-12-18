#!/bin/bash
# A graph_resolve variant on the Drosophila case (bench/drosophila, after its build.sh): joins and QUAST per guide.
# usage: run_fly_variant.sh <script> <tag>   (outputs in bench/graph_method/out/<tag>_fly_<guide>)
set -uo pipefail
SCRIPT=$(realpath $1); TAG=$2
cd "$(dirname "$0")/../.."
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
D=bench/drosophila; O=bench/graph_method/out; G=$D/out/spades/assembly_graph_with_scaffolds.gfa
for g in dyak dsim oracle; do
  ( mkdir -p $O/${TAG}_fly_$g
    python $SCRIPT $G $D/out/spades/contigs.paths $D/ref/$g.fa $O/${TAG}_fly_$g/graph > $O/${TAG}_fly_$g/log.txt 2>&1 || echo "$g FAILED"
    ~/miniconda3/envs/cs466/bin/quast.py -r $D/ref/window.fa -o $O/${TAG}_fly_$g/quast -t 8 $O/${TAG}_fly_$g/graph.fasta > /dev/null 2>&1 &
    python bench/graph_method/score_graph_joins.py $D/ref/window.fa $O/${TAG}_fly_$g/graph 0 > $O/${TAG}_fly_$g/joins_score.txt 2>&1
    wait ) &
done
wait
row() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} NR==2{print "contigs="$h["# contigs"]" NGA50="$h["NGA50"]" misasm="$h["# misassemblies"]" local="$h["# local misassemblies"]}' $1; }
for g in dyak dsim oracle; do
  echo "fly_$g | $(row $O/${TAG}_fly_$g/quast/transposed_report.tsv) | $(tail -1 $O/${TAG}_fly_$g/joins_score.txt) | $(grep -o 'reciprocal joins [0-9]*' $O/${TAG}_fly_$g/log.txt)"
done | tee $O/summary_fly_$TAG.txt
