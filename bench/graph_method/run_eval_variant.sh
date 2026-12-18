#!/bin/bash
# graph_resolve.py on every case, all in parallel; QUAST and per-decision accuracy for each, plus SPAdes contigs alone.
set -uo pipefail
SCRIPT=$1; TAG=$2
cd "$(dirname "$0")/../.."          # repo root
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
O=bench/graph_method/out; mkdir -p $O
H=bench/human_rat
QUAST=~/miniconda3/envs/cs466/bin/quast.py
declare -A GFA GUIDE REF CIRC CTG
GFA[syn3b]=out/spades50/assembly_graph_with_scaffolds.gfa; GUIDE[syn3b]=ref/syn1.0.fa; REF[syn3b]=ref/syn3A.fa; CIRC[syn3b]=1
GFA[jkd]=bench/jkd6159/out/spades50/assembly_graph_with_scaffolds.gfa; GUIDE[jkd]=bench/jkd6159/ancestors/split/sample_aureus__NZ_AP024738.1.fa
REF[jkd]=bench/jkd6159/ref/chromosome.fa; CIRC[jkd]=1
for g in rat orangutan chimp oracle; do
  GFA[hs_$g]=$H/out/spades/assembly_graph_with_scaffolds.gfa; GUIDE[hs_$g]=$H/ref/guides/$g.fa; REF[hs_$g]=$H/ref/hs6_96_101.fa; CIRC[hs_$g]=0
done
CTG[syn3b]=out/spades50/contigs.fasta; CTG[jkd]=bench/jkd6159/out/spades50/contigs.fasta; CTG[hs]=$H/out/spades/contigs.fasta
REF[hs]=$H/ref/hs6_96_101.fa

for c in "${!GFA[@]}"; do
  ( mkdir -p $O/${TAG}_$c
    /usr/bin/time -v python $SCRIPT ${GFA[$c]} $(dirname ${GFA[$c]})/contigs.paths ${GUIDE[$c]} $O/${TAG}_$c/graph > $O/${TAG}_$c/log.txt 2> $O/${TAG}_$c/time.txt || echo "$c FAILED"
    $QUAST -r ${REF[$c]} -o $O/${TAG}_$c/quast -t 8 $O/${TAG}_$c/graph.fasta > /dev/null 2>&1 &
    python bench/graph_method/score_graph_joins.py ${REF[$c]} $O/${TAG}_$c/graph ${CIRC[$c]} > $O/${TAG}_$c/joins_score.txt 2>&1
    wait ) &
done
for c in syn3b jkd hs; do
  [ -e $O/spades_$c/quast/transposed_report.tsv ] || $QUAST -r ${REF[$c]} -o $O/spades_$c/quast -t 8 ${CTG[$c]} > /dev/null 2>&1 &
done
wait

row() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} NR==2{print "contigs="$h["# contigs"]" NGA50="$h["NGA50"]" misasm="$h["# misassemblies"]" local="$h["# local misassemblies"]" GF="$h["Genome fraction (%)"]}' $1; }
{ for c in syn3b jkd hs; do echo "spades_$c | $(row $O/spades_$c/quast/transposed_report.tsv)"; done
  for c in syn3b jkd hs_rat hs_orangutan hs_chimp hs_oracle; do
    echo "graph_$c | $(row $O/${TAG}_$c/quast/transposed_report.tsv) | $(tail -1 $O/${TAG}_$c/joins_score.txt) | $(grep -o 'reciprocal joins [0-9]*' $O/${TAG}_$c/log.txt) | $(grep -o 'Maximum resident set size.*' $O/${TAG}_$c/time.txt) | $(grep -o 'Elapsed.*' $O/${TAG}_$c/time.txt)"
  done; } | tee $O/summary_$TAG.txt
echo EVAL_DONE
