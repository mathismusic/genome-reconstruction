#!/bin/bash
# graph_walk.py on every case, all in parallel; QUAST, per-decision accuracy, time and memory for each.
set -uo pipefail
cd "$(dirname "$0")/../.."
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
O=bench/graph_method/out/walk; mkdir -p $O
H=bench/human_rat
QUAST=~/miniconda3/envs/cs466/bin/quast.py
declare -A GFA GUIDE REF
GFA[syn3b]=out/spades50/assembly_graph_with_scaffolds.gfa; GUIDE[syn3b]=ref/syn1.0.fa; REF[syn3b]=ref/syn3A.fa
GFA[jkd]=bench/jkd6159/out/spades50/assembly_graph_with_scaffolds.gfa; GUIDE[jkd]=bench/jkd6159/ancestors/split/sample_aureus__NZ_AP024738.1.fa
REF[jkd]=bench/jkd6159/ref/chromosome.fa
for g in rat orangutan chimp oracle; do
  GFA[hs_$g]=$H/out/spades/assembly_graph_with_scaffolds.gfa; GUIDE[hs_$g]=$H/ref/guides/$g.fa; REF[hs_$g]=$H/ref/hs6_96_101.fa
done
for c in "${!GFA[@]}"; do
  ( mkdir -p $O/$c
    /usr/bin/time -v python scripts/graph_walk.py ${GFA[$c]} $(dirname ${GFA[$c]})/contigs.paths ${GUIDE[$c]} $O/$c/walk > $O/$c/log.txt 2> $O/$c/time.txt || echo "$c FAILED"
    $QUAST -r ${REF[$c]} -o $O/$c/quast -t 8 $O/$c/walk.fasta > /dev/null 2>&1 &
    python bench/graph_method/score_walk_decisions.py ${REF[$c]} $O/$c/walk > $O/$c/decisions_score.txt 2>&1
    wait ) &
done
for g in rat chimp; do
  $QUAST -r $H/ref/hs6_96_101.fa -o $O/untrusted_$g/quast -t 8 $H/out/spades_untrusted_$g/contigs.fasta > /dev/null 2>&1 &
done
wait
row() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} NR==2{print "contigs="$h["# contigs"]" NGA50="$h["NGA50"]" misasm="$h["# misassemblies"]" local="$h["# local misassemblies"]" GF="$h["Genome fraction (%)"]}' $1; }
{ for c in syn3b jkd hs_rat hs_orangutan hs_chimp hs_oracle; do
    echo "walk_$c | $(row $O/$c/quast/transposed_report.tsv) | $(cat $O/$c/decisions_score.txt | tail -1) | $(tail -1 $O/$c/log.txt) | $(grep -o 'Maximum resident set size.*' $O/$c/time.txt) | $(grep -o 'Elapsed.*' $O/$c/time.txt)"
  done
  for g in rat chimp; do echo "spades_untrusted_hs_$g | $(row $O/untrusted_$g/quast/transposed_report.tsv)"; done; } | tee $O/summary.txt
echo EVAL_DONE
