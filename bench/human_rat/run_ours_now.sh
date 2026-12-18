#!/bin/bash
# Same "ours" step as run_guided.sh, run early in parallel, plus join scoring and a QUAST of RagTag vs ours.
set -uo pipefail
cd "$(dirname "$0")"
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
W=ref/hs6_96_101.fa
for g in rat orangutan chimp oracle; do
  ( G=ref/guides/$g.fa; [ $g = rat ] && G=ref/contig_chosen_chrom_rat.fa
    mkdir -p out/ours_$g
    python ../../scripts/ancestral_scaffold.py out/spades/contigs.fasta $G out/ours_$g/ours > out/ours_$g/log.txt 2>&1 || echo "ours $g FAILED"
    python ours_order.py out/spades/contigs.fasta out/ours_$g/ours.fasta > out/ours_$g/order.agp 2> out/ours_$g/order.err ) &
done; wait
for g in rat orangutan chimp oracle; do
  echo "ours_$g [$(grep -o '[0-9]* placements$' out/ours_$g/log.txt), $(cat out/ours_$g/order.err)] $(python score_joins.py $W out/spades/contigs.fasta out/ours_$g/order.agp)"
done | tee out/joins_ours.txt
conda activate cs466
L=spades; F=out/spades/contigs.fasta
for g in rat orangutan chimp oracle; do
  L="$L,ragtag_${g}_default,ragtag_${g}_xs,ours_$g"
  F="$F out/ragtag_${g}_default/ragtag.scaffold.fasta out/ragtag_${g}_xs/ragtag.scaffold.fasta out/ours_$g/ours.fasta"
done
quast.py -r $W -o out/quast_ragtag_vs_ours -t 32 -l "$L" $F > out/quast_ragtag_vs_ours.log 2>&1
echo OURS_DONE
