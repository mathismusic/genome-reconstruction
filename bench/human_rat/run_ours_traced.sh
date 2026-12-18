#!/bin/bash
set -uo pipefail
cd "$(dirname "$0")"
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
W=ref/hs6_96_101.fa
for g in rat orangutan chimp oracle; do
  ( G=ref/guides/$g.fa; [ $g = rat ] && G=ref/contig_chosen_chrom_rat.fa
    mkdir -p out/ourst_$g
    python trace_ours.py out/spades/contigs.fasta $G out/ourst_$g/ours > out/ourst_$g/log.txt 2>&1 || echo "ours $g FAILED" ) &
done; wait
for g in rat orangutan chimp oracle; do
  cmp -s out/ourst_$g/ours.fasta out/ours_$g/ours.fasta && same=identical || same=DIFFERENT
  echo "ours_$g [$(grep -o '[0-9]* placements$' out/ourst_$g/log.txt), agp $(wc -l < out/ourst_$g/ours.agp), fasta vs untraced: $same] $(python score_joins.py $W out/spades/contigs.fasta out/ourst_$g/ours.agp)"
done | tee out/joins_ours_traced.txt
