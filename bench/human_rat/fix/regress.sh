#!/bin/bash
# Old vs new ancestral_scaffold.py on every case we have, all runs in parallel, then QUAST in parallel.
set -uo pipefail
cd "$(dirname "$0")/../../.."          # repo root
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
O=bench/human_rat/out/fix_regress; mkdir -p $O
H=bench/human_rat
declare -A CTG GUIDE REF
CTG[syn3b]=out/spades50/contigs.fasta;             GUIDE[syn3b]=ref/syn1.0.fa;   REF[syn3b]=ref/syn3A.fa
CTG[jkd]=bench/jkd6159/out/spades50/contigs.fasta;  GUIDE[jkd]=bench/jkd6159/ancestors/split/sample_aureus__NZ_AP024738.1.fa; REF[jkd]=bench/jkd6159/ref/chromosome.fa
for g in rat orangutan chimp oracle; do
  CTG[hs_$g]=$H/out/spades/contigs.fasta; GUIDE[hs_$g]=$H/ref/guides/$g.fa; REF[hs_$g]=$H/ref/hs6_96_101.fa
done
GUIDE[hs_rat]=$H/ref/contig_chosen_chrom_rat.fa
declare -A SCRIPT=([old]=$H/fix/ancestral_scaffold_before_fix.py [new]=scripts/ancestral_scaffold.py)
for c in "${!CTG[@]}"; do for v in old new; do
  ( mkdir -p $O/${v}_$c
    SCAFFOLD_SCRIPT=${SCRIPT[$v]} python $H/trace_ours.py ${CTG[$c]} ${GUIDE[$c]} $O/${v}_$c/ours > $O/${v}_$c/log.txt 2>&1 || echo "$v $c FAILED"
    ~/miniconda3/envs/cs466/bin/quast.py -r ${REF[$c]} -o $O/${v}_$c/quast -t 8 $O/${v}_$c/ours.fasta > /dev/null 2>&1 ) &
done; done; wait
for c in syn3b jkd hs_rat hs_orangutan hs_chimp hs_oracle; do for v in old new; do
  d=$O/${v}_$c; r=$d/quast/transposed_report.tsv
  m=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i} NR==2{print "misasm="$h["# misassemblies"]" local="$h["# local misassemblies"]" NGA50="$h["NGA50"]" GF="$h["Genome fraction (%)"]}' $r)
  j=$(python $H/score_joins.py ${REF[$c]} ${CTG[$c]} $d/ours.agp 2>/dev/null | cut -d' ' -f1-3)
  echo "$c $v | $(grep -o '[0-9]* placements.*' $d/log.txt) | len=$(grep -o 'resolved length [0-9]*' $d/log.txt | cut -d' ' -f3) | $m | $j"
done; done | tee $O/summary.txt
echo REGRESS_DONE
