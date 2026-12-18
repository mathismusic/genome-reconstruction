#!/bin/bash
# score_graph_joins.py (v1) and score_graph_joins_v2.py on every method's joins, every case; 12 at a time.
# Writes bench/graph_method/out/score_v2_summary.txt. Reporting only: no method output is changed.
set -uo pipefail
cd "$(dirname "$0")/../.."
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
O=bench/graph_method/out; H=bench/human_rat; D=bench/drosophila; D2=bench/drosophila2; C2=bench/heldout_chr2; C11=bench/heldout_chr11
[ -s bench/graphaligner/jkd_gajoins.joins.tsv ] || python scripts/gaf_joins.py bench/jkd6159/out/spades50/contigs.paths \
    bench/graphaligner/jkd_AP024738.gaf bench/jkd6159/out/spades50/assembly_graph_with_scaffolds.gfa bench/graphaligner/jkd_gajoins > /dev/null
JOBS=$O/score_v2_jobs.txt; : > $JOBS
job() { echo "$1 $2 $3 $4 $5 $6 $7" >> $JOBS; }  # case method prefix truth circular spades-dir guide
for m in v7:$O/v7_syn3b/graph v8:$O/v8route1_syn3b/graph ga:bench/graphaligner/syn3b_ga; do
  job syn3b ${m%%:*} ${m#*:} ref/syn3A.fa 1 out/spades50 ref/syn1.0.fa; done
for m in v7:$O/v7_jkd/graph v8:$O/v8route1_jkd/graph ga:bench/graphaligner/jkd_gajoins; do
  job jkd ${m%%:*} ${m#*:} bench/jkd6159/ref/chromosome.fa 1 bench/jkd6159/out/spades50 bench/jkd6159/ancestors/split/sample_aureus__NZ_AP024738.1.fa; done
for g in rat orangutan chimp oracle; do
  for m in v7:$O/v7_hs_$g/graph v8:$O/v8route1_hs_$g/graph ga:bench/graphaligner/human/$g; do
    job hs6_$g ${m%%:*} ${m#*:} $H/ref/hs6_96_101.fa 0 $H/out/spades $H/ref/guides/$g.fa; done
  for m in v7:$C2/out/ours_$g/graph v8:$C2/out/v8_$g/graph ga:$C2/out/ga_$g; do
    job chr2_$g ${m%%:*} ${m#*:} $C2/ref/hs2_33_38.fa 0 $C2/out/spades $C2/ref/guides/$g.fa; done
  if [ -e $C11/out/ga_$g.joins.tsv ]; then
    for m in v7:$C11/out/ours_$g/graph v8:$C11/out/v8_$g/graph ga:$C11/out/ga_$g; do
      job chr11_$g ${m%%:*} ${m#*:} $C11/ref/hs11_64_69.fa 0 $C11/out/spades $C11/ref/guides/$g.fa; done
  fi
done
for g in dyak dsim oracle; do
  for m in v7:$O/v7_fly_$g/graph v8:$O/v8route1_fly_$g/graph ga:$D/out/ga_$g; do
    job fly_$g ${m%%:*} ${m#*:} $D/ref/window.fa 0 $D/out/spades $D/ref/$g.fa; done
  for m in v8:$D2/out/ours_$g/graph ga:$D2/out/ga_$g; do  # fly2 was run with frozen v8 only
    job fly2_$g ${m%%:*} ${m#*:} $D2/ref/window.fa 0 $D2/out/spades $D2/ref/$g.fa; done
done
FP=$O/forced_pairs  # jack's graph-forced pairs (each end reaches only the other anchor within 20 kb), shortest walk
job syn3b forced $FP/syn3b ref/syn3A.fa 1 out/spades50 ref/syn1.0.fa
job jkd forced $FP/jkd bench/jkd6159/ref/chromosome.fa 1 bench/jkd6159/out/spades50 bench/jkd6159/ancestors/split/sample_aureus__NZ_AP024738.1.fa
job hs6 forced $FP/hs6 $H/ref/hs6_96_101.fa 0 $H/out/spades $H/ref/guides/chimp.fa
job chr2 forced $FP/chr2 $C2/ref/hs2_33_38.fa 0 $C2/out/spades $C2/ref/guides/chimp.fa
job chr11 forced $FP/chr11 $C11/ref/hs11_64_69.fa 0 $C11/out/spades $C11/ref/guides/chimp.fa
job fly forced $FP/fly_dyak $D/ref/window.fa 0 $D/out/spades $D/ref/dyak.fa
job fly2 forced $FP/fly2_dyak $D2/ref/window.fa 0 $D2/out/spades $D2/ref/dyak.fa
run() {
  read -r c m p t circ s g <<< "$1"
  python bench/graph_method/score_graph_joins.py $t $p $circ > $p.score_v1.txt 2>&1
  python bench/graph_method/score_graph_joins_v2.py $t $p $circ $s/assembly_graph_with_scaffolds.gfa $s/contigs.paths $g > $p.score_v2.txt 2>&1 || echo "$c $m FAILED"
  python bench/graph_method/diag_true_length_route.py $t $p $s/assembly_graph_with_scaffolds.gfa $s/contigs.paths $g $circ > $p.route.txt 2>&1 || echo "$c $m route FAILED"
}
export -f run
xargs -P 12 -I{} bash -c 'run "{}"' < $JOBS
while read -r c m p _; do
  echo "== $c $m | v1: $(tail -1 $p.score_v1.txt) | route: $(tail -1 $p.route.txt)"
  cat $p.score_v2.txt
done < $JOBS > $O/score_v2_summary.txt
echo SCORE_V2_DONE
