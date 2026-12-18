#!/bin/bash
# Which junctions could a real guide have resolved? The joins v8 makes with the true genome as guide are the
# junctions the assembly graph can resolve; score them again with each real guide and record its evidence.
cd "$(dirname "$0")/../.."
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cs466-guide
O=bench/final/out/guide_backing; mkdir -p $O
one() {
  read -r c m p t circ sp g <<< "$1"
  base=${c%_oracle}
  for gp in $(ls $(dirname $g)/*.fa | grep -vE 'oracle|untrusted|contig_chosen|window|chm13|dmel'); do
    gn=$(basename $gp .fa); d=$O/${base}_$gn; mkdir -p $d
    cp $p.anchors.fa $d/oracle.anchors.fa; cp $p.joins.tsv $d/oracle.joins.tsv
    python bench/graph_method/score_graph_joins_v2.py $t $d/oracle $circ $sp/assembly_graph_with_scaffolds.gfa $sp/contigs.paths $gp > $d/log.txt 2>&1 &
  done; wait
}
export -f one; export O
grep -E '_oracle v8 ' bench/graph_method/out/score_v2_jobs.txt | xargs -P 5 -I{} bash -c 'one "{}"'
echo BACKING_DONE
