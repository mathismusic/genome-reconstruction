#!/bin/bash
# The frozen method and the GraphAligner baseline on the held-out chr2 case (run after build.sh). Refuses to run anything but the frozen
# scripts/graph_resolve.py. One QUAST run over SPAdes, every baseline and ours, so all are scored alike.
set -euo pipefail
cd "$(dirname "$0")"
FROZEN=1a59fcd35bed13402c9a69b9a007364b
S=../../scripts/graph_resolve.py
[ "$(md5sum < $S | cut -d' ' -f1)" = $FROZEN ] || { echo "scripts/graph_resolve.py is not the frozen version"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh
T=32; W=ref/hs2_33_38.fa; G=out/spades/assembly_graph_with_scaffolds.gfa
GUIDES="rat orangutan chimp oracle"
graphaligner() {  # GraphAligner baseline, the recipe of scripts/ga_human.sh: guide cut into 1 Mb pieces overlapping by 100 kb
  g=$1; conda activate cs466
  python -c "
name, buf, out = None, [], open('out/ga_$g.chunks.fa', 'w')
def flush():
    s = ''.join(buf)
    for i in range(0, max(len(s) - 100000, 1), 900000):
        out.write(f'>{name}:{i}\\n{s[i:i + 1000000]}\\n')
for line in open('ref/guides/$g.fa'):
    if line[0] == '>':
        if name: flush()
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
flush()"
  conda activate cs466-graphaligner
  GraphAligner -g $G -f out/ga_$g.chunks.fa -a out/ga_$g.gaf -x dbg -t 16 > out/ga_$g.log 2>&1
  conda activate cs466
  python ../../scripts/gaf_joins.py out/spades/contigs.paths out/ga_$g.gaf $G out/ga_$g > out/ga_$g.joins.log
  python ../graph_method/score_graph_joins.py $W out/ga_$g 0 > out/ga_$g.score.txt 2>&1
}
for g in $GUIDES; do graphaligner $g & done
conda activate cs466-guide
for g in $GUIDES; do
  ( mkdir -p out/ours_$g
    python $S $G out/spades/contigs.paths ref/guides/$g.fa out/ours_$g/graph > out/ours_$g/log.txt 2>&1 || echo "ours $g FAILED"
    python ../graph_method/score_graph_joins.py $W out/ours_$g/graph 0 > out/ours_$g/joins_score.txt 2>&1 ) &
done
wait
while [ ! -s out/spades_untrusted_chimp/contigs.fasta ]; do sleep 60; done  # build.sh's last SPAdes run may still be going
conda activate cs466
L=spades; F=out/spades/contigs.fasta
for g in $GUIDES; do for c in default xs; do L="$L,ragtag_${g}_$c"; F="$F out/ragtag_${g}_$c/ragtag.scaffold.fasta"; done; done
for g in rat chimp; do L="$L,untrusted_$g"; F="$F out/spades_untrusted_$g/contigs.fasta"; done
for g in $GUIDES; do L="$L,ga_$g,ours_$g"; F="$F out/ga_$g.fasta out/ours_$g/graph.fasta"; done
quast.py -r $W -o out/quast_all -t $T -l "$L" $F > out/quast_all.log 2>&1
for g in $GUIDES; do echo "ours_$g $(tail -1 out/ours_$g/joins_score.txt) | $(grep 'reciprocal' out/ours_$g/log.txt)"; done | tee out/ours_joins.txt
for g in $GUIDES; do echo "ga_$g $(tail -1 out/ga_$g.score.txt)"; done | tee -a out/ours_joins.txt
echo METHOD_DONE
