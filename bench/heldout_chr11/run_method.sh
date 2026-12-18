#!/bin/bash
# Frozen v7 (scripts/graph_resolve.py), frozen v8 (bench/graph_method/graph_resolve_v8.py) and the GraphAligner baseline on the
# held-out chr11 case (run after build.sh's SPAdes and RagTag steps). Refuses any method file but the frozen ones. One QUAST run
# over SPAdes, every baseline, v7 and v8, so all are scored alike.
set -euo pipefail
cd "$(dirname "$0")"
V7=../../scripts/graph_resolve.py; V8=../graph_method/graph_resolve_v8.py
[ "$(md5sum < $V7 | cut -d' ' -f1)" = 1a59fcd35bed13402c9a69b9a007364b ] || { echo "scripts/graph_resolve.py is not frozen v7"; exit 1; }
[ "$(md5sum < $V8 | cut -d' ' -f1)" = 0661d84c4581b0df764f73e21b849a47 ] || { echo "graph_resolve_v8.py is not frozen v8"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh
T=32; W=ref/hs11_64_69.fa; G=out/spades/assembly_graph_with_scaffolds.gfa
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
for v in ours:$V7 v8:$V8; do for g in $GUIDES; do
  ( d=out/${v%%:*}_$g; mkdir -p $d
    python ${v#*:} $G out/spades/contigs.paths ref/guides/$g.fa $d/graph > $d/log.txt 2>&1 || echo "$d FAILED"
    python ../graph_method/score_graph_joins.py $W $d/graph 0 > $d/joins_score.txt 2>&1 ) &
done; done
wait
echo JOINS_DONE
for g in ours v8; do for x in $GUIDES; do echo "${g}_$x $(tail -1 out/${g}_$x/joins_score.txt) | $(grep reciprocal out/${g}_$x/log.txt)"; done; done | tee out/ours_joins.txt
for g in $GUIDES; do echo "ga_$g $(tail -1 out/ga_$g.score.txt)"; done | tee -a out/ours_joins.txt
while [ ! -s out/spades_untrusted_chimp/contigs.fasta ]; do sleep 60; done  # build.sh's last SPAdes run may still be going
conda activate cs466
L=spades; F=out/spades/contigs.fasta
for g in $GUIDES; do for c in default xs; do L="$L,ragtag_${g}_$c"; F="$F out/ragtag_${g}_$c/ragtag.scaffold.fasta"; done; done
for g in rat chimp; do L="$L,untrusted_$g"; F="$F out/spades_untrusted_$g/contigs.fasta"; done
for g in $GUIDES; do L="$L,ga_$g,ours_$g,v8_$g"; F="$F out/ga_$g.fasta out/ours_$g/graph.fasta out/v8_$g/graph.fasta"; done
quast.py -r $W -o out/quast_all -t $T -l "$L" $F > out/quast_all.log 2>&1
echo METHOD_DONE
