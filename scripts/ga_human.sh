#!/bin/bash
# GraphAligner baseline on the human window: each guide cut into 1 Mb pieces overlapping by 100 kb
# (GraphAligner aligns one query per thread; its alignments here are <= tens of kb, well under the overlap).
set -uo pipefail
source /home/kagaram2/miniconda3/etc/profile.d/conda.sh
cd /data01/kagaram2/Documents/misc/cs466/genome-reconstruction
H=bench/human_rat; O=bench/graphaligner/human; mkdir -p $O
for g in oracle chimp orangutan rat; do (
  conda activate cs466
  python -c "
import sys
name, buf, out = None, [], open('$O/$g.chunks.fa', 'w')
def flush():
    s = ''.join(buf)
    for i in range(0, max(len(s) - 100000, 1), 900000):
        out.write(f'>{name}:{i}\n{s[i:i + 1000000]}\n')
for line in open('$H/ref/guides/$g.fa'):
    if line[0] == '>':
        if name: flush()
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
flush()"
  conda activate cs466-graphaligner
  GraphAligner -g $H/out/spades/assembly_graph_with_scaffolds.gfa -f $O/$g.chunks.fa -a $O/$g.gaf -x dbg -t 48 > $O/$g.log 2>&1
  conda activate cs466
  python scripts/gaf_joins.py $H/out/spades/contigs.paths $O/$g.gaf $H/out/spades/assembly_graph_with_scaffolds.gfa $O/$g > $O/$g.joins.log
  python bench/graph_method/score_graph_joins.py $H/ref/hs6_96_101.fa $O/$g 0 > $O/$g.score.txt 2>&1
  quast.py -o $O/q_$g -r $H/ref/hs6_96_101.fa -t 8 --no-plots --no-html --no-icarus $O/$g.fasta > /dev/null 2>&1
  echo "$g: $(grep -o 'consistent joins [0-9]*' $O/$g.joins.log) | $(tail -1 $O/$g.score.txt) | $(awk -F'\t' '/^# misassemblies|^NGA50/{printf "%s=%s ",$1,$2}' $O/q_$g/report.tsv)"
) & done
wait
