#!/bin/bash
# Held-out organism case (pre-registered in claude_log/2026-12-18.html, block jack-prereg), built like
# bench/heldout_chr2/build.sh. Truth: D. melanogaster 2L:3,059,317-8,059,317 (draw_window.py, seed 466).
# Guides: D. simulans and D. yakuba whole genomes (closeness 0.9745/0.9451 and 0.8069/0.9005, both pass the
# pre-registered coverage >= 0.50), the 2L arm itself (oracle). Builds the case and every baseline: SPAdes,
# RagTag default/xs, SPAdes --untrusted-contigs, GraphAligner joins. The method runs in run_method.sh.
set -euo pipefail
cd "$(dirname "$0")"
source ~/miniconda3/etc/profile.d/conda.sh
T=32; W=ref/window.fa; GUIDES="dyak dsim oracle"; ROOT=../..
mkdir -p reads out
seqkit() { ~/miniconda3/envs/cs466/bin/seqkit "$@"; }
conda activate cs466-guide
[ -s reads/r1.fq ] || wgsim -N 666667 -1 150 -2 150 -d 400 -s 40 -e 0.001 -r 0 -R 0 -X 0 -S 11 \
    $W reads/r1.fq reads/r2.fq > out/wgsim.log
conda activate cs466
[ -s out/spades/contigs.fasta ] || spades.py --isolate -1 reads/r1.fq -2 reads/r2.fq -o out/spades -t $T > out/spades.stdout 2>&1
G=out/spades/assembly_graph_with_scaffolds.gfa

ragtag() {
  conda activate cs466-guide
  for g in $GUIDES; do
    [ -s out/ragtag_${g}_default/ragtag.scaffold.fasta ] || \
      ragtag.py scaffold ref/$g.fa out/spades/contigs.fasta -o out/ragtag_${g}_default -t 8 -r -w > /dev/null 2>&1
    [ -s out/ragtag_${g}_xs/ragtag.scaffold.fasta ] || \
      ragtag.py scaffold ref/$g.fa out/spades/contigs.fasta -o out/ragtag_${g}_xs -r -w -f 200 --mm2-params "-x asm20 -t 8" > /dev/null 2>&1
  done
  for d in out/ragtag_*; do echo "$(basename $d) $(python ../human_rat/score_joins.py $W out/spades/contigs.fasta $d/ragtag.scaffold.agp)"; done > out/joins.txt
}
untrusted() {  # g: SPAdes with the guide region the assembled contigs point to, as in the human cases
  conda activate cs466-guide; g=$1
  read -r seq lo hi < <(minimap2 -x asm20 -t 8 ref/$g.fa out/spades/contigs.fasta 2>/dev/null | awk '$12>=5' |
    python -c "
import sys, collections
h=[l.split('\t') for l in sys.stdin]; c=collections.Counter()
for f in h: c[f[5]]+=int(f[10])
t=c.most_common(1)[0][0]; s=[int(f[7]) for f in h if f[5]==t]; e=[int(f[8]) for f in h if f[5]==t]
pad=int(0.05*(max(e)-min(s))); print(t, max(1,min(s)-pad), max(e)+pad)")
  echo "untrusted $g region: $seq:$lo-$hi" >> out/untrusted_regions.txt
  seqkit grep -p "$seq" ref/$g.fa | seqkit subseq -r $lo:$hi > ref/untrusted_$g.fa
  [ -s out/spades_untrusted_$g/contigs.fasta ] || ~/miniconda3/envs/cs466/bin/spades.py --isolate -1 reads/r1.fq -2 reads/r2.fq \
      --untrusted-contigs ref/untrusted_$g.fa -o out/spades_untrusted_$g -t 8 > out/spades_untrusted_$g.stdout 2>&1
}
graphaligner() {  # g: guide cut into 1 Mb pieces overlapping by 100 kb, as in scripts/ga_human.sh
  g=$1; conda activate cs466
  python -c "
name, buf, out = None, [], open('out/ga_$g.chunks.fa', 'w')
def flush():
    s = ''.join(buf)
    for i in range(0, max(len(s) - 100000, 1), 900000):
        out.write(f'>{name}:{i}\n{s[i:i + 1000000]}\n')
for line in open('ref/$g.fa'):
    if line[0] == '>':
        if name: flush()
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
flush()"
  conda activate cs466-graphaligner
  GraphAligner -g $G -f out/ga_$g.chunks.fa -a out/ga_$g.gaf -x dbg -t 16 > out/ga_$g.log 2>&1
  conda activate cs466
  python $ROOT/scripts/gaf_joins.py out/spades/contigs.paths out/ga_$g.gaf $G out/ga_$g > out/ga_$g.joins.log
  python ../graph_method/score_graph_joins.py $W out/ga_$g 0 > out/ga_$g.score.txt 2>&1
}
ragtag & untrusted dsim & untrusted dyak &
for g in $GUIDES; do graphaligner $g & done
wait
echo BUILD_DONE
