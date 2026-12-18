#!/bin/bash
# Held-out human case, built exactly like bench/human_rat/run_guided.sh but on a window drawn before any
# result existed (pre-registered in claude_log/2026-12-18.html, jill-t34-prereg):
#   chromosome: random.Random(467).choice(chr1-22, X minus chr6 and chr2) -> chr11
#   window:     same RNG stream, randrange(0, len(chr11) - 5 Mb + 1) -> CHM13 chr11:64,290,482-69,290,481
# Guides: chimp and orangutan T2T homologs of human chr11 (chimp chr9, orangutan chr9, both named hsa11; accessions from the NCBI
# datasets sequence_reports; the same lookup reproduces the chr6 accessions used before), rat whole
# genome (reused), CHM13 chr11 itself (oracle). This script builds the case and the baselines only;
# the guide-resolution method is run separately, once the frozen version is settled.
set -euo pipefail
cd "$(dirname "$0")"
source ~/miniconda3/etc/profile.d/conda.sh
T=32
W=ref/hs11_64_69.fa
mkdir -p ref/guides reads out
seqkit() { ~/miniconda3/envs/cs466/bin/seqkit "$@"; }
fetch() {  # accession -> fasta on stdout
  curl -sS --fail -m 3600 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$1&rettype=fasta&retmode=text"
  sleep 1
}
[ -s ref/chm13_chr11.fa ] || { fetch CP068267.2 > ref/chm13_chr11.fa.part; mv ref/chm13_chr11.fa.part ref/chm13_chr11.fa; }
[ -s ref/guides/chimp.fa ] || { fetch CM054443.2 > ref/guides/chimp.fa.part; mv ref/guides/chimp.fa.part ref/guides/chimp.fa; }
[ -s ref/guides/orangutan.fa ] || { fetch CM054688.2 > ref/guides/orangutan.fa.part; mv ref/guides/orangutan.fa.part ref/guides/orangutan.fa; }
[ -e ref/guides/rat.fa ] || ln -s ../../../human_rat/ref/guides/rat.fa ref/guides/rat.fa
[ -e ref/guides/oracle.fa ] || ln -s ../chm13_chr11.fa ref/guides/oracle.fa
[ "$(seqkit fx2tab -n -l ref/chm13_chr11.fa | cut -f2)" = 135127769 ] || { echo 'chr11 length differs from the drawn one'; exit 1; }
grep -c '>' ref/chm13_chr11.fa ref/guides/chimp.fa ref/guides/orangutan.fa
[ -s $W ] || seqkit subseq -r 64290482:69290481 ref/chm13_chr11.fa | sed '1s/.*/>hs11_64_69/' > $W
seqkit stats $W
GUIDES="rat orangutan chimp oracle"

conda activate cs466-guide
# identical read simulation to the chr6 case: 40x of 2x150, 400 bp fragments, 0.1% errors, seed 11
[ -s reads/r1.fq ] || wgsim -N 666667 -1 150 -2 150 -d 400 -s 40 -e 0.001 -r 0 -R 0 -X 0 -S 11 \
    $W reads/r1.fq reads/r2.fq > out/wgsim.log
echo "closeness of each guide to the truth (minimap2 asm20, blocks >= 1 kb: union coverage, gap-compressed identity)"
for g in $GUIDES; do echo "$g $(python ../human_rat/closeness.py ref/guides/$g.fa $W)"; done | tee out/closeness.txt

conda activate cs466
[ -s out/spades/contigs.fasta ] || spades.py --isolate -1 reads/r1.fq -2 reads/r2.fq -o out/spades -t $T > out/spades.stdout 2>&1

conda activate cs466-guide
for g in $GUIDES; do
  [ -s out/ragtag_${g}_default/ragtag.scaffold.fasta ] || \
    ragtag.py scaffold ref/guides/$g.fa out/spades/contigs.fasta -o out/ragtag_${g}_default -t $T -r -w > /dev/null 2>&1
  [ -s out/ragtag_${g}_xs/ragtag.scaffold.fasta ] || \
    ragtag.py scaffold ref/guides/$g.fa out/spades/contigs.fasta -o out/ragtag_${g}_xs -r -w -f 200 \
      --mm2-params "-x asm20 -t $T" > /dev/null 2>&1
done
for d in out/ragtag_*; do
  echo "$(basename $d) $(python ../human_rat/score_joins.py $W out/spades/contigs.fasta $d/ragtag.scaffold.agp)"
done | tee out/joins.txt

# "fake long reads" baseline, as in the chr6 case: SPAdes --untrusted-contigs with the guide region the
# assembled contigs (not the truth) point to
for g in rat chimp; do
  read -r seq lo hi < <(minimap2 -x asm20 -t $T ref/guides/$g.fa out/spades/contigs.fasta 2>/dev/null | awk '$12>=5' |
    python -c "
import sys, collections
h=[l.split('\t') for l in sys.stdin]; c=collections.Counter()
for f in h: c[f[5]]+=int(f[10])
t=c.most_common(1)[0][0]; s=[int(f[7]) for f in h if f[5]==t]; e=[int(f[8]) for f in h if f[5]==t]
pad=int(0.05*(max(e)-min(s))); print(t, max(1,min(s)-pad), max(e)+pad)")
  echo "untrusted $g region: $seq:$lo-$hi" | tee -a out/untrusted_regions.txt
  seqkit grep -p "$seq" ref/guides/$g.fa > ref/contig_chosen_chrom_$g.fa
  seqkit subseq -r $lo:$hi ref/contig_chosen_chrom_$g.fa > ref/untrusted_$g.fa
  [ -s out/spades_untrusted_$g/contigs.fasta ] || ~/miniconda3/envs/cs466/bin/spades.py --isolate -1 reads/r1.fq -2 reads/r2.fq \
      --untrusted-contigs ref/untrusted_$g.fa -o out/spades_untrusted_$g -t $T > out/spades_untrusted_$g.stdout 2>&1
done

conda activate cs466
L=spades; F=out/spades/contigs.fasta
for g in $GUIDES; do for c in default xs; do L="$L,${g}_$c"; F="$F out/ragtag_${g}_$c/ragtag.scaffold.fasta"; done; done
for g in rat chimp; do L="$L,untrusted_$g"; F="$F out/spades_untrusted_$g/contigs.fasta"; done
quast.py -r $W -o out/quast_baselines -t $T -l "$L" $F > out/quast_baselines.log 2>&1
echo BUILD_DONE
