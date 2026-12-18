#!/bin/bash
# Phase 2: can a guide genome resolve a human short-read assembly?
# Truth: CHM13 chr6:96,000,001-101,000,000 (picked in phase 1 as the window most collinear with rat).
# Reads are simulated from the truth only. Guides: rat (whole genome), chimp and orangutan (chr6
# homolog), human chr6 itself (oracle = best case for guide-ordering). The truth is used only by
# QUAST, score_joins.py and the oracle.
set -euo pipefail
cd "$(dirname "$0")"
source ~/miniconda3/etc/profile.d/conda.sh
T=32
APES=../chm13_mhc/ref/apes
W=ref/hs6_96_101.fa
mkdir -p reads out ref/guides
conda activate cs466-guide

seqkit() { ~/miniconda3/envs/cs466/bin/seqkit "$@"; }
[ -s $W ] || seqkit subseq -r 96000001:101000000 ../chm13_mhc/ref/chm13_chr6.fa | sed '1s/.*/>hs6_96_101/' > $W
[ -s ref/guides/rat.fa ] || zcat ref/rat_mRatBN7.2.fna.gz > ref/guides/rat.fa
[ -s ref/guides/chimp.fa ] || zcat $APES/chimp_pri/chr.fa.gz > ref/guides/chimp.fa
[ -s ref/guides/orangutan.fa ] || zcat $APES/pongo_abe_pri/chr.fa.gz > ref/guides/orangutan.fa
[ -e ref/guides/oracle.fa ] || ln -s ../../../chm13_mhc/ref/chm13_chr6.fa ref/guides/oracle.fa
GUIDES="rat orangutan chimp oracle"

# 40x of 2x150 paired reads, 400 bp fragments, 0.1% substitution errors, no mutations, fixed seed
[ -s reads/r1.fq ] || wgsim -N 666667 -1 150 -2 150 -d 400 -s 40 -e 0.001 -r 0 -R 0 -X 0 -S 11 \
    $W reads/r1.fq reads/r2.fq > out/wgsim.log

echo "closeness of each guide to the truth (minimap2 asm20, blocks >= 1 kb: union coverage, gap-compressed identity)"
for g in $GUIDES; do echo "$g $(python closeness.py ref/guides/$g.fa $W)"; done | tee out/closeness.txt

conda activate cs466
[ -s out/spades/contigs.fasta ] || spades.py --isolate -1 reads/r1.fq -2 reads/r2.fq -o out/spades -t $T > out/spades.stdout 2>&1
QT_QPA_PLATFORM=offscreen Bandage image out/spades/assembly_graph_with_scaffolds.gfa out/spades_graph.png \
    --height 1500 --colour depth --nodewidth 9 --depwidth 0.85 --deppower 0.6 --edgewidth 1.6 --outline 0.4

conda activate cs466-guide
# Two configurations, identical for every guide: RagTag defaults (minimap2 -x asm5, alignments
# >= 1 kb) and a cross-species setting (-x asm20, alignments >= 200 bp), chosen after phase 1 showed
# rat alignments have median length 686 bp.
for g in $GUIDES; do
  ragtag.py scaffold ref/guides/$g.fa out/spades/contigs.fasta -o out/ragtag_${g}_default -t $T -r -w > /dev/null 2>&1
  ragtag.py scaffold ref/guides/$g.fa out/spades/contigs.fasta -o out/ragtag_${g}_xs -r -w -f 200 \
      --mm2-params "-x asm20 -t $T" > /dev/null 2>&1
done
for d in out/ragtag_*; do
  echo "$(basename $d) $(python score_joins.py $W out/spades/contigs.fasta $d/ragtag.scaffold.agp)"
done | tee out/joins.txt

# "Fake long reads" variant: SPAdes --untrusted-contigs with the guide region that the ASSEMBLED
# CONTIGS (not the truth) point to: dominant guide sequence, span of mapq>=5 hits, padded 5%.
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
  ~/miniconda3/envs/cs466/bin/spades.py --isolate -1 reads/r1.fq -2 reads/r2.fq --untrusted-contigs ref/untrusted_$g.fa \
      -o out/spades_untrusted_$g -t $T > out/spades_untrusted_$g.stdout 2>&1
done

# Our scaffolder, unmodified. It needs a single-sequence guide, so rat gets the chromosome the
# contigs point to (chosen above, without the truth). Known handicaps on this data: it treats the
# guide as circular (one wrap junction) and abuts contigs without N gaps.
for g in rat orangutan chimp oracle; do
  G=ref/guides/$g.fa; [ $g = rat ] && G=ref/contig_chosen_chrom_rat.fa
  mkdir -p out/ours_$g
  python ../../scripts/ancestral_scaffold.py out/spades/contigs.fasta $G out/ours_$g/ours > out/ours_$g/log.txt 2>&1 \
    || echo "ours $g FAILED (see out/ours_$g/log.txt)"
done

conda activate cs466
L=spades; F=out/spades/contigs.fasta
for g in $GUIDES; do for c in default xs; do L="$L,${g}_$c"; F="$F out/ragtag_${g}_$c/ragtag.scaffold.fasta"; done; done
for g in rat chimp; do L="$L,untrusted_$g"; F="$F out/spades_untrusted_$g/contigs.fasta"; done
for g in rat orangutan chimp oracle; do [ -s out/ours_$g/ours.fasta ] && { L="$L,ours_$g"; F="$F out/ours_$g/ours.fasta"; }; done
quast.py -r $W -o out/quast_all -t $T -l "$L" $F > out/quast_all.log 2>&1
echo PHASE2_DONE
