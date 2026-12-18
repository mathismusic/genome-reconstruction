#!/bin/bash
# Held-out organism (pre-registered in claude_log/2026-12-18.html, block jack-prereg): RefSeq reference genomes.
set -euo pipefail
cd "$(dirname "$0")/ref"
for acc in GCF_000001215.4:dmel GCF_016746395.2:dsim GCF_016746365.2:dyak; do
  a=${acc%%:*}; n=${acc##*:}
  [ -s $n.fa ] && continue
  curl -sS --fail --max-time 1800 -o $n.zip "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$a/download?include_annotation_type=GENOME_FASTA"
  unzip -o -q $n.zip -d $n.unz && cat $n.unz/ncbi_dataset/data/$a/*.fna > $n.fa && rm -rf $n.zip $n.unz
  echo "$n $a $(grep -c '>' $n.fa) sequences, $(stat -c %s $n.fa) bytes"
done
