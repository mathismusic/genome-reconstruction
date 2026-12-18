#!/bin/bash
# Complete Staphylococcus chromosomes spanning a range of relatedness to JKD6159.
# One esearch + one efetch per group: fewer requests, and NCBI rate limits are 3/s
# without an API key. Strain identity is read from the FASTA headers afterwards.
set -uo pipefail
D=/data01/kagaram2/Documents/misc/cs466/genome-reconstruction/bench/jkd6159/ancestors
E="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
mkdir -p "$D"

fetch () {   # $1 = term, $2 = retmax, $3 = basename
  ids=$(curl -s --max-time 120 "$E/esearch.fcgi?db=nuccore&term=$1&retmax=$2&sort=relevance" \
        | grep -oE '<Id>[0-9]+</Id>' | sed 's/<[^>]*>//g' | tr '\n' ',' | sed 's/,$//')
  if [ -z "$ids" ]; then echo "$3: no ids"; return 0; fi
  sleep 1
  curl -s --max-time 600 "$E/efetch.fcgi?db=nuccore&id=$ids&rettype=fasta&retmode=text" > "$D/$3.fa"
  n=$(grep -c '^>' "$D/$3.fa" || true)
  echo "$3: $n sequences, $(wc -c < "$D/$3.fa") bytes"
  sleep 1
}

L='+AND+complete+genome%5BTitle%5D'
fetch "%22Staphylococcus+aureus%22%5BOrganism%5D${L}+AND+2600000%3A3100000%5BSLEN%5D" 60 sample_aureus
fetch "%22Staphylococcus+argenteus%22%5BOrganism%5D${L}+AND+2500000%3A3100000%5BSLEN%5D" 4 out_argenteus
fetch "%22Staphylococcus+schleiferi%22%5BOrganism%5D${L}+AND+2300000%3A2900000%5BSLEN%5D" 2 out_schleiferi
fetch "%22Staphylococcus+epidermidis%22%5BOrganism%5D${L}+AND+2300000%3A2800000%5BSLEN%5D" 4 out_epidermidis
fetch "%22Staphylococcus+haemolyticus%22%5BOrganism%5D${L}+AND+2300000%3A2900000%5BSLEN%5D" 3 out_haemolyticus
echo FETCH_DONE
