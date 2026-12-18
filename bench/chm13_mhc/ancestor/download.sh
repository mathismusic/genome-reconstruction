#!/bin/bash
# Download the chromosome homologous to human chr6 (named chr5_*_hsa6 in the T2T ape assemblies)
# from NCBI nuccore via E-utilities efetch. Accessions taken from the NCBI datasets
# sequence_reports of each assembly (see README notes in the report).
# Output: bench/chm13_mhc/ref/apes/<name>/chr.fa.gz  (one new directory per file).
set -euo pipefail
OUT=$(cd "$(dirname "$0")/../ref/apes" && pwd)
# name  sequence-accession  (assembly)
while read -r name acc; do
  [ -z "$name" ] && continue
  d="$OUT/$name"; mkdir -p "$d"
  if [ -s "$d/chr.fa.gz" ]; then echo "have $name"; continue; fi
  echo "fetch $name $acc"
  curl -sS --fail -m 3600 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=fasta&retmode=text" \
    | gzip -c > "$d/chr.fa.gz.part"
  mv "$d/chr.fa.gz.part" "$d/chr.fa.gz"
  sleep 1
done <<LIST
chimp_pri    CM054439.2
gorilla_pri  CM055451.2
pongo_pyg_pri CM054635.2
pongo_abe_pri CM054684.2
bonobo_pri   CM055477.2
chimp_alt    CM054416.2
gorilla_alt  CM054563.2
pongo_pyg_alt CM054612.2
pongo_abe_alt CM054661.2
bonobo_alt   CM054489.2
LIST
echo done
