#!/bin/bash
# Phase 1 of the human-window / guide experiment (run on cm001).
# 1) rat genome mRatBN7.2 (RefSeq GCF_015227675.2) as a guide; the ape chr6 homologs are already in
#    bench/chm13_mhc/ref/apes. 2) a separate env for RagTag + wgsim so cs466 is untouched.
# 3) a synteny map of CHM13 chr6 against the whole rat genome, used ONLY to pick a test window
#    (scope condition: a region the guide is syntenic with), never by the method itself.
set -euo pipefail
cd "$(dirname "$0")"
source ~/miniconda3/etc/profile.d/conda.sh
R=ref/rat_mRatBN7.2.fna.gz
if [ ! -s $R ]; then
  curl -sS --fail -o $R.part https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/015/227/675/GCF_015227675.2_mRatBN7.2/GCF_015227675.2_mRatBN7.2_genomic.fna.gz
  mv $R.part $R
fi
echo "rat: $(stat -c %s $R) bytes"
if ! conda env list | grep -q '^cs466-guide '; then
  conda create -y -n cs466-guide --override-channels -c conda-forge -c bioconda --strict-channel-priority \
    ragtag wgsim minimap2 last > out/env_create.log 2>&1
fi
conda activate cs466-guide
ragtag.py --version; minimap2 --version; command -v wgsim lastal
/usr/bin/time -v -o out/chr6_vs_rat.time minimap2 -x asm20 -c -t 32 $R ../chm13_mhc/ref/chm13_chr6.fa > out/chr6_vs_rat.paf 2> out/chr6_vs_rat.log
echo "paf lines: $(wc -l < out/chr6_vs_rat.paf)"
echo PHASE1_DONE
