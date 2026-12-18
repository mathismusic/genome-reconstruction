#!/bin/bash
# Baseline: SPAdes given the guide as --untrusted-contigs (same reads and settings as our SPAdes runs).
set -uo pipefail
source /home/kagaram2/miniconda3/etc/profile.d/conda.sh
conda activate cs466
cd /data01/kagaram2/Documents/misc/cs466/genome-reconstruction
run() {  # name reads1 reads2 guide truth outdir
  spades.py --isolate -1 "$2" -2 "$3" --untrusted-contigs "$4" -t 32 -m 64 -o "$6" > "$6.stdout" 2>&1
  quast.py -o "$6/quast" -r "$5" -t 16 --no-plots --no-html --no-icarus "$6/contigs.fasta" > /dev/null 2>&1
  echo "$1 done: $(grep -c '^>' "$6/contigs.fasta") contigs"
}
run syn3b bench/syn3b/reads/syn3b_ill50_1.fq.gz bench/syn3b/reads/syn3b_ill50_2.fq.gz \
    ref/syn1.0.fa ref/syn3A.fa out/spades_untrusted_syn1 &
run jkd6159 bench/jkd6159/reads/ill50_1.fq.gz bench/jkd6159/reads/ill50_2.fq.gz \
    bench/jkd6159/ancestors/split/sample_aureus__NZ_AP024738.1.fa bench/jkd6159/ref/chromosome.fa \
    bench/jkd6159/out/spades_untrusted_AP024738 &
wait
