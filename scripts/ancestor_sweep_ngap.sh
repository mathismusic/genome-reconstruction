#!/bin/bash
# For every candidate ancestor: measure its distance to JKD6159, scaffold the
# JKD6159 short-read contigs against it, and score the result against the
# finished JKD6159 chromosome. JKD6159 is complete, so every ancestor-supplied
# constraint can be scored right or wrong.
set -uo pipefail
source /home/kagaram2/miniconda3/etc/profile.d/conda.sh
conda activate cs466
P=/data01/kagaram2/Documents/misc/cs466/genome-reconstruction
cd "$P"
A=bench/jkd6159/ancestors
W=$A/split
OUT=bench/jkd6159/out/ancestral
mkdir -p "$W" "$OUT"

# one file per candidate genome
if [ ! -f "$W/.done" ]; then
  python - <<'PY'
import os, glob
W='bench/jkd6159/ancestors/split'
n=0
for fa in sorted(glob.glob('bench/jkd6159/ancestors/*.fa')):
    grp=os.path.basename(fa)[:-3]
    name=None; buf=[]
    def flush():
        global name,buf,n
        if name and sum(len(x) for x in buf) >= 2_000_000:
            acc=name.split()[0].replace('/','_')
            with open(f'{W}/{grp}__{acc}.fa','w') as fh:
                fh.write('>'+name+'\n'); fh.writelines(s+'\n' for s in buf)
            n+=1
    for line in open(fa):
        if line[0]=='>': flush(); name=line[1:].strip(); buf=[]
        else: buf.append(line.strip())
    flush()
print(f'split into {n} genomes')
PY
  touch "$W/.done"
fi

REF=bench/jkd6159/ref/chromosome.fa
CTG=bench/jkd6159/out/spades50/contigs.fasta
TSV=$OUT/sweep_ngap.tsv
echo -e "genome\tanc_len\taligned_bp\taligned_frac\tidentity\tplacements\tcontigs\tgenome_frac\tmisassemblies\tNGA50\tlargest" > "$TSV"

for g in "$W"/*.fa; do
  b=$(basename "$g" .fa)
  # distance: how much of JKD6159 aligns to this candidate, and at what identity
  read -r abp ident <<< "$(minimap2 -x asm20 -c -t 16 "$g" "$REF" 2>/dev/null \
      | awk '{a+=$11; m+=$10} END{if(a>0) printf "%d %.4f", a, m/a; else print "0 0"}')"
  alen=$(grep -v '^>' "$g" | tr -d '\n' | wc -c)
  afrac=$(awk -v a="$abp" -v r=2818670 'BEGIN{printf "%.4f", a/r}')

  pl=$(python scripts/ancestral_scaffold.py "$CTG" "$g" "$OUT/ngap_$b" 2>/dev/null \
       | awk '/placements$/{print $4}')
  [ -s "$OUT/ngap_$b.fasta" ] || { echo -e "$b\t$alen\t$abp\t$afrac\t$ident\tFAIL" >> "$TSV"; continue; }

  quast.py -o "$OUT/qn_$b" -r "$REF" -t 16 --no-plots --no-html --no-icarus \
           "$OUT/ngap_$b.fasta" > /dev/null 2>&1
  R="$OUT/qn_$b/report.tsv"
  get () { awk -F'\t' -v k="$1" '$1==k{print $2}' "$R"; }
  echo -e "$b\t$alen\t$abp\t$afrac\t$ident\t${pl:-NA}\t$(get '# contigs')\t$(get 'Genome fraction (%)')\t$(get '# misassemblies')\t$(get 'NGA50')\t$(get 'Largest contig')" >> "$TSV"
  cp "$OUT/qn_$b/contigs_reports/misassemblies_report.tsv" "$OUT/mis_$b.tsv" 2>/dev/null; rm -rf "$OUT/qn_$b"
  echo "done $b"
done
echo SWEEP_DONE
