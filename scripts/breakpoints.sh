#!/bin/bash
# For each candidate guide, count rearrangement breakpoints against JKD6159:
# places where two alignment blocks that are adjacent along JKD6159 are NOT
# adjacent, in the same order and strand, along the guide. Tests whether guide
# usefulness is governed by order conservation rather than sequence similarity.
set -uo pipefail
source /home/kagaram2/miniconda3/etc/profile.d/conda.sh
conda activate cs466
cd /data01/kagaram2/Documents/misc/cs466/genome-reconstruction
REF=bench/jkd6159/ref/chromosome.fa
OUT=bench/jkd6159/out/ancestral/breakpoints.tsv
echo -e "genome\tblocks\taligned_bp\tidentity\tbreakpoints\tstrand_flips\tlargest_collinear_bp" > "$OUT"
for g in bench/jkd6159/ancestors/split/*.fa; do
  b=$(basename "$g" .fa)
  minimap2 -x asm20 -c -t 16 "$g" "$REF" 2>/dev/null | python -c "
import sys
B=[]
for line in sys.stdin:
    f=line.split('\t')
    if len(f)<12 or int(f[10])<2000: continue
    B.append((int(f[2]),int(f[3]),f[4],int(f[7]),int(f[8]),int(f[9]),int(f[10])))
if not B:
    print('0\t0\t0\t0\t0\t0'); raise SystemExit
B.sort()
aln=sum(x[6] for x in B); mat=sum(x[5] for x in B)
bp=flip=0; run=B[0][1]-B[0][0]; best=run
for i in range(len(B)-1):
    a,c = B[i],B[i+1]
    same = a[2]==c[2]
    if a[2]=='+': ok = same and 0 <= c[3]-a[4] < 50000
    else:         ok = same and 0 <= a[3]-c[4] < 50000
    if not same: flip+=1
    if ok: run += c[1]-c[0]
    else:  bp+=1; best=max(best,run); run=c[1]-c[0]
best=max(best,run)
print(f'{len(B)}\t{aln}\t{mat/aln:.4f}\t{bp}\t{flip}\t{best}')
" | sed "s|^|$b\t|" >> "$OUT"
done
echo BREAKPOINTS_DONE
