import sys, collections
# QUAST all_alignments_*.tsv -> census of breaks between consecutive aligned blocks
path, reflen = sys.argv[1], int(sys.argv[2])
refname = sys.argv[3] if len(sys.argv)>3 else None
iv=[]
for line in open(path):
    f=line.rstrip('\n').split('\t')
    if len(f)<7 or f[0] in ('S1','CONTIG') or not f[0].lstrip('-').isdigit(): continue
    s1,e1=int(f[0]),int(f[1]); ref=f[4]; ctg=f[5]; idy=float(f[6])
    if refname and ref!=refname: continue
    iv.append((min(s1,e1), max(s1,e1), ctg, idy))
iv.sort()
print(f"aligned blocks: {len(iv)}   reference length: {reflen}")
cov=sum(b-a+1 for a,b,_,_ in iv)
print(f"sum of block lengths: {cov} ({100*cov/reflen:.2f}% of reference, before merging overlaps)")
# gaps between consecutive blocks, circularised
gaps=[]
for i in range(len(iv)):
    a,b,c,_ = iv[i]
    if i+1 < len(iv):
        na,nb,nc,_ = iv[i+1]
        g = na - b - 1
    else:
        na,nc = iv[0][0]+reflen, iv[0][2]
        g = na - b - 1
    gaps.append((g, c, nc, b, na if i+1<len(iv) else na-reflen))
bins = collections.Counter()
def lab(g):
    if g < -500: return 'overlap > 500 bp'
    if g < -50:  return 'overlap 51-500 bp'
    if g < 0:    return 'overlap 1-50 bp'
    if g == 0:   return 'exact abutment (0 bp)'
    if g <= 50:  return 'gap 1-50 bp'
    if g <= 500: return 'gap 51-500 bp'
    if g <= 5000:return 'gap 501-5000 bp'
    return 'gap > 5000 bp'
for g,*_ in gaps: bins[lab(g)] += 1
order=['overlap > 500 bp','overlap 51-500 bp','overlap 1-50 bp','exact abutment (0 bp)',
       'gap 1-50 bp','gap 51-500 bp','gap 501-5000 bp','gap > 5000 bp']
print(f"\n{'junction class':<24}{'count':>7}{'share':>9}   interpretation")
interp={'overlap > 500 bp':'shared sequence in both contigs -> AMBIGUITY',
 'overlap 51-500 bp':'shared sequence in both contigs -> AMBIGUITY',
 'overlap 1-50 bp':'marginal overlap -> AMBIGUITY',
 'exact abutment (0 bp)':'clean break, nothing lost -> AMBIGUITY',
 'gap 1-50 bp':'tiny loss -> ambiguity or short low-complexity',
 'gap 51-500 bp':'reference sequence MISSING',
 'gap 501-5000 bp':'reference sequence MISSING',
 'gap > 5000 bp':'reference sequence MISSING'}
n=len(gaps)
for k in order:
    if bins[k]: print(f"{k:<24}{bins[k]:>7}{100*bins[k]/n:>8.1f}%   {interp[k]}")
amb=sum(bins[k] for k in order[:4]); mis=sum(bins[k] for k in order[4:])
print(f"\nAMBIGUITY-type junctions (overlap or abutment): {amb}  ({100*amb/n:.1f}%)")
print(f"MISSING-sequence junctions (positive gap):      {mis}  ({100*mis/n:.1f}%)")
tot_missing=sum(g for g,*_ in gaps if g>0)
print(f"total bases in positive gaps: {tot_missing}  ({100*tot_missing/reflen:.2f}% of reference)")
big=sorted([x for x in gaps if x[0]>500], reverse=True)[:12]
print(f"\nlargest {len(big)} missing-sequence gaps (gap bp, ref start..end of gap):")
for g,c,nc,endprev,startnext in big:
    print(f"   {g:>7} bp   {endprev+1}..{startnext-1}")
