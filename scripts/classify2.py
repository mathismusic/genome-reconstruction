import sys
paf, aln, reflen = sys.argv[1], sys.argv[2], int(sys.argv[3])
refname = sys.argv[4] if len(sys.argv)>4 else None
MINLEN, MINPERIOD = 200, 500

seg=[]; kept=0; rej=0
for line in open(paf):
    f=line.split('\t')
    if len(f)<12: continue
    qs,qe,st,ts,te = int(f[2]),int(f[3]),f[4],int(f[7]),int(f[8])
    if qe-qs < MINLEN: continue
    ov = max(0, min(qe,te)-max(qs,ts))
    ovfrac = ov/min(qe-qs, te-ts)
    period = min(abs(qs-ts), abs(qe-te))
    # a self-alignment marks a repeat unless it is just the diagonal: heavily
    # overlapping intervals at a period too short to be a real tandem unit
    if ovfrac > 0.5 and period < MINPERIOD:
        rej += 1; continue
    kept += 1; seg.append((qs,qe))
def union(iv):
    iv=sorted(iv); out=[]
    for a,b in iv:
        if out and a<=out[-1][1]: out[-1][1]=max(out[-1][1],b)
        else: out.append([a,b])
    return out
rep=union(seg); repbp=sum(b-a for a,b in rep)
print(f"self-alignments: {kept} kept as repeat evidence, {rej} rejected as diagonal")
print(f"repeated reference positions: {repbp} bp in {len(rep)} blocks ({100*repbp/reflen:.2f}% of the genome)")
ln=sorted(b-a for a,b in rep)
print(f"repeat block lengths: max {ln[-1]}, median {ln[len(ln)//2]}, min {ln[0]}")
def repfrac(a,b):
    if b<=a: return 0.0
    return sum(max(0,min(b,y)-max(a,x)) for x,y in rep)/(b-a)
iv=[]
for line in open(aln):
    f=line.rstrip('\n').split('\t')
    if len(f)<7 or f[0] in ('S1','CONTIG') or not f[0].lstrip('-').isdigit(): continue
    if refname and f[4]!=refname: continue
    iv.append((min(int(f[0]),int(f[1])), max(int(f[0]),int(f[1]))))
iv.sort()
gaps=[]
for i in range(len(iv)):
    b=iv[i][1]; na = iv[i+1][0] if i+1<len(iv) else iv[0][0]+reflen
    if na-b-1>0: gaps.append((na-b-1, b, min(na-1,reflen)))
tot=sum(g for g,_,_ in gaps)
cls={'collapsed repeat (>=50% repeated)':[],'partly repeated (10-50%)':[],'unique sequence missing (<10%)':[]}
for g,a,b in gaps:
    fr=repfrac(a,b)
    k='collapsed repeat (>=50% repeated)' if fr>=.5 else ('partly repeated (10-50%)' if fr>=.1 else 'unique sequence missing (<10%)')
    cls[k].append((g,a,b,fr))
print(f"\npositive-gap junctions: {len(gaps)}, total {tot} bp ({100*tot/reflen:.2f}% of the genome)\n")
print(f"{'class':<36}{'gaps':>6}{'bp':>9}{'share of missing bp':>22}")
for k,v in cls.items():
    bp=sum(x[0] for x in v); print(f"{k:<36}{len(v):>6}{bp:>9}{100*bp/tot:>21.1f}%")
print("\nlargest gaps, repeated fraction:")
for g,a,b in sorted(gaps,reverse=True)[:14]:
    print(f"   {g:>7} bp  {a+1}..{b}   repfrac {repfrac(a,b):.2f}")
print("\nsize profile of the 'unique sequence missing' gaps:")
u=sorted(x[0] for x in cls['unique sequence missing (<10%)'])
if u: print(f"   n={len(u)}  total={sum(u)} bp  median={u[len(u)//2]}  max={u[-1]}  >=500bp: {sum(1 for x in u if x>=500)}")
