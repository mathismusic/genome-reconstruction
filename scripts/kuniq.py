import sys
fa = sys.argv[1]; ks = [int(x) for x in sys.argv[2].split(',')]
seqs={}; name=None; buf=[]
for line in open(fa):
    if line[0]=='>':
        if name: seqs[name]=''.join(buf)
        name=line[1:].split()[0]; buf=[]
    else: buf.append(line.strip().upper())
if name: seqs[name]=''.join(buf)
comp=str.maketrans('ACGT','TGCA')
out={}
for k in ks:
    cnt={}
    for s in seqs.values():
        n=len(s); ext=s+s[:k-1]          # circular
        for i in range(n):
            w=ext[i:i+k]
            r=w.translate(comp)[::-1]
            h=hash(w if w<r else r)
            cnt[h]=cnt.get(h,0)+1
    for nm,s in seqs.items():
        n=len(s); ext=s+s[:k-1]
        flag=bytearray(n)
        for i in range(n):
            w=ext[i:i+k]; r=w.translate(comp)[::-1]
            if cnt[hash(w if w<r else r)]>1: flag[i]=1
        out[(k,nm)]=flag
        amb=sum(flag)
        print(f"k={k:<4} {nm:<12} length {n}   non-unique k-mer positions: {amb} ({100*amb/n:.2f}%)")
import pickle
pickle.dump({k:bytes(v) for k,v in out.items()}, open(sys.argv[3],'wb'))
