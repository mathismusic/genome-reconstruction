import collections, json, sys
exec(open('viz/graph_method/real_graph/pick.py').read().split("rows = []")[0])
import mappy
aln = mappy.Aligner('bench/human_rat/ref/hs6_96_101.fa', preset='asm5')
def where(u):
    o = occ(seq[u])
    if o or len(seq[u]) < 200: return o, 'exact'
    return sorted((h.r_st, '+' if h.strand > 0 else '-') for h in aln.map(seq[u]) if h.q_en - h.q_st >= 0.9 * len(seq[u])), 'aln'
centre, d = sys.argv[1], int(sys.argv[2])
H = hood(centre, d)
print('nodes', len(H))
for u in sorted(H, key=lambda u: -len(seq[u])):
    w, how = where(u)
    print(f'{u:>7s} len {len(seq[u]):7d} dp {dp[u]:6.1f} copies {copies[u]:2d} contigs {contig_of[u]} true[{how}] {[(round(p/1e3,1), s) for p, s in w][:8]}{" ..." if len(w) > 8 else ""}')
print('links:')
for (a, ao), bs in sorted(succ.items()):
    if a in H:
        for b, bo in sorted(bs):
            if b in H and (a, ao) <= (b, flip[bo]): print(f'  {a}{ao} -> {b}{bo}')
for n in sorted({c for u in H for c in contig_of[u]}):
    full = [k for k in paths if k.split('_length')[0] == n][0]
    p = paths[full]
    print(n, 'len', full.split('_length_')[1].split('_')[0], 'path', ' '.join(u + o for u, o in p[:4]), '...' if len(p) > 8 else '', ' '.join(u + o for u, o in p[-4:]) if len(p) > 4 else '')
