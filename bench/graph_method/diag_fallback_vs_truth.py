"""For each end the fallback handles (no guide walk), compare with the truth: is the true neighbour reachable, is
the shortest route the true route, and did the fallback pick the true neighbour. Truth routes come from
out/diag_walk_search/ends.tsv (true junctions aligned to the graph; guide-independent).
usage: diag_fallback_vs_truth.py <fallback_ends.tsv from diag_fallback_ends_dump.py>   -> TSV on stdout"""
import sys
truth = {}
for l in list(open('bench/graph_method/out/diag_walk_search/ends.tsv'))[1:]:
    f = l.rstrip('\n').split('\t')
    truth[f[0]] = (f[1], f[3], int(f[5]) if f[5] else None, int(f[8]) if f[8] else None)
print('end\tdecided\troute_class\tpicked_true_neighbour')
for e, st, pick in (l.rstrip('\n').split('\t') for l in open(sys.argv[1])):
    t = truth.get(e)
    if not t:
        cls = 'no true neighbour'
    elif t[1] == 'not a candidate':
        cls = 'true neighbour not reachable'
    elif t[1] == 'candidate walk is not the true route':
        cls = 'true route longer than shortest' if t[2] and t[3] and t[2] > t[3] else 'true route blocked'
    else:
        cls = 'shortest route is the true route'
    print(f"{e}\t{st}\t{cls}\t{'-' if st == 'undecided' or not t else ('yes' if pick == t[0] else 'no')}")
