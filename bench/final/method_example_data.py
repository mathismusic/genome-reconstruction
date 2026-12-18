"""Numbers for the method figures' running example: human chr2 (held-out) with the chimp guide, read from the v8 replay
state (bench/final/method_example.sh) and its guide stretches. Writes results/method_example.json.
usage: python bench/final/method_example_data.py   (cs466-guide env)"""
import csv, importlib.util, json, mappy, pickle

spec = importlib.util.spec_from_file_location('gr', 'scripts/graph_resolve.py'); gr = importlib.util.module_from_spec(spec); spec.loader.exec_module(gr)
P = 'bench/final/out/method_example/chr2_chimp/graph'
S = pickle.load(open(P + '.state.pkl', 'rb')); seq = S['seq']
stretch, name = {}, None
for line in open(P + '.stretches.fa'):
    if line[0] == '>': name = line[1:].strip()
    else: stretch[name] = line.strip()
sh = lambda n: n.split('_length')[0]
A = {sh(n): n for n in S['anchors']}
end = lambda a, o: (A[a], o)
interior = lambda w: sum(len(seq[u]) - ov for u, _, ov in w[1:-1]) - w[-1][2]
units = lambda w: [{'id': u + o, 'len': len(seq[u]), 'depth': round(S['dp'][u] / S['base'], 1)} for u, o, _ in w[1:-1]]
truth = {(r['a'], r['ao'], r['b'], r['bo']): r for r in csv.DictReader(open('bench/heldout_chr2/out/v8_chimp/graph.score_v2.tsv'), delimiter='\t')}

D = {'case': 'human chr2 window (held-out), chimp guide',
     'unitigs': len(S['dp']), 'single_copy': len(S['single']), 'unitig_median_depth': round(S['base'], 2),
     'contigs': len(S['paths']), 'contig_median_cov': round(S['cbase'], 2), 'anchors': len(S['anchors']),
     'contigs_1kb': sorted([[sh(n), len(seq[n]), round(S['cov'][n], 1), n in S['anchors']] for n in S['paths'] if len(seq[n]) >= 1000], key=lambda x: x[2])}

e = end('NODE_24', '+'); w, s, _ = S['joins'][e]; back = (w[-1][0], '+')
short = next(x for x in gr.walks_from(e, S['succ'], seq, S['out_of'], S['start_of'], S['single']) if x[-1][:2] == w[-1][:2])
st = stretch[f'{e[0]}+|0']
win = lambda x: len(gr.spell(seq, x, 1000, 1000)[0])
t = truth[(e[0], '+', w[-1][0], w[-1][1])]
D['main'] = {'a': 'NODE_24', 'a_len': len(seq[e[0]]), 'a_units': len(S['full'][e[0]]), 'b': 'NODE_30', 'b_len': len(seq[w[-1][0]]), 'b_units': len(S['full'][w[-1][0]]),
             'last_unitig': S['out_of'][e][0], 'last_unitig_len': len(seq[S['out_of'][e][0]]),
             'entry_unitig': next(k for k, v in S['start_of'].items() if v == w[-1][:2])[0],
             'walk': units(w), 'interior': interior(w), 'window': win(w), 'score': s, 'back_score': S['joins'][back][1],
             'short': units(short), 'short_interior': interior(short), 'short_window': win(short), 'short_score': gr.window_score(seq, short, st),
             'place': S['place'][e][0][:3], 'pos': S['pos'][e][0], 'back_place': S['place'][back][0][:3], 'back_pos': S['pos'][back][0],
             'stretch_len': len(st), 'outdeg': [len(S['succ'].get((u, o), [])) for u, o, _ in w[1:-1]],
             'truth': {k: t[k] for k in ('verdict', 'evidence', 'interior', 'fill', 'fill_net', 'fill_interior_identity')}}
x, y = D['main']['pos'], D['main']['back_pos']; D['main']['guide_distance'] = (y[1] - x[1]) * x[2]

d = end('NODE_17', '+'); ps = sorted(S['picks'][d], key=lambda p: -p[0]); ch = S['best'][d][0][-1]; fb = (ch[0], '+' if ch[1] == '-' else '-')
D['decision'] = {'end': 'NODE_17+', 'places': len(S['place'][d]), 'cands': [[p[0], sh(p[1][0]) + p[1][1]] for p in ps],
                 'chosen': sh(ch[0]) + ch[1], 'facing': sh(fb[0]) + fb[1], 'facing_choice': sh(S['best'][fb][0][-1][0]) + S['best'][fb][0][-1][1], 'facing_score': S['best'][fb][1]}

f = end('NODE_26', '-'); routes, scored = S['FB'][f]; tgt = next(y for y in routes if sh(y[0]) == 'NODE_2' and y[1] == '+')
sf = stretch[f'{f[0]}-|0']; py = S['pos'][(tgt[0], '-')][0]; pf = S['pos'][f][0]
t = truth.get((tgt[0], '-', f[0], '+')) or truth.get((f[0], '-', tgt[0], '+'))
D['fallback'] = {'end': 'NODE_26-', 'reached': len(routes), 'pos': pf, 'target': 'NODE_2+', 'target_pos': py, 'guide_distance': (py[1] - pf[1]) * pf[2],
                 'walks': [{'interior': interior(r), 'units': len(r) - 2, 'score': gr.window_score(seq, r, sf)} for r in routes[tgt]],
                 'scored': [[sc, sh(r[-1][0]) + r[-1][1]] for sc, r in scored], 'best': list(S['best'][f][1:]), 'joined': f in S['joins'],
                 'truth': {k: t[k] for k in ('verdict', 'interior', 'fill', 'fill_net', 'fill_interior_identity')}}

chain = next(c for c in S['out'] if any(sh(u) == 'NODE_24' for u, _, _ in c))
D['output'] = {'anchors': [[sh(u) + o, len(seq[u])] for u, o, _ in chain if u in S['anchors']],
               'walk_interiors': [], 'length': len(gr.spell(seq, chain)[0]), 'nodes': len(chain),
               'sequences_out': sum(1 for line in open(P + '.fasta') if line[0] == '>')}
for i, (u, o, _) in enumerate(chain):
    if u in S['anchors'] and i:
        j = max(k for k in range(i) if chain[k][0] in S['anchors'])
        D['output']['walk_interiors'].append(sum(len(seq[v]) - ov for v, _, ov in chain[j + 1:i]) - chain[i][2])
json.dump(D, open('results/method_example.json', 'w'), indent=1)
print(json.dumps({k: D[k] for k in ('unitigs', 'single_copy', 'contigs', 'anchors')}), json.dumps({k: v for k, v in D['main'].items() if k not in ('walk', 'short')}),
      json.dumps(D['fallback']['walks']), json.dumps(D['output']), sep='\n')
