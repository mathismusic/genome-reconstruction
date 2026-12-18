"""Replay scripts/graph_resolve.py (v8) on one case from its saved GraphAligner output and pickle its internal state
(graph, anchors, places, guide-walk candidates, fallback routes and scores, joins) for the method figures.
usage: method_example_state.py <graph.gfa> <contigs.paths> <guide.fa> <saved stretches.gaf> <out-prefix>"""
import os, pickle, shutil, sys

gfa, paths_fn, guide, gaf, prefix = sys.argv[1:6]
src = open(os.path.join(os.path.dirname(__file__), '..', '..', 'scripts', 'graph_resolve.py')).read()
for old, new in (('subprocess.run([GRAPHALIGNER', '(lambda *a, **k: None)([GRAPHALIGNER'),
                 ('scored.sort(key=lambda x: -x[0])', 'scored.sort(key=lambda x: -x[0]); FB[e] = ({y: list(rs) for y, rs in routes.items()}, list(scored))')):
    assert src.count(old) == 1, old
    src = src.replace(old, new)
shutil.copy(gaf, prefix + '.stretches.gaf')
sys.argv = ['graph_resolve.py', gfa, paths_fn, guide, prefix]
ns = {'__name__': '__main__', 'FB': {}}
exec(compile(src, 'graph_resolve.py', 'exec'), ns)
keep = ['seq', 'dp', 'succ', 'ovl', 'single', 'base', 'paths', 'cov', 'cbase', 'anchors', 'out_of', 'start_of', 'members',
        'pos', 'picks', 'best', 'joins', 'out', 'FB']
state = {k: ns[k] for k in keep}
state['place'] = {e: [p[:3] for p in ps] for e, ps in ns['place'].items()}  # without the stretch sequences
state['full'] = ns['load_paths'](paths_fn)
pickle.dump(state, open(prefix + '.state.pkl', 'wb'))
print('saved', prefix + '.state.pkl')
