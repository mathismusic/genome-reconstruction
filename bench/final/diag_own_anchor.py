"""How often is the end's own anchor the fallback's choice or runner-up? Replays scripts/graph_resolve.py on one
case with its saved GraphAligner output (no realignment) and dumps every fallback end's scored anchors.
usage: diag_own_anchor.py <graph.gfa> <contigs.paths> <guide.fa> <saved stretches.gaf> <out-prefix>"""
import os, shutil, sys

gfa, paths_fn, guide, gaf, prefix = sys.argv[1:6]
src = open(os.path.join(os.path.dirname(__file__), '..', '..', 'scripts', 'graph_resolve.py')).read()
assert src.count('subprocess.run([GRAPHALIGNER') == 1 and src.count('scored.sort(key=lambda x: -x[0])') == 1
src = src.replace('subprocess.run([GRAPHALIGNER', '(lambda *a, **k: None)([GRAPHALIGNER')
src = src.replace('scored.sort(key=lambda x: -x[0])', 'scored.sort(key=lambda x: -x[0]); DUMP.write(f"{e[0]}\\t{e[1]}\\t" + ";".join(f"{sc}:{w[-1][0]}" for sc, w in scored) + "\\n")')
shutil.copy(gaf, prefix + '.stretches.gaf')
sys.argv = ['graph_resolve.py', gfa, paths_fn, guide, prefix]
DUMP = open(prefix + '.fallback_scores.tsv', 'w')
exec(compile(src, 'graph_resolve.py', 'exec'), {'__name__': '__main__', 'DUMP': DUMP})
DUMP.close()
