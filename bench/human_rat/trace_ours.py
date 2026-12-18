"""Run scripts/ancestral_scaffold.py unchanged (exec of its source) and write its exact placement
order as AGP, so score_joins.py scores the joins it actually made.

usage: trace_ours.py <contigs.fa> <guide.fa> <out-prefix>   (writes <out-prefix>.agp)
"""
import sys, os
src = os.environ.get('SCAFFOLD_SCRIPT') or os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../scripts/ancestral_scaffold.py')
sys.argv = [src] + sys.argv[1:4]
ns = {'__name__': '__main__'}
exec(compile(open(src).read(), src, 'exec'), ns)
with open(sys.argv[3] + '.agp', 'w') as fh:
    for i, p in enumerate(ns['placements'], 1):
        fh.write(f"ancestral_scaffold\t{p['ts']}\t{p['te']}\t{i}\tW\t{p['q']}\t1\t1\t{p['st']}\n")
