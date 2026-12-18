"""Placement rules of scripts/ancestral_scaffold.py, tested on hand-made alignment blocks.

The script runs at import, so only its function definitions and COPY_COV are loaded here.
Coordinates: qs/qe on the contig, ts/te on the guide.
"""
import ast, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / 'scripts' / 'ancestral_scaffold.py'


def load(contig_lengths):
    tree = ast.parse(SRC.read_text())
    keep = [n for n in tree.body if isinstance(n, ast.FunctionDef) or
            (isinstance(n, ast.Assign) and any(getattr(t, 'id', '') == 'COPY_COV' for t in n.targets))]
    ns = {'itertools': __import__('itertools'), 'ctg': {q: 'A' * n for q, n in contig_lengths.items()}}
    exec(compile(ast.Module(body=keep, type_ignores=[]), str(SRC), 'exec'), ns)
    return lambda blocks: ns['keep_copies'](ns['group_placements'](blocks))


def blk(q, qs, qe, ts, te, st='+'):
    return dict(q=q, qs=qs, qe=qe, st=st, ts=ts, te=te)


def test_full_length_repeat_contig_keeps_both_copies():
    # Syn3B's collapsed rRNA operon: the whole contig matches the guide twice.
    place = load({'R': 5000})
    out = place([blk('R', 0, 5000, 10_000, 15_000), blk('R', 0, 5000, 300_000, 305_000)])
    assert sorted(p['ts'] for p in out) == [10_000, 300_000]


def test_repeat_inside_contig_does_not_copy_it_hit_after():
    # Human case: a 6 kb L1 inside a 300 kb contig also matches far away (after the true spot).
    place = load({'Z': 300_000})
    out = place([blk('Z', 0, 150_000, 1_000_000, 1_150_000), blk('Z', 150_000, 300_000, 1_150_000, 1_300_000),
                 blk('Z', 100_000, 106_000, 5_000_000, 5_006_000)])
    assert [(p['ts'], round(p['cov'], 3)) for p in out] == [(1_000_000, 1.0)]


def test_repeat_hit_before_true_spot_is_not_absorbed():
    # Same, but the far L1 hit sits EARLIER in the guide. The old rule merged it into the main
    # placement, which then started at the far spot.
    place = load({'Z': 300_000})
    out = place([blk('Z', 100_000, 106_000, 50_000, 56_000),
                 blk('Z', 0, 150_000, 1_000_000, 1_150_000), blk('Z', 150_000, 300_000, 1_150_000, 1_300_000)])
    assert [(p['ts'], p['te']) for p in out] == [(1_000_000, 1_300_000)]


def test_contig_spanning_a_deletion_stays_one_placement():
    # Syn3B NODE_2: one contig whose two halves sit 550 kb apart in syn1.0 (deleted in syn3).
    place = load({'N': 250_000})
    out = place([blk('N', 0, 100_000, 0, 100_000), blk('N', 99_900, 250_000, 650_000, 800_100)])
    assert [(p['ts'], p['te']) for p in out] == [(0, 800_100)]


def test_partial_copy_below_threshold_dropped_at_threshold_kept():
    place = load({'R': 10_000})
    main = blk('R', 0, 10_000, 0, 10_000)
    assert len(place([main, blk('R', 0, 8_900, 50_000, 58_900)])) == 1
    assert len(place([main, blk('R', 0, 9_000, 50_000, 59_000)])) == 2
