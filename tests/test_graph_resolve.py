"""graph_resolve.py on a tiny repeat graph: unique X, W, Y, Z (3 kb) and a 2 kb repeat R collapsed
into one node, X->R, W->R, R->Y, R->Z. Only the guide can say which way to leave R."""
import importlib.util, os, random, subprocess, sys
import pytest

SCRIPT = os.environ.get('GRAPH_RESOLVE', os.path.join(os.path.dirname(__file__), '..', 'scripts', 'graph_resolve.py'))
COMP = str.maketrans('ACGT', 'TGCA')
_spec = importlib.util.spec_from_file_location('graph_resolve', SCRIPT)
gr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gr)

rng = random.Random(7)
rand = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
X, W, Y, Z, R, SPACER, INS = rand(3000), rand(3000), rand(3000), rand(3000), rand(2000), rand(5000), rand(4000)
XL, YL = rand(20000), rand(20000)  # long enough that skipping one of them cannot pass for a deletion


def run(tmp_path, guide, gapped=None, segs=None, links=(('X', 'R'), ('W', 'R'), ('R', 'Y'), ('R', 'Z')), groups=None):
    gfa = tmp_path / 'g.gfa'
    segs = segs or {'X': (X, 10), 'W': (W, 10), 'Y': (Y, 10), 'Z': (Z, 10), 'R': (R, 20)}
    lines = [f'S\t{n}\t{s}\tDP:f:{d}' for n, (s, d) in segs.items()]
    lines += [f'L\t{a}\t+\t{b}\t+\t0M' for a, b in links]
    groups = groups or {n: [n] for n in segs}  # by default each unitig is its own SPAdes contig: every branch is left open
    paths = contigs = ''
    for c, us in groups.items():
        s, d = ''.join(segs[u][0] for u in us), segs[us[0]][1]
        name = f'NODE_{c}_length_{len(s)}_cov_{d}'
        paths += f"{name}\n{','.join(u + '+' for u in us)}\n{name}'\n{','.join(u + '-' for u in reversed(us))}\n"
        contigs += f'>{name}\n{s}\n'
    if gapped:  # one more contig, A gap B, whose gap SPAdes closed with sequence that is in no unitig
        a, fill, b = gapped
        lines += [f'S\tA\t{a}\tDP:f:10', f'S\tB\t{b}\tDP:f:10']
        name = f'NODE_AB_length_{len(a + fill + b)}_cov_10'
        paths += f"{name}\nA+;\nB+\n{name}'\nB-;\nA-\n"
        contigs += f'>{name}\n{a + fill + b}\n'
    gfa.write_text('\n'.join(lines) + '\n')
    (tmp_path / 'contigs.paths').write_text(paths)
    (tmp_path / 'contigs.fasta').write_text(contigs)
    (tmp_path / 'guide.fa').write_text(f'>guide\n{guide}\n')
    env = dict(os.environ, PATH=os.path.dirname(sys.executable) + os.pathsep + os.environ['PATH'])
    subprocess.run([sys.executable, SCRIPT, str(gfa), str(tmp_path / 'contigs.paths'), str(tmp_path / 'guide.fa'),
                    str(tmp_path / 'out')],
                   check=True, env=env, capture_output=True)
    seqs = (tmp_path / 'out.fasta').read_text().split('\n')[1::2]
    joins = (tmp_path / 'out.joins.tsv').read_text().splitlines()
    return seqs + [s.translate(COMP)[::-1] for s in seqs], joins


def test_guide_resolves_the_repeat(tmp_path):
    seqs, joins = run(tmp_path, X + R + Y + SPACER + W + R + Z)
    assert X + R + Y in seqs and W + R + Z in seqs
    assert not any(X + R + Z in s or W + R + Y in s for s in seqs)
    assert len(joins) == 4  # X->Y and W->Z, each written from both ends


def test_ambiguous_guide_makes_no_join(tmp_path):
    seqs, joins = run(tmp_path, X + R + Y + SPACER + X + R + Z)
    assert joins == []
    assert sorted(seqs[:5]) == sorted([X, W, Y, Z, R])


def test_partial_copy_of_an_end_does_not_win(tmp_path):
    """The guide also holds a 300 bp copy of X's last bases followed by R Z, so X's end and Z's start each have a
    second place. Every place is tried, and the full context at the real places wins: X->Y and W->Z."""
    seqs, joins = run(tmp_path, X + R + Y + SPACER + W + R + Z + SPACER + X[-300:] + R + Z)
    assert X + R + Y in seqs and W + R + Z in seqs
    assert not any(X + R + Z in s or W + R + Y in s for s in seqs)
    assert len(joins) == 4


def test_guide_only_sequence_next_to_the_repeat(tmp_path):
    """A descendant made by deletion: the guide has 4 kb the descendant lost, 150 bp before R."""
    seqs, joins = run(tmp_path, X[:2850] + INS + X[2850:] + R + Y + SPACER + W + R + Z)
    assert X + R + Y in seqs and W + R + Z in seqs
    assert not any(X + R + Z in s or W + R + Y in s for s in seqs)


def test_gapped_contig_kept_whole(tmp_path):
    a, fill, b = rand(3000), rand(30), rand(3000)
    seqs, _ = run(tmp_path, X + R + Y + SPACER + W + R + Z, gapped=(a, fill, b))
    assert a + fill + b in seqs


def test_guide_picks_a_route_longer_than_the_shortest(tmp_path):
    """Two repeat routes from X to Y: A (500 bp) and B (1.5 kb). The guide holds X B Y, so the walk goes
    through B, although the shortest walk goes through A."""
    A, B = rand(500), rand(1500)
    segs = {'X': (X, 10), 'Y': (Y, 10), 'A': (A, 40), 'B': (B, 40)}
    seqs, joins = run(tmp_path, X + B + Y, segs=segs, links=(('X', 'A'), ('A', 'Y'), ('X', 'B'), ('B', 'Y')))
    assert X + B + Y in seqs
    assert not any(X + A + Y in s for s in seqs)


def test_guide_walk_crosses_another_anchors_end_piece(tmp_path):
    """Contig W ends in a 300 bp repeat T that also lies between X and Y (genome: X T Y ... W T Z).
    Read from Y backwards, the route to X passes T, which is where W's other end starts; the walk must go
    on through it to X rather than stop at W."""
    T, Wu = rand(300), rand(3000)
    segs = {'X': (X, 10), 'Y': (Y, 10), 'Z': (Z, 10), 'Wu': (Wu, 10), 'T': (T, 20)}
    seqs, joins = run(tmp_path, X + T + Y + SPACER + Wu + T + Z, segs=segs,
                      links=(('X', 'T'), ('Wu', 'T'), ('T', 'Y'), ('T', 'Z')),
                      groups={'X': ['X'], 'Y': ['Y'], 'Z': ['Z'], 'W': ['Wu', 'T']})
    assert X + T + Y in seqs and Wu + T + Z in seqs
    assert not any(X + T + Z in s or Wu + T + Y in s for s in seqs)


def test_guide_only_sequence_after_an_end_falls_back_to_window_scoring(tmp_path):
    """The guide has 250 bp right after X that are in no unitig, so its alignment to the graph stops there
    and no guide walk reaches Y from either side. X->Y is then decided by scoring the candidate walks'
    windows against the guide."""
    seqs, joins = run(tmp_path, X + rand(250) + R + Y + SPACER + W + R + Z)
    assert X + R + Y in seqs and W + R + Z in seqs
    assert not any(X + R + Z in s or W + R + Y in s for s in seqs)


def test_circle_is_output_once(tmp_path):
    """Circular genome XL R YL R: both junctions resolve, closing a circle; each anchor is output once."""
    segs = {'X': (XL, 10), 'Y': (YL, 10), 'R': (R, 20)}
    seqs, joins = run(tmp_path, XL + R + YL + R + XL[:3000], segs=segs,
                      links=(('X', 'R'), ('R', 'Y'), ('Y', 'R'), ('R', 'X')))
    out = seqs[:len(seqs) // 2]
    assert len(joins) == 4
    for s in (XL, YL):
        assert sum(s in o or s.translate(COMP)[::-1] in o for o in out) == 1


def test_anchor_spelled_inside_a_walk_is_not_output_again(tmp_path):
    """Anchor S (1,255 bp, two short unitigs) lies between X and Y. Both guide walks pass through S to the next
    single-copy unitig, so X->Y is joined with S spelled inside it, while S's own ends find no reciprocal partner.
    S must appear once, inside the walk, and not again on its own."""
    S1, S2 = rand(600), rand(655)
    segs = {'X': (X, 10), 'Y': (Y, 10), 'S1': (S1, 10), 'S2': (S2, 10)}
    seqs, joins = run(tmp_path, X + S1 + S2 + Y, segs=segs, links=(('X', 'S1'), ('S1', 'S2'), ('S2', 'Y')),
                      groups={'X': ['X'], 'Y': ['Y'], 'S': ['S1', 'S2']})
    assert X + S1 + S2 + Y in seqs
    assert S1 + S2 not in seqs


def test_repeat_spelled_inside_both_walks_is_not_output_again(tmp_path):
    """In the first test both copies of R are spelled, inside X R Y and W R Z: R is not output on its own as well."""
    seqs, joins = run(tmp_path, X + R + Y + SPACER + W + R + Z)
    assert X + R + Y in seqs and W + R + Z in seqs
    assert R not in seqs


# One-sided joins, on decided ends given directly: end -> (walk, score, runner-up score); a walk is
# (anchor, orientation, 0), then (unitig, orientation, overlap from the previous), ending with the next anchor.
A_TO_B = [('A', '+', 0), ('u', '+', 77), ('v', '-', 55), ('B', '+', 77)]


def test_one_sided_join_when_unopposed_and_backed_by_the_guide():
    joins = gr.make_joins({('A', '+'): (A_TO_B, 1500, 0)})
    assert joins[('A', '+')][0] == A_TO_B
    assert joins[('B', '-')][0] == [('B', '-', 0), ('v', '+', 77), ('u', '-', 55), ('A', '-', 77)]
    assert gr.reverse(gr.reverse(A_TO_B)) == A_TO_B


def test_no_one_sided_join_without_guide_support():
    assert gr.make_joins({('A', '+'): (A_TO_B, 0, 0)}) == {}


def test_no_one_sided_join_when_a_rival_has_guide_support():
    assert gr.make_joins({('A', '+'): (A_TO_B, 1500, 900)}) == {}


def test_no_one_sided_join_when_another_end_chose_the_same_partner():
    c_to_b = [('C', '-', 0), ('B', '+', 77)]
    assert gr.make_joins({('A', '+'): (A_TO_B, 1500, 0), ('C', '-'): (c_to_b, 1500, 0)}) == {}


def test_no_one_sided_join_when_the_partner_chose_elsewhere():
    b_to_d = [('B', '-', 0), ('D', '+', 77)]
    joins = gr.make_joins({('A', '+'): (A_TO_B, 1500, 0), ('B', '-'): (b_to_d, 1500, 0)})
    assert ('A', '+') not in joins
    assert set(joins) == {('B', '-'), ('D', '-')}  # B's own pick is one-sided: D chose nothing


def test_mutual_join_kept_even_at_score_zero():
    b_to_a = gr.reverse(A_TO_B)
    joins = gr.make_joins({('A', '+'): (A_TO_B, 0, 0), ('B', '-'): (b_to_a, 0, 0)})
    assert set(joins) == {('A', '+'), ('B', '-')}
