"""graph_walk.py on tiny graphs built from random sequence: forks decided by the guide, ties logged,
SPAdes contigs kept whole, repeats walked once per copy."""
import os, random, subprocess, sys

SCRIPT = os.path.join(os.path.dirname(__file__), '..', 'scripts', 'graph_walk.py')
COMP = str.maketrans('ACGT', 'TGCA')
rc = lambda s: s.translate(COMP)[::-1]
rng = random.Random(11)
rand = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
X, W, Y, Z, R, SPACER = rand(3000), rand(3000), rand(3000), rand(3000), rand(2000), rand(5000)
A, XL, YL = rand(4000), rand(20000), rand(20000)


def run(tmp_path, segs, links, guide, contigs=None):
    """segs: name -> (sequence, depth). contigs: name -> unitig names (forward), default one per unitig."""
    contigs = contigs or {n: [n] for n in segs}
    lines = [f'S\t{n}\t{s}\tDP:f:{d}' for n, (s, d) in segs.items()]
    lines += [f'L\t{a}\t+\t{b}\t+\t0M' for a, b in links]
    (tmp_path / 'g.gfa').write_text('\n'.join(lines) + '\n')
    paths, fasta = '', ''
    for n, us in contigs.items():
        s = ''.join(segs[u][0] for u in us)
        name = f'NODE_{n}_length_{len(s)}_cov_{segs[us[0]][1]}'
        paths += f"{name}\n{','.join(u + '+' for u in us)}\n{name}'\n{','.join(u + '-' for u in reversed(us))}\n"
        fasta += f'>{name}\n{s}\n'
    (tmp_path / 'contigs.paths').write_text(paths)
    (tmp_path / 'contigs.fasta').write_text(fasta)
    (tmp_path / 'guide.fa').write_text(f'>guide\n{guide}\n')
    env = dict(os.environ, PATH=os.path.dirname(sys.executable) + os.pathsep + os.environ['PATH'])
    subprocess.run([sys.executable, SCRIPT, str(tmp_path / 'g.gfa'), str(tmp_path / 'contigs.paths'),
                    str(tmp_path / 'guide.fa'), str(tmp_path / 'out')], check=True, env=env, capture_output=True)
    seqs = (tmp_path / 'out.fasta').read_text().split('\n')[1::2]
    decisions = (tmp_path / 'out.decisions.tsv').read_text().splitlines()[1:]
    return seqs, [r.split('\t') for r in decisions]


def has(seqs, s):
    return any(s in x or rc(s) in x for x in seqs)


def test_fork_decided_by_guide(tmp_path):
    segs = {'X': (X, 10), 'W': (W, 10), 'Y': (Y, 10), 'Z': (Z, 10), 'R': (R, 20)}
    seqs, dec = run(tmp_path, segs, [('X', 'R'), ('W', 'R'), ('R', 'Y'), ('R', 'Z')], X + R + Y + SPACER + W + R + Z)
    assert has(seqs, X + R + Y) and has(seqs, W + R + Z)
    assert not has(seqs, X + R + Z) and not has(seqs, W + R + Y)
    assert dec and all(r[4] == 'False' for r in dec)


def test_ambiguous_fork_logged_as_tie_and_walk_continues(tmp_path):
    segs = {'A': (A, 10), 'R': (R, 10), 'Y': (Y, 10), 'Z': (Z, 10)}
    seqs, dec = run(tmp_path, segs, [('A', 'R'), ('R', 'Y'), ('R', 'Z')], A + R + Y + SPACER + A + R + Z)
    assert len(dec) == 1 and dec[0][4] == 'True'
    assert has(seqs, A + R + Y) or has(seqs, A + R + Z)


def test_contig_kept_whole(tmp_path):
    """Contig P-Q is taken whole even though the graph forks at P and the guide prefers P-C."""
    P, Q, C = X, Y, Z
    segs = {'P': (P, 10), 'Q': (Q, 10), 'C': (C, 10)}
    seqs, dec = run(tmp_path, segs, [('P', 'Q'), ('P', 'C')], P + C, contigs={'PQ': ['P', 'Q'], 'C': ['C']})
    assert has(seqs, P + Q) and not has(seqs, P + C)


def test_circle_walks_repeat_once_per_copy(tmp_path):
    segs = {'X': (XL, 10), 'Y': (YL, 10), 'R': (R, 20)}
    seqs, dec = run(tmp_path, segs, [('X', 'R'), ('R', 'Y'), ('Y', 'R'), ('R', 'X')], XL + R + YL + R + XL[:3000])
    long = [s for s in seqs if len(s) >= 1000]
    assert len(long) == 1 and (YL + R + XL + R in long[0] + long[0] or rc(YL + R + XL + R) in long[0] + long[0])


def test_contigs_sharing_a_repeat_both_stay_whole(tmp_path):
    """R's depth says one copy, but two SPAdes contigs, P-R and Q-R, use it: both come out whole, as in SPAdes."""
    P, Q = rand(5000), rand(4000)
    segs = {'P': (P, 10), 'Q': (Q, 10), 'R': (R, 10)}
    seqs, _ = run(tmp_path, segs, [('P', 'R'), ('Q', 'R')], P + R + SPACER + Q, contigs={'PR': ['P', 'R'], 'QR': ['Q', 'R']})
    assert has(seqs, P + R) and has(seqs, Q + R)
    assert sum(x.count(R) + x.count(rc(R)) for x in seqs) == 2
