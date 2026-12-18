"""Order and orient short-read contigs along an ancestral genome, emitting one
resolved circular sequence.

The ancestor supplies ORDER, ORIENTATION and COPY NUMBER only. Each contig keeps its
best placement; a second placement counts as another copy only when it covers at least
COPY_COV of the contig, so a repeat INSIDE a contig (e.g. a human L1) matching elsewhere in
the ancestor does not duplicate the whole contig. No ancestral
sequence is copied into the output, so every base of the result comes from the
reads; ancestral sequence lying between two placed contigs is written as a run of N of
the ancestor's estimated length, not as ancestral letters, because the ancestor
can estimate how much sequence is missing but cannot supply it: it does not know
whether the stretch was deleted in the descendant or is merely unassembled.

Both genomes are circular. A contig may occupy two intervals at opposite ends of
the ancestor's coordinate frame because it spans the descendant's own origin, so
the frame is cut in the largest stretch of the ancestor that no contig covers.

usage: ancestral_scaffold.py <contigs.fa> <ancestor.fa> <out-prefix> [min-aln]
"""
import sys, subprocess, itertools, collections

contigs_fa, anc_fa, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
MIN_ALN = int(sys.argv[4]) if len(sys.argv) > 4 else 400
COPY_COV = 0.9
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
rc = lambda s: s.translate(COMP)[::-1]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line[0] == '>':
            if name: seqs[name] = ''.join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name: seqs[name] = ''.join(buf)
    return seqs


def group_placements(blocks):
    """Blocks of one contig+strand that tile different parts of the contig are a
    single placement spanning ancestral deletions; blocks re-using the SAME part
    of the contig are separate copies of a repeat. Overlap is judged against both
    blocks, so a short repeat hit is never absorbed into a long placement."""
    out = []

    def emit(q, st, cur):
        cov, end = 0, 0
        for a, b in sorted((c['qs'], c['qe']) for c in cur):
            cov += max(0, b - max(a, end)); end = max(end, b)
        out.append(dict(q=q, st=st, ts=cur[0]['ts'], te=max(c['te'] for c in cur),
                        cov=cov / len(ctg[q])))

    for (q, st), bs in itertools.groupby(
            sorted(blocks, key=lambda b: (b['q'], b['st'], b['ts'])),
            key=lambda b: (b['q'], b['st'])):
        cur = []
        for b in bs:
            ov = [max(0, min(b['qe'], c['qe']) - max(b['qs'], c['qs'])) for c in cur]
            if cur and (sum(ov) > 0.5 * (b['qe'] - b['qs']) or
                        any(o > 0.5 * (c['qe'] - c['qs']) for o, c in zip(ov, cur))):
                emit(q, st, cur); cur = []
            cur.append(b)
        if cur: emit(q, st, cur)
    return out


def keep_copies(placements):
    """Best placement per contig (most of the contig aligned), plus any other placement that
    covers >= COPY_COV of the contig."""
    best = {}
    for p in placements:
        if p['q'] not in best or p['cov'] > best[p['q']]['cov']: best[p['q']] = p
    return [p for p in placements if p is best[p['q']] or p['cov'] >= COPY_COV]


ctg = read_fasta(contigs_fa)
anc_len = sum(len(s) for s in read_fasta(anc_fa).values())
paf = subprocess.run(['minimap2', '-x', 'asm20', '-c', '-t', '8', anc_fa, contigs_fa],
                     capture_output=True, text=True, check=True).stdout
blocks = []
for line in paf.splitlines():
    f = line.split('\t')
    if len(f) < 12 or int(f[10]) < MIN_ALN: continue
    blocks.append(dict(q=f[0], qs=int(f[2]), qe=int(f[3]), st=f[4],
                       ts=int(f[7]), te=int(f[8])))

pl = sorted(keep_copies(group_placements(blocks)), key=lambda p: p['ts'])
reach = list(itertools.accumulate((p['te'] for p in pl), max))
gaps = [(n['ts'] - r, n['ts']) for r, n in zip(reach, pl[1:])] + [(pl[0]['ts'] + anc_len - reach[-1], pl[0]['ts'])]
gap, origin = max(gaps)
print(f"frame cut at {origin}, after the largest ancestor stretch with no contig ({gap} bp)")
for b in blocks:
    b['ts'], b['te'] = (b['ts'] - origin) % anc_len, (b['te'] - origin) % anc_len
    if b['te'] <= b['ts']: b['te'] += anc_len

grouped = group_placements(blocks)
placements = sorted(keep_copies(grouped), key=lambda p: p['ts'])
print(f'{len(blocks)} alignment blocks -> {len(placements)} placements '
      f'({len(grouped) - len(placements)} partial repeat hits not counted as copies)')
for name, n in sorted(collections.Counter(p['q'] for p in placements).items(),
                      key=lambda x: -x[1]):
    print(f'   {name:<42} copies inferred from ancestor: {n}')

out, cursor, log, anc_gaps = [], None, [], []
for p in placements:
    seq = ctg[p['q']] if p['st'] == '+' else rc(ctg[p['q']])
    if cursor is not None:
        d = p['ts'] - cursor
        if d < 0:
            trim = min(-d, len(seq) - 1)
            seq = seq[trim:]
            log.append(f"   trim {trim:>6} bp shared with previous, before {p['q']}")
        elif d > 0:
            anc_gaps.append((cursor, p['ts'], d, p['q']))
            seq = 'N' * d + seq
    out.append(seq)
    cursor = p['te']

resolved = ''.join(out)
placed = {p['q'] for p in placements}
unplaced = [(q, seq) for q, seq in ctg.items() if q not in placed]
print('\n'.join(log))
print(f'\ncontigs with no alignment to the ancestor, kept as separate sequences: '
      f'{len(unplaced)} ({sum(len(s) for _, s in unplaced)} bp)')
print(f'\nancestral sequence between placed contigs, not inserted '
      f'(deleted in the descendant, or unassembled): {len(anc_gaps)} stretches')
for a, b, d, q in anc_gaps:
    print(f'   {d:>6} bp at ancestor {a}..{b}, before {q}')
print(f'\nresolved length {len(resolved)}')

with open(f'{prefix}.fasta', 'w') as fh:
    fh.write(f'>ancestral_scaffold length={len(resolved)} circular=true\n')
    for i in range(0, len(resolved), 60): fh.write(resolved[i:i + 60] + '\n')
    for q, seq in unplaced:
        fh.write(f'>unplaced_{q}\n')
        for i in range(0, len(seq), 60): fh.write(seq[i:i + 60] + '\n')
with open(f'{prefix}.gfa', 'w') as fh:
    fh.write('H\tVN:Z:1.0\n')
    fh.write(f'S\tresolved\t{resolved}\tLN:i:{len(resolved)}\tdp:f:1\n')
    fh.write('L\tresolved\t+\tresolved\t+\t0M\n')
    for q, seq in unplaced:
        fh.write(f'S\tunplaced_{q}\t{seq}\tLN:i:{len(seq)}\tdp:f:1\n')
print(f'wrote {prefix}.fasta and {prefix}.gfa')
