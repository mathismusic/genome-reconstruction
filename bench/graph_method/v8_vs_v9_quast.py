"""v8 against v9, read straight from jill's QUAST runs (results/quast/<case>/).

Part 1: QUAST's own numbers (report.tsv) for every v8__ and v9__ assembly, with the file QUAST was given (quast.log).
Part 2: every extensive misassembly QUAST lists for v8 and v9 (contigs_reports/*.stdout), located in the output
sequence: which two anchor contigs it falls between, and whether v8 also made that join or only v9 does
(a one-sided join). An anchor is found in an output sequence by an exact match of 1 kb from its middle.

usage: python bench/graph_method/v8_vs_v9_quast.py
"""
import glob, os, re

COMP = str.maketrans('ACGTN', 'TGCAN')
rc = lambda s: s.translate(COMP)[::-1]
sh = lambda n: n.split('_length')[0]


def fasta(fn):
    out, name = {}, None
    for line in open(fn):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]; out[name] = []
        else:
            out[name].append(line)
    return {n: ''.join(s) for n, s in out.items()}


def misassemblies(stdout):
    """(contig, breakpoint position in the contig, QUAST's description) for each extensive misassembly."""
    out, contig, prev = [], None, None
    for line in open(stdout):
        line = line.strip()
        if line.startswith('CONTIG:'):
            contig, prev, pending = line.split()[1], None, None
        m = re.match(r'Real Alignment \d+: \d+ \d+ \| (\d+) (\d+) \|', line)
        if m:
            lo, hi = sorted(map(int, m.groups()))
            if prev and pending:
                out.append((contig, (prev + lo) // 2, pending))
            prev, pending = hi, None
        elif line.startswith('Extensive misassembly'):
            pending = line
    return out


def locate(seq, anchors):
    """Sorted (start, end, anchor) of every anchor found in seq."""
    hits = []
    for a, s in anchors.items():
        k = s[len(s) // 2 - 500: len(s) // 2 + 500]
        for q in (k, rc(k)):
            i = seq.find(q)
            if i >= 0:
                start = i - (len(s) // 2 - 500) if q == k else i - (len(s) - (len(s) // 2 + 500))
                hits.append((max(start, 0), min(start + len(s), len(seq)), a))
    return sorted(hits)


def pairs(joins_fn):
    return {frozenset([sh(f.split('\t')[0]), sh(f.split('\t')[2])]) for f in open(joins_fn)}


rows, where = [], []
for qdir in sorted(glob.glob('results/quast/*/')):
    case = os.path.basename(qdir.rstrip('/'))
    files = dict(re.findall(r'^\s*\d+\s+(\S+) ==> (\S+)$', open(qdir + 'quast.log').read(), re.M))
    files = {label: path for path, label in files.items()}
    rep = [l.rstrip('\n').split('\t') for l in open(qdir + 'report.tsv')]
    col = {name: i for i, name in enumerate(rep[0])}
    val = lambda label, key: next(r[col[label]] for r in rep if r[0] == key)
    for label in rep[0][1:]:
        if not label.startswith('v9__'):
            continue
        guide = label[4:]
        v8, v9 = 'v8__' + guide, label
        rows.append((case, guide, *[(val(x, '# contigs'), val(x, '# misassemblies'), val(x, '# local misassemblies'), val(x, 'NGA50')) for x in (v8, v9)], files[v8], files[v9]))
        j8, j9 = (pairs(os.path.join(os.path.dirname(files[x]), os.path.basename(files[x]).replace('.fasta', '.joins.tsv'))) for x in (v8, v9))
        for x in (v8, v9):
            seqs = fasta(files[x])
            anchors = {sh(n): s for n, s in fasta(os.path.join(os.path.dirname(files[x]), 'graph.anchors.fa')).items()}
            mis = misassemblies(f'{qdir}contigs_reports/contigs_report_{x}.stdout')
            assert len(mis) == int(val(x, '# misassemblies')), (x, len(mis))
            for contig, p, what in mis:
                hits = locate(seqs[contig], anchors) if contig.startswith('walk') else []
                inside = [a for s, e, a in hits if s + 500 <= p <= e - 500]
                before = [h for h in hits if h[1] <= p + 500]
                after = [h for h in hits if h[0] >= p - 500 and h not in before]
                if not contig.startswith('walk'):
                    at, kind = f'inside SPAdes contig {sh(contig)}', 'not at a join (SPAdes)'
                elif inside:
                    joins_here = [(min(abs(p - hits[i][1]), abs(p - hits[i + 1][0])), hits[i][2], hits[i + 1][2]) for i in range(len(hits) - 1)]
                    d, a, b = min(joins_here) if joins_here else (None, None, None)
                    at = f'inside {inside[0]}'
                    if d is None:
                        kind = 'not at a join (SPAdes)'
                    else:
                        jk = 'v8 join' if frozenset([a, b]) in j8 else ('one-sided join, v9 only' if frozenset([a, b]) in j9 else 'not a join')
                        kind = f'not at a join; nearest junction {a}-{b} ({jk}) {d:,} bp away'
                elif before and after:
                    a, b = before[-1][2], after[0][2]
                    at = f'between {a} and {b}'
                    kind = 'v8 join (both versions)' if frozenset([a, b]) in j8 else ('one-sided join (v9 only)' if frozenset([a, b]) in j9 else 'not a join')
                else:
                    at, kind = 'unplaced', '?'
                where.append((case, guide, x[:2], contig, p, re.sub(r'Extensive misassembly \((.*)\).*', r'\1', what), at, kind))

print('PART 1. QUAST report.tsv (contigs / misassemblies / local misassemblies / NGA50)\n')
print(f"{'case':<12}{'guide':<18}{'v8':>34}{'v9':>34}")
tot = {'v8': [0, 0], 'v9': [0, 0]}
for case, guide, a, b, f8, f9 in rows:
    print(f"{case:<12}{guide:<18}{' / '.join(a):>34}{' / '.join(b):>34}")
    if 'oracle' not in guide and 'true' not in guide:
        for k, v in (('v8', a), ('v9', b)):
            tot[k][0] += int(v[1]); tot[k][1] += int(v[2])
print(f"\nreal guides, total misassemblies / local: v8 {tot['v8'][0]} / {tot['v8'][1]}   v9 {tot['v9'][0]} / {tot['v9'][1]}")
print('\nfiles QUAST was given:')
for case, guide, a, b, f8, f9 in rows:
    print(f'  {guide:<18} v8 {f8}\n  {"":<18} v9 {f9}')

print('\nPART 2. Where each extensive misassembly is (from QUAST contigs_reports/*.stdout).')
print('NEW = in v9 but not in v8 (matched by QUAST\'s inconsistency value within the same case and guide).\n')
for r in where:
    v8vals = [x[5] for x in where if x[1] == r[1] and x[2] == 'v8']
    new = 'NEW' if r[2] == 'v9' and r[5] not in v8vals else '   '
    print(f'{new} {r[1]:<16} {r[2]}  {r[3]:<9} at {r[4]:>8}  {r[5]:<38} {r[6]:<30} {r[7]}')
