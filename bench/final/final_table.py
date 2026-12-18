"""Final results: one QUAST run per case over SPAdes, every baseline and v8, then one table.
  python bench/final/final_table.py quast     # QUAST for all cases in parallel -> results/quast/<case>/
  python bench/final/final_table.py collect   # -> results/summary.tsv
Run from the repo root. Reads existing outputs only. v8 and GraphAligner use the outputs with the
duplicate-output fix (bench/graph_method/out/v81_check); their joins are identical to the scored runs, so the
join verdicts come from those runs' score_graph_joins_v2.py tables."""
import csv, os, re, subprocess, sys

QUAST = os.path.expanduser('~/miniconda3/envs/cs466/bin/quast.py')
FIX = 'bench/graph_method/out/v81_check'
V9 = 'bench/graph_method/out/v9'  # ablation: v8 + one-sided joins (bench/graph_method/graph_resolve_v9_onesided.py)
SHOWN = {'v9': 'v8_onesided_ablation'}  # method name written to the table
HUMAN = [('rat', 'rat'), ('orangutan', 'orangutan'), ('chimp', 'chimp'), ('true genome', 'oracle')]
FLY = [('D. simulans', 'dsim'), ('D. yakuba', 'dyak'), ('true genome', 'oracle')]
CASES = [  # name, split, truth, SPAdes dir, baseline dir, case id prefix, guides (label, file key)
    ('syn3b', 'dev', 'ref/syn3A.fa', 'out/spades50', 'out', 'syn3b', [('syn1.0', 'syn1')]),
    ('jkd6159', 'dev', 'bench/jkd6159/ref/chromosome.fa', 'bench/jkd6159/out/spades50', 'bench/jkd6159/out', 'jkd',
     [('S. aureus AP024738', 'AP024738')]),
    ('human_chr6', 'dev', 'bench/human_rat/ref/hs6_96_101.fa', 'bench/human_rat/out/spades', 'bench/human_rat/out', 'hs6', HUMAN),
    ('human_chr2', 'held-out', 'bench/heldout_chr2/ref/hs2_33_38.fa', 'bench/heldout_chr2/out/spades', 'bench/heldout_chr2/out', 'chr2', HUMAN),
    ('human_chr11', 'held-out', 'bench/heldout_chr11/ref/hs11_64_69.fa', 'bench/heldout_chr11/out/spades', 'bench/heldout_chr11/out', 'chr11', HUMAN),
    ('fly1', 'dev', 'bench/drosophila/ref/window.fa', 'bench/drosophila/out/spades', 'bench/drosophila/out', 'fly', FLY),
    ('fly2', 'held-out', 'bench/drosophila2/ref/window.fa', 'bench/drosophila2/out/spades', 'bench/drosophila2/out', 'fly2', FLY),
]
TIMEOUT = {('spades_guide', 'hs6_chimp'), ('spades_guide', 'chr2_chimp'), ('spades_guide', 'chr11_chimp'), ('graphaligner', 'chr11_rat')}
SCORE = {}  # (method, case id) -> score_graph_joins_v2.py table of the scored run
for line in open('bench/graph_method/out/score_v2_jobs.txt'):
    c, m, p = line.split()[:3]
    if m in ('v8', 'ga'): SCORE['v8' if m == 'v8' else 'graphaligner', c] = p + '.score_v2.tsv'


def assemblies(case):
    """(method, guide label, case id, fasta or None, status) for every cell of the case."""
    name, split, truth, sp, d, cid, guides = case
    yield 'spades', '-', cid, sp + '/contigs.fasta', 'ok'
    for lab, key in guides:
        gid = cid if len(guides) == 1 else f'{cid}_{key}'
        cells = [('v9', f'{V9}/{gid}/graph.fasta'), ('v8', f'{FIX}/v8_{gid}/graph.fasta'), ('graphaligner', f'{FIX}/ga_{gid}/ga.fasta'),
                 ('ragtag_default', f'{d}/ragtag_{key}_default/ragtag.scaffold.fasta'),
                 ('ragtag_sensitive', f'{d}/ragtag_{key}_xs/ragtag.scaffold.fasta'),
                 ('spades_guide', f'{d}/spades_untrusted_{key}/contigs.fasta')]
        for m, f in cells:
            if m == 'v8' and not os.path.exists(f) and gid == 'chr11_rat':
                f = 'bench/heldout_chr11/out/v8_rat/graph.fasta'  # 0 joins, so the fix leaves it unchanged
            if os.path.exists(f) and os.path.getsize(f) > 0: yield m, lab, gid, f, 'ok'
            else: yield m, lab, gid, None, 'timeout' if (m, gid) in TIMEOUT else 'not run'


def label(m, gid): return f'{m}__{gid}'


def quast():
    procs = []
    for case in CASES:
        ok = [(m, gid, f) for m, lab, gid, f, st in assemblies(case) if st == 'ok']
        out = f'results/quast/{case[0]}'
        cmd = [QUAST, '-r', case[2], '-o', out, '-t', '16', '--no-plots', '--no-html', '--no-icarus',
               '-l', ','.join(label(m, gid) for m, gid, f in ok)] + [f for m, gid, f in ok]
        os.makedirs(out, exist_ok=True)
        procs.append((case[0], subprocess.Popen(cmd, stdout=open(out + '.log', 'w'), stderr=subprocess.STDOUT)))
    for name, p in procs: print(name, 'QUAST exit', p.wait())


QCOLS = [('contigs', '# contigs'), ('total_length', 'Total length'), ('NGA50', 'NGA50'), ('misassemblies', '# misassemblies'),
         ('local_misassemblies', '# local misassemblies'), ('genome_fraction', 'Genome fraction (%)'),
         ('duplication_ratio', 'Duplication ratio'), ('N_per_100kbp', "# N's per 100 kbp")]


def joins(m, gid, d, key):
    """joins, right partner, wrong partner, fill ok/local/relocation/broken, scorer."""
    if m in ('v9', 'v8', 'graphaligner'):
        p = f'{V9}/{gid}/graph.score_v2.tsv' if m == 'v9' else SCORE.get((m, gid))
        rows = list(csv.DictReader(open(p), delimiter='\t')) if p and os.path.exists(p) else []
        right = [r for r in rows if r['verdict'] == 'correct']
        fill = [sum(r['fill'] == k for r in right) for k in ('ok', 'local', 'relocation', 'broken')]
        return [len(rows), len(right), sum(r['verdict'] == 'wrong' for r in rows)] + fill + ['score_graph_joins_v2']
    if m.startswith('ragtag') and os.path.exists(d + '/joins.txt'):
        tag = f'ragtag_{key}_' + ('default' if m == 'ragtag_default' else 'xs')
        for line in open(d + '/joins.txt'):
            if line.split()[0] == tag:
                kv = dict(x.split('=') for x in line.split()[1:] if '=' in x)
                return [kv['joins'], kv['correct'], kv['wrong'], '', '', '', '', 'score_joins']
    return [''] * 8


def collect():
    head = ['case', 'split', 'guide', 'method', 'status'] + [c for c, _ in QCOLS] + \
           ['joins', 'joins_right_partner', 'joins_wrong_partner', 'fill_ok', 'fill_local', 'fill_relocation', 'fill_broken', 'join_scorer']
    out = csv.writer(open('results/summary.tsv', 'w'), delimiter='\t', lineterminator='\n')
    out.writerow(head)
    for case in CASES:
        name, split, truth, sp, d, cid, guides = case
        rep = {}
        t = f'results/quast/{name}/transposed_report.tsv'
        if os.path.exists(t):
            for r in csv.DictReader(open(t), delimiter='\t'): rep[r['Assembly']] = r
        keys = {lab: key for lab, key in guides}
        for m, lab, gid, f, st in assemblies(case):
            q = rep.get(label(m, gid), {})
            if st == 'ok' and not q: st = 'quast missing'
            out.writerow([name, split, lab, SHOWN.get(m, m), st] + [q.get(k, '') for _, k in QCOLS] +
                         (joins(m, gid, d, keys.get(lab)) if st == 'ok' else [''] * 8))
    print('wrote results/summary.tsv')


if __name__ == '__main__':
    {'quast': quast, 'collect': collect}[sys.argv[1]]()
