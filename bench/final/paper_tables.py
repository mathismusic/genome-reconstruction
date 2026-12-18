"""Paper tables from results/summary.tsv, written as LaTeX (booktabs) and Markdown to results/tables/.

main      held-out then dev cases x real guides; NGA50 (kb) and misassemblies for SPAdes, RagTag (default),
          GraphAligner, SPAdes given the guide, and ours (v8)
joins     joins made, wrong partners and ok fills for ours, GraphAligner and RagTag, with totals
ablation  v8 against the one-sided ablation, summed over real guides (rat excluded)
full      every row of summary.tsv (appendix)

usage: python bench/final/paper_tables.py
"""
import csv, os

R = list(csv.DictReader(open('results/summary.tsv'), delimiter='\t'))
ROW = {(r['case'], r['guide'], r['method']): r for r in R}
SPADES = {r['case']: r for r in R if r['method'] == 'spades'}
CASES = [('held-out', [('human_chr2', 'Human chr2'), ('human_chr11', 'Human chr11'), ('fly2', 'Fly 2')]),
         ('dev', [('human_chr6', 'Human chr6'), ('fly1', 'Fly 1'), ('syn3b', 'Syn3B'), ('jkd6159', 'JKD6159')])]
MAIN = [('spades', 'SPAdes'), ('ragtag_default', 'RagTag$^\\dagger$'), ('graphaligner', 'GraphAligner'),
        ('spades_guide', 'SPAdes+guide'), ('v8', 'Ours')]
OUT = 'results/tables'
SHORT = {'S. aureus AP024738': 'S. aureus'}


def guides(case):
    return list(dict.fromkeys(r['guide'] for r in R if r['case'] == case and r['guide'] not in ('-', 'true genome')))


def cell(case, guide, method):
    r = SPADES[case] if method == 'spades' else ROW[(case, guide, method)]
    return r


def show(r, key):
    if r['status'] == 'timeout': return 't/o'
    if r['status'] != 'ok': return '--'
    if key == 'NGA50': return f"{round(int(r['NGA50']) / 1000):,}"
    return r[key]


def latex(c):
    for sp in ('D. simulans', 'D. yakuba', 'S. aureus'): c = c.replace(sp, f'\\emph{{{sp}}}')
    return c.replace('_', '\\_')


def write(name, header, rows, latex_head, caption, colspec):
    """rows: list of lists of cells, or a string for a section label."""
    os.makedirs(OUT, exist_ok=True)
    n = len(header)
    with open(f'{OUT}/{name}.md', 'w') as f:
        f.write('| ' + ' | '.join(h.replace('$^\\dagger$', '†') for h in header) + ' |\n|' + '---|' * n + '\n')
        for row in rows:
            f.write(f'| **{row}** |' + ' |' * (n - 1) + '\n' if isinstance(row, str) else '| ' + ' | '.join(row) + ' |\n')
    with open(f'{OUT}/{name}.tex', 'w') as f:
        f.write('\\begin{table}[t]\n\\centering\n\\footnotesize\n\\setlength{\\tabcolsep}{2.5pt}\n')
        f.write(f'\\caption{{{caption}}}\n\\label{{tab:{name}}}\n\\begin{{tabular}}{{{colspec}}}\n\\toprule\n{latex_head}\\midrule\n')
        for row in rows:
            if isinstance(row, str): f.write(f'\\multicolumn{{{n}}}{{l}}{{\\emph{{{row}}}}}\\\\\n')
            else: f.write(' & '.join(latex(c) for c in row) + ' \\\\\n')
        f.write('\\bottomrule\n\\end{tabular}\n\\end{table}\n')


def main_table():
    header = ['Case', 'Guide'] + [f'{lab} {m}' for _, lab in MAIN for m in ('NGA50', 'Mis.')]
    head = ' & & ' + ' & '.join(f'\\multicolumn{{2}}{{c}}{{{lab}}}' for _, lab in MAIN) + ' \\\\\n'
    head += ''.join(f'\\cmidrule(lr){{{3 + 2 * i}-{4 + 2 * i}}}' for i in range(len(MAIN))) + '\n'
    head += 'Case & Guide' + ' & NGA50 & Mis.' * len(MAIN) + ' \\\\\n'
    rows = []
    for split, cases in CASES:
        rows.append('Held-out cases' if split == 'held-out' else 'Development cases')
        for case, label in cases:
            for i, g in enumerate(guides(case)):
                rows.append([label if i == 0 else '', SHORT.get(g, g)] + [show(cell(case, g, m), k) for m, _ in MAIN for k in ('NGA50', 'misassemblies')])
    write('main', header, rows, head,
          'Assembly quality with a real guide genome. NGA50 in kb; Mis.: QUAST misassemblies (sequence joined across '
          '$\\geq$1 kb in the truth). t/o: did not finish; --: not run. $^\\dagger$RagTag fills gaps with N and QUAST '
          'does not break its scaffolds at N gaps, so its NGA50 spans sequence it did not assemble.',
          'll' + 'rr' * len(MAIN))


def joins_table():
    M = [('v8', 'Ours', True), ('graphaligner', 'GraphAligner', True), ('ragtag_default', 'RagTag', False)]
    header = ['Case', 'Guide'] + [f'{lab} {k}' for _, lab, fill in M for k in (('joins', 'wrong', 'fill ok') if fill else ('joins', 'wrong'))]
    head = ' & & ' + ' & '.join(f'\\multicolumn{{{3 if fill else 2}}}{{c}}{{{lab}}}' for _, lab, fill in M) + ' \\\\\n'
    head += '\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-10}\n'
    head += 'Case & Guide & joins & wrong & fill ok & joins & wrong & fill ok & joins & wrong \\\\\n'
    keys = lambda fill: ('joins', 'joins_wrong_partner', 'fill_ok') if fill else ('joins', 'joins_wrong_partner')
    rows, tot = [], {}
    for split, cases in CASES:
        rows.append('Held-out cases' if split == 'held-out' else 'Development cases')
        for case, label in cases:
            for i, g in enumerate(guides(case)):
                row = [label if i == 0 else '', SHORT.get(g, g)]
                for m, _, fill in M:
                    r = ROW[(case, g, m)]
                    for k in keys(fill):
                        row.append(r[k] if r['status'] == 'ok' and r[k] != '' else ('t/o' if r['status'] == 'timeout' else '--'))
                        if r['status'] == 'ok' and r[k] != '':
                            tot.setdefault((split, m, k), 0); tot[(split, m, k)] += int(r[k])
                rows.append(row)
    rows.append('Totals')
    for split, lab in (('held-out', 'held-out'), ('dev', 'development')):
        rows.append(['', lab] + [str(tot.get((split, m, k), 0)) for m, _, fill in M for k in keys(fill)])
    write('joins', header, rows, head,
          'Joins between contigs, scored against the truth. wrong: the two contigs joined are not neighbours in the '
          'truth. fill ok: the sequence put between two right neighbours matches the truth within 200 bp. RagTag '
          'fills with N, so it has no fill column; its joins are scored from its AGP by contig order along the truth. Totals are over the runs that finished.',
          'll' + 'rrr' * 2 + 'rr')


def ablation_table():
    K = [('joins', 'joins'), ('joins_right_partner', 'right'), ('joins_wrong_partner', 'wrong'), ('fill_ok', 'fill ok'),
         ('fill_local', 'local'), ('fill_relocation', 'reloc.'), ('fill_broken', 'broken'),
         ('misassemblies', 'Mis.'), ('local_misassemblies', 'local Mis.')]
    rows = []
    for m, lab in (('v8', 'Ours (v8)'), ('v8_onesided_ablation', '+ one-sided joins')):
        s = [sum(int(r[k] or 0) for r in R if r['method'] == m and r['status'] == 'ok'
                 and r['guide'] not in ('true genome', 'rat')) for k, _ in K]
        rows.append([lab] + [str(x) for x in s])
    header = ['Method'] + [lab for _, lab in K]
    head = ' & \\multicolumn{7}{c}{joins and their fills} & \\multicolumn{2}{c}{QUAST} \\\\\n\\cmidrule(lr){2-8}\\cmidrule(lr){9-10}\n'
    head += ' & '.join(header) + ' \\\\\n'
    write('ablation', header, rows, head,
          'Ablation: also joining when only one contig end chooses the other (one-sided joins). Sums over all runs '
          'with a real guide other than rat. The one-sided rule was set after seeing every case, held-out ones '
          'included.', 'l' + 'r' * len(K))


def full_table():
    K = ['contigs', 'NGA50', 'misassemblies', 'local_misassemblies', 'genome_fraction', 'N_per_100kbp', 'joins', 'joins_wrong_partner']
    header = ['case', 'split', 'guide', 'method', 'status'] + K
    rows = [[r[k] for k in header] for r in R]
    head = ' & '.join(h.replace('_', '\\_') for h in header) + ' \\\\\n'
    write('full', header, rows, head, 'All runs (results/summary.tsv).', 'lllll' + 'r' * len(K))


main_table(); joins_table(); ablation_table(); full_table()
print('wrote', ', '.join(sorted(os.listdir(OUT))))
