"""Figure: graph-level method (scripts/graph_resolve.py) against SPAdes, contig-level ours and RagTag.
Numbers from bench/graph_method/out/summary_v{1,2,3}.txt and the per-case joins_score.txt files,
bench/human_rat/out/fix_regress/summary_noN.txt and bench/human_rat/out/quast_ragtag_vs_ours."""
import re, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

BLUE, ORANGE, GREY, DARK, RED = '#257de0', '#f47230', '#c3c8d2', '#6b7385', '#dc3c3d'
TEXT, TEXT2 = '#191919', '#666666'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})
G = 'bench/graph_method/out/'


def quast(line):
    return {k: float(v) for k, v in re.findall(r'(NGA50|misasm)=(\d+)', line)}


graph = {c: quast(l) for l in open(G + 'summary_v3.txt') for c in [l.split()[0].replace('graph_', '')]}
noN = {l.split()[0]: quast(l) for l in open('bench/human_rat/out/fix_regress/summary_noN.txt')}
rag = {}
for l in open('bench/human_rat/out/quast_ragtag_vs_ours/transposed_report.tsv'):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'Assembly': h = {k: i for i, k in enumerate(f)}
    elif f[0].startswith('ragtag_') and f[0].endswith('_default'):
        rag['hs_' + f[0].split('_')[1]] = {'NGA50': float(f[h['NGA50']]), 'misasm': float(f[h['# misassemblies']])}


def decisions(path):
    t = open(path).read().split('\n')[2]
    return [int(x) for x in re.findall(r'(?:correct|wrong)=(\d+)', t)]


def title(ax, t, sub):
    ax.text(0, 1.16, t, transform=ax.transAxes, fontsize=14, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.14, sub, transform=ax.transAxes, fontsize=10.5, color=TEXT2, va='top', linespacing=1.35)


def clean(ax):
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.tick_params(colors=TEXT2); ax.yaxis.grid(True, color='#eef0f4'); ax.set_axisbelow(True)


guides = ['rat', 'orangutan', 'chimp', 'oracle']
hs = ['hs_' + g for g in guides]
series = [('SPAdes contigs', GREY, {c: graph['spades_hs'] for c in hs}), ('RagTag', DARK, rag),
          ('ours, contig level', ORANGE, noN), ('ours, graph level (v3)', BLUE, graph)]

fig = plt.figure(figsize=(17, 11), dpi=150)
gs = fig.add_gridspec(2, 2, left=0.06, right=0.98, top=0.86, bottom=0.07, hspace=0.62, wspace=0.2)
x = np.arange(len(guides)); w = 0.2

ax = fig.add_subplot(gs[0, 0]); clean(ax)
for k, (name, col, d) in enumerate(series):
    v = [d[c]['NGA50'] / 1e3 for c in hs]
    ax.bar(x + (k - 1.5) * w, v, w, color=col, label=name)
    for xi, vi in zip(x + (k - 1.5) * w, v):
        ax.text(xi, vi * 1.08, f'{vi:.0f}', ha='center', va='bottom', fontsize=8.5, color=TEXT2, rotation=90)
ax.set_yscale('log'); ax.set_ylim(100, 40000); ax.set_xticks(x, [f'guide: {g}' for g in guides])
ax.set_ylabel('NGA50 (kb, log scale)', color=TEXT2)
ax.legend(frameon=False, ncol=4, fontsize=10, loc='upper left', bbox_to_anchor=(0, 1.02))
title(ax, 'Human 5 Mb window: contiguity (NGA50)',
      'v3 starts from SPAdes contigs, so it can only add length: 210 kb with rat (no decisions),\n'
      '240-342 kb with apes. RagTag reaches ~4.9 Mb because it may glue across holes; ours never does.')

ax = fig.add_subplot(gs[0, 1]); clean(ax)
for k, (name, col, d) in enumerate(series):
    v = [d[c]['misasm'] for c in hs]
    ax.bar(x + (k - 1.5) * w, v, w, color=col)
    for xi, vi in zip(x + (k - 1.5) * w, v):
        ax.text(xi, vi + 1.2, f'{vi:.0f}', ha='center', va='bottom', fontsize=9, color=TEXT2)
ax.set_xticks(x, [f'guide: {g}' for g in guides]); ax.set_ylabel('QUAST misassemblies', color=TEXT2)
ax.set_ylim(0, 108)
title(ax, 'Human: misassemblies (QUAST, relocations > 1 kb)',
      'The graph method makes 0-2. Contig-level ours makes 13-95, because without N-gaps every\n'
      'glued hole counts. RagTag\'s 15 with rat are all joins across scaffold gaps.')

ax = fig.add_subplot(gs[1, 0]); clean(ax)
cases = ['hs_orangutan', 'hs_chimp', 'hs_oracle']
labels, cor, wro = [], [], []
for c in cases:
    for v, d in (('v1', f'{G}v1_{c}'), ('v2', f'{G}v2_{c}'), ('v3', f'{G}{c}')):
        a, b = decisions(d + '/joins_score.txt')
        labels.append(v); cor.append(a); wro.append(b)
xs = np.arange(len(labels)) + np.repeat(np.arange(len(cases)) * 0.6, 3)
ax.bar(xs, cor, 0.7, color=BLUE, label='correct join')
ax.bar(xs, wro, 0.7, bottom=cor, color=RED, label='wrong join')
for xi, a, b in zip(xs, cor, wro):
    ax.text(xi, a + b + 1.5, f'{a}/{a + b}', ha='center', va='bottom', fontsize=9, color=TEXT2)
ax.set_xticks(xs, labels, fontsize=10)
for i, c in enumerate(cases):
    ax.text(xs[3 * i + 1], -0.13, f'guide: {c[3:]}', transform=ax.get_xaxis_transform(), ha='center', va='top', color=TEXT2); ax.set_ylabel('reciprocal joins', color=TEXT2); ax.set_ylim(0, 112)
ax.legend(frameon=False, loc='upper left', fontsize=10)
title(ax, 'Per-decision accuracy (joins checked against the truth)',
      'v1/v2 decide between raw unitigs, v3 only where a SPAdes contig stops (39 anchor contigs).\n'
      'Rat makes no decision in any version: no window aligns to rat across both 1 kb flanks.')

ax = fig.add_subplot(gs[1, 1]); clean(ax)
bact = [('syn3b', 'Syn3B (guide Syn1.0)'), ('jkd', 'JKD6159 (guide S. aureus)')]
bs = [('SPAdes contigs', GREY, lambda c: graph['spades_' + c]), ('ours, contig level', ORANGE, lambda c: noN[c]),
      ('ours, graph level (v3)', BLUE, lambda c: graph[c])]
xb = np.arange(2); wb = 0.25
for k, (name, col, get) in enumerate(bs):
    for xi, (c, _) in zip(xb + (k - 1) * wb, bact):
        q = get(c)
        ax.bar(xi, q['NGA50'] / 1e3, wb, color=col)
        ax.text(xi, q['NGA50'] / 1e3 * 1.08, f"{q['NGA50'] / 1e3:.0f} kb\n{q['misasm']:.0f} mis.", ha='center',
                va='bottom', fontsize=9, color=TEXT2)
ax.set_yscale('log'); ax.set_ylim(5, 3000); ax.set_xticks(xb, [b for _, b in bact])
ax.set_ylabel('NGA50 (kb, log scale)', color=TEXT2)
title(ax, 'Bacteria: NGA50 and misassemblies',
      'Syn3B: one correct join, 283 -> 321 kb. JKD6159: 69% of the graph has no links, so only\n'
      '2 joins; splitting SPAdes\' 6 gapped contigs at their gaps costs a little NGA50.')

fig.savefig('viz/graph_method/graph_results.png')
