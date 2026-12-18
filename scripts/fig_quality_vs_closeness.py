"""Assembly quality against guide closeness for 74 candidate guides of S. aureus
JKD6159. Left column: the full range, where the species boundary dominates.
Right column: the S. aureus guides alone, where the trend is visible."""
import csv, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

S1, S2, S3 = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID = '#191919', '#666666', '#d8d8d8'
L = 2818670

prox = {r['genome']: r for r in csv.DictReader(open('bench/jkd6159/out/ancestral/proxy.tsv'), delimiter='\t')}
sw = {r['genome']: r for r in csv.DictReader(open('bench/jkd6159/out/ancestral/sweep.tsv'), delimiter='\t')}

def grp(g):
    k = g.split('__')[0]
    if k.startswith(('named_', 'sample_')): return 0
    return 1 if k == 'out_argenteus' else 2

pts = [[], [], []]
for g, p in prox.items():
    if g not in sw: continue
    try:
        m, n = float(sw[g]['misassemblies']), float(sw[g]['NGA50'])
    except ValueError:
        continue
    pts[grp(g)].append((float(p['identity']), m / (L / 1e6), n / L))

BASE = (2 / (L / 1e6), 20672 / L)
cols = [S1, S2, S3]
names = ['S. aureus (same species)', 'S. argenteus (sister species)', 'other Staphylococcus']
ys = [(1, 'misassemblies per Mb'), (2, 'NGA50 / genome length')]

fig, ax = plt.subplots(2, 2, figsize=(11.4, 8.2), facecolor='white')
for r, (yi, ylab) in enumerate(ys):
    for c in range(2):
        a = ax[r][c]
        a.set_facecolor('white')
        a.axhline(BASE[r], color=INK2, ls=(0, (5, 3)), lw=1.4, zorder=1)
        groups = range(3) if c == 0 else [0]
        for gi in groups:
            a.scatter([p[0] for p in pts[gi]], [p[yi] for p in pts[gi]], s=64,
                      c=cols[gi], alpha=.85, linewidths=1.1, edgecolors='white', zorder=3)
        if c == 0:
            a.annotate('no guide at all', (0.015, BASE[r]), xycoords=('axes fraction', 'data'),
                       va='top', ha='left', fontsize=8.5, color=INK2)
            for gi, lbl in enumerate(names):
                mx = sum(p[0] for p in pts[gi]) / len(pts[gi])
                my = max(p[yi] for p in pts[gi])
                a.annotate(lbl, (mx, my), textcoords='offset points',
                           xytext=(10 if gi == 0 else 0, 11),
                           ha='right' if gi == 0 else 'center',
                           fontsize=8.5, color=cols[gi], fontstyle='italic')
        else:
            x = np.array([p[0] for p in pts[0]]); y = np.array([p[yi] for p in pts[0]])
            m, b = np.polyfit(x, y, 1)
            xx = np.linspace(x.min(), x.max(), 2)
            a.plot(xx, m * xx + b, color=INK, lw=1.8, zorder=4)
            rr = np.corrcoef(x, y)[0, 1]
            a.annotate(f'r = {rr:+.2f}   n = {len(x)}', (0.025, 0.96), xycoords='axes fraction',
                       ha='left', va='top', fontsize=10, color=INK)
        a.set_xlabel('gap-compressed identity to target', fontsize=9.5, color=INK2)
        if c == 0: a.set_ylabel(ylab, fontsize=10, color=INK)
        a.grid(True, color=GRID, lw=.7, zorder=0)
        a.set_axisbelow(True)
        for s in ('top', 'right'): a.spines[s].set_visible(False)
        for s in ('left', 'bottom'): a.spines[s].set_color(GRID)
        a.tick_params(colors=INK2, labelsize=8.5, length=3)

ax[0][0].set_title('all 74 candidate guides', fontsize=10.5, color=INK, loc='left', pad=24)
ax[0][1].set_title('S. aureus guides alone', fontsize=10.5, color=INK, loc='left', pad=24)
fig.legend(handles=[Line2D([], [], marker='o', ls='', mfc=c, mec='white', ms=8.5, label=n)
                    for c, n in zip(cols, names)],
           loc='upper center', ncol=3, frameon=False, fontsize=9, bbox_to_anchor=(.5, .947))
fig.text(.5, .972, 'Closer guides give better assemblies — but no available guide is close enough',
         ha='center', fontsize=12.5, color=INK)
fig.subplots_adjust(left=.082, right=.985, top=.845, bottom=.078, hspace=.32, wspace=.16)
fig.savefig('viz/ancestral/quality_vs_closeness.png', dpi=200, facecolor='white')
fig.savefig('viz/ancestral/quality_vs_closeness.svg', facecolor='white')
print('wrote figure')
