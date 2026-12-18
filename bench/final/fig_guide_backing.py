"""Figure of results/guide_backing.tsv (bench/final/guide_backing_tally.py). Run from the repo root."""
import csv, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows = [r for r in csv.DictReader(open('results/guide_backing.tsv'), delimiter='\t') if r['resolvable'] and r['resolvable'] != 'missing']
order = ['hs6_chimp', 'chr2_chimp', 'chr11_chimp', 'hs6_orangutan', 'chr2_orangutan', 'chr11_orangutan', 'fly_dsim', 'fly2_dsim', 'fly_dyak', 'fly2_dyak']
name = {'hs6': 'human chr6 (dev)', 'chr2': 'human chr2 (held out)', 'chr11': 'human chr11 (held out)', 'fly': 'fly 1 (dev)', 'fly2': 'fly 2 (held out)'}
gl = {'chimp': 'chimp', 'orangutan': 'orangutan', 'dsim': 'D. simulans', 'dyak': 'D. yakuba'}
R = {r['case_guide']: r for r in rows}
fig, ax = plt.subplots(figsize=(12, 6.6)); fig.subplots_adjust(left=0.27, right=0.96, top=0.80, bottom=0.17)
for i, k in enumerate(order):
    r = R[k]; j, nb = map(int, r['v8_joined_of_backed'].split('/')); none = int(r['guide_none'])
    segs = [(j, '#2f6db3'), (nb - j, '#f08a24'), (none, '#c9ccd1')]; left = 0
    for v, c in segs:
        if v: ax.barh(i, v, 0.66, left=left, color=c, edgecolor='white', linewidth=1.5); ax.text(left + v / 2, i, str(v), ha='center', va='center', fontsize=10, color='white' if c != '#c9ccd1' else '#333333', fontweight='bold')
        left += v
    c, g = k.rsplit('_', 1)
    ax.text(-0.6, i, f'{name[c]}, {gl[g]}', ha='right', va='center', fontsize=10.5, color='#191919')
ax.set_ylim(len(order) - 0.4, -0.6); ax.set_yticks([]); ax.set_xlim(0, 40); ax.set_xlabel('breaks between contigs that the graph can resolve (v8\'s right joins with the true genome as guide)', fontsize=10, color='#555555')
for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
for y in (2.5, 5.5): ax.axhline(y, color='#e0e0e0', lw=1)
fig.text(0.02, 0.965, 'The guide backs far more breaks than v8 joins: about half are left on the table', fontsize=14.5, fontweight='bold', va='top', color='#191919')
fig.text(0.02, 0.905, 'For each break the graph can resolve, does the real guide say which contig comes next (one guide alignment covers both contig ends,\n'
         'or each end matches the guide in exactly one place, facing the other)? And did v8 (ours) make that join with that guide?', fontsize=10.5, va='top', color='#555555', linespacing=1.4)
for k, (c, t) in enumerate([('#2f6db3', 'guide backs it, v8 joined it'), ('#f08a24', 'guide backs it, v8 did NOT join it'), ('#c9ccd1', 'guide does not back it')]):
    fig.patches.append(plt.Rectangle((0.27 + k * 0.24, 0.04), 0.015, 0.03, transform=fig.transFigure, fc=c, ec='none'))
    fig.text(0.29 + k * 0.24, 0.055, t, fontsize=10, va='center', color='#191919')
fig.savefig('results/guide_backing.png', dpi=150)
