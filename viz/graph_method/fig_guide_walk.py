"""The guide walk (scripts/graph_resolve.py v6): how an end is decided now, and what it changed.
Sketch panel (no data) + real panels read from bench/graph_method/out/summary_{v5,align_best,v6}.txt and
bench/graph_method/out/diag_fallback/{chimp,orangutan}.log."""
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

O = 'bench/graph_method/out'
BLUE, BLUE2, AQUA, ORANGE, GREY, RED = '#257de0', '#9cc3f0', '#00b894', '#f47230', '#8a93a6', '#dc3c3d'
TEXT, TEXT2, TRACK, LGREY = '#191919', '#666666', '#eef0f4', '#c9ced8'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})

CASES = [('hs_chimp', 'human, chimp guide'), ('hs_orangutan', 'human, orangutan guide'),
         ('hs_oracle', 'human, perfect guide'), ('jkd', 'S. aureus JKD6159')]
RUNS = [('v5', 'before (shortest walk)', LGREY), ('align_best', 'guide walk only', BLUE2), ('v6', 'now (guide walk + fallback)', BLUE)]


def summary(tag):
    out = {}
    for line in open(f'{O}/summary_{tag}.txt'):
        m = re.match(r'graph_(\S+) \| .*NGA50=(\d+) misasm=(\d+).*all correct=(\d+) wrong=(\d+)', line)
        if m: out[m[1]] = dict(nga50=int(m[2]), mis=int(m[3]), right=int(m[4]), wrong=int(m[5]))
    return out


S = {tag: summary(tag) for tag, _, _ in RUNS}


def title(ax, t, sub):
    ax.text(0, 1.14, t, transform=ax.transAxes, fontsize=15, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.12, sub, transform=ax.transAxes, fontsize=11, color=TEXT2, va='top', linespacing=1.35)


def box(ax, x0, x1, y, c, label, h=0.075, tc='white'):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, fc=c, ec='white', lw=1.5))
    ax.text((x0 + x1) / 2, y, label, ha='center', va='center', color=tc, fontweight='bold', fontsize=11)


def arrow(ax, p, q, c, ls='-', rad=0.0, lw=2.2):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=14, color=c, lw=lw, ls=ls,
                                 connectionstyle=f'arc3,rad={rad}'))


fig = plt.figure(figsize=(18, 13.5), dpi=150)
gs = fig.add_gridspec(2, 2, left=0.07, right=0.97, top=0.89, bottom=0.06, hspace=0.55, wspace=0.2)

# A: sketch
ax = fig.add_subplot(gs[0, 0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Sketch: the guide now chooses the route, not the shortest path',
      'An anchor is a long contig present once in the genome (blue, aqua). Between anchors the graph has\n'
      'repeat pieces (grey) that can be crossed in several ways. Top: the guide genome around anchor X.')
ax.add_patch(Rectangle((0.02, 0.80), 0.96, 0.09, fc=TRACK, ec='none'))
for a, b, c, n in [(0.04, 0.30, BLUE, 'X'), (0.30, 0.62, GREY, 'B'), (0.62, 0.96, AQUA, 'Y')]:
    box(ax, a, b, 0.845, c, n, h=0.06)
ax.text(0.01, 0.845, 'guide', ha='right', va='center', fontsize=11, color=TEXT2)
box(ax, 0.04, 0.26, 0.42, BLUE, 'X'); box(ax, 0.74, 0.96, 0.42, AQUA, 'Y')
box(ax, 0.42, 0.58, 0.60, GREY, 'A (short)', h=0.065); box(ax, 0.36, 0.64, 0.24, GREY, 'B (long)', h=0.065)
arrow(ax, (0.26, 0.44), (0.42, 0.59), RED, ls='--'); arrow(ax, (0.58, 0.59), (0.74, 0.44), RED, ls='--')
arrow(ax, (0.26, 0.40), (0.36, 0.25), BLUE); arrow(ax, (0.64, 0.25), (0.74, 0.40), BLUE)
ax.text(0.50, 0.70, 'before: only the shortest walk to each anchor was a candidate (X-A-Y)',
        ha='center', fontsize=10.5, color=RED)
ax.text(0.50, 0.13, 'now: the guide after X is aligned to the graph, and the walk follows it (X-B-Y)\n'
        'until it enters the next anchor; repeat pieces never stop it',
        ha='center', fontsize=10.5, color=BLUE, va='top', linespacing=1.35)
ax.text(0.50, -0.02, "If the guide's path reaches no anchor, the old shortest-walk scoring decides that end (fallback).",
        ha='center', fontsize=10, color=TEXT2, va='top')

# B: joins right / wrong
ax = fig.add_subplot(gs[0, 1])
title(ax, 'Real data: more right joins, no wrong ones',
      'A join connects two anchors through the graph; it is right if they are neighbours, in that orientation,\n'
      'in the true genome. Bar = right joins; red cap = wrong joins. Syn3B and rat guide: unchanged.')
w = 0.26
for j, (tag, lab, c) in enumerate(RUNS):
    for i, (case, _) in enumerate(CASES):
        r = S[tag][case]; x = i + (j - 1) * w
        ax.bar(x, r['right'], w * 0.92, color=c, edgecolor='white', linewidth=1.5, label=lab if i == 0 else None)
        if r['wrong']:
            ax.bar(x, r['wrong'], w * 0.92, bottom=r['right'], color=RED, edgecolor='white', linewidth=1.5)
        ax.text(x, r['right'] + r['wrong'] + 0.6, f"{r['right']}" + (f"+{r['wrong']}✗" if r['wrong'] else ''),
                ha='center', fontsize=10, color=RED if r['wrong'] else TEXT)
ax.set_xticks(range(len(CASES))); ax.set_xticklabels([l for _, l in CASES], fontsize=10.5)
ax.set_ylabel('joins'); ax.set_ylim(0, 41)
ax.text(1, 13.5, 'wrong join gone,\npartly by luck (see text)', ha='center', fontsize=9, color=TEXT2)
ax.legend(frameon=False, fontsize=10, loc='upper left')
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.grid(axis='y', color='#e5e7eb', lw=0.8); ax.set_axisbelow(True)

# C: NGA50 relative to before
ax = fig.add_subplot(gs[1, 0])
title(ax, 'Real data: contiguity (NGA50), relative to before',
      'NGA50: after cutting the output wherever it disagrees with the true genome, half the genome lies in\n'
      'pieces at least this long. Label: NGA50, and misassemblies (places the output joins non-neighbours).')
for j, (tag, lab, c) in enumerate(RUNS):
    for i, (case, _) in enumerate(CASES):
        r, r0 = S[tag][case], S['v5'][case]; x = i + (j - 1) * w; v = r['nga50'] / r0['nga50']
        ax.bar(x, v, w * 0.92, color=c, edgecolor='white', linewidth=1.5)
        kb = f"{r['nga50'] / 1e6:.1f} Mb" if r['nga50'] >= 1e6 else f"{r['nga50'] / 1e3:.0f} kb"
        ax.text(x, v + 0.08, f"{kb}\n{r['mis']} mis", ha='center', fontsize=8.5, color=TEXT, linespacing=1.15)
ax.axhline(1, color=TEXT2, lw=1, ls=':')
ax.set_xticks(range(len(CASES))); ax.set_xticklabels([l for _, l in CASES], fontsize=10.5)
ax.set_ylabel('NGA50 / NGA50 before'); ax.set_ylim(0, 7.3)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.grid(axis='y', color='#e5e7eb', lw=0.8); ax.set_axisbelow(True)
ax.text(2.45, 5.6, 'the perfect guide contains\nthe true sequence, so this\nresult is close to circular', ha='left', fontsize=9.5, color=TEXT2, va='top')

# D: why ends still have no guide walk
ax = fig.add_subplot(gs[1, 1])
title(ax, 'Real data: why an end still gets no guide walk',
      'Anchor ends (of 78) whose guide alignment reaches no other anchor, by the first reason it fails;\n'
      'the fallback decides some of them. Most fail where the guide leaves the graph, at the end itself.')
LAB = {'end-unitig-not-in-path': "guide's path skips the anchor's own last piece",
       'path-ends-in-repeats': 'path stops in repeat pieces right after the end',
       'single-unitig-not-in-that-anchor': "enters an anchor's one-copy piece, not by its start",
       'other': 'other'}
rows = {}
for g in ('chimp', 'orangutan'):
    d = {}
    for line in open(f'{O}/diag_fallback/{g}.log'):
        m = re.match(r'WHY (\d+) (.+)', line)
        if m:
            k = m[2].split(' + ')[0] if m[2].split(' + ')[0] in LAB else 'other'
            d[k] = d.get(k, 0) + int(m[1])
    rows[g] = d
keys = list(LAB)
cols = [ORANGE, GREY, BLUE2, LGREY]
for yi, g in enumerate(('orangutan', 'chimp')):
    x = 0
    for k, c in zip(keys, cols):
        v = rows[g].get(k, 0)
        ax.barh(yi, v, 0.55, left=x, color=c, edgecolor='white', linewidth=1.5, label=LAB[k] if yi == 0 else None)
        if v >= 4: ax.text(x + v / 2, yi, str(v), ha='center', va='center', color='white' if c != LGREY else TEXT, fontweight='bold')
        x += v
    ax.text(x + 1, yi, f'{x} of 78 ends', va='center', fontsize=10, color=TEXT2)
ax.set_yticks([0, 1]); ax.set_yticklabels(['orangutan guide', 'chimp guide'])
ax.set_xlim(0, 80); ax.set_xlabel('anchor ends')
ax.set_ylim(-0.5, 2.6)
ax.legend(frameon=False, fontsize=9.5, loc='upper center', ncol=2)
for s in ('top', 'right'): ax.spines[s].set_visible(False)

fig.text(0.07, 0.965, 'The guide walk: align the guide into the assembly graph, follow it to the next anchor',
         fontsize=19, fontweight='bold', color=TEXT)
fig.savefig('viz/graph_method/guide_walk.png')
print('wrote viz/graph_method/guide_walk.png')
