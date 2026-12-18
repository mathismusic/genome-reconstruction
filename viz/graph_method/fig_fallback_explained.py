"""What the shortest-walk fallback does, why the guide walk is the best-fit alignment, why scoring both side by
side loses joins, and the one-sided-junction question. Sketch panels + real panels read from
bench/graph_method/out/summary_{v6,parallel}.txt and out/diag_parallel_chimp.txt."""
import ast, re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

O = 'bench/graph_method/out'
BLUE, BLUE2, AQUA, ORANGE, GREY, RED, PURPLE = '#257de0', '#9cc3f0', '#00b894', '#f47230', '#8a93a6', '#dc3c3d', '#8e6cc9'
TEXT, TEXT2, TRACK, LGREY = '#191919', '#666666', '#eef0f4', '#c9ced8'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})


def title(ax, t, sub):
    ax.text(0, 1.15, t, transform=ax.transAxes, fontsize=14.5, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.13, sub, transform=ax.transAxes, fontsize=10.5, color=TEXT2, va='top', linespacing=1.35)


def box(ax, x0, x1, y, c, label, h=0.07, tc='white', fs=11):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, fc=c, ec='white', lw=1.5))
    ax.text((x0 + x1) / 2, y, label, ha='center', va='center', color=tc, fontweight='bold', fontsize=fs)


def arrow(ax, p, q, c, ls='-', lw=2.0, rad=0.0):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=13, color=c, lw=lw, ls=ls,
                                 connectionstyle=f'arc3,rad={rad}'))


fig = plt.figure(figsize=(21, 14), dpi=150)
gs = fig.add_gridspec(2, 3, left=0.04, right=0.98, top=0.88, bottom=0.06, hspace=0.6, wspace=0.18)

# A: the fallback
ax = fig.add_subplot(gs[0, 0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Fallback: one route per anchor, then score',
      'Step 1, before looking at the guide: search outward from X through\n'
      'repeat pieces; keep only the SHORTEST route to each anchor reached,\n'
      'and stop at any anchor\'s first piece. Step 2: score each route (right).')
box(ax, 0.02, 0.20, 0.55, BLUE, 'X')
for y, lab, c in [(0.88, 'Y', AQUA), (0.55, 'Z', ORANGE), (0.22, 'W', PURPLE)]:
    box(ax, 0.80, 0.98, y, c, lab)
box(ax, 0.40, 0.52, 0.80, GREY, 'a', h=0.06); box(ax, 0.40, 0.52, 0.55, GREY, 'b', h=0.06)
box(ax, 0.33, 0.45, 0.30, GREY, 'c', h=0.06); box(ax, 0.55, 0.67, 0.30, GREY, 'd', h=0.06)
arrow(ax, (0.20, 0.57), (0.40, 0.79), TEXT, lw=2.4); arrow(ax, (0.52, 0.80), (0.80, 0.87), TEXT, lw=2.4)
arrow(ax, (0.20, 0.55), (0.40, 0.55), TEXT, lw=2.4); arrow(ax, (0.52, 0.55), (0.80, 0.55), TEXT, lw=2.4)
arrow(ax, (0.20, 0.53), (0.33, 0.31), TEXT, lw=2.4); arrow(ax, (0.45, 0.30), (0.55, 0.30), LGREY, lw=1.6, ls='--')
arrow(ax, (0.67, 0.30), (0.80, 0.23), LGREY, lw=1.6, ls='--'); arrow(ax, (0.45, 0.31), (0.80, 0.53), LGREY, lw=1.6, ls='--', rad=-0.2)
arrow(ax, (0.45, 0.29), (0.80, 0.21), TEXT, lw=2.4, rad=0.1)
ax.text(0.5, 0.08, 'black: the one route kept per anchor (shortest)\ngrey dashed: longer routes, never considered',
        ha='center', fontsize=10, color=TEXT2, va='top', linespacing=1.35)

# B: scoring and the guide walk
ax = fig.add_subplot(gs[0, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Scoring a route vs. the guide walk',
      'Score of a route: build its "window" = last 1 kb of X + route + first 1 kb\n'
      'of the next anchor, align it to the guide near X; score = letters that match.\n'
      'Highest score wins if it beats the best route to every other anchor.')
ax.add_patch(Rectangle((0.0, 0.76), 1, 0.10, fc=TRACK, ec='none'))
for a, b, c, n in [(0.02, 0.24, BLUE, 'X'), (0.24, 0.33, GREY, 'c'), (0.33, 0.42, GREY, 'd'), (0.42, 0.64, PURPLE, 'W'),
                   (0.64, 0.98, LGREY, '…guide continues…')]:
    box(ax, a, b, 0.81, c, n, h=0.07, tc='white' if c != LGREY else TEXT2, fs=10)
ax.text(0.0, 0.89, 'guide near X', fontsize=10, color=TEXT2)
box(ax, 0.12, 0.24, 0.58, BLUE, '1 kb X', fs=9.5); box(ax, 0.24, 0.33, 0.58, GREY, 'c', fs=10)
box(ax, 0.33, 0.45, 0.58, PURPLE, '1 kb W', fs=9.5)
ax.text(0.47, 0.58, '← window of route X-c-W: matches c, mismatches at W\n    (the true route is X-c-d-W, longer)',
        fontsize=9.5, color=RED, va='center')
ax.text(0.5, 0.40, 'Guide walk (the primary step since v6) IS a best-fit alignment:',
        ha='center', fontsize=11, color=BLUE, fontweight='bold')
ax.text(0.5, 0.34, "GraphAligner aligns the guide's own letters after X to the graph,\n"
        'choosing at every fork the branch that matches best, and the route is\n'
        'read off that alignment: X-c-d-W. No route has to be listed first.',
        ha='center', fontsize=10.5, color=TEXT, va='top', linespacing=1.4)
ax.text(0.5, 0.10, 'The fallback runs only for ends where that alignment\nnever reaches another anchor.',
        ha='center', fontsize=10.5, color=TEXT2, va='top', linespacing=1.35)

# C: decision 2 sketch
ax = fig.add_subplot(gs[0, 2]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Open question: join when only one side decides?',
      'Rule today: a join is made only if BOTH ends pick each other (a double check\n'
      'against wrong joins). Syn3B\'s last junction: from Y the guide clearly reaches X;\n'
      'from X the guide has 4.4 kb the sample lost, so X picks nothing.')
box(ax, 0.03, 0.30, 0.55, BLUE, 'X'); box(ax, 0.70, 0.97, 0.55, AQUA, 'Y')
box(ax, 0.42, 0.58, 0.55, GREY, 'repeat', h=0.06, fs=10)
arrow(ax, (0.70, 0.60), (0.30, 0.60), AQUA, lw=2.6, rad=0.35)
ax.text(0.5, 0.80, 'Y picks X (guide walk reaches X)', ha='center', fontsize=10.5, color=AQUA)
ax.text(0.17, 0.40, 'X picks nothing:\nguide leaves the graph\nright at X\'s end', ha='center', fontsize=10, color=RED, va='top')
ax.text(0.5, 0.17, 'Join anyway when one side picks and the other picks NOTHING?\n'
        '(not when the other side picks someone else)', ha='center', fontsize=10.5, color=TEXT, va='top',
        linespacing=1.35, fontweight='bold')

# D: v6 vs side by side
ax = fig.add_subplot(gs[1, 0])
title(ax, 'Real data: scoring both side by side is worse',
      'Joins right (bar) and wrong (red) for v6 (guide walk first, fallback only\n'
      'where it fails) vs both kinds of route scored together. Rat, Syn3B, JKD: same.')
CASES = [('hs_chimp', 'chimp'), ('hs_orangutan', 'orangutan'), ('hs_oracle', 'perfect')]


def summary(tag):
    out = {}
    for line in open(f'{O}/summary_{tag}.txt'):
        m = re.match(r'graph_(\S+) \| .*NGA50=(\d+) misasm=(\d+).*all correct=(\d+) wrong=(\d+)', line)
        if m: out[m[1]] = dict(nga50=int(m[2]), mis=int(m[3]), right=int(m[4]), wrong=int(m[5]))
    return out


S = {t: summary(t) for t in ('v6', 'parallel')}
w = 0.36
for j, (tag, lab, c) in enumerate([('v6', 'v6 (adopted)', BLUE), ('parallel', 'side by side', BLUE2)]):
    for i, (case, _) in enumerate(CASES):
        r = S[tag][case]; x = i + (j - 0.5) * w
        ax.bar(x, r['right'], w * 0.92, color=c, edgecolor='white', lw=1.5, label=lab if i == 0 else None)
        if r['wrong']: ax.bar(x, r['wrong'], w * 0.92, bottom=r['right'], color=RED, edgecolor='white', lw=1.5)
        nga = f"{r['nga50'] / 1e6:.1f} Mb" if r['nga50'] >= 1e6 else f"{r['nga50'] / 1e3:.0f} kb"
        ax.text(x, r['right'] + r['wrong'] + 0.6, f"{r['right']}" + (f"+{r['wrong']}✗" if r['wrong'] else '') + f"\n{nga}",
                ha='center', fontsize=9.5, color=RED if r['wrong'] else TEXT, linespacing=1.15)
ax.set_xticks(range(len(CASES))); ax.set_xticklabels([f'human, {l} guide' for _, l in CASES])
ax.set_ylabel('joins'); ax.set_ylim(0, 44); ax.legend(frameon=False, loc='upper left')
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.grid(axis='y', color='#e5e7eb', lw=0.8); ax.set_axisbelow(True)

# E: why
ax = fig.add_subplot(gs[1, 1:])
title(ax, 'Real data: why: a wrong anchor\'s shortest route out-scores the true guide walk',
      'Chimp guide, every end of a join that v6 makes and side-by-side loses. Score = matched letters of the window.\n'
      'Where the wrong route wins, that end picks a wrong anchor, nobody picks it back, and the true join is lost.\n'
      'Shaded and unshaded bands alternate; each band holds the two ends of one join.')
rows = []
for line in open(f'{O}/diag_parallel_chimp.txt'):
    _, end, rest = line.split(' ', 2)
    cands = ast.literal_eval(rest)
    g = max([c for c in cands if 'G' in c[2]], key=lambda c: c[0])
    wrong = [c for c in cands if c[1] != g[1]]
    b = max(wrong, key=lambda c: c[0]) if wrong else (0, '-', '', 0)
    rows.append((end, g, b))
ORDER = ['NODE_13+', 'NODE_35-', 'NODE_14+', 'NODE_2-', 'NODE_20-', 'NODE_4-', 'NODE_35+', 'NODE_9+']
rows.sort(key=lambda r: ORDER.index(r[0]))
for i, (end, g, b) in enumerate(rows):
    lost = b[0] > g[0]
    ax.bar(i - 0.2, g[0], 0.38, color=BLUE, edgecolor='white', lw=1.5, label='true guide walk' if i == 0 else None)
    ax.bar(i + 0.2, b[0], 0.38, color=RED if lost else LGREY, edgecolor='white', lw=1.5,
           label='best route to a wrong anchor (wins)' if lost and i == 0 else None)
    ax.text(i - 0.2, g[0] + 60, f'{g[3]}\npieces', ha='center', fontsize=8.5, color=TEXT2, linespacing=1.05)
    ax.text(i + 0.2, b[0] + 60, f'{b[3]}\npieces', ha='center', fontsize=8.5, color=TEXT2, linespacing=1.05)
    ax.text(i, -560, f'{end}\n→ {g[1]}' + ('\npicks wrong' if lost else '\nkeeps'), ha='center', fontsize=9,
            color=RED if lost else TEXT, linespacing=1.2)
ax.bar([0], [0], color=LGREY, label='best route to a wrong anchor (loses)')
ax.set_xticks([]); ax.set_ylim(0, 5400); ax.set_xlim(-0.6, len(rows) - 0.4)
ax.set_ylabel('window score (matched letters)')
for k in range(0, len(rows), 2):
    ax.axvspan(k - 0.5, k + 1.5, color='#f6f7f9' if (k // 2) % 2 == 0 else 'white', zorder=0)
ax.legend(frameon=False, loc='upper right', fontsize=9.5, ncol=3)
for s in ('top', 'right'): ax.spines[s].set_visible(False)

fig.text(0.04, 0.965, 'The fallback, explained: why the route comes from the guide first, and scoring is only a backup',
         fontsize=18.5, fontweight='bold', color=TEXT)
fig.savefig('viz/graph_method/fallback_explained.png')
print('wrote viz/graph_method/fallback_explained.png')
