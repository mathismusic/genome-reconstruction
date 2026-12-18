"""Why the fallback picks wrong anchors (real data: bench/graph_method/out/fallback_choice/{chimp,orangutan}.tsv) and
the place filter that removes them (sketch)."""
import collections
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

O = 'bench/graph_method/out'
BLUE, AQUA, ORANGE, GREY, RED = '#257de0', '#00b894', '#f47230', '#8a93a6', '#dc3c3d'
TEXT, TEXT2, TRACK = '#191919', '#666666', '#eef0f4'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})


def title(ax, t, sub):
    ax.text(0, 1.17, t, transform=ax.transAxes, fontsize=14, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.15, sub, transform=ax.transAxes, fontsize=10.5, color=TEXT2, va='top', linespacing=1.35)


fig = plt.figure(figsize=(19, 8.4), dpi=150)
gs = fig.add_gridspec(1, 2, left=0.04, right=0.98, top=0.74, bottom=0.1, wspace=0.16, width_ratios=[1.1, 0.9])
fig.text(0.04, 0.95, 'Wrong picks come from long repeat routes; a position check in the guide removes most of them',
         fontsize=17.5, fontweight='bold', color=TEXT)

ax = fig.add_subplot(gs[0, 0])
title(ax, 'Real data: what each candidate window matches, at ends where the fallback picked wrong',
      'Each window = 1,000 letters of X + the route + 1,000 letters of the next anchor. Its score counts matching letters\n'
      'in all three parts. Wrong picks (red) win on long repeat routes while matching only ~300 letters inside their anchor;\n'
      'the true neighbour (green) matches ~950 inside its anchor but has a shorter route. Hollow = fails the place filter.')
fb = {}
for g in ('chimp', 'orangutan'):
    for l in open(f'{O}/fallback_vs_truth/fallback_ends_{g}.tsv'):
        e, st, pick = l.rstrip('\n').split('\t'); fb[(g, e)] = (st, pick)
pts = collections.defaultdict(list)
for g, mk in (('chimp', 'o'), ('orangutan', 's')):
    for l in list(open(f'{O}/fallback_choice/{g}.tsv'))[1:]:
        r = l.rstrip('\n').split('\t')
        st, pick = fb[(g, r[0])]
        if st != 'decided' or pick == r[1] or r[6] == '': continue
        kind = 'true' if r[3] == '1' else 'pick' if r[2] == pick else None
        if kind: pts[(kind, mk)].append((int(r[8]), int(r[7]), r[4] != ''))
for (kind, mk), v in pts.items():
    c = AQUA if kind == 'true' else RED
    for x, y, ok in v:
        ax.scatter(x, y, s=70, marker=mk, facecolor=c if ok else 'white', edgecolor=c, lw=2, zorder=3)
for lab, c, mk in (('true neighbour (candidate route)', AQUA, 'o'), ('anchor the fallback picked (wrong)', RED, 'o')):
    ax.scatter([], [], s=70, color=c, marker=mk, label=lab)
ax.scatter([], [], s=70, marker='o', color=TEXT2, label='chimp guide'); ax.scatter([], [], s=70, marker='s', color=TEXT2, label='orangutan guide')
ax.axvline(200, color=GREY, ls=':', lw=1.5); ax.text(210, 4300, 'minimum required\ninside the anchor (200)', fontsize=9.5, color=TEXT2, va='top')
ax.set_xlabel('matching letters inside the next anchor (of 1,000)'); ax.set_ylabel('matching letters in the route (repeat pieces)')
ax.set_xlim(0, 1050); ax.set_ylim(0, 4600)
ax.legend(frameon=False, fontsize=9.5, loc='upper right', ncol=2)
for s in ('top', 'right'): ax.spines[s].set_visible(False)

ax = fig.add_subplot(gs[0, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Sketch: the place filter (a candidate check, fallback only)',
      'A candidate anchor counts only if its end facing X also matches the guide, pointing back at X,\n'
      'at most 20,000 letters past X\'s place on the same guide sequence. A wrong anchor\'s end sits\n'
      'elsewhere in the guide, so it is dropped however well its repeat route matches.')
ax.add_patch(Rectangle((0.0, 0.55), 1.0, 0.05, fc=TRACK, ec='none')); ax.text(0.0, 0.63, 'guide genome', fontsize=10, color=TEXT2)
ax.add_patch(Rectangle((0.05, 0.55), 0.12, 0.05, fc=BLUE, ec='white')); ax.text(0.11, 0.575, 'X', ha='center', va='center', color='white', fontweight='bold')
ax.add_patch(Rectangle((0.38, 0.55), 0.12, 0.05, fc=AQUA, ec='white')); ax.text(0.44, 0.575, 'Y', ha='center', va='center', color='white', fontweight='bold')
ax.add_patch(Rectangle((0.83, 0.55), 0.12, 0.05, fc=RED, ec='white')); ax.text(0.89, 0.575, 'Z', ha='center', va='center', color='white', fontweight='bold')
ax.add_patch(FancyArrowPatch((0.17, 0.48), (0.68, 0.48), arrowstyle='<->', mutation_scale=12, color=TEXT2, lw=1.5))
ax.text(0.425, 0.43, 'up to 20,000 letters past X\'s place', ha='center', fontsize=10, color=TEXT2)
ax.text(0.44, 0.70, 'Y kept', ha='center', fontsize=11, color=AQUA, fontweight='bold')
ax.text(0.89, 0.70, 'Z dropped', ha='center', fontsize=11, color=RED, fontweight='bold')
ax.text(0.0, 0.22, 'End-level replay (fallback decisions vs the true genome):', fontsize=11, color=TEXT, fontweight='bold')
ax.text(0.0, 0.16, 'chimp guide       right 10 → 16    wrong 15 → 1     undecided 14 → 22', fontsize=11, color=TEXT, family='DejaVu Sans Mono')
ax.text(0.0, 0.10, 'orangutan guide   right 10 → 14    wrong 26 → 16    undecided 29 → 35', fontsize=11, color=TEXT, family='DejaVu Sans Mono')
fig.savefig('viz/graph_method/fallback_wrong_picks.png')
print('wrote viz/graph_method/fallback_wrong_picks.png')
