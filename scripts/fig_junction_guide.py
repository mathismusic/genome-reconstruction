"""Can the guide span each true junction? One stacked bar per case, from bench/graph_method/junction_guide_check.py
outputs (bench/graph_method/out/junction_guide/*.txt)."""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, MUTED, BLUE, GREY, RED, ORANGE = '#1f2328', '#5f6670', '#257de0', '#9aa0aa', '#d64545', '#f47230'
D = 'bench/graph_method/out/junction_guide'
CASES = [('chr6_chimp', 'human chr6, chimp guide (dev)'), ('chr2_chimp', 'human chr2, chimp guide (held-out)'),
         ('chr6_orangutan', 'human chr6, orangutan guide (dev)'), ('chr2_orangutan', 'human chr2, orangutan guide (held-out)'),
         ('fly1_dsim', 'fly window 1, D. simulans guide (dev)'), ('fly2_dsim', 'fly window 2, D. simulans guide (held-out)'),
         ('fly1_dyak', 'fly window 1, D. yakuba guide (dev)'), ('fly2_dyak', 'fly window 2, D. yakuba guide (held-out)')]
GROUPS = [('guide has the right distance', ('faithful',), BLUE),
          ('guide lacks sequence the genome has', ('guide short',), ORANGE),
          ('guide cannot place an end (0 or several places)', ('multi place', 'no place'), '#c9cdd3'),
          ('other (guide longer, rearranged, > 20 kb)', ('guide long', 'rearranged', 'far'), GREY)]

fig, ax = plt.subplots(figsize=(12, 6.2))
fig.subplots_adjust(left=0.27, right=0.97, top=0.72, bottom=0.09)
for y, (c, label) in enumerate(CASES):
    last = open(f'{D}/{c}.txt').read().strip().splitlines()[-1]
    n = {k: int(v) for k, v in (part.rsplit(' ', 1) for part in last.split(' | '))}
    total, x = n.pop('junctions'), 0
    for _, keys, col in GROUPS:
        v = sum(n.get(k, 0) for k in keys)
        if v:
            ax.barh(y, v / total * 100, left=x, color=col, height=0.62, edgecolor='white', linewidth=2)
            if v / total >= 0.07:
                ax.text(x + v / total * 50, y, str(v), ha='center', va='center', fontsize=9.5,
                        color='white' if col in (BLUE, ORANGE) else INK)
            x += v / total * 100
    ax.text(101, y, f'of {total}', va='center', fontsize=9, color=MUTED)
ax.set_yticks(range(len(CASES)), [l for _, l in CASES], fontsize=10, color=INK)
ax.invert_yaxis(); ax.set_xlim(0, 108); ax.set_xticks([0, 25, 50, 75, 100], ['0%', '25%', '50%', '75%', '100%'], color=MUTED)
for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
ax.tick_params(left=False)
ax.set_xlabel('share of the gaps between neighbouring contigs (counts in the bars)', color=MUTED)
fig.text(0.01, 0.95, 'Why the fly is hard: at its contig gaps the guide species lacks sequence the fly has', fontsize=13.5,
         weight='bold', color=INK)
fig.text(0.01, 0.905, 'For every pair of contigs next to each other in the true genome: does the guide put the two contig ends '
         'the right distance apart?\nIn the fly the guide usually has them ~100 bp apart where the fly has a median 2.5-7 kb more '
         '(likely fly-only transposon insertions).\nNo guide-following method can fill those gaps correctly.',
         fontsize=9.5, color=MUTED, va='top')
handles = [plt.Rectangle((0, 0), 1, 1, color=col) for _, _, col in GROUPS]
fig.legend(handles, [g for g, _, _ in GROUPS], loc='lower left', bbox_to_anchor=(0.27, 0.73), ncol=2, frameon=False, fontsize=9.3)
fig.savefig('viz/graph_method/junction_guide.png', dpi=150)
