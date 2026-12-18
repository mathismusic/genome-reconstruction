"""How close each human guide is, and what the guide buys (graph_resolve v3, jill's runs; SPAdes alone = 210 kb)."""
import matplotlib.pyplot as plt

BLUE, GREY, INK, MUTED, RED = '#257de0', '#9aa0aa', '#1f2328', '#5f6670', '#d64545'
g = ['rat', 'orangutan', 'chimp', 'perfect\n(human itself)']
ident = [89.54, 96.72, 98.68, 100.0]          # bench/human_rat/out/closeness.txt
cover = [0.66, 99.82, 99.97, 100.0]
nga = [210, 240, 253, 342]                    # kb, viz/graph_method/graph_results.png (v3)
mis = [0, 1, 2, 1]
fig, ax = plt.subplots(figsize=(9.5, 4.6))
x = range(len(g))
ax.bar(x, nga, color=BLUE, width=0.55, zorder=3)
ax.axhline(210, color=GREY, ls='--', lw=1.5, zorder=2)
ax.text(-0.42, 196, 'SPAdes alone: 210 kb', color=MUTED, fontsize=9, ha='left', va='top')
for i in x:
    ax.text(i, nga[i] + 6, f'{nga[i]} kb\n{mis[i]} misassembl{"y" if mis[i] == 1 else "ies"}', ha='center', va='bottom', fontsize=9.5, color=INK)
labels = [f'{g[i]}\n{ident[i]:.1f}% identical\n1 difference per {100 / (100 - ident[i]):.0f} bp' if ident[i] < 100 else f'{g[i]}\n100%\n' for i in x]
labels[0] += f'\nonly {cover[0]}% aligns'
ax.set_xticks(list(x), labels, fontsize=9.5)
ax.set_ylabel('NGA50 (kb)', color=MUTED); ax.set_ylim(0, 420)
ax.spines[['top', 'right']].set_visible(False)
ax.set_title('Human 5 Mb window: how close each guide is, and what it buys (ours, graph_resolve)', fontsize=11.5, weight='bold', color=INK, loc='left')
ax.annotate('no guide here yet:\n90-96% (e.g. a monkey)', xy=(0.5, 330), ha='center', fontsize=9, color=RED)
fig.tight_layout(); fig.savefig('viz/graph_method/guide_distance.png', dpi=140)
