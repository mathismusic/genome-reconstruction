"""Scoreboard: every method on every case (QUAST NGA50 vs the truth; label = misassemblies)."""
import matplotlib.pyplot as plt

M = ['SPAdes alone', 'SPAdes + guide\n(pastes guide letters)', 'GraphAligner', 'ours: graph_resolve', 'ours: literal walk\n+ stop rule']
COL = ['#b8bdc6', '#f47230', '#00b894', '#257de0', '#f2a600']
cases = {  # (NGA50 kb, misassemblies) or None = not available
    'Syn3B\n(guide: its ancestor syn1.0)': [(283.0, 1), (148.6, 1), (543.4, 1), (320.7, 1), (542.4, 1)],
    'JKD6159\n(guide: closest S. aureus, 97.7%)': [(20.7, 2), (83.0, 5), (20.7, 2), (20.9, 2), (21.1, 3)],
    'human 5 Mb\n(guide: chimp, 98.7%)': [(209.9, 0), None, (252.9, 1), (252.9, 2), (159.2, 10)],
    'human 5 Mb\n(guide: human itself)': [(209.9, 0), None, (281.2, 0), (342.4, 1), (181.3, 9)],
}
fig, axes = plt.subplots(1, 4, figsize=(15, 4.8))
for ax, (title, vals) in zip(axes, cases.items()):
    top = max(v[0] for v in vals if v)
    for i, v in enumerate(vals):
        if v is None:
            ax.text(i, top * 0.04, 'did not\nfinish' if 'chimp' in title else 'not run', ha='center', va='bottom', fontsize=7.5, color='#8a9099', rotation=90)
            continue
        ax.bar(i, v[0], color=COL[i], width=0.75, hatch='//' if i == 1 else None, edgecolor='white', zorder=3)
        ax.text(i, v[0] + top * 0.02, f'{v[0]:.0f}\n{v[1]} mis', ha='center', va='bottom', fontsize=8.5, color='#1f2328')
    ax.axhline(vals[0][0], color='#8a9099', ls='--', lw=1, zorder=2)
    ax.set_ylim(0, top * 1.25); ax.set_xticks([]); ax.set_title(title, fontsize=10.5, weight='bold', color='#1f2328')
    ax.spines[['top', 'right']].set_visible(False)
axes[0].set_ylabel('NGA50 (kb)', color='#5f6670')
fig.legend([plt.Rectangle((0, 0), 1, 1, color=c, hatch='//' if i == 1 else None, ec='white') for i, c in enumerate(COL)], M,
           loc='lower center', ncol=5, frameon=False, fontsize=9.5, bbox_to_anchor=(0.5, -0.02))
fig.suptitle('Every method, every case (dashed line = SPAdes alone; label = NGA50 kb and misassemblies)', fontsize=12.5, weight='bold', x=0.01, ha='left', color='#1f2328')
fig.tight_layout(rect=(0, 0.08, 1, 0.95))
fig.savefig('viz/graph_method/scoreboard.png', dpi=140)
