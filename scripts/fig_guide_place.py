"""Before/after: graph_resolve scoring each window against the whole guide vs only at the guide place of its anchor end."""
import matplotlib.pyplot as plt

M = ['SPAdes alone', 'GraphAligner', 'ours before:\nwhole guide', 'ours now:\nat the anchor end\'s guide place']
COL = ['#b8bdc6', '#00b894', '#9cc3ef', '#1f5fae']
cases = {  # (NGA50 kb, joins right, joins wrong, misassemblies); joins None for SPAdes alone
    'Syn3B\n(guide: ancestor syn1.0)': [(283.0, None, None, 1), (543.4, 2, 0, 1), (320.7, 1, 0, 1), (320.7, 1, 0, 1)],
    'JKD6159\n(guide: S. aureus, 97.7%)': [(20.7, None, None, 2), (20.7, 0, 0, 2), (20.9, 2, 0, 2), (20.9, 2, 0, 2)],
    'human 5 Mb\n(guide: orangutan, 96.7%)': [(209.9, None, None, 0), (209.9, 2, 0, 0), (240.4, 5, 1, 1), (306.3, 9, 1, 1)],
    'human 5 Mb\n(guide: chimp, 98.7%)': [(209.9, None, None, 0), (252.9, 6, 0, 1), (252.9, 5, 2, 2), (341.4, 12, 0, 0)],
    'human 5 Mb\n(guide: human itself)': [(209.9, None, None, 0), (281.2, 7, 0, 0), (342.4, 9, 1, 1), (394.1, 16, 0, 1)],
}
fig, axes = plt.subplots(1, 5, figsize=(16, 5))
for ax, (title, vals) in zip(axes, cases.items()):
    top = max(v[0] for v in vals)
    for i, (n, r, w, mis) in enumerate(vals):
        ax.bar(i, n, color=COL[i], width=0.75, edgecolor='white', zorder=3)
        lab = f'{n:.0f}' + ('' if r is None else f'\n{r} right\n{w} wrong') + f'\n{mis} mis'
        ax.text(i, n + top * 0.02, lab, ha='center', va='bottom', fontsize=7.8, color='#1f2328')
    ax.axhline(vals[0][0], color='#8a9099', ls='--', lw=1, zorder=2)
    ax.set_ylim(0, top * 1.42); ax.set_xticks([]); ax.set_title(title, fontsize=10.5, weight='bold', color='#1f2328')
    ax.spines[['top', 'right']].set_visible(False)
axes[0].set_ylabel('NGA50 (kb), higher = longer correct pieces', color='#5f6670')
fig.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in COL], M, loc='lower center', ncol=4, frameon=False, fontsize=10,
           bbox_to_anchor=(0.5, -0.02))
fig.suptitle('Judging each fork at the anchor end\'s own place in the guide: more joins, fewer wrong ones\n'
             'label: NGA50 kb / joins checked against the truth / misassemblies.  Rat guide: nothing aligns, all = SPAdes.',
             fontsize=11.5, weight='bold', x=0.01, ha='left', color='#1f2328')
fig.tight_layout(rect=(0, 0.09, 1, 0.9))
fig.savefig('viz/graph_method/guide_place.png', dpi=140)
