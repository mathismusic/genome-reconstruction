"""House style for the paper's main figures (Krishna's template). Import before plotting:

    from paper_style import plt, METHODS, style_axes, legend_below
    fig, axes = plt.subplots(1, 3, figsize=(5.5, 2.4))     # 5.5 in = ICLR text width
    ... style_axes(ax, "Human chr6", "NGA50 (kb)") ...
    legend_below(fig); fig.tight_layout(rect=[0, 0.07, 1, 1])
    fig.savefig("out.pdf"); fig.savefig("out.png", dpi=300)
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.lines import Line2D
from matplotlib.offsetbox import HPacker, TextArea, DrawingArea, AnchoredOffsetbox


# Helvetica Light exists only on macOS; elsewhere the next font in font.sans-serif is used.
def _register_helvetica_light():
    cache = os.path.expanduser("~/.cache/sapg_fonts/Helvetica-Light.ttf"); ttc = "/System/Library/Fonts/Helvetica.ttc"
    if not os.path.exists(cache) and os.path.exists(ttc):
        from fontTools.ttLib import TTCollection
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        for f in TTCollection(ttc).fonts:
            if f["name"].getDebugName(6) == "Helvetica-Light": f.save(cache); break
    if os.path.exists(cache): fm.fontManager.addfont(cache); return True
    return False
HAS_LIGHT = _register_helvetica_light()

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Nimbus Sans", "Arial", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "font.weight": "light" if HAS_LIGHT else "normal", "axes.titleweight": "normal",
    "axes.linewidth": 0.7, "axes.edgecolor": "#444444", "axes.labelcolor": "#222222", "text.color": "#222222",
    "xtick.color": "#444444", "ytick.color": "#444444", "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 3, "ytick.major.size": 3,
    "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "axes.labelsize": 8.5, "axes.titlesize": 9.5, "legend.fontsize": 8.5,
    "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.5, "axes.axisbelow": True, "figure.dpi": 100})

# (key, legend text parts as (text, size), colour)
METHODS = [("SPADES",       [("SPAdes", 8.5)],       "#92c1fd"),
           ("RAGTAG",       [("RagTag", 8.5)],       "#f6a88d"),
           ("GRAPHALIGNER", [("GraphAligner", 8.5)], "#82d2a8"),
           ("OURS",         [("Ours", 8.5)],         "#d2acee")]
COLOR = {k: c for k, _, c in METHODS}


def style_axes(ax, title, ylabel):
    ax.set_title(title, pad=5); ax.set_ylabel(ylabel, labelpad=3)
    ax.grid(axis="x", visible=False)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)


def legend_below(fig, methods=METHODS):
    entries = []
    for _, parts, col in methods:
        da = DrawingArea(20, 6, 0, 0)
        da.add_artist(Line2D([0, 20], [3, 3], color=col, lw=1.1, solid_capstyle="round"))
        da.add_artist(Line2D([10], [3], color=col, marker="o", ms=3.6, mew=0, lw=0))
        text = HPacker(children=[TextArea(t, textprops=dict(size=sz, color="#222222", weight="normal")) for t, sz in parts],
                       pad=0, sep=0, align="baseline")
        entries.append(HPacker(children=[da, text], pad=0, sep=4, align="center"))
    fig.add_artist(AnchoredOffsetbox(loc="lower center", child=HPacker(children=entries, pad=0, sep=18, align="center"),
                                     frameon=False, bbox_to_anchor=(0.5, 0.004), bbox_transform=fig.transFigure, borderpad=0))
