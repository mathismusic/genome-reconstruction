"""Slide figures of Flye assembly graphs.

Overviews are Bandage drawings (pieces to scale, no text); the small knots are redrawn
as schematics so their topology is readable. Run with the cs466 env python:
    ~/miniconda3/envs/cs466/bin/python viz/graphs/slides/make_figs.py
"""
import os
import subprocess
import tempfile

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Annulus, Circle, ConnectionPatch, FancyBboxPatch, Wedge

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BANDAGE = os.path.expanduser("~/miniconda3/envs/cs466/bin/Bandage")

GREY, BLUE, ORANGE, AQUA, YELLOW = "#a7b0ba", "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK2, OUTLINE = "#191919", "#666666", "#4a4a4a"


# ---------- Bandage overview ----------

def render(gfa, colors, cache, height=1400, linear=False):
    """Bandage drawing of a GFA with per-node fill colours (CL tags) and no labels, cropped.
    Bandage's layout is random per run, so the drawing is cached under bandage/<cache>.png;
    delete that file to get a new layout."""
    cache = os.path.join(HERE, "bandage", cache + ".png")
    if os.path.exists(cache):
        return plt.imread(cache)[..., :3]
    lines = []
    for line in open(gfa):
        f = line.rstrip("\n").split("\t")
        if f[0] == "S":
            f = [x for x in f if not x.startswith("LN:i:")] + ["CL:z:" + colors.get(f[1], GREY)]
        lines.append("\t".join(f))
    with tempfile.TemporaryDirectory() as d:
        g, png = os.path.join(d, "g.gfa"), os.path.join(d, "g.png")
        open(g, "w").write("\n".join(lines) + "\n")
        cmd = [BANDAGE, "image", g, png, "--height", str(height), "--colour", "custom",
               "--depwidth", "0", "--nodewidth", "6", "--outline", "1", "--outcol", OUTLINE,
               "--edgecol", OUTLINE, "--edgewidth", "3"] + (["--linear"] if linear else [])
        subprocess.run(cmd, check=True, env={**os.environ, "QT_QPA_PLATFORM": "offscreen"})
        img = plt.imread(png)
    if img.shape[2] == 4:
        a = img[..., 3:4]
        img = img[..., :3] * a + (1 - a)
    ys, xs = np.nonzero(img.min(axis=2) < 0.97)
    img = img[max(ys.min() - 30, 0): ys.max() + 30, max(xs.min() - 30, 0): xs.max() + 30]
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    plt.imsave(cache, img)
    return img


def locate(img, hexcol):
    """Centroid of the pixels drawn in one fill colour."""
    rgb = np.array([int(hexcol[i: i + 2], 16) / 255 for i in (1, 3, 5)])
    ys, xs = np.nonzero(np.abs(img - rgb).max(axis=2) < 0.04)
    return xs.mean(), ys.mean()


def show(fig, rect, img):
    ax = fig.add_axes(rect)
    ax.imshow(img, interpolation="lanczos")
    ax.axis("off")
    return ax


# ---------- schematic pieces (data units; one inset spans x 0..8) ----------

def piece(ax, xs, ys, color, lw=16):
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="butt", zorder=2,
            path_effects=[pe.Stroke(linewidth=lw + 3, foreground=OUTLINE), pe.Normal()])


def bar(ax, x0, x1, y, color, lw=16):
    piece(ax, [x0, x1], [y, y], color, lw)


def arc(ax, cx, cy, r, a0, a1, color, lw=16):
    t = np.radians(np.linspace(a0, a1, 80))
    piece(ax, cx + r * np.cos(t), cy + r * np.sin(t), color, lw)
    return (cx + r * np.cos(t[0]), cy + r * np.sin(t[0])), (cx + r * np.cos(t[-1]), cy + r * np.sin(t[-1]))


def link(ax, p, q, rad=0.0):
    ax.annotate("", xy=q, xytext=p, zorder=1,
                arrowprops=dict(arrowstyle="-", color=OUTLINE, lw=3, connectionstyle=f"arc3,rad={rad}"))


def inset_axes(fig, rect, ylim=(-4.6, 3.4)):
    ax = fig.add_axes(rect)
    ax.set_xlim(-0.4, 8.4)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")
    return ax


def row_label(ax, y, text):
    ax.text(-0.4, y + 0.42, text, fontsize=11, color=INK2, va="bottom")


def genome_row(ax, y, parts):
    """parts: list of (length units, colour); drawn left to right with small gaps."""
    row_label(ax, y, "In the genome")
    x = 0.0
    total = sum(p[0] for p in parts)
    scale = 8.0 / (total + 0.15 * (len(parts) - 1))
    for n, (w, c) in enumerate(parts):
        bar(ax, x, x + w * scale, y, c, lw=11)
        x += w * scale + 0.15 * scale


def knot_tandem(ax, y, color, rep_text, loop_text):
    """Flank -> repeat -> loop back (the stretch between copies) -> repeat -> flank."""
    row_label(ax, y + 1.9, "In Flye's graph")
    bar(ax, 0.0, 2.6, y, GREY)
    bar(ax, 3.0, 5.0, y, color)
    bar(ax, 5.4, 8.0, y, GREY)
    link(ax, (2.6, y), (3.0, y))
    link(ax, (5.0, y), (5.4, y))
    s, e = arc(ax, 4.0, y + 0.95, 1.15, -30, 210, GREY)
    link(ax, (5.0, y), s)
    link(ax, e, (3.0, y))
    ax.text(4.0, y - 0.55, rep_text, ha="center", va="top", fontsize=11.5, color=INK)
    ax.text(5.6, y + 1.55, loop_text, ha="left", va="center", fontsize=11.5, color=INK)


def knot_selfloop(ax, y, color, rep_text, loop_text):
    """Flank -> repeat -(link back to its own start)-> repeat -> flank."""
    row_label(ax, y + 1.9, "In Flye's graph")
    bar(ax, 0.0, 2.6, y, GREY)
    bar(ax, 3.0, 5.0, y, color)
    bar(ax, 5.4, 8.0, y, GREY)
    link(ax, (2.6, y), (3.0, y))
    link(ax, (5.0, y), (5.4, y))
    ax.annotate("", xy=(3.0, y + 0.1), xytext=(5.0, y + 0.1), zorder=1,
                arrowprops=dict(arrowstyle="-|>", color=OUTLINE, lw=3, mutation_scale=22,
                                connectionstyle="arc3,rad=1.1"))
    ax.text(4.0, y - 0.55, rep_text, ha="center", va="top", fontsize=11.5, color=INK)
    ax.text(5.2, y + 1.3, loop_text, ha="left", va="center", fontsize=11.5, color=INK)


def knot_bubble(ax, y, top, bottom, top_text, bottom_text):
    """Flank -> two alternative routes -> flank."""
    row_label(ax, y + 1.9, "In Flye's graph")
    bar(ax, 0.0, 2.2, y, GREY)
    bar(ax, 5.8, 8.0, y, GREY)
    for dy, c in ((0.8, top), (-0.8, bottom)):
        bar(ax, 2.9, 5.1, y + dy, c)
        link(ax, (2.2, y), (2.9, y + dy))
        link(ax, (5.1, y + dy), (5.8, y))
    ax.text(4.0, y + 1.3, top_text, ha="center", va="bottom", fontsize=11, color=INK)
    ax.text(4.0, y - 1.3, bottom_text, ha="center", va="top", fontsize=11, color=INK)


# ---------- shared text helpers ----------

def heading(fig, title, sub):
    fig.text(0.03, 0.935, title, fontsize=27, weight="bold", color=INK, va="center")
    fig.text(0.03, 0.885, sub, fontsize=15, color=INK2, va="center")


def panel_label(fig, x, y, text):
    fig.text(x, y, text, fontsize=15.5, weight="bold", color=INK, va="bottom")


def swatch_list(fig, x, y, items, dy=0.058, size=13):
    """items: (colour, bold name, explanation); returns y below the list."""
    for c, name, expl in items:
        fig.patches.append(FancyBboxPatch((x, y - 0.012), 0.022, 0.024, boxstyle="round,pad=0.002",
                                          transform=fig.transFigure, facecolor=c, edgecolor=OUTLINE, lw=1.2))
        fig.text(x + 0.032, y, name, fontsize=size, weight="bold", color=INK, va="center")
        fig.text(x + 0.032, y - 0.028, expl, fontsize=size - 1, color=INK2, va="center")
        y -= dy
    return y


def mark(fig, ax_img, img, hexcol, target_xy, r):
    """Circle a coloured spot in the overview (r in image pixels) and connect it to a figure point."""
    cx, cy = locate(img, hexcol)
    ax_img.add_patch(Circle((cx, cy), r, fill=False, ec=INK, lw=2.2, zorder=5, clip_on=False))
    ax_img.apply_aspect()  # fix the axes box first, so data -> figure coordinates are final
    x0, y0 = fig.transFigure.inverted().transform(ax_img.transData.transform((cx, cy + r)))
    fig.add_artist(plt.Line2D([x0, target_xy[0]], [y0, target_xy[1]], transform=fig.transFigure,
                              color=INK2, lw=1.4, ls=(0, (4, 3))))


def new_fig():
    return plt.figure(figsize=(16, 9), dpi=200, facecolor="white")


def save(fig, name):
    path = os.path.join(HERE, name)
    fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)
    print("wrote", path)


# ---------- figures ----------

DEFS = ("Read: a stretch of DNA read by the sequencing machine.   "
        "Coverage: how many reads cover a position.   "
        "Repeat: DNA that occurs more than once in the genome.")


def fig_syn3b():
    before = render(os.path.join(ROOT, "out/flye/20-repeat/graph_before_rr.gfa"), {"edge_4": BLUE}, "syn3b_before", height=1600)
    fig = new_fig()
    heading(fig, "Syn3B: one repeat pinches a circular genome into a figure-8",
            "Flye assembly graph from Nanopore reads of a 545 kb minimal bacterial genome")

    panel_label(fig, 0.03, 0.80, "1   Flye's graph before untangling the repeat")
    fig.text(0.03, 0.775, "Each band is one piece of assembled DNA, drawn to scale; lines show which pieces follow which.",
             fontsize=12, color=INK2, va="center")
    ax = show(fig, [0.03, 0.20, 0.56, 0.55], before)
    cx, cy = locate(before, BLUE)
    ax.add_patch(Circle((cx, cy), 150, fill=False, ec=INK, lw=2.2, zorder=5))
    note_y = 0.135
    fig.add_artist(ConnectionPatch(xyA=(cx, cy + 150), coordsA="data", axesA=ax, xyB=(0.31, note_y + 0.035),
                                   coordsB="figure fraction", color=INK2, lw=1.4, ls=(0, (4, 3))))
    fig.text(0.31, note_y, "The blue piece is where both loops meet: the rRNA operon,\n"
             "which the genome contains twice. Reads from both copies look alike,\n"
             "so they pile onto one piece (coverage 2,335 vs ~700 elsewhere).",
             fontsize=12.5, color=INK, ha="center", va="top")

    panel_label(fig, 0.64, 0.80, "2   Final assembly: one circle")
    ax2 = fig.add_axes([0.66, 0.43, 0.30, 0.33])
    ax2.set_xlim(-1.5, 1.5)
    ax2.set_ylim(-1.25, 1.25)
    ax2.set_aspect("equal")
    ax2.axis("off")
    genome = 543_379
    ax2.add_patch(Annulus((0, 0), 1.11, 0.22, facecolor=GREY, edgecolor=OUTLINE, lw=1.5))
    for start, label in ((52_416, "copy 1"), (340_220, "copy 2")):
        a0 = 90 - 360 * start / genome
        ax2.add_patch(Wedge((0, 0), 1.11, a0 - 360 * 12_000 / genome, a0, width=0.22,
                            facecolor=BLUE, edgecolor=OUTLINE, lw=1.5))
        am = np.radians(a0 - 360 * 6_000 / genome)
        ax2.text(1.3 * np.cos(am), 1.3 * np.sin(am), label, fontsize=12.5, color=INK,
                 ha="left" if np.cos(am) > 0 else "right", va="center")
    ax2.text(0, 0.08, "544,515 bp", ha="center", va="center", fontsize=15, weight="bold", color=INK)
    ax2.text(0, -0.17, "both copies in place", ha="center", va="center", fontsize=12, color=INK2)
    fig.text(0.81, 0.405, "(blue arcs widened so they are visible)", fontsize=10.5, color=INK2, ha="center")

    y = swatch_list(fig, 0.64, 0.34, [
        (GREY, "Single-copy DNA", "occurs once in the genome"),
        (BLUE, "rRNA operon, 4.9 kb: a repeat", "two copies ~288 kb apart, 99.8% identical"),
    ])
    fig.text(0.64, y - 0.005, "How Flye untangled it: reads longer than the repeat run\n"
             "from unique DNA, across the operon, into unique DNA.\n"
             "They show which loop follows which, so the figure-8\n"
             "can be unrolled into one circle with both copies.",
             fontsize=12.5, color=INK, va="top")
    fig.text(0.03, 0.025, DEFS, fontsize=11, color=INK2)
    save(fig, "syn3b.png")


def fig_mhc_hifi():
    d = os.path.join(ROOT, "bench/chm13_mhc/out/flye_mhc_hifi")
    before = render(os.path.join(d, "20-repeat/graph_before_rr.gfa"), {"edge_2": BLUE}, "mhc_hifi_before", linear=True)
    fig = new_fig()
    heading(fig, "Human MHC with PacBio HiFi reads: one knot, fully resolved",
            "4.9 Mb immune-gene region of chromosome 6 (CHM13 genome, chr6:28.4–33.3 Mb); HiFi reads are ~99.9% accurate")

    panel_label(fig, 0.03, 0.80, "1   Flye's graph before untangling repeats (to scale)")
    ax = show(fig, [0.03, 0.69, 0.94, 0.09], before)
    fig.text(0.03, 0.665, "3.47 Mb single piece", fontsize=12, color=INK2, va="top")
    fig.text(0.97, 0.665, "1.44 Mb single piece", fontsize=12, color=INK2, va="top", ha="right")

    panel_label(fig, 0.03, 0.555, "2   The knot, enlarged: the RCCX duplication at chr6:31.83–31.90 Mb")
    mark(fig, ax, before, BLUE, (0.505, 0.475), r=280)
    ins = inset_axes(fig, [0.03, 0.04, 0.56, 0.50], ylim=(-3.1, 3.3))
    genome_row(ins, 2.3, [(18, GREY), (15.4, BLUE), (17.3, GREY), (15.4, BLUE), (18, GREY)])
    knot_tandem(ins, -1.4, BLUE, "15.4 kb, stored once,\npath passes through twice", "17.3 kb between\nthe two copies")
    ins.text(0.0, -2.0, "flanks shortened", fontsize=10, color=INK2, va="top")

    panel_label(fig, 0.63, 0.555, "3   Final assembly")
    a3 = fig.add_axes([0.63, 0.45, 0.34, 0.08])
    a3.set_xlim(0, 10)
    a3.set_ylim(-1, 1)
    a3.axis("off")
    bar(a3, 0.1, 9.9, 0.0, GREY, lw=18)
    fig.text(0.63, 0.435, "One piece, 4.97 Mb, no structural errors", fontsize=13.5, weight="bold",
             color=INK, va="top")

    y = swatch_list(fig, 0.63, 0.35, [
        (GREY, "Single-copy DNA", "occurs once in this region"),
        (BLUE, "Repeated DNA (RCCX)", "a 32.7 kb block present twice in a row"),
    ], size=12.5)
    fig.text(0.63, y - 0.005, "The block holds the C4, CYP21, TNX and STK19 genes.\n"
             "Its first 15.4 kb is nearly identical in both copies, so the\n"
             "graph keeps it once and the path loops through it twice.\n"
             "HiFi reads longer than 15.4 kb cross it, tying each copy\n"
             "to its true neighbours, so Flye rebuilt one piece.",
             fontsize=12.5, color=INK, va="top")
    fig.text(0.03, 0.015, DEFS, fontsize=11, color=INK2)
    save(fig, "mhc_hifi.png")


def fig_mhc_ont():
    d = os.path.join(ROOT, "bench/chm13_mhc/out/flye_mhc_ont")
    cols = {"edge_5": BLUE, "edge_2": ORANGE, "edge_9": AQUA, "edge_10": YELLOW}
    before = render(os.path.join(d, "20-repeat/graph_before_rr.gfa"), cols, "mhc_ont_before", linear=True)
    fig = new_fig()
    heading(fig, "Human MHC with Nanopore reads: three knots, one left behind",
            "Same 4.9 Mb region and genome as the HiFi assembly; these Nanopore reads differ from one another by ~8%")

    panel_label(fig, 0.03, 0.825, "1   Flye's graph before untangling repeats (to scale)")
    ax = show(fig, [0.06, 0.50, 0.55, 0.32], before)

    w, gap, x0 = 0.200, 0.010, 0.025
    rects = [[x0 + i * (w + gap), 0.03, w, 0.38] for i in range(3)]
    titles = ["HLA-DRB genes\nchr6:32.34–32.42 Mb", "RCCX block\nchr6:31.83–31.90 Mb", "ABCF1 genes\nchr6:30.40–30.44 Mb"]
    for r, t in zip(rects, titles):
        fig.text(r[0] + 0.005, 0.385, t, fontsize=12.5, weight="bold", color=INK, va="bottom", linespacing=1.3)
    a, b, c = [inset_axes(fig, r, ylim=(-4.3, 3.3)) for r in rects]
    for (col, r) in ((ORANGE, rects[0]), (BLUE, rects[1]), (AQUA, rects[2])):
        mark(fig, ax, before, col, (r[0] + w / 2, 0.455), r=75)

    genome_row(a, 2.3, [(14, GREY), (11.7, ORANGE), (51.9, GREY), (11.7, ORANGE), (14, GREY)])
    knot_tandem(a, -1.0, ORANGE, "11.7 kb, stored once", "51.9 kb\nbetween copies")
    a.text(4.0, -2.4, "The two copies differ by ~6%.\nThese Nanopore reads differ from each\nother by ~8%, more than the copies do;\nHiFi reads (~0.05%) leave no knot here.\nResolved in the end.",
           ha="center", va="top", fontsize=11, color=INK)

    genome_row(b, 2.3, [(20, GREY), (32.7, BLUE), (32.7, BLUE), (20, GREY)])
    knot_selfloop(b, -1.0, BLUE, "32.7 kb, stored once", "path goes\naround twice")
    b.text(4.0, -2.4, "Two copies side by side collapse into\none piece with a loop back to itself.\nResolved in the end.",
           ha="center", va="top", fontsize=11, color=INK)

    genome_row(c, 2.3, [(20, GREY), (39.9, AQUA), (20, GREY)])
    knot_bubble(c, -0.9, AQUA, YELLOW, "39.9 kb, coverage 111", "36.5 kb, coverage 1")
    c.text(4.0, -2.85, "Two routes where the genome has one;\nyellow is a single error-filled read.",
           ha="center", va="top", fontsize=11, color=INK)

    panel_label(fig, 0.67, 0.825, "2   Final assembly")
    a3 = fig.add_axes([0.67, 0.68, 0.31, 0.13])
    a3.set_xlim(0, 10)
    a3.set_ylim(-1.6, 1.2)
    a3.axis("off")
    bar(a3, 0.1, 9.9, 0.55, GREY, lw=18)
    bar(a3, 0.1, 1.6, -0.95, AQUA, lw=18)
    a3.text(1.9, -0.95, "40 kb extra piece (not to scale)", fontsize=12, color=INK, va="center")
    fig.text(0.67, 0.665, "Main piece: 5.29 Mb, RCCX and HLA-DRB resolved.\n"
             "Extra piece: a false duplicate of the ABCF1 stretch,\n"
             "which is also inside the main piece. Its coverage is\n"
             "53 vs 112, about half; Flye flags it as an alternative copy.",
             fontsize=12, color=INK, va="top")

    y = swatch_list(fig, 0.67, 0.50, [
        (GREY, "Single-copy DNA", "occurs once in this region"),
        (ORANGE, "Merged near-copies", "~94% identical stretches stored as one"),
        (BLUE, "Tandem repeat", "two nearly identical copies in a row"),
        (AQUA, "Real route of a fork", "later output twice"),
        (YELLOW, "Single-read route", "noise from one read"),
    ], dy=0.056, size=12)
    fig.text(0.67, y - 0.0, "With HiFi reads the same region shows\nonly the RCCX knot.",
             fontsize=12.5, weight="bold", color=INK, va="top")
    fig.text(0.03, 0.005, DEFS, fontsize=10.5, color=INK2)
    save(fig, "mhc_ont.png")


if __name__ == "__main__":
    fig_syn3b()
    fig_mhc_hifi()
    fig_mhc_ont()
