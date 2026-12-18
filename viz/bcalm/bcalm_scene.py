"""Manim explainer for BCALM2 (Chikhi, Limasset, Medvedev, ISMB 2016).

Every k-mer, count, bucket, compacted string and glued unitig shown here comes from
toy_check.run(); nothing about the toy is hand-typed in this file.

Render:
    manim -qm --media_dir viz/bcalm/media viz/bcalm/bcalm_scene.py BCALM   (from the repo root)
"""
import os
import sys

import numpy as np
from manim import *

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import toy_check as tc  # noqa: E402

R = tc.run()
K = tc.K

MONO = "DejaVu Sans Mono"
SANS = "DejaVu Sans"
MAX_W = 13.4          # usable frame width (frame is ~14.2 wide)

UNITIG_COLORS = [BLUE_C, ORANGE, GREEN_C, PURPLE_B, TEAL_C, PINK]
LONELY = RED_C
DOUBLED = YELLOW_C


def mono(s, size=30, color=WHITE):
    return Text(s, font=MONO, font_size=size, color=color)


def sans(s, size=28, color=WHITE, **kw):
    t = Text(s, font=SANS, font_size=size, color=color, **kw)
    assert t.width <= MAX_W, f"text too wide ({t.width:.2f}): {s!r}"
    return t


def caption(s, size=26):
    return sans(s, size, line_spacing=0.9).to_edge(DOWN, buff=0.35)


def title(s):
    return sans(s, 38, weight=BOLD).to_edge(UP, buff=0.3)


def kbox(kmer, color=WHITE, size=26):
    t = mono(kmer, size, color)
    box = RoundedRectangle(corner_radius=0.12, width=t.width + 0.35, height=0.62,
                           stroke_color=color, stroke_width=3)
    g = VGroup(box, t)
    g.text, g.box = t, box
    return g


def edge_arrow(a, b, color=GREY_B):
    """Arrow from box a to box b, starting/ending on the box borders."""
    ca, cb = a.get_center(), b.get_center()
    d = cb - ca
    d = d / np.linalg.norm(d)

    def exit_t(box):
        w, h = box.width / 2, box.height / 2
        tx = w / abs(d[0]) if abs(d[0]) > 1e-6 else 1e9
        ty = h / abs(d[1]) if abs(d[1]) > 1e-6 else 1e9
        return min(tx, ty)

    start = ca + d * (exit_t(a.box) + 0.05)
    end = cb - d * (exit_t(b.box) + 0.05)
    return Arrow(start, end, buff=0, stroke_width=4, color=color,
                 max_tip_length_to_length_ratio=0.3, tip_length=0.2)


def lonely_string(s, lp, ls, color=WHITE, size=28):
    """String with a red dot at each lonely end."""
    t = mono(s, size, color)
    parts = VGroup()
    if lp:
        parts.add(Dot(radius=0.09, color=LONELY).next_to(t, LEFT, buff=0.1))
    parts.add(t)
    if ls:
        parts.add(Dot(radius=0.09, color=LONELY).next_to(t, RIGHT, buff=0.1))
    parts.text = t
    return parts


class BCALM(Scene):
    def construct(self):
        self.intro()
        self.reads_to_kmers()
        self.graph_and_unitigs()
        self.partition()
        self.reunite()
        self.closing()

    # ------------------------------------------------------------------ helpers
    def swap_caption(self, old, new_text, wait=2.0):
        new = caption(new_text)
        if old is None:
            self.play(FadeIn(new, shift=UP * 0.2), run_time=0.6)
        else:
            self.play(FadeOut(old), run_time=0.3)
            self.play(FadeIn(new), run_time=0.4)
        if wait > 0:
            self.wait(wait)
        return new

    def clear(self):
        self.play(*[FadeOut(m) for m in self.mobjects], run_time=0.7)

    # ------------------------------------------------------------------ 0
    def intro(self):
        t = sans("BCALM2", 64, weight=BOLD).shift(UP * 1.2)
        s = sans("compacting a de Bruijn graph in low memory", 34).next_to(t, DOWN, buff=0.4)
        c = sans("Chikhi, Limasset & Medvedev, Bioinformatics 32(12) i201, ISMB 2016",
                 24, color=GREY_B).next_to(s, DOWN, buff=0.5)
        p = sans(f"toy example:  k = {K},  minimizer length l = {tc.L},  "
                 f"abundance-min = {tc.ABUND_MIN}", 26, color=YELLOW_C).next_to(c, DOWN, buff=0.6)
        self.play(FadeIn(t), FadeIn(s, shift=UP * 0.2))
        self.play(FadeIn(c), FadeIn(p))
        self.wait(2.5)
        self.clear()

    # ------------------------------------------------------------------ 1
    def reads_to_kmers(self):
        ttl = title(f"1.  Reads  →  k-mers  (k = {K})")
        self.play(FadeIn(ttl))

        reads = VGroup()
        for i, r in enumerate(tc.READS):
            lab = sans(f"read {i + 1}", 24, color=GREY_B)
            txt = mono(r, 30)
            row = VGroup(lab, txt).arrange(RIGHT, buff=0.35)
            row.txt = txt
            reads.add(row)
        reads.arrange(DOWN, buff=0.32, aligned_edge=LEFT).to_edge(LEFT, buff=0.6).shift(UP * 0.2)
        # align the sequences on a common left edge
        x0 = max(r[0].get_right()[0] for r in reads) + 0.35
        for r in reads:
            r.txt.shift(RIGHT * (x0 - r.txt.get_left()[0]))
        self.play(LaggedStart(*[FadeIn(r) for r in reads], lag_ratio=0.15))

        cap = self.swap_caption(None, "Slide a length-k window along each read: each position gives a k-mer.", 0.3)

        # sliding window over read 1
        r1 = reads[0].txt
        win = SurroundingRectangle(r1[0:K], color=YELLOW, buff=0.06)
        self.play(Create(win), run_time=0.5)
        for i in range(1, len(tc.READS[0]) - K + 1):
            self.play(win.animate.move_to(SurroundingRectangle(r1[i:i + K], buff=0.06)), run_time=0.35)
        self.play(FadeOut(win), run_time=0.3)

        # count table (two columns), computed counts
        items = list(R["counts"].items())
        half = (len(items) + 1) // 2
        table = VGroup()
        rows = {}
        for idx, (km, c) in enumerate(items):
            row = VGroup(mono(km, 28), mono(f"×{c}", 28, GREY_A)).arrange(RIGHT, buff=0.3)
            col, r = divmod(idx, half)
            row.move_to(np.array([2.2 + 3.0 * col, 2.0 - 0.62 * r, 0]))
            rows[km] = row
            table.add(row)
        header = sans("k-mer counts", 28, color=GREY_B).next_to(table, UP, buff=0.3)

        # fly every k-mer occurrence into the table
        flies = []
        for rr, r in zip(reads, tc.READS):
            for i in range(len(r) - K + 1):
                piece = rr.txt[i:i + K].copy()
                flies.append(piece.animate.move_to(rows[r[i:i + K]][0]).set_opacity(0.0))
        cap = self.swap_caption(cap, "Count how often each k-mer occurs across all reads.", 0.0)
        self.play(FadeIn(header), LaggedStart(*flies, lag_ratio=0.03), run_time=2.5)
        self.play(FadeIn(table), run_time=0.6)
        self.wait(1.0)

        # abundance filter
        bad = R["filtered"]
        bad_rows = VGroup(*[rows[b] for b in bad])
        cap = self.swap_caption(
            cap, f"abundance-min = {tc.ABUND_MIN}: rarer k-mers are treated as sequencing\n"
                 f"errors and dropped.  Here: {', '.join(bad)}.", 0.3)
        # locate the erroneous read positions (k-mers that are filtered)
        err_marks = VGroup()
        for rr, r in zip(reads, tc.READS):
            for i in range(len(r) - K + 1):
                if r[i:i + K] in bad:
                    err_marks.add(SurroundingRectangle(rr.txt[i:i + K], color=RED, buff=0.06))
        self.play(bad_rows.animate.set_color(RED), Create(err_marks))
        self.wait(1.0)
        strikes = VGroup(*[Line(r.get_left() + LEFT * 0.1, r.get_right() + RIGHT * 0.1,
                                color=RED, stroke_width=5) for r in bad_rows])
        self.play(Create(strikes), bad_rows.animate.set_opacity(0.35))
        self.wait(1.5)
        self.clear()

    # ------------------------------------------------------------------ 2 + 3
    def graph_layout(self):
        """Place k-mers by their first position in the toy genome: main path on a line,
        the stretch between the two copies of the repeat on an arc above it."""
        g = tc.GENOME
        gk = tc.kmers_of(g)
        rep = [x for x in set(gk) if gk.count(x) > 1]
        assert len(rep) == 1, "layout assumes exactly one repeated k-mer"
        rep = rep[0]
        i1 = gk.index(rep)
        i2 = gk.index(rep, i1 + 1)
        pos = {}
        before, loop, after = gk[:i1], gk[i1 + 1:i2], gk[i2 + 1:]
        y = -1.2
        pos[rep] = np.array([0, y, 0])
        for j, x in enumerate(reversed(before)):
            pos[x] = np.array([-2.7 * (j + 1), y, 0])
        for j, x in enumerate(after):
            pos[x] = np.array([2.7 * (j + 1), y, 0])
        n = len(loop)
        for j, x in enumerate(loop):
            ang = np.deg2rad(-25 + (230) * j / (n - 1))
            pos[x] = np.array([3.1 * np.cos(ang), 1.05 + 1.55 * np.sin(ang), 0])
        assert set(pos) == set(R["solid"])
        return pos, rep

    def graph_and_unitigs(self):
        ttl = title("2.  The de Bruijn graph")
        self.play(FadeIn(ttl))
        pos, rep = self.graph_layout()
        nodes = {x: kbox(x).move_to(p) for x, p in pos.items()}
        arrows = {(u, v): edge_arrow(nodes[u], nodes[v]) for (u, v) in R["edges"]}

        cap = self.swap_caption(None, "Nodes = the surviving k-mers.", 0.2)
        self.play(LaggedStart(*[FadeIn(n) for n in nodes.values()], lag_ratio=0.08))

        # explain one edge on the main path
        u, v = next((a, b) for (a, b) in R["edges"] if a == tc.GENOME[:K])
        cap = self.swap_caption(
            cap, f"Edge u → v  when the last k-1 letters of u = the first k-1 letters of v\n"
                 f"(here {u} → {v}: both contain {u[1:]}).", 0.2)
        self.play(nodes[u].text[1:].animate.set_color(YELLOW),
                  nodes[v].text[:K - 1].animate.set_color(YELLOW))
        self.play(GrowArrow(arrows[(u, v)]))
        self.wait(1.5)
        self.play(nodes[u].text.animate.set_color(WHITE), nodes[v].text.animate.set_color(WHITE))
        self.play(LaggedStart(*[GrowArrow(a) for e, a in arrows.items() if e != (u, v)],
                              lag_ratio=0.1))

        # the branch
        indeg = sum(1 for e in R["edges"] if e[1] == rep)
        outdeg = sum(1 for e in R["edges"] if e[0] == rep)
        cap = self.swap_caption(
            cap, f"{rep} occurs twice in the genome (a repeat):\n"
                 f"{indeg} in-edges, {outdeg} out-edges.  The graph branches.", 0.3)
        self.play(Indicate(nodes[rep], color=ORANGE, scale_factor=1.25), run_time=1.5)
        self.wait(1.2)

        # ghost of the filtered error k-mer
        bad = R["filtered"][0]
        parent = next(x for x in R["solid"] if tc.arrow(x, bad))
        ghost = kbox(bad, color=RED).move_to(pos[parent] + DOWN * 1.35)
        ga = DashedVMobject(edge_arrow(nodes[parent], ghost, color=RED))
        cap = self.swap_caption(
            cap, f"Had we kept the error k-mer {bad}, it would hang off {parent}\n"
                 f"as a spurious dead-end branch.  The abundance filter removed it.", 0.2)
        self.play(FadeIn(ghost), Create(ga))
        self.wait(1.5)
        self.play(FadeOut(ghost), FadeOut(ga))

        # ---------------- 3. unitigs
        ttl3 = title("3.  Goal: maximal unitigs")
        self.play(Transform(ttl, ttl3))
        unitigs = R["direct_unitigs"]
        col = {}
        for ci, ut in enumerate(unitigs):
            for x in tc.kmers_of(ut):
                col[x] = UNITIG_COLORS[ci]
        anims = []
        for x, n in nodes.items():
            anims += [n.box.animate.set_stroke(col[x], width=5), n.text.animate.set_color(col[x])]
        for (a, b), arr in arrows.items():
            same = any(a in tc.kmers_of(ut) and b in tc.kmers_of(ut) for ut in unitigs)
            anims.append(arr.animate.set_color(col[a] if same else GREY_D))
        cap = self.swap_caption(
            cap, "Compaction merges each maximal non-branching path\ninto one string: a unitig.", 0.0)
        self.play(*anims, run_time=1.5)
        row = VGroup(*[mono(ut, 30, UNITIG_COLORS[i]) for i, ut in enumerate(unitigs)])
        row.arrange(RIGHT, buff=0.8).move_to(DOWN * 2.2)
        self.play(LaggedStart(*[FadeIn(r, shift=UP * 0.2) for r in row], lag_ratio=0.2))
        self.wait(1.5)
        cap = self.swap_caption(
            cap, f"{len(unitigs)} unitigs.  Easy if the graph fits in RAM, but a human dataset\n"
                 "has billions of k-mers.  BCALM2 gets the same answer bucket by bucket.", 3.0)
        self.clear()

    # ------------------------------------------------------------------ 4
    def partition(self):
        ttl = title(f"4.  Partition by minimizer (l = {tc.L})")
        self.play(FadeIn(ttl))

        # minimizer example on a doubled k-mer
        x = R["doubled"][-1]
        big = mono(x, 56).move_to(UP * 2.3)
        lex = sans("minimizer = smallest l-mer, here in plain lexicographic order", 26, color=GREY_B).next_to(big, DOWN, buff=0.3)
        self.play(FadeIn(big), FadeIn(lex))
        pre, suf = x[:K - 1], x[-(K - 1):]

        def lmers(s):
            return [s[i:i + tc.L] for i in range(len(s) - tc.L + 1)]

        def line(label, s, which, color):
            m = tc.minimizer(s)
            parts = VGroup(sans(label, 28), mono(s, 32, color), sans(":", 28))
            for lm in lmers(s):
                parts.add(mono(lm, 32, YELLOW if lm == m else GREY_B))
            parts.add(sans("→", 30), sans(f"{which} =", 28), mono(m, 32, YELLOW))
            return parts.arrange(RIGHT, buff=0.25)

        l1 = line("(k-1)-prefix", pre, "lmm", BLUE_C)
        l2 = line("(k-1)-suffix", suf, "rmm", GREEN_C)
        VGroup(l1, l2).arrange(DOWN, buff=0.45, aligned_edge=LEFT).move_to(UP * 0.1)
        self.play(big[:K - 1].animate.set_color(BLUE_C), FadeIn(l1))
        self.wait(0.8)
        self.play(big[:K - 1].animate.set_color(WHITE), big[1:].animate.set_color(GREEN_C), FadeIn(l2))
        self.wait(0.8)
        rule = VGroup(
            sans("Each k-mer x is written to bucket F(lmm(x)),", 28),
            sans("and also to F(rmm(x)) if lmm(x) ≠ rmm(x)   (a \"doubled\" k-mer).", 28),
        ).arrange(DOWN, buff=0.2).move_to(DOWN * 1.55)
        self.play(FadeIn(rule))
        cap = self.swap_caption(
            None, f"{x} goes to F({tc.lmm(x)}) and F({tc.rmm(x)}).  (Algorithm 1 in the paper)", 2.5)
        self.play(FadeOut(VGroup(big, lex, l1, l2, rule)), FadeOut(cap))

        # buckets
        buckets = R["buckets"]
        cols = VGroup()
        bmob = {}
        for m, ks in buckets.items():
            head = VGroup(sans("F(", 30), mono(m, 32, YELLOW), sans(")", 30)).arrange(RIGHT, buff=0.05)
            body = VGroup(*[mono(k, 28, DOUBLED if k in R["doubled"] else WHITE) for k in ks])
            body.arrange(DOWN, buff=0.22)
            col = VGroup(head, body).arrange(DOWN, buff=0.35)
            bmob[m] = (head, body, col)
            cols.add(col)
        # fixed-size frames, wide enough for the compacted strings shown later
        fw, fh = 3.8, max(c.height for c in cols) + 0.5
        n = len(cols)
        assert n <= 3, "frame spacing assumes at most 3 buckets"
        frames = VGroup()
        for j, c in enumerate(cols):
            cx = 4.4 * (j - (n - 1) / 2)
            c.move_to([cx, 0, 0]).align_to(UP * 2.35, UP)
            frames.add(RoundedRectangle(corner_radius=0.1, width=fw, height=fh, color=GREY_B)
                       .move_to([cx, 0, 0]).align_to(UP * 2.6, UP))
        cap = self.swap_caption(
            None, "All buckets.  Yellow = doubled k-mers (stored in two buckets).", 0.0)
        self.play(LaggedStart(*[FadeIn(VGroup(f, c)) for f, c in zip(frames, cols)], lag_ratio=0.3))
        self.wait(1.5)

        # why the partition is safe: one edge example
        u, v = next((a, b) for (a, b) in R["edges"]
                    if tc.rmm(a) == tc.lmm(b) and len(buckets[tc.rmm(a)]) == max(map(len, buckets.values())))
        m = tc.rmm(u)
        cap = self.swap_caption(
            cap, "Edge u → v: overlap = suffix(u) = prefix(v), so rmm(u) = lmm(v) = m.\n"
                 "Bucket m holds u, v and every k-mer sharing that overlap.", 0.2)
        head, body, _ = bmob[m]
        uu = body[buckets[m].index(u)]
        vv = body[buckets[m].index(v)]
        hl = VGroup(SurroundingRectangle(uu, color=TEAL, buff=0.08),
                    SurroundingRectangle(vv, color=TEAL, buff=0.08))
        ex = VGroup(mono(f"{u} → {v}", 28, TEAL), sans(f"overlap {u[1:]}, minimizer {m}", 26, TEAL))
        others = [w for w in buckets[m] if tc.arrow(u, w) and w != v]
        if others:
            ex[1] = sans(f"overlap {u[1:]}, minimizer {m}.  But {u} → {others[0]} is also in F({m}),\n"
                         f"so this edge is (correctly) not compacted.", 26, TEAL)
            hl.add(SurroundingRectangle(body[buckets[m].index(others[0])], color=RED_C, buff=0.08))
        ex.arrange(DOWN, buff=0.12).next_to(frames, DOWN, buff=0.2)
        self.play(Create(hl), FadeIn(ex))
        self.wait(2.5)
        cap = self.swap_caption(
            cap, "So bucket m alone decides if u → v is compactable (u has no other\n"
                 "out-edge, v no other in-edge).  Each edge is decided in one bucket.", 2.8)
        self.play(FadeOut(hl), FadeOut(ex))

        # CompactBucket
        ttl2 = title("4b.  Compact each bucket independently")
        self.play(Transform(ttl, ttl2))
        cap = self.swap_caption(
            cap, "In bucket m, merge only along edges whose overlap minimizer is m.\n"
                 "• = lonely end: its minimizer ≠ m, so its k-mer has a twin elsewhere.", 0.3)
        anims = []
        self.cbodies = {}
        for m, res in R["compacted"].items():
            head, body, col = bmob[m]
            new = VGroup(*[lonely_string(s, lp, ls, GREEN_C if not (lp or ls) else WHITE)
                           for (s, lp, ls) in res])
            new.arrange(DOWN, buff=0.3).next_to(head, DOWN, buff=0.45)
            anims.append(ReplacementTransform(body, new))
            self.cbodies[m] = new
        self.play(*anims, run_time=1.8)
        self.wait(3.0)
        n_direct = len(R["output_direct"])
        cap = self.swap_caption(
            cap, f"Green: no lonely end, already a maximal unitig: output now ({n_direct}).\n"
                 f"The other {len(R['reunite_file'])} strings go to the Reunite file.", 2.8)
        self.clear()

    # ------------------------------------------------------------------ 5
    def reunite(self):
        ttl = title("5.  Reunite: glue the pieces back")
        self.play(FadeIn(ttl))
        rf = R["reunite_file"]
        left = VGroup(*[lonely_string(s, lp, ls) for (s, lp, ls) in rf]).arrange(DOWN, buff=0.3)
        lhead = sans("Reunite file", 28, color=GREY_B)
        lcol = VGroup(lhead, left).arrange(DOWN, buff=0.35).to_edge(LEFT, buff=0.8).shift(UP * 0.4)
        out = VGroup(*[mono(s, 28, GREEN_C) for (s, _, _) in R["output_direct"]]).arrange(DOWN, buff=0.3)
        rhead = sans("already output", 28, color=GREY_B)
        rcol = VGroup(rhead, out).arrange(DOWN, buff=0.35).to_edge(RIGHT, buff=0.8).shift(UP * 0.4)
        self.play(FadeIn(lcol), FadeIn(rcol))

        # union-find
        cls = R["uf_classes"]
        cap = self.swap_caption(
            None, "Union-find over the end k-mers.  A string with both ends lonely unions\n"
                  "its two ends.  Each class can then be glued independently.", 0.3)
        uf = VGroup()
        for a, b in R["uf_unions"]:
            uf.add(VGroup(sans("union(", 26), mono(a, 28, YELLOW), sans(",", 26),
                          mono(b, 28, YELLOW), sans(")", 26)).arrange(RIGHT, buff=0.12))
        crow = VGroup(*[VGroup(sans("{", 30), *[mono(e, 26) for e in c], sans("}", 30)).arrange(RIGHT, buff=0.15)
                        for c in cls]).arrange(RIGHT, buff=0.5)
        ufg = VGroup(uf, sans("classes:", 26, color=GREY_B), crow).arrange(DOWN, buff=0.3).move_to(UP * 0.4)
        self.play(FadeIn(uf))
        self.wait(1.0)
        self.play(FadeIn(ufg[1:]))
        self.wait(3.0)
        self.play(FadeOut(ufg))

        # glue chains, one by one, in the centre
        cap = self.swap_caption(
            cap, "Start at a string whose prefix is not lonely; glue on the string whose\n"
                 f"first k-mer = our last k-mer (overlap k = {K}: the doubled k-mer).", 0.3)
        for ch in R["chains"]:
            pieces, res = ch["pieces"], ch["result"]
            res_t = mono(res, 32, GREEN_C)
            pts = VGroup()
            off = 0
            for j, (s, lp, ls) in enumerate(pieces):
                t = lonely_string(s, lp, ls, size=32)
                # align first letter of this piece with letter `off` of the result
                t.shift(np.array([res_t[off].get_center()[0] - t.text[0].get_center()[0],
                                  -0.6 * j, 0]))
                pts.add(t)
                off += len(s) - K
            # result goes below the stack, keeping its x position (letters stay aligned)
            res_t.shift(DOWN * (res_t.get_top()[1] - pts.get_bottom()[1] + 0.55))
            line = Line(LEFT, RIGHT, color=GREY_B).set_width(res_t.width + 0.4)
            line.move_to([res_t.get_center()[0], (res_t.get_top()[1] + pts.get_bottom()[1]) / 2, 0])
            VGroup(pts, line, res_t).move_to(UP * 0.4)
            src_idx = [rf.index(p) for p in pieces]
            self.play(*[ReplacementTransform(left[i].copy(), pts[j]) for j, i in enumerate(src_idx)],
                      *[left[i].animate.set_opacity(0.25) for i in src_idx], run_time=1.2)
            # highlight the k-letter overlaps
            ov = VGroup()
            off = 0
            for j in range(len(pieces) - 1):
                off += len(pieces[j][0]) - K
                ov.add(SurroundingRectangle(VGroup(res_t[off:off + K]), color=[YELLOW, TEAL][j % 2],
                                            buff=0.05 + 0.04 * j)
                       .stretch_to_fit_height(pts.height + 0.15).align_to(pts, UP).shift(UP * 0.08))
            self.play(Create(ov), run_time=0.6)
            self.play(Create(line), FadeIn(res_t, shift=DOWN * 0.2))
            self.wait(1.8)
            self.play(FadeOut(VGroup(pts, ov, line, res_t)))

        # final comparison
        self.play(FadeOut(lcol), FadeOut(rcol), FadeOut(cap))
        final = R["final_unitigs"]
        direct = R["direct_unitigs"]
        same = final == direct
        a = VGroup(sans("BCALM2 output", 28, color=GREY_B),
                   *[mono(s, 30, UNITIG_COLORS[direct.index(s)] if s in direct else RED) for s in final]
                   ).arrange(DOWN, buff=0.3)
        b = VGroup(sans("direct compaction (scene 3)", 28, color=GREY_B),
                   *[mono(s, 30, UNITIG_COLORS[i]) for i, s in enumerate(direct)]).arrange(DOWN, buff=0.3)
        VGroup(a, b).arrange(RIGHT, buff=2.0).move_to(UP * 0.3)
        eq = sans("=" if same else "≠", 60, color=GREEN if same else RED).move_to(
            (a.get_center() + b.get_center()) / 2)
        self.play(FadeIn(a), FadeIn(b))
        self.play(FadeIn(eq, scale=1.5))
        cap = self.swap_caption(
            None, "Same unitigs as compacting the whole graph at once.  Compaction only\n"
                  "ever loaded one bucket; Reunite only handles strings with lonely ends.", 3.5)
        self.clear()

    # ------------------------------------------------------------------ 6
    def closing(self):
        ttl = title("What the toy left out")
        bullets = VGroup(
            sans("•  Real BCALM2 uses canonical k-mers: a k-mer and its reverse\n"
                 "    complement are one node, so the graph is bidirected.\n"
                 "    The toy skips this and uses one strand only.", 26),
            sans("•  Real minimizer orders are not plain lexicographic: the paper\n"
                 "    orders l-mers by increasing frequency (l = 8) to balance buckets.", 26),
            sans("•  In the paper, k-mers were counted and filtered beforehand (DSK);\n"
                 "    the bcalm tool can also count them itself (-abundance-min).", 26),
            sans("•  Buckets are compacted in parallel.  Circular unitigs are a corner\n"
                 "    case that the paper sets aside.", 26),
        ).arrange(DOWN, buff=0.45, aligned_edge=LEFT).next_to(ttl, DOWN, buff=0.6)
        self.play(FadeIn(ttl))
        self.play(LaggedStart(*[FadeIn(b, shift=UP * 0.2) for b in bullets], lag_ratio=0.5), run_time=3)
        self.wait(7)
        self.play(*[FadeOut(m) for m in self.mobjects], run_time=1.0)
