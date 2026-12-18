"""Can the guide span each true junction? For every pair of anchors adjacent in the truth, the end leaving
the first and the end entering the second are placed on the guide the way graph_resolve places them (the
end's terminal 1 kb, asm20, alignments >= 200 bp). Each junction is then one of:
  no place      some end has no place: the guide cannot locate it
  multi place   some end has several places (and none has zero): the guide cannot say which copy
  rearranged    both single-place, but not facing on one guide sequence within [-1 kb, 20 kb]
  faithful      both single-place, facing, guide distance within 500 bp of the true distance
  guide short   ... guide distance more than 500 bp shorter than the truth (an insertion in the target)
  guide long    ... more than 500 bp longer (a deletion in the target)
  far           true distance > 20 kb: no walk reaches it whatever the guide says
Anchors are placed on the truth by their best whole-anchor hit (asm5, mapq >= 20), as score_graph_joins.py.

usage: junction_guide_check.py <graph.anchors.fa> <truth.fa> <guide.fa>"""
import sys, collections, mappy

END, MIN_ALN, FLANK, MAX_INTERIOR, TOL = 1000, 200, 1000, 20000, 500
anchors_fa, truth, guide = sys.argv[1:4]
seq = {n: s for n, s, _ in mappy.fastx_read(anchors_fa)}
tr, gd = mappy.Aligner(truth, preset='asm5'), mappy.Aligner(guide, preset='asm20')

hit = {}
for n, s in seq.items():
    hs = [h for h in tr.map(s) if h.is_primary and h.mapq >= 20]
    if hs:
        hit[n] = max(hs, key=lambda h: h.mlen)


def places(n, o):  # (guide sequence, guide coordinate of the contig end, walk direction) per place
    L = len(seq[n]); q = seq[n][L - END:] if o == '+' else seq[n][:END]
    return [(h.ctg, h.r_en, 1) if (o == '+') == (h.strand == 1) else (h.ctg, h.r_st, -1)
            for h in gd.map(q) if h.q_en - h.q_st >= MIN_ALN]


flip = lambda o: '-' if o == '+' else '+'
by_seq = collections.defaultdict(list)
for n, h in hit.items():
    by_seq[h.ctg].append(n)
tally, rows = collections.Counter(), []
for t, ns in by_seq.items():
    ns.sort(key=lambda n: hit[n].r_st)
    for a, b in zip(ns, ns[1:]):
        ha, hb = hit[a], hit[b]
        oa, ob = ('+' if ha.strand == 1 else '-'), ('+' if hb.strand == 1 else '-')
        a_end = ha.r_en + (len(seq[a]) - ha.q_en if oa == '+' else ha.q_st)   # truth coordinate where A ends
        b_start = hb.r_st - (hb.q_st if ob == '+' else len(seq[b]) - hb.q_en)
        true_gap = b_start - a_end
        pa, pb = places(a, oa), places(b, flip(ob))
        if true_gap > MAX_INTERIOR:
            kind, g = 'far', None
        elif not pa or not pb:
            kind, g = 'no place', None
        elif len(pa) > 1 or len(pb) > 1:
            kind, g = 'multi place', None
        else:
            (ca, xa, da), (cb, yb, db) = pa[0], pb[0]
            g = (yb - xa) * da
            if ca != cb or db != -da or not -FLANK <= g <= MAX_INTERIOR:
                kind = 'rearranged'
            elif abs(g - true_gap) <= TOL:
                kind = 'faithful'
            else:
                kind = 'guide short' if g < true_gap else 'guide long'
        tally[kind] += 1
        rows.append((a.split('_length')[0] + oa, b.split('_length')[0] + ob, true_gap, len(pa), len(pb), g, kind))
for r in rows:
    print('%s -> %s: true %d, places %d/%d, guide %s, %s' % r)
n = sum(tally.values())
print('junctions %d | ' % n + ' | '.join(f'{k} {tally[k]}' for k in
      ('faithful', 'guide short', 'guide long', 'rearranged', 'multi place', 'no place', 'far')))
