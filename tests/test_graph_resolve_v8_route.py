"""The length-matched route search of scripts/graph_resolve.py (v8) on a toy repeat: anchor X, then a 300 bp
repeat end E, a 4 kb repeat body B, E again, then anchor Y. In the graph E is one node, so the shortest
route X,E,Y skips the body; the search must find the route whose interior length matches what is asked."""
import collections, importlib.util, os

spec = importlib.util.spec_from_file_location('v8', os.path.join(os.path.dirname(__file__), '..', 'scripts', 'graph_resolve.py'))
v8 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v8)
OV = 50
seq = {'X': 'A' * 3000, 'E': 'C' * 300, 'B': 'G' * 4000, 'Y': 'T' * 3000}
succ, pred = collections.defaultdict(set), collections.defaultdict(list)
for a, b in (('X', 'E'), ('E', 'B'), ('B', 'E'), ('E', 'Y')):
    succ[(a, '+')].add((b, '+', OV)); pred[(b, '+')].append(((a, '+'), OV))
out_of, start_of, single = {('X', '+'): ('X', '+')}, {('Y', '+'): ('Y', '+')}, {'X', 'Y'}
reach = v8.reach_from(('X', '+'), succ, seq, out_of, start_of, single)


def interior(w):  # bases strictly between the two anchors
    return sum(len(seq[u]) - ov for u, _, ov in w[1:-1]) - w[-1][2]


def test_reach_lists_every_length_through_the_loop():
    e, b = 300 - OV, 4000 - OV
    assert reach[('E', '+')] == sum(1 << (e + k * (b + e)) for k in range(5))  # 250, 4450, ... up to MAX_INTERIOR
    assert reach[('B', '+')] == sum(1 << (e + b + k * (b + e)) for k in range(4))
    assert ('Y', '+') not in reach  # the next anchor ends a route, it is not part of one


def test_shortest_length_gives_the_shortcut():
    w = v8.length_walk(('X', '+'), ('Y', '+'), 0, reach, pred, seq, out_of, start_of)
    assert [u for u, _, _ in w] == ['X', 'E', 'Y'] and interior(w) == 200


def test_guide_length_gives_the_route_through_the_body():
    w = v8.length_walk(('X', '+'), ('Y', '+'), 4500, reach, pred, seq, out_of, start_of)
    assert [u for u, _, _ in w] == ['X', 'E', 'B', 'E', 'Y'] and interior(w) == 4400
    assert all(ov == OV for _, _, ov in w[1:])


def test_closest_bit_takes_the_lower_on_a_tie():
    assert v8.closest_bit(0b100010, 3) == 1 and v8.closest_bit(0b100010, 4) == 5 and v8.closest_bit(0, 4) is None
