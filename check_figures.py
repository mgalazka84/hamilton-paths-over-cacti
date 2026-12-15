"""Finite checks for the four worked illustrations. Run with Python 3.10+."""
from itertools import permutations, product, pairwise

from ends import bridge, cycle, free_degrees


def connected(vertices, edges):
    left = set(vertices)
    seen = {left.pop()}
    while True:
        before = len(seen)
        for u, v in edges:
            if u in seen or v in seen:
                seen.update((u, v))
        if before == len(seen):
            return left <= seen


def pentagon():
    graph = {frozenset(e) for e in ('s1', 's4', 'u1', 'u4', '12', '23', '34')}
    paths = {'s' + ''.join(order) for order in permutations('u1234')
             if all(frozenset(e) in graph for e in pairwise(('s',) + order))}
    assert {'s1u432', 's1234u'} <= paths
    assert {path[-1] for path in paths} == {'u', '2', '3'}
    edges = [(i, (i + 1) % 5) for i in range(5)]
    demand = [3, 2, 2, 2, 2]
    values = [set() for _ in demand]
    for x in product(range(4), repeat=5):
        if not connected(range(5), [e for e, a in zip(edges, x) if a]):
            continue
        d = [x[i-1] + x[i] for i in range(5)]
        for p in range(5):
            if all(d[i] == demand[i] for i in range(5) if i != p):
                values[p].add(d[p])
    assert values == [{2}, {3}, {1, 3}, {1, 3}, {3}]
    assert free_degrees([(k, k) for k in demand], [cycle(range(5))]) == [
        (min(v), max(v)) for v in values]
    print('Figure 1. Ends from s are u, 2 and 3. All five degree sets agree.')


def exchange():
    edges = [(i, (i + 1) % 4) for i in range(4)]
    def test(x):
        degrees = [x[i-1] + x[i] for i in range(4)]
        ok = (degrees[1] == 3 and degrees[2] in {1, 3} and degrees[3] in {1, 3})
        return degrees[0], ok, connected(range(4), [e for e, a in zip(edges, x) if a])
    assert test((1, 2, 1, 0)) == (1, True, True)
    assert test((3, 0, 1, 2)) == (5, True, True)
    assert test((3, 0, 1, 0)) == (3, True, False)
    assert test((1, 2, 1, 2)) == (3, True, True)
    assert {w for w, ok, conn in map(test, product(range(4), repeat=4))
            if ok and conn} == {1, 3, 5}
    print('Figure 2. Both candidates give degree 3. Only the last is connected.')


def two_blocks():
    weights = set()
    for ab, ap, bp, pc in product(range(3), repeat=4):
        if (ab + ap, ab + bp, pc) != (2, 2, 1):
            continue
        edges = [e for e, x in zip(('ab', 'ap', 'bp', 'pc'), (ab, ap, bp, pc)) if x]
        if connected('abpc', edges):
            weights.add((ab, ap + bp, pc, ap + bp + pc))
    assert weights == {(0, 4, 1, 5), (1, 2, 1, 3)}
    assert free_degrees([(2, 2), (2, 2), (3, 3), (1, 1)],
                        [cycle([0, 1, 2]), bridge(2, 3)])[2] == (3, 5)
    print('Figure 3. Contributions {2,4} and {1} give {3,5}. Degree 3 forces x_ab = 1.')


def gap():
    # Enumerate multiplicities away from p. Every such edge has
    # multiplicity at most two. The remaining degrees force the edges at p.
    edges = list(pairwise(range(10))) + [(1, 5), (4, 8)]
    neighbours = {0, 3, 6, 9}
    p = 10
    answers = set()
    relaxed = set()
    for weights in product(range(3), repeat=len(edges)):
        need = [2]*10
        path_edges = []
        for (u, v), w in zip(edges, weights):
            if w:
                need[u] -= w
                need[v] -= w
                path_edges.append((u, v))
        if min(need) < 0 or any(d and i not in neighbours for i, d in enumerate(need)):
            continue
        relaxed.add(sum(need))
        if connected(range(11), path_edges + [(p, i) for i, d in enumerate(need) if d]):
            assert max(weights) <= 1
            answers.add((sum(need), tuple(need), frozenset(path_edges)))
    assert relaxed == {0, 2, 4, 6, 8}
    assert {d for d, _, _ in answers} == {2, 6}
    drawn = tuple(2 if i in (0, 9) else int(i in (3, 6)) for i in range(10))
    path = (3, 2, 1, 5, 4, 8, 7, 6)
    assert (6, drawn, frozenset(tuple(sorted(e)) for e in pairwise(path))) in answers
    clusters = [set(map(int, key)) | {p} for key in
                ('234', '124', '145', '456', '467', '478', '01', '89')]
    tree = list(pairwise(range(6))) + [(6, 1), (7, 5)]
    assert max(map(len, clusters)) - 1 == 3
    assert all(any(set(e) <= bag for bag in clusters)
               for e in edges + [(p, i) for i in neighbours])
    for vertex in range(11):
        nodes = {i for i, bag in enumerate(clusters) if vertex in bag}
        assert nodes and connected(nodes, [e for e in tree if set(e) <= nodes])
    print('Figure 4. F_p = {2,6} with connectivity and {0,2,4,6,8} without. The degree-six drawing and width-three decomposition agree.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so that the checks are enabled.")
    pentagon()
    exchange()
    two_blocks()
    gap()
