"""Exhaustive search for a gap on small 2-connected bases of treewidth two.

Use Python 3.10+ without -O. No third-party packages are needed.
Generate graphs up to isomorphism by adding a vertex on an edge, either
retaining or removing that edge. The inverse suppresses a vertex of degree
two. Test each root with all six nonempty parity intervals in [1,4] at
every other vertex. No edge constraints are imposed. The enumeration
uses neither the block algorithm nor the interval conclusion.
"""
from collections import defaultdict
from itertools import permutations, product
from math import comb


def canonical(n, graph):
    """Minimum adjacency string over all orders respecting invariant colours."""
    adj = [set() for _ in range(n)]
    for i, j in graph:
        adj[i].add(j)
        adj[j].add(i)
    groups = defaultdict(list)
    for i, neighbours in enumerate(adj):
        key = (len(neighbours), tuple(sorted(len(adj[j]) for j in neighbours)))
        groups[key].append(i)
    blocks = [groups[k] for k in sorted(groups)]
    best = None
    for chunks in product(*(permutations(block) for block in blocks)):
        order = sum(chunks, ())
        code = tuple(order[i] in adj[order[j]] for j in range(1, n) for i in range(j))
        if best is None or code < best:
            best = code
    return tuple((i, j) for j in range(1, n) for i in range(j)
                 if best[comb(j, 2)+i])


def next_graphs(n, graphs):
    result = set()
    for graph in sorted(graphs):
        for edge in graph:
            a, b = edge
            extra = {(a, n), (b, n)}
            for keep in (False, True):
                g = set(graph) | extra
                if not keep:
                    g.remove(edge)
                result.add(canonical(n+1, g))
    return result


def exact_degrees(n, edges, root):
    """Map all off-root degree tuples to bit masks of attainable root degrees."""
    # The root is processed last. Whenever a component can no longer
    # touch an unprocessed vertex, no edge can connect it to the root.
    # Reverse a breadth-first order. Every nonroot vertex has a
    # later neighbour, so the test at its last outgoing edge always runs.
    order = [root]
    for v in order:
        for u, w in edges:
            if u == v and w not in order:
                order.append(w)
            if w == v and u not in order:
                order.append(u)
    order.reverse()
    assert len(order) == n
    pairs = sorted(tuple(sorted((order.index(u), order.index(v)))) for u, v in edges)
    degree = [0]*n
    result = [0]*(4**(n-1))
    caps = [4]*(n-1)+[4*(n-1)]
    end = len(pairs)

    def visit(k, comp):
        if k == end:
            index = 0
            for i in range(n-2, -1, -1):
                index = 4*index + degree[i]-1
            result[index] |= 1 << degree[-1]
            return
        i, j = pairs[k]
        last = k+1 == end or pairs[k+1][0] != i
        # A zero edge is possible unless it would close a component.
        if not last or comp[i] in comp[i+1:]:
            visit(k+1, comp)
        limit = min(caps[i]-degree[i], caps[j]-degree[j])
        if limit:
            a, b = comp[i], comp[j]
            merged = comp if a == b else comp.replace(a, b)
            for _ in range(limit):
                degree[i] += 1
                degree[j] += 1
                visit(k+1, merged)
            degree[i] -= limit
            degree[j] -= limit

    visit(0, ''.join(chr(65+i) for i in range(n)))
    return result


def extend(table, k):
    """Expand each coordinate 1,2,3,4 by adjoining {1,3} and {2,4}."""
    step = 1
    for _ in range(k):
        extended = []
        for offset in range(0, len(table), 4*step):
            block = table[offset:offset+4*step]
            extended += block
            extended.extend(x | y for x, y in zip(block[:2*step], block[2*step:]))
        step *= 6
        table = extended
    return table


def run(limit=8):
    graphs = {((0, 1), (0, 2), (1, 2))}
    total = noncycles = inputs = feasible = 0
    for n in range(3, limit+1):
        # Bit d represents the attainable root degree d. Test against a
        # precomputed list of all parity intervals, including the empty set.
        valid = {0}
        for lo in range(1, 4*(n-1)+1):
            mask = 0
            for hi in range(lo, 4*(n-1)+1, 2):
                mask |= 1 << hi
                valid.add(mask)
        count = nonempty = 0
        for g in sorted(graphs):
            for root in range(n):
                table = extend(exact_degrees(n, g, root), n-1)
                assert len(table) == 6**(n-1)
                if not set(table) <= valid:
                    bad = next(i for i, m in enumerate(table) if m not in valid)
                    raise AssertionError((g, root, bad, table[bad]))
                count += len(table)
                nonempty += len(table) - table.count(0)
        total += len(graphs)
        noncycles += sum(len(g) > n for g in graphs)
        inputs += count
        feasible += nonempty
        print(f"n={n}: graphs={len(graphs)}, inputs={count}, feasible={nonempty}", flush=True)
        if n < limit:
            graphs = next_graphs(n, graphs)
    print("Graphs, noncycles, rooted interval assignments, feasible:",
          total, noncycles, inputs, feasible)
    print("No gap found.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    run()
