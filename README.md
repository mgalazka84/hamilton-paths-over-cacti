# Hamilton paths with prescribed ends in substitutions over cacti

Which vertices can be the other end of a Hamilton path if its start is fixed? This repository contains the Python implementation and finite checks for the paper *Hamilton paths with prescribed ends in substitutions over cacti*.

## Reproduce the results

Use Python 3.10 or later. All three programs use only the standard library. The recorded run used CPython 3.12.16 and random seed `210702`. Run these commands in the repository root without the `-O` flag.

```sh
python3 ends.py
python3 check_figures.py
python3 verify.py
```

- [ends.py](ends.py) prints `[0, 2, 3]` for the pentagon in Figure 1. These numbers identify bags. The possible end in bag 0 is the other copy, *u*.
- [check_figures.py](check_figures.py) checks Figures 1–4 by enumeration and verifies the tree decomposition in Proposition 7.1. Compare its four lines with [figures.txt](figures.txt).
- [verify.py](verify.py) compares the algorithms with independent enumerations and subset dynamic programming. It should end with `All checks passed.` The complete expected output is in [verification.txt](verification.txt).

| Part of the paper | Functions or checks |
| --- | --- |
| Theorem 1.1, possible ends | `compact_ends`, `cograph_ends` |
| Theorem 1.1, unordered pairs | `compact_pairs`, `cograph_pairs` |
| Theorem 1.2, attainable degrees at every root | `free_degrees` |
| Sections 3 and 4, individual blocks | `cycle_windows`, `multipartite_windows` |
| Proposition 7.1, planar example | `gap` in both verification scripts |

## Inputs

Use a connected base of order q ≥ 2 with vertices 0 through q−1. Supply its blocks. A vertex may belong to several blocks. The vertex–block incidence graph must be a tree.

- `bridge(i,j)` gives a single edge. The optional third argument is a pair of inclusive nonnegative bounds for its multiplicity.
- `cycle(vertices)` takes at least three indices in cyclic order. The optional second argument is an array of inclusive multiplicity bounds, one for each edge from position i to i+1, including the wraparound edge.
- `parts(group1,group2,...)` gives a complete multipartite block by its disjoint, nonempty parts. Use the bridge or cycle form if the block carries the corresponding edge bounds.

All sizes are positive integers. Valid input is assumed. The implementation uses arbitrary-precision integers. It accepts a decomposition supplied by the caller and does not search for one in an expanded graph.

## Worked examples

```python
from ends import bridge, cycle, compact_ends, compact_pairs, cograph_ends, cograph_pairs

# The duplicated vertex of a pentagon is bag 0.
sizes = [2, 1, 1, 1, 1]
blocks = [cycle(range(5))]
assert compact_ends(sizes, blocks, 0) == {0, 2, 3}
assert compact_pairs(sizes, blocks) == 5

# The bags are P3, K2, P3 in order. Within each P3 the centre is leaf label 2.
path = ('*', ('+', 0, 1), 2)
trees = [path, ('*', 0, 1), path]
blocks = [bridge(0, 1), bridge(1, 2)]
assert cograph_pairs(trees, blocks) == 22
assert cograph_ends(trees, blocks, (0, 2)) == {(0, 0), (0, 1), (2, 0), (2, 1)}
```

For `compact_ends` and `compact_pairs`, use the optional `cliques` argument to list indices representing cliques. The other bags are independent sets. A returned bag index includes every vertex of that bag except the given start. For the cotree functions use distinct integer leaf labels within each bag. The tokens `+` and `*` denote disjoint union and complete join. A vertex is identified by its bag index and its leaf label. Pair counts are unordered and count each pair once, regardless of how many paths it admits.

The low-level `free_degrees` routine implements Theorem 1.2. Its input and output use inclusive degree intervals with step two. `None` denotes the empty set. Edge bounds have step one. The cycle routine records six tight bounds for each state. `compose` eliminates the middle variable by intersecting the three intervals it must lie in. Their pairwise intersections suffice for a common point, since they are integer intervals.

## What was checked

- All six positive parity intervals with upper endpoint at most four were used independently at each constrained vertex on rooted cycles of orders 3 through 7. A separate enumerator starts with the first edge, propagates every feasible degree, and counts zero edges. Further random cases use edge bounds and every root position.
- On complete multipartite graphs of orders 2 through 5, use every integer partition of the order into at least two parts, every root and the same degree intervals. Enumerate multiplicities away from the root, force the edges at the root and check connectivity.
- Enumerate the labelled connected bases of orders 2 through 5 whose blocks are complete multipartite graphs or cycles. Use all combinations of a singleton, an independent pair and a two-vertex clique with total order at most 8. For each starting bag it suffices to test a representative by symmetry. Count that representative once in the ordered-pair test totals. For the unordered-pair comparison, weight each such start by the size of its bag.
- Independently generate further substitutions with binary cotrees, including larger mixed bases. Test every start. The reference routine uses subset dynamic programming on the expanded adjacency masks. It does not use a block, degree, path-cover or cotree recurrence.
- Check the planar example of Proposition 7.1, a nested cotree regression, edge bounds, and bag sizes near 10^80.

The comparison covers 74,983 exhaustively generated substitutions and 690 randomized instances. These checks test the code. The mathematical proofs in the paper are independent of the computations.
