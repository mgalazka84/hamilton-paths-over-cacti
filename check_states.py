"""Reproduce the segment example and count states in the cycle checks.

Run in the repository root with Python 3.10+ and without -O.
An actual concatenation has two operands, neither equal to the identity None.
An infeasible description, whose state set is empty, still counts as an output.
"""
from collections import Counter
from itertools import product
from unittest.mock import patch

import ends
import verify


def check_example():
    # Two consecutive vertices of a square, both with degree in {2,4}.
    # All edge bounds are [0,4]. Restrict to even boundary multiplicities.
    term = ends.singleton((2, 4), (0, 4), (0, 4))
    both = ends.concatenate(term, term)
    for r, segment in enumerate((term, both), 1):
        for w in (0, 1):
            actual = {z for p, q, b, z in segment[1] if (p, q, b) == (0, 0, w)}
            expected = set()
            for waived in (range(r) if w else [None]):
                points = []
                for x in product((0, 2, 4), repeat=r+1):
                    if any(x[i] == 0 and i != waived for i in range(r)):
                        continue
                    if any(x[i]+x[i+1] not in {2, 4} for i in range(r)):
                        continue
                    a, b = x[0]//2, (-1)**r * (x[-1]//2)
                    points.append((a, b, b-a))
                bounds = tuple(v for col in zip(*points) for v in (min(col), max(col)))
                expected.add(bounds)
                l, u, g, h, m, n = bounds
                assert {(a, b, b-a) for a in range(l, u+1) for b in range(g, h+1)
                        if m <= b-a <= n} == set(points)
            assert actual == expected
            print(f"Length {r}, waivers {w}: {sorted(actual)}")


def five_projections():
    """Check all six edge coordinates of the five-state witness directly."""
    windows = [(2, 4), (1, 3), (1, 3), (2, 4), (4, 4)]
    segment = None
    for w in windows:
        segment = ends.concatenate(segment, ends.singleton(w, (0, 4), (0, 4)))
    projections = [set() for _ in range(5)]
    for x in product(range(5), repeat=6):
        if x[0] % 2:
            continue
        if not all(x[i]+x[i+1] in range(l, u+1, 2) for i, (l, u) in enumerate(windows)):
            continue
        for j in range(5):
            if all(x[i] or i == j for i in range(5)):
                projections[j].add((x[0], x[-1]))
    assert all((2, 2) in v for v in projections)
    extras = [sorted(v - {(2, 2)}) for v in projections]
    assert extras == [[(0, 2)], [(4, 2)], [], [(2, 0)], [(2, 4)]]
    reported = set()
    for a, b, w, bounds in segment[1]:
        if (a, b, w) != (0, 0, 1):
            continue
        l, u, g, h, m, n = bounds
        reported.add(frozenset((2*x, -2*y) for x in range(l, u+1)
                               for y in range(g, h+1) if m <= y-x <= n))
    assert reported == set(map(frozenset, projections))
    print("Five projections, removing the common pair (2, 2):", extras)


def profile():
    histogram = Counter()
    class_max = [0, 0]
    max_pairs = 0
    max_compatible = 0
    original = ends.concatenate

    def counted(left, right):
        nonlocal max_pairs, max_compatible
        result = original(left, right)
        if left is None or right is None:
            return result
        pairs = len(left[1]) * len(right[1])
        compatible = sum(b == c and u+v <= 1 for _, b, u, _ in left[1]
                         for c, _, v, _ in right[1])
        max_pairs = max(max_pairs, pairs)
        max_compatible = max(max_compatible, compatible)
        assert pairs <= 144 and compatible <= 22
        histogram[len(result[1])] += 1
        counts = Counter((p, w) for p, _, w, _ in result[1])
        for (p, w), k in counts.items():
            assert k <= (1, 5)[w]
            class_max[w] = max(class_max[w], k)
        return result

    verify.rng.seed(verify.SEED)
    with patch.object(ends, "concatenate", counted):
        verify.cycles()
    print("Nonidentity concatenations:", sum(histogram.values()))
    print("Output size and frequency:", sorted(histogram.items()))
    print("Largest class for zero and one waiver:", class_max)
    print("Maxima of tested and compatible pairs per call:", max_pairs, max_compatible)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_example()
    five_projections()
    profile()
