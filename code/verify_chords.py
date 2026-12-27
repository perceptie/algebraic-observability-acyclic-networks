"""Direct path checks of the hidden-chord bound in Theorem S6.2.

The census covers every forward simple DAG on 2--5 ordered vertices, every
spanning TTSP backbone and all nonempty monitor sets satisfying the witnesses.
Counts refer to labeled triples, without isomorphism reduction. No pair formula
is used to count paths. A separate graph construction checks sharpness.
"""

from collections import Counter
from itertools import combinations
from math import prod

if not __debug__:
    raise RuntimeError("Use Python without -O.")


def submasks(x):
    t = x
    while t:
        yield t
        t = (t - 1) & x
    yield 0


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def is_backbone(n, edges):
    """Series reduction. Using a set performs parallel reductions immediately."""
    active = set(range(1, n - 1))
    arcs = set(edges)
    while active:
        for v in active:
            left = [i for i, j in arcs if j == v]
            right = [j for i, j in arcs if i == v]
            if len(left) == len(right) == 1:
                a, b = left[0], right[0]
                arcs.remove((a, v))
                arcs.remove((v, b))
                arcs.add((a, b))
                break
        else:
            return False
        active.remove(v)
    return arcs == {(0, n - 1)}


def masks(n, indexed, graph):
    result = [[] for _ in range(n)]
    result[0] = [0]
    for bit, (i, j) in indexed.items():
        if graph & bit:
            result[j].extend(t | bit for t in result[i])
    return result[-1]


def covered(n, indexed, allowed):
    """Every vertex has a monitor-free backbone prefix or suffix."""
    prefix, suffix = {0}, {n - 1}
    for bit, (i, j) in indexed.items():
        if allowed & bit and i in prefix:
            prefix.add(j)
    for bit, (i, j) in reversed(indexed.items()):
        if allowed & bit and j in suffix:
            suffix.add(i)
    return len(prefix | suffix) == n


def census(n):
    indexed = {1 << i: e for i, e in enumerate(combinations(range(n), 2))}
    universe = sum(indexed)
    paths = {g: masks(n, indexed, g) for g in range(universe + 1)}
    totals = Counter()
    for backbone in range(1, universe + 1):
        if not is_backbone(n, (indexed[i] for i in bits(backbone))):
            continue
        totals["backbones"] += 1
        for chords in submasks(universe ^ backbone):
            graph = backbone | chords
            for labels in submasks(graph):
                if not labels:
                    continue
                coeff = Counter(path & labels for path in paths[graph])
                if not coeff[0] or not all(coeff[i] for i in bits(labels)):
                    continue
                totals["witnessed"] += 1
                inside = labels & backbone
                singleton = all(i in {p & inside for p in paths[backbone]} for i in bits(inside))
                cover = covered(n, indexed, backbone & ~inside)
                assert not singleton or cover
                if not cover:
                    continue
                totals["covered"] += 1
                totals["backbone_witnesses"] += int(singleton)
                h = bin(chords & ~labels).count("1")
                totals["hidden"] += int(h > 0)
                # Bits are in increasing topological order of the edge tails.
                # Group paths by their exact labels and by hidden chords strictly
                # between the outermost labels. Prefix and suffix chords are free.
                grouped = Counter()
                for path in paths[graph]:
                    a = path & labels
                    if a:
                        lo, hi = a & -a, 1 << a.bit_length()
                        hidden = path & (hi - lo) & chords & ~labels
                        grouped[a, hidden] += 1
                for (a, hidden), size in grouped.items():
                    assert size <= prod(coeff[i] for i in bits(a)), (graph, a, hidden)
                totals["groups"] += len(grouped)
                for a, count in coeff.items():
                    if not a:
                        continue
                    weight = prod(coeff[i] for i in bits(a))
                    assert count <= (1 << h) * weight, (backbone, chords, labels, a)
                    if not h:
                        assert weight % count == 0
                    totals["positive_coefficients"] += 1
                    totals["tight_hidden"] += int(h > 0 and count == (1 << h) * weight)
    assert totals["backbones"] > 0
    if n <= 3:
        assert totals["covered"] == totals["witnessed"]
    if n >= 3:
        assert totals["covered"] > 0
    return totals


def expansion(n, edges):
    values = [Counter() for _ in range(n)]
    values[0][0] = 1
    for u, v, bit in sorted(edges):
        assert 0 <= u < v < n
        for labels, count in values[u].items():
            values[v][labels | bit] += count
    return values[-1]


def sharp(h):
    edges = []
    for j in range(h + 1):
        a = 3 * j
        edges.extend([(a, a + 1, 0), (a + 1, a + 2, 1 << j), (a + 2, a + 3, 0), (a, a + 3, 0)])
    n = 3 * (h + 1) + 1
    assert is_backbone(n, ((i, j) for i, j, _ in edges))
    base = expansion(n, edges)
    assert len(base) == 1 << (h + 1) and set(base.values()) == {1}
    edges.extend((3 * j + 2, 3 * j + 4, 0) for j in range(h))
    coeff = expansion(n, edges)
    assert len(coeff) == len(base)
    for a in base:
        assert coeff[a] == 1 << bin(a & (a >> 1)).count("1")
    return coeff[(1 << (h + 1)) - 1]


if __name__ == "__main__":
    total = Counter()
    for n in range(2, 6):
        result = census(n)
        print(n, dict(result), flush=True)
        total.update(result)
    assert total["tight_hidden"] > 0
    print("All triples", dict(total))
    powers = [sharp(h) for h in range(13)]
    assert powers == [2**h for h in range(13)]
    print("Full-set multiplicity for h=0,...,12", powers)
