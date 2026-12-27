"""Compare the exact and cumulative distance layers with exhaustive polynomial enumeration."""

from math import comb
from itertools import accumulate, combinations
from functools import lru_cache
from collections import Counter
from path_counts import balanced_sum, irreparable, split_rows

if not __debug__:
    raise RuntimeError("Run without -O")
L = 7
pop = [bin(i).count("1") for i in range(1 << L)]


def sub(m):
    base = m
    while m:
        yield m
        m = (m - 1) & base
    yield 0


@lru_cache(None)
def G(n):
    return max([n] + [i * G(n - i) for i in range(1, n)])


@lru_cache(None)
def Z(t, m, r):
    if not m:
        return 1
    p = [1]
    for j in range(m):
        l = t // m + (j < t % m)
        p = [x + l * y for x, y in zip(p + [0], [0] + p)]
    return sum(p[: r + 1])


@lru_cache(None)
def predicted(n, t, k, r, a, exact=True):
    base = G(n) * Z(t, t - k, r)
    other = Z(t, k if exact else t, r)
    return max([base] + [n // d * (other + d - 1) for d in range(2, a + 1) if n % d == 0])


def collect():
    # Ordered formula leaves are consecutively numbered. All nonempty records
    # are inspected, so omitting permutations loses no possible statistic here.
    by_b = [{} for _ in range(L + 1)]
    for b in range(1, L + 1):
        out = by_b[b]

        def insert(poly, constant):
            assert poly[0] == 0
            out[poly] = min(out.get(poly, constant), constant)

        insert((0, b), 0)
        for bl in range(1, b):
            for br in range(1, b - bl + 1):
                for l, ml in by_b[bl].items():
                    for r, mr in by_b[br].items():
                        if bl + br == b:
                            insert(
                                tuple(
                                    x * (j == 0) + y * (i == 0)
                                    for j, y in enumerate(r)
                                    for i, x in enumerate(l)
                                ),
                                ml + mr,
                            )
                        for al in range(max(1, ml), (b - bl) // br + 1):
                            ar, rem = divmod(b - al * br, bl)
                            if rem == 0 and ar >= max(1, mr):
                                insert(
                                    tuple(
                                        x * (ar if j == 0 else y) + y * al * (i == 0)
                                        for j, y in enumerate(r)
                                        for i, x in enumerate(l)
                                    ),
                                    al * ar,
                                )
        # Include direct scaling as a redundant check of absorption.
        for j in range(1, b):
            if b % j == 0:
                for p, mp in by_b[j].items():
                    scaled = tuple(x * (b // j) for x in p)
                    assert out[scaled] <= mp * (b // j)
        assert all(sum(p[1 << i] for i in range(len(p).bit_length() - 1)) == b for p in out)
    return by_b


def equality_family(p, W, bits, S, U, n, t, k, a):
    """Recognize an equality family from *all* coefficients, without a formula tree."""
    inside = [i for i in bits if S & i]
    outside = [i for i in bits if U & i]
    failures = [j for i in inside for j in outside if p[j] == 1 and 0 < p[i | j] < p[i]]
    if failures:
        assert len(inside) == 1 and len(outside) == k and t < 2 * k
        D, rem = divmod(n, p[S | failures[0]])
        assert not rem and 2 <= D <= a and n % D == 0
        sizes = [p[j] for j in outside]
        assert max(sizes) - min(sizes) <= 1
        for E in sub(U):
            if E:
                assert p[E] == W[E] and D * p[S | E] == n * W[E]
        return "arithmetic"

    assert W[S] == G(n)
    if t == k:
        assert all(p[j] == 1 and any(not p[i | j] for i in inside) for j in outside)
        for m in range(1, len(p)):
            active = [i for i in bits if i & m]
            clique = all(p[i | j] for i, j in combinations(active, 2))
            assert p[m] == (W[m] if clique else 0)
        return "endpoint"

    # Recover alternative blocks through the equivalence of absent pairs.
    parts = {sum(j for j in outside if i == j or not p[i | j]) for i in outside}
    assert len(parts) == t - k and sum(parts) == U
    assert not any(x & y for x, y in combinations(parts, 2))
    sizes = []
    for block in parts:
        weights = [p[i] for i in outside if block & i]
        assert all(v == 1 for v in weights) or weights == [2]
        sizes.append(sum(weights))
    assert max(sizes) - min(sizes) <= 1
    for m in range(1, len(p)):
        allowed = all(pop[m & block] <= 1 for block in parts)
        assert p[m] == (W[m] if allowed else 0)
    return "balanced"


def check_irreparable(p, W, bits, S, U, n):
    assert W[S] == 2 * G(n - 2)
    assert all(p[i] == 1 for i in bits if i & U)
    # One exceptional variable of weight two or four halves each joint count containing it.
    assert any(
        i & S
        and p[i] in (2, 4)
        and all(p[m] * (2 if i & m and m != i else 1) == W[m] for m in range(1, len(p)))
        for i in bits
    )


def evaluate():
    census = Counter()
    maxima = {}
    for b, catalogue in enumerate(collect()):
        for p, minimum in catalogue.items():
            allmask = len(p) - 1
            bits = [1 << i for i in range(allmask.bit_length())]
            unit = sum(i for i in bits if p[i] == 1)
            W = [1] * len(p)
            for m in range(1, len(p)):
                W[m] = p[m & -m] * W[m & (m - 1)]
            ok = {m for m in range(1, len(p)) if all(W[j] == p[j] for j in sub(m) if j)}
            for S in range(1, len(p)):
                census["query"] += 1
                U = allmask ^ S
                n = sum(p[i] for i in bits if S & i)
                t = b - n
                if S not in ok:
                    if n >= 3 and minimum <= L:
                        v2 = sum(p[S | E] for E in sub(U) if pop[E] <= 2)
                        bound = G(n - 2) * Z(t, t, 2)
                        assert v2 <= bound
                        if v2 == bound:
                            check_irreparable(p, W, bits, S, U, n)
                            census["irreparable_equality"] += 1
                    continue
                k = pop[U] - max(pop[v] for v in sub(U & unit) if (S | v) in ok)
                if not k:
                    continue
                census["nonrigid_repairable"] += 1
                if any(S & i and U & unit & j and 0 < p[i | j] < p[i] for i in bits for j in bits):
                    assert k == pop[U] and pop[S] == 1
                    census["type_A"] += 1
                layers = [0] * (t + 1)
                for E in sub(U):
                    layers[pop[E]] += p[S | E]
                # The maximum is nondecreasing in a. Equality at r >= 2
                # entails equality at 2 in the same branch, but the winning
                # branch may change, so test every radius through saturation.
                amin = max(1, minimum)
                if amin <= L and any(
                    v == predicted(n, t, k, r, amin)
                    for r, v in enumerate(accumulate(layers + [0]))
                    if r >= 2
                ):
                    family = equality_family(p, W, bits, S, U, n, t, k, amin)
                    census[family + "_equality"] += 1
                for a in range(amin, L + 1):
                    for r, v in enumerate(accumulate(layers)):
                        key = (n, t, k, r, a)
                        maxima[key] = max(maxima.get(key, 0), v)
        if b:
            print("budget", b, "ordered coefficient vectors", len(catalogue))
    print(census)
    assert all(
        census[family + "_equality"] > 0
        for family in ("balanced", "endpoint", "arithmetic", "irreparable")
    )
    count = 0
    for b in range(2, L + 1):
        for n in range(1, b):
            t = b - n
            for r in range(t + 1):
                for a in range(1, L + 1):
                    top = 0
                    for k in range(t, 0, -1):
                        key = (n, t, k, r, a)
                        top = max(top, maxima[key])
                        assert maxima[key] == predicted(*key), (key, maxima[key], predicted(*key))
                        assert top == predicted(*key, False), (key, top, predicted(*key, False))
                        count += 1
    print("exact distance and tail envelope tests each", count)
    for exact in (True, False):
        values = [predicted(12 - t, t, 3, 6, 2, exact) for t in range(3, 12)]
        assert max(values) == (848 if exact else 849)
        print("b12 k3 r6 a2", "exact" if exact else "tail", values)


def check_layer_solver():
    # Independent direct polynomial multiplication, including the endpoint m=0.
    checks = rows = 0
    for t in range(41):
        for m in range(t + 1):
            for r in range(m + 2):
                assert balanced_sum(t, m, r) == Z(t, m, r)
                checks += 1
    for b in range(1, 26):
        for a in (1, 2, 3, 5, 8, 30):
            for r in (0, 1, 2, 3, 6, 15, 32):
                for k in range(1, b + 1):
                    seen = 0
                    for item in split_rows(b, r, k, a):
                        t = item.t
                        assert t == k + seen
                        n = b - t
                        vals = [(d, n // d) for d in range(2, a + 1) if n % d == 0]
                        assert item.balanced == G(n) * Z(t, t - k, r)
                        for num, actual in ((k, item.exact_arithmetic), (t, item.tail_arithmetic)):
                            expected = max((h * (Z(t, num, r) + d - 1) for d, h in vals), default=None)
                            assert actual == expected
                        rows += 1
                        seen += 1
                    assert seen == b - k
                if b == 1:
                    assert irreparable(b, r, a) is None
                elif b == 2 or a == 1:
                    assert irreparable(b, r, a) == 0
                else:
                    assert irreparable(b, r, a) == max(G(b - 2 - t) * Z(t, t, r) for t in range(b - 2))
    print("Balanced sums", checks, "split rows", rows)


def check_local():
    ties = []
    count = 0
    for t in range(3, 401):

        def prefix(n):
            return list(accumulate(comb(n, j) for j in range(81)))

        a, b, c = prefix(t), prefix(t - 2), prefix(t - 3)
        for r in range(2, 81):
            both = c[r - 3] if r >= 3 else 0
            v = a[r] - 2 * b[r - 2] + both
            assert 2 * (a[r] - b[r - 2]) == a[r] + v - both
            margin = 10 * max(a[r], 3 * c[r]) - 11 * v
            assert margin >= 0
            if not margin:
                ties.append((r, t))
            count += 1
    assert ties == [(2, 6)]
    print("Local comparisons:", count, "equality at", ties)


if __name__ == "__main__":
    check_local()
    check_layer_solver()
    evaluate()
