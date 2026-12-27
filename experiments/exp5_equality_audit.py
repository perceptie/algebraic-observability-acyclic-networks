"""Exhaustive structural equalities, direct coefficient audit, and global branch ties.
Called by exp5_sublinear_dynamic_erasure.py equality. All temporary tables are
recomputed from integer formulas. The catalogue lists one representative per orbit.
"""

import csv, gzip, json, math, os, platform, shutil, tempfile, time
from collections import Counter, defaultdict
from functools import cache
from itertools import groupby, permutations, combinations
from math import prod
from pathlib import Path


@cache
def g(n):
    if n < 5:
        return n
    q, s = divmod(n, 3)
    return (3**q, 4 * 3 ** (q - 1), 2 * 3**q)[s]


@cache
def H(t, r):
    if r >= t:
        return 1 << t
    if r == 0:
        return 1
    return H(t - 1, r - 1) + H(t - 1, r)


@cache
def zrow(t, k):
    if t == k:
        return (1,) * (t + 1)
    m = t - k
    small, large = divmod(t, m)
    pol = [1]
    for size in [small] * (m - large) + [small + 1] * large:
        pol = (
            [pol[0]]
            + [pol[j] + size * pol[j - 1] for j in range(1, len(pol))]
            + [size * pol[-1]]
        )
    out = []
    total = 0
    for i in range(t + 1):
        if i < len(pol):
            total += pol[i]
        out.append(total)
    return tuple(out)


def Z(t, k, r):
    return zrow(t, k)[min(t, r)]


def large():
    stats = Counter()
    ties = defaultdict(list)
    with gzip.open("ties.tsv.gz", "wt") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["b", "k", "r", "minimum_a", "T_splits_t", "A2_splits_t", "value"])
        for b in range(2, 201):
            for k in range(1, min(8, b - 1) + 1):
                all_t = range(k, b)
                for r in range(101):
                    tvals = [g(b - t) * Z(t, k, r) for t in all_t]
                    tv = max(tvals)
                    if r == 0:
                        n = b - k
                        threshold = next(
                            (d for d in range(2, n + 1) if n % d == 0), None
                        )
                        if tv != n or threshold is None:
                            continue
                        w.writerow(
                            [b, k, r, threshold, k, str(k) if n % 2 == 0 else "-", tv]
                        )
                        ties[k, r].append(b)
                        stats[k, r] += 1
                        continue
                    a2 = [
                        ((b - t) // 2 * (H(t, r) + 1), t)
                        for t in all_t
                        if (b - t) % 2 == 0
                    ]
                    if not a2:
                        continue
                    av = max(x for x, _ in a2)
                    if av == tv:
                        tt = ",".join(str(t) for t, v in zip(all_t, tvals) if v == tv)
                        at = ",".join(str(t) for v, t in a2 if v == av)
                        w.writerow([b, k, r, 2, tt, at, tv])
                        ties[k, r].append(b)
                        stats[k, r] += 1

    # Group cells by their exact common b set, keeping explicit radius intervals.
    def ranges(seq):
        return [
            [v[0], v[-1]]
            for _, group in groupby(enumerate(seq), lambda z: z[1] - z[0])
            if (v := [x[1] for x in group])
        ]

    summary = {}
    for k in range(1, 9):
        inv = defaultdict(list)
        for r in range(101):
            if ties[k, r]:
                inv[tuple(ties[k, r])].append(r)
        summary[k] = [{"r": ranges(rs), "b": ranges(bs)} for bs, rs in inv.items()]
    with open("ties_summary.json", "w") as o:
        json.dump(summary, o, indent=1)
    print(
        "global tie counts",
        {k: sum(stats[k, r] for r in range(2, 101)) for k in range(1, 9)},
        flush=True,
    )


# In a canonical tree -1 is a leaf of weight w, 0 a missing cross pair,
# and a positive color is the common singleton-product / pair-coefficient.
def leaf(w):
    return (-1, w)


@cache
def node(c, children):
    flat = []
    for ch in children:
        flat.extend(ch[1] if ch[0] == c else (ch,))
    if len(flat) == 1:
        return flat[0]
    return c, tuple(sorted(flat))


@cache
def scaled(T, K):
    if K == 1:
        return T
    c, x = T
    if c == -1:
        return leaf(K * x)
    return node(c * K, tuple(scaled(ch, K) for ch in x))


def generate():
    states = {}
    for b in range(1, 9):
        for a in range(5):
            if b == 8 and a > 2:
                continue
            trees = {leaf(b)}
            if a:
                trees.update(states[a - 1, b])
            for K in range(2, b + 1):
                if a % K == 0 and b % K == 0:
                    trees.update(scaled(ch, K) for ch in states[a // K, b // K])
            for p in range(1, b):
                for c in range(a + 1):
                    for L in states[c, p]:
                        for R in states[a - c, b - p]:
                            trees.add(node(0, (L, R)))
            for l in range(1, a + 1):
                if a % l:
                    continue
                q = a // l
                for p in range(1, b):
                    rem = b - q * p
                    if rem <= 0 or rem % l:
                        continue
                    for L in states[l, p]:
                        for R in states[q, rem // l]:
                            trees.add(node(a, (scaled(L, q), scaled(R, l))))
            states[a, b] = trees
    return states


def flatten(T):
    c, v = T
    if c == -1:
        return [v], [1, v]
    weights = []
    coef = [1]
    for ch in v:
        ws, cs = flatten(ch)
        new = []
        for j, x in enumerate(cs):
            for i, y in enumerate(coef):
                if not i or not j:
                    new.append(x * y)
                elif not c or not x * y:
                    new.append(0)
                else:
                    assert (x * y) % c == 0
                    new.append(x * y // c)
        weights += ws
        coef = new
    return weights, coef


# Colored key for deduplicating masks under polynomial automorphisms.
def mark(T, s):
    c, v = T
    if c == -1:
        return (-1, v, s & 1), s >> 1
    out = []
    for ch in v:
        m, s = mark(ch, s)
        out.append(m)
    return (c, tuple(sorted(out))), s


@cache
def bench(b, r):
    return max(g(b - t) * H(t, r) for t in range(b))


@cache
def split(a, n, t, k, r):
    T = g(n) * Z(t, k, r)
    A = max(
        (n // D * (H(t, r) + D - 1) for D in range(2, a + 1) if n % D == 0), default=0
    )
    return max(T, A)


@cache
def glob(a, b, k, r):
    return max(split(a, b - t, t, k, r) for t in range(k, b))


def ar_model(s, W, S, U, D):
    return (
        len(S) == 1
        and all(W[u] == 1 for u in U)
        and node(D, (leaf(W[S[0]]), node(1, tuple(leaf(1) for _ in U)))) == s
    )


def ir_model(tree, W, S, U, P, n):
    if n < 3 or len(S) < 2 or any(W[u] != 1 for u in U):
        return False
    for x in S:
        if W[x] not in (2, 4) or P // 2 != g(n - 2):
            continue
        if (
            node(
                2,
                (
                    leaf(W[x]),
                    node(1, tuple(leaf(w) for j, w in enumerate(W) if j != x)),
                ),
            )
            == tree
        ):
            # If the tree has equivalent labels only one must be the exterior retained x.
            # Check the actual colored S later through the cross-pair test.
            yield x


def t_model(W, S, U, C, P, n, t, k):
    if P != g(n):
        return False
    allpossat = all(
        C[(1 << i) | (1 << j)] in (0, W[i] * W[j])
        for i in range(len(W))
        for j in range(i)
    )
    if not allpossat:
        return False
    if t == k:
        return all(W[u] == 1 and any(C[(1 << u) | (1 << s)] == 0 for s in S) for u in U)
    if any(not C[(1 << s) | (1 << u)] for s in S for u in U):
        return False
    remaining = set(U)
    parts = []
    while remaining:
        u = min(remaining)
        part = {v for v in remaining if v == u or C[(1 << u) | (1 << v)] == 0}
        if any(C[(1 << i) | (1 << j)] != 0 for i in part for j in part if i < j):
            return False
        if any(C[(1 << i) | (1 << j)] == 0 for i in part for j in remaining - part):
            return False
        if any(W[i] > 1 for i in part) and (len(part) != 1 or W[u] != 2):
            return False
        parts.append(sum(W[i] for i in part))
        remaining -= part
    m = t - k
    q, h = divmod(t, m)
    return sorted(parts) == [q] * (m - h) + [q + 1] * h


def subset(A):
    x = A
    while x:
        yield x
        x = (x - 1) & A
    yield 0


def masks(rs):
    return sum(1 << r for r in rs)


def enumerate_orbits():
    start = time.time()
    states = generate()
    stats = Counter()
    flags = Counter()
    actual = {}
    checks = Counter()
    with (
        gzip.open("polynomials.tsv.gz", "wt") as f1,
        gzip.open("equalities.tsv.gz", "wt") as f2,
    ):
        p = csv.writer(f1, delimiter="\t")
        eq = csv.writer(f2, delimiter="\t")
        p.writerow(
            ["id", "a", "b", "canonical_tree", "nonempty_coefficients_in_mask_order"]
        )
        eq.writerow(
            [
                "id",
                "S_bitmask",
                "n",
                "t",
                "distance",
                "k",
                "class",
                "branch_rmask",
                "split_rmask",
                "budget_rmask",
            ]
        )
        num = 0
        for (a, b), trees in states.items():
            if not a:
                continue
            print(
                "running", a, b, len(trees), round(time.time() - start, 2), flush=True
            )
            for tree in sorted(trees):
                num += 1
                W, C = flatten(tree)
                nn = len(W)
                allm = (1 << nn) - 1
                p.writerow(
                    [
                        num,
                        a,
                        b,
                        json.dumps(tree, separators=(",", ":")),
                        ",".join(map(str, C[1:])),
                    ]
                )
                stats["polynomials"] += 1
                weights = [0] * (allm + 1)
                prod = [1] * (allm + 1)
                good = [True] * (allm + 1)
                for s in range(1, allm + 1):
                    bit = s & -s
                    w = W[bit.bit_length() - 1]
                    weights[s] = weights[s ^ bit] + w
                    prod[s] = prod[s ^ bit] * w
                    good[s] = C[s] == prod[s] and all(
                        good[s ^ (1 << i)] for i in range(nn) if s >> i & 1
                    )
                unit = sum(1 << i for i, w in enumerate(W) if w == 1)
                seen = set()
                for s in range(1, allm + 1):
                    sm, _ = mark(tree, s)
                    if sm in seen:
                        continue
                    seen.add(sm)
                    stats["query_orbits"] += 1
                    U = [i for i in range(nn) if not s >> i & 1]
                    S = [i for i in range(nn) if s >> i & 1]
                    rem = allm ^ s
                    n = weights[s]
                    t = b - n
                    P = prod[s]
                    vals = [0] * 6
                    for e in subset(rem):
                        deg = e.bit_count()
                        if deg <= 5:
                            vals[deg] += C[s | e]
                    for j in range(1, 6):
                        vals[j] += vals[j - 1]
                    if not good[s]:
                        stats["infinite"] += 1
                        A = []
                        B = []
                        ir = any(
                            all(
                                C[(1 << x) | (1 << j)] * 2 == W[x] * W[j]
                                for j in range(nn)
                                if j != x
                            )
                            for x in ir_model(tree, W, S, U, P, n)
                        )
                        for r, v in enumerate(vals):
                            loc = g(n - 2) * H(t, r) if a >= 2 and n >= 3 else 0
                            globv = bench(b - 2, r) if a >= 2 and b >= 3 else 0
                            assert v <= loc and v <= globv
                            if a >= 2 and n >= 3 and r >= 2:
                                checks["I"] += 1
                                assert (v == loc) == ir, (a, b, tree, s, r, v, loc, ir)
                            if v == loc:
                                A.append(r)
                            if v == globv:
                                B.append(r)
                            if v == globv:
                                actual[a, b, 0, r] = True
                        if A or B:
                            eq.writerow(
                                [
                                    num,
                                    s,
                                    n,
                                    t,
                                    "inf",
                                    0,
                                    "I",
                                    masks(A),
                                    masks(A),
                                    masks(B),
                                ]
                            )
                            flags["Irows"] += 1
                        continue
                    d = len(U) - max(
                        e.bit_count() for e in subset(rem & unit) if good[s | e]
                    )
                    if not d:
                        continue
                    cross = {
                        W[i] // C[(1 << i) | (1 << j)]
                        for i in S
                        for j in U
                        if W[j] == 1 and 0 < C[(1 << i) | (1 << j)] < W[i]
                    }
                    assert len(cross) <= 1
                    D = next(iter(cross), None)
                    for k in range(1, min(d, 5) + 1):
                        A = []
                        B = []
                        G = []
                        label = "T" if D is None else "A" + str(D)
                        claim = (
                            t_model(W, S, U, C, P, n, t, k)
                            if D is None
                            else ar_model(tree, W, S, U, D)
                        )
                        for r, v in enumerate(vals):
                            bound = (
                                g(n) * Z(t, k, r)
                                if D is None
                                else n // D * (H(t, r) + D - 1)
                            )
                            full = split(a, n, t, k, r)
                            gv = glob(a, b, k, r)
                            assert v <= bound <= full <= gv
                            if r >= 2:
                                checks[label] += 1
                                assert (v == bound) == claim, (
                                    a,
                                    b,
                                    n,
                                    t,
                                    k,
                                    r,
                                    tree,
                                    s,
                                    label,
                                    v,
                                    bound,
                                    claim,
                                )
                                if D is None and v == bound:
                                    assert d == k
                            if v == bound:
                                A.append(r)
                            if v == full:
                                B.append(r)
                                actual[a, b, n, t, k, r] = True
                            if v == gv:
                                G.append(r)
                                actual[a, b, k, r] = True
                        if A or B or G:
                            eq.writerow(
                                [
                                    num,
                                    s,
                                    n,
                                    t,
                                    d,
                                    k,
                                    label,
                                    masks(A),
                                    masks(B),
                                    masks(G),
                                ]
                            )
                            flags[label + "rows"] += 1
    for a, b in states:
        if not a:
            continue
        for t in range(1, b):
            for k in range(1, min(5, t) + 1):
                for r in range(6):
                    assert actual[a, b, b - t, t, k, r] and actual[a, b, k, r]
        if b >= 2:
            for r in range(6):
                assert actual[a, b, 0, r]
    report = {
        "runtime_seconds": time.time() - start,
        "python": platform.python_version(),
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "stats": stats,
        "rows": flags,
        "iff_checks_r2_5": checks,
        "n_polynomials_per_ab": {
            f"{a},{b}": len(v) for (a, b), v in states.items() if a
        },
    }
    with open("enumeration.json", "w") as o:
        json.dump(report, o, indent=1)
    print(report, flush=True)


def parts(n, lo=1):
    if n == 0:
        yield ()
    for i in range(lo, n + 1):
        for p in parts(n - i, i):
            yield (i, *p)


@cache
def embeds(indices):
    return tuple(
        sum((x >> j & 1) << v for j, v in enumerate(indices))
        for x in range(1 << len(indices))
    )


@cache
def dense(a, W):
    m = len(W)
    z = 1 << m
    linear = bytes(
        a if j == 0 else W[j.bit_length() - 1] if j & (j - 1) == 0 else 0
        for j in range(z)
    )
    out = {linear}
    if not a or m == 1:
        return out
    out.update(bytes((a,)) + u[1:] for u in dense(a - 1, W))
    for K in range(2, a + 1):
        if a % K or any(w % K for w in W):
            continue
        out.update(
            bytes(x * K for x in u) for u in dense(a // K, tuple(w // K for w in W))
        )
    for mask in range(1, z - 1, 2):
        L = tuple(i for i in range(m) if mask >> i & 1)
        R = tuple(i for i in range(m) if not mask >> i & 1)
        X, Y = tuple(W[i] for i in L), tuple(W[i] for i in R)
        I, J = embeds(L), embeds(R)
        for c in range(a + 1):
            for A in dense(c, X):
                for B in dense(a - c, Y):
                    T = bytearray(z)
                    T[0] = a
                    for i, j in enumerate(I[1:], 1):
                        T[j] = A[i]
                    for i, j in enumerate(J[1:], 1):
                        T[j] = B[i]
                    out.add(bytes(T))
        for c in range(1, a + 1):
            if a % c:
                continue
            q = a // c
            if any(w % q for w in X) or any(w % c for w in Y):
                continue
            for A in dense(c, tuple(w // q for w in X)):
                for B in dense(q, tuple(w // c for w in Y)):
                    T = bytearray(z)
                    for i, j in enumerate(I):
                        for h, k in enumerate(J):
                            T[j | k] = A[i] * B[h]
                    out.add(bytes(T))
    return out


def check_small_and_low_radii():
    raw = defaultdict(set)
    get = lambda f: csv.DictReader(gzip.open(f, "rt"), delimiter="\t")
    polys = {}
    for row in get("polynomials.tsv.gz"):
        i, a, b = map(int, (row["id"], row["a"], row["b"]))
        C = (a, *map(int, row["nonempty_coefficients_in_mask_order"].split(",")))
        W = tuple(C[1 << j] for j in range(len(C).bit_length() - 1))
        polys[i] = (a, b, C, W)
        if b > 6:
            continue
        sorted_w = tuple(sorted(W))
        values = set()
        for perm in permutations(range(len(W))):
            if tuple(W[j] for j in perm) != sorted_w:
                continue
            values.add(bytes(C[j] for j in embeds(perm)))
        assert not values & raw[a, sorted_w]
        raw[a, sorted_w].update(values)
    tally = Counter()
    for a in range(1, 5):
        for b in range(1, 7):
            for W in parts(b):
                D = dense(a, W)
                assert D == raw[a, W], (a, W, len(D), len(raw[a, W]))
                tally[a, b] += len(D)
    ix = []
    for a in range(2, 5):
        for b in range(3, 9 if a == 2 else 8):
            for n in range(1, b):
                t = b - n
                p = next((d for d in range(2, a + 1) if n % d == 0), None)
                if not p:
                    continue
                for k in range(1, min(5, t) + 1):
                    rs = [
                        r
                        for r in range(2, 6)
                        if n // p * (H(t, r) + p - 1) == g(n) * Z(t, k, r)
                    ]
                    if rs:
                        ix.append((a, n, t, k, p, rs))
    # Complete reduced descriptions for r=0,1 on positive irreparable fixed splits.
    # Directly test each orbit through the original formulas, independently of equality TSV.
    audited = Counter()
    seen = defaultdict(set)
    for row in get("equalities.tsv.gz"):
        i, s, k = map(int, (row["id"], row["S_bitmask"], row["k"]))
        seen[i].add(s)
    # Test independent structural low-radius criteria on ALL masks (including nonwinners).
    for i, (a, b, C, W) in polys.items():
        nn = len(W)
        full = (1 << nn) - 1
        pro = [1] * (full + 1)
        for s in range(1, full + 1):
            pro[s] = pro[s ^ (s & -s)] * W[(s & -s).bit_length() - 1]
        for s in range(1, full + 1):
            S = [j for j in range(nn) if s >> j & 1]
            U = [j for j in range(nn) if not s >> j & 1]
            P = pro[s]
            n = sum(W[j] for j in S)
            t = b - n
            if C[s] != P:
                if a < 2 or n < 3:
                    continue
                lhs = C[s] + sum(C[s | (1 << u)] for u in U)
                incl = all(
                    all(C[(1 << u) | (1 << v)] for v in S)
                    and any(C[(1 << u) | (1 << v)] == W[u] * W[v] for v in S)
                    for u in U
                )
                assert (lhs == g(n - 2) * H(t, 1)) == (
                    C[s] * 2 == P and P == 2 * g(n - 2) and incl
                )
                assert (C[s] == g(n - 2)) == (2 * C[s] == P and P == 2 * g(n - 2))
                audited["I r01"] += 1
                continue
            if not U:
                continue

            def pair(j, h):
                return C[(1 << j) | (1 << h)]

            V = {j for j in U if W[j] == 1 and all(pair(j, h) == W[h] for h in S)}
            # clique number by hereditary equality with S, optimized by direct subset count.
            eligible = sum(1 << j for j in V)
            x = eligible
            largest = 0
            while x:
                if C[s | x] == pro[s | x]:
                    largest = max(largest, x.bit_count())
                x = (x - 1) & eligible
            d = len(U) - largest
            if not d:
                continue
            D = next(
                (
                    W[h] // pair(j, h)
                    for h in S
                    for j in U
                    if W[j] == 1 and 0 < pair(j, h) < W[h]
                ),
                None,
            )
            v = C[s] + sum(C[s | (1 << j)] for j in U)
            for k in range(1, min(d, 5) + 1):
                if D:
                    assert C[s] == n
                    cond = all(pair(S[0], j) * D == n * W[j] for j in U)
                    assert (v == n // D * (H(t, 1) + D - 1)) == cond
                else:
                    assert (C[s] == g(n)) == (P == g(n))
                    cond = P == g(n) and (
                        t == k or all(pair(j, h) == W[j] * W[h] for h in S for j in U)
                    )
                    assert (v == g(n) * Z(t, k, 1)) == cond
                audited["AT r01"] += 1
    result = {
        "labelled_vectors_by_a_b": {str(k): v for k, v in tally.items()},
        "labelled_vectors_total": sum(tally.values()),
        "small_fixed_split_ties_r2_5": ix,
        "low_radius_tests_all_masks": audited,
    }
    print(result)
    json.dump(result, open("audit.json", "w"), indent=1)


def A(c, **terms):
    return {frozenset(): c, **{frozenset([x]): w for x, w in terms.items()}}


def add(p, q):
    o = Counter(p)
    o.update(q)
    return dict(o)


def mul(p, q):
    o = Counter()
    for s, w in p.items():
        for t, h in q.items():
            assert s.isdisjoint(t)
            o[s | t] += w * h
    return dict(o)


def product(seq):
    p = A(1)
    for x in seq:
        p = mul(p, x)
    return p


def powerset(seq):
    for j in range(len(seq) + 1):
        for s in combinations(seq, j):
            yield frozenset(s)


def check(p, S, r):
    S = frozenset(S)
    O = set.union(set(), *(set(x) for x in p))
    U = O - set(S)
    w = {x: p[frozenset([x])] for x in O}
    t = sum(w[x] for x in U)
    n = sum(w[x] for x in S)
    score = sum(p.get(S | e, 0) for e in powerset(U) if len(e) <= r)
    d = min(
        (
            len(U) - len(v)
            for v in powerset(U)
            if all(w[x] == 1 for x in v)
            and all(p.get(f, 0) == prod(w[x] for x in f) for f in powerset(S | v) if f)
        ),
        default="inf",
    )
    return {
        "a": p[frozenset()],
        "n": n,
        "t": t,
        "r": r,
        "C": score,
        "distance": d,
        "singleton": w,
    }


def check_examples():
    inner = product([A(1, y=3)] + [A(1, **{"w" + str(j): 1}) for j in range(4)])
    cases = {
        "weight4_global": (mul(A(1, x=2), add(A(1), inner)), ["x", "y"], 2, 66, "inf"),
        "weight4_local": (
            mul(A(1, x=2), add(A(1), mul(A(1, y=2), A(1, w=1)))),
            ["x", "y"],
            2,
            8,
            "inf",
        ),
        "two_nonlinear_U_components": (
            add(A(0, s=1), add(mul(A(1, u=1), A(1, v=1)), mul(A(1, w=1), A(1, z=1)))),
            ["s"],
            2,
            1,
            4,
        ),
        "hiding_in_size3": (
            product([A(1, s=1), A(1, u=2, v=1), A(1, x=1, y=1)]),
            ["s"],
            2,
            12,
            2,
        ),
        "ar_r1_nonunit": (product([A(1, s=1), A(1, h=1), A(2, u=1)]), ["s"], 1, 5, 2),
        "ar_r1_incompatible_units": (mul(A(1, s=1), A(2, u=1, v=1)), ["s"], 1, 4, 2),
        "ar_t1": (mul(A(1, s=3), A(2, w=1)), ["s"], 2, 9, 1),
        "k7_turan": (
            product(
                [
                    A(1, s=2),
                    A(1, **{"v" + str(j): 1 for j in range(5)}),
                    A(1, **{"w" + str(j): 1 for j in range(4)}),
                ]
            ),
            ["s"],
            2,
            60,
            7,
        ),
        "k7_arith": (
            mul(
                A(1, s=2),
                add(A(1), product([A(1, **{"w" + str(j): 1}) for j in range(7)])),
            ),
            ["s"],
            2,
            60,
            7,
        ),
    }
    results = {}
    for tag, (p, S, r, v, d) in cases.items():
        row = check(p, S, r)
        assert (row["C"], row["distance"]) == (v, d), (tag, row)
        results[tag] = row

    # Min-constant test on every observed all-saturated polynomial.
    def kap(T):
        c, x = T
        if c < 0:
            return 0
        if c == 0:
            return sum(map(kap, x))
        if c == 1:
            return 1 if max(map(kap, x)) <= 1 else float("inf")
        return float("inf")

    present = {}
    count = 0
    for row in csv.DictReader(gzip.open("polynomials.tsv.gz", "rt"), delimiter="\t"):
        a, b = map(int, [row["a"], row["b"]])
        key = row["canonical_tree"]
        h = kap(json.loads(key))
        if h != float("inf"):
            assert h <= a
            present.setdefault((b, key, h), set()).add(a)
    for (b, key, h), vals in present.items():
        levels = range(1, 3 if b == 8 else 5)
        assert vals == {a for a in levels if a >= h}
        count += len(levels)
    results["kappa_grid_tests"] = count
    json.dump(results, open("examples.json", "w"), indent=1)
    print(results)


@cache
def M(b, r):
    return max(g(n) * H(b - n, r) for n in range(1, b + 1))


@cache
def partition_list(n, lo=1):
    if not n:
        return [()]
    return [(j, *p) for j in range(lo, n + 1) for p in partition_list(n - j, j)]


def check_divisors():
    # Search the first genuinely additional m=2 global witness, excluding m=1 aliases.
    for b in range(3, 25):
        wins = []
        for n in range(5, b + 1):
            t = b - n
            for rest in partition_list(n - 4):
                if not rest or math.prod(rest) * 2 != g(n - 2):
                    continue
                if t == 0 and len(rest) == 1 and rest[0] == 2:
                    continue
                for r in range(2, 6):
                    if 2 * math.prod(rest) * H(t, r) == M(b - 2, r):
                        wins.append((n, t, r, rest, M(b - 2, r)))
        if wins:
            first = (b, wins)
            break
    # Test all D explicitly at every b<=200 for radii 1-100, all k<=8 (a≥b covers ALL D).
    # Use suffix maxima at n up to b-k, so the cost is O(200^2*100*mean_tau).
    divisors = {n: [d for d in range(2, n + 1) if n % d == 0] for n in range(1, 201)}
    test_counter = Counter()
    for b in range(2, 201):
        for r in range(1, 101):
            two = all_d = 0
            for n in range(1, b):
                t = b - n
                hh = H(t, r)
                if n % 2 == 0:
                    two = max(two, n // 2 * (hh + 1))
                scores = [n // D * (hh + D - 1) for D in divisors[n]]
                if scores:
                    all_d = max(all_d, max(scores))
                if t <= 8:
                    assert all_d == two
                    test_counter["full_divisor_grid"] += 1
                if r >= 2:
                    for D, score in zip(divisors[n], scores):
                        if D > 2:
                            d = n // D
                            assert score < d * (H(b - 2 * d, r) + 1)
                            test_counter["strict_substitutions"] += 1
    # Check where the irreparable global envelope hides a T=A equality.
    cases = []
    for row in csv.DictReader(gzip.open("ties.tsv.gz", "rt"), delimiter="\t"):
        b, k, r, v = map(int, [row["b"], row["k"], row["r"], row["value"]])
        if r >= 2 and M(b - 2, r) >= v:
            cases.append((b, k, r, v, M(b - 2, r)))
    # Independent catalogue integrity and equality incidence counts
    eq = Counter()
    unique = Counter()
    summary = Counter()
    for row in csv.DictReader(gzip.open("equalities.tsv.gz", "rt"), delimiter="\t"):
        kind = "I" if row["class"] == "I" else "repair"
        for col in ("branch", "split", "budget"):
            mask = int(row[col + "_rmask"])
            for r in range(6):
                if mask >> r & 1:
                    eq[kind, col, r] += 1
        summary["row"] += 1
    out = {
        "first_genuine_m2_global_r2_5": first,
        "divisor_checks": test_counter,
        "full_layer_hides_or_ties_grid": cases,
        "equality_rows": summary["row"],
        "incidences": {str(k): v for k, v in eq.items()},
    }
    json.dump(out, open("extras.json", "w"), indent=1)
    print(out)


def records(f):
    return csv.DictReader(gzip.open(f, "rt"), delimiter="\t")


def unpack(t):
    c, x = t
    return (c, x) if c < 0 else (c, tuple(map(unpack, x)))


def colored(t, s):
    c, x = t
    if c < 0:
        return (-1, x, s & 1), s >> 1
    kids = []
    for ch in x:
        k, s = colored(ch, s)
        kids.append(k)
    return (c, tuple(sorted(kids))), s


@cache
def count(t):
    if t[0] < 0:
        return 1, 1
    counts = [count(ch) for ch in t[1]]
    return sum(m for m, v in counts), math.prod(v for m, v in counts) * math.prod(
        math.factorial(cnt) for cnt in Counter(t[1]).values()
    )


def count_labelled_orbits():
    totals = Counter()
    eq = Counter()
    trees = {}
    for p in records("polynomials.tsv.gz"):
        t = unpack(json.loads(p["canonical_tree"]))
        trees[int(p["id"])] = t
        m, v = count(t)
        mult = math.factorial(m) // v
        totals["labelled_polynomials"] += mult
        totals["labelled_nonempty_S_queries"] += mult * ((1 << m) - 1)
    for row in records("equalities.tsv.gz"):
        t = trees[int(row["id"])]
        col, _ = colored(t, int(row["S_bitmask"]))
        m, v = count(col)
        mult = math.factorial(m) // v
        for level in ("branch", "split", "budget"):
            mask = int(row[level + "_rmask"])
            kind = "I" if row["class"] == "I" else "repair"
            for r in range(6):
                if mask >> r & 1:
                    eq[kind, level, r] += mult
    out = {"totals": totals, "labelled_incidences": {str(k): v for k, v in eq.items()}}
    print(totals)
    json.dump(out, open("labelled_counts.json", "w"), indent=1)


def audit_suite():
    results = Path(__file__).resolve().parent / "results"
    with tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"]) as scratch:
        old = Path.cwd()
        os.chdir(scratch)
        try:
            enumerate_orbits()
            check_small_and_low_radii()
            large()
            check_divisors()
            check_examples()
            count_labelled_orbits()
            out = {
                name: json.loads(Path(name + ".json").read_text())
                for name in (
                    "enumeration",
                    "audit",
                    "ties_summary",
                    "extras",
                    "examples",
                    "labelled_counts",
                )
            }
            with gzip.open("ties.tsv.gz", "rt") as f:
                out["global_branch_ties"] = list(csv.DictReader(f, delimiter="\t"))
            out["iff_checks_r_ge_2"] = sum(
                out["enumeration"]["iff_checks_r2_5"].values()
            )
            assert (
                out["enumeration"]["stats"]["polynomials"],
                out["enumeration"]["stats"]["query_orbits"],
                out["iff_checks_r_ge_2"],
            ) == (7893, 247158, 1273908)
            ex = out["examples"]
            w = ex["weight4_global"]
            assert (w["n"] + w["t"], w["r"], w["distance"], w["C"], M(9, 2)) == (
                11,
                2,
                "inf",
                66,
                66,
            )
            assert ex["k7_turan"]["C"] == ex["k7_arith"]["C"] == glob(2, 11, 7, 2) == 60
            assert out["extras"]["full_layer_hides_or_ties_grid"] == [
                [11, 7, 2, 60, 66]
            ]
            out["discrepancies"] = 0
            for name in ("polynomials", "equalities"):
                dest = "exp5_equality_" + name + ".tsv.gz"
                shutil.copyfile(name + ".tsv.gz", results / dest)
            return out
        finally:
            os.chdir(old)


if __name__ == "__main__":
    print(json.dumps(audit_suite(), indent=2))
