"""Reconstruct E2, evaluate exact identifiability frontiers, and check weight boundaries.

python3 -B exp6_identifiability_and_weights.py all
Working files go into TMPDIR. Requires the frozen E1/E2 Python library and E2 full CSV.
"""

from concurrent.futures import ThreadPoolExecutor
import argparse, collections, csv, gzip, hashlib, itertools, json, math, os, random, socket, subprocess, sys, time
from collections import defaultdict, deque
from datetime import datetime, timezone
from fractions import Fraction
from functools import cache
from itertools import groupby, product
from math import comb, prod
from pathlib import Path
from trees import coefficients, generate, repair, response, exact_fields
from common import thresholds, H, g

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"


def reconstruct():
    """Recreate every E2 row, including masks, costs, and residual responses."""
    outpath = OUT / "exp6_reconstructed_queries.csv.gz"
    groups = queries = matched = 0
    seen = set()
    with (
        gzip.open(ROOT / "results/exp2_landscape_full.csv.gz", "rt") as fh,
        open("profiles.tsv", "w") as prof,
        gzip.open(outpath, "wt", newline="") as out,
    ):
        writer = csv.writer(out)
        writer.writerow("seed S b s u a C_0 C_1 C_2 C_3 C_4 C_6 Q d t".split())
        for seed, group in groupby(csv.DictReader(fh), lambda row: int(row["seed"])):
            rows = list(group)
            assert len(rows) == 24 and seed not in seen
            seen.add(seed)
            row = rows[0]
            n = int(row["n"])
            par = float(row["p_par"])
            padded = int(row["padded"])
            rng = random.Random(seed)
            tree = generate(n, par, 0.35 if padded else 0, rng)
            poly = coefficients(tree)
            beta = [poly[1 << i] for i in range(n)]
            a = poly[0]
            b = sum(beta)
            full = (1 << n) - 1
            saturated = [True] * (1 << n)
            weights = [1] * (1 << n)
            for mask in range(1, 1 << n):
                bit = mask & -mask
                weights[mask] = weights[mask ^ bit] * beta[bit.bit_length() - 1]
                saturated[mask] = poly.get(mask, 0) == weights[mask]
            for i in range(n):
                for mask in range(1 << n):
                    if mask & (1 << i):
                        saturated[mask] &= saturated[mask ^ (1 << i)]
            heavy = sum(1 << i for i, v in enumerate(beta) if v > 1)
            for j, sm in enumerate(rng.sample(range(1, 1 << n), 6)):
                s = sm.bit_count()
                u = n - s
                legal = (full ^ sm) & ~heavy
                d = -1
                sub = legal
                while True:
                    if saturated[sm | sub]:
                        dist = u - sub.bit_count()
                        d = dist if d < 0 else min(d, dist)
                    if not sub:
                        break
                    sub = (sub - 1) & legal
                q = [0] * (u + 1)
                for mask, val in poly.items():
                    if mask & sm == sm:
                        q[(mask ^ sm).bit_count()] += val
                t = sum(w for i, w in enumerate(beta) if not sm >> i & 1)
                S = {i for i in range(n) if sm >> i & 1}
                ux = repair(tree, S, [1] * n)
                wx = repair(tree, S, beta)
                assert ux == wx and d == (-1 if ux is None else len(ux))
                removed = None if ux is None else sum(1 << i for i in ux)
                wc = None if ux is None else sum(beta[i] for i in ux)
                for row, r in zip(rows[4 * j : 4 * j + 4], (2, 3, 4, 6), strict=True):
                    M, N, T = thresholds(r, b, a == 1)
                    after = None if ux is None else response(poly, sm, r, removed)
                    expected = dict(
                        p_par=par,
                        padded=padded,
                        n=n,
                        seed=seed,
                        S=sm,
                        r=r,
                        a=a,
                        b=b,
                        C=sum(q[: r + 1]),
                        M=M,
                        N=N,
                        T_tilde=T,
                        d=d,
                        unit_mask=removed,
                        budget_mask=removed,
                        unit_card=None if ux is None else d,
                        budget_card=None if ux is None else d,
                        unit_solution_budget=wc,
                        budget_opt_cost=wc,
                        unit_C_after=after,
                        budget_C_after=after,
                    )
                    assert {
                        k: "" if v is None else str(v) for k, v in expected.items()
                    } == row, (seed, sm, r)
                    matched += 1
                prof.write(" ".join(map(str, (a, b, s, u, d, *q))) + "\n")
                writer.writerow(
                    [
                        seed,
                        sm,
                        b,
                        s,
                        u,
                        a,
                        *[sum(q[: r + 1]) for r in (0, 1, 2, 3, 4, 6)],
                        json.dumps(q, separators=(",", ":")),
                        d,
                        t,
                    ]
                )
                queries += 1
            groups += 1
    assert (groups, queries, matched) == (18000, 108000, 432000)
    return dict(
        trees=groups, queries=queries, rows=matched, all_frozen_fields_matched=True
    )


def prepare():
    Path("prep_affinity.json").write_text(json.dumps(sorted(os.sched_getaffinity(0))))
    data = reconstruct()
    Path("reconstruction.json").write_text(json.dumps(data))
    print(data, flush=True)
    subprocess.run(
        ["g++", "-O3", "-std=c++20", ROOT / "exp6_frontiers.cpp", "-o", "frontiers"],
        check=True,
    )
    # All observations with the same group stay together. Each subprocess
    # sees the full group, as required for the active-query pruning rule.
    conditioned_shards("profiles.tsv", "classifications.tsv")


def conditioned_shards(source, destination, *limits):
    from contextlib import ExitStack
    import shutil
    count = max(1, int(os.getenv("BENCH_E6_SHARDS", "8")))
    with ExitStack() as files:
        inputs = [files.enter_context(open(f"{source}.{i}", "w")) for i in range(count)]
        with open(source) as stream:
            for line in stream:
                _, b, s, u, *_ = line.split()
                slot = (int(b) * 31 + int(s) * 7 + int(u)) % count
                inputs[slot].write(line)
    def run(i):
        call_binary(["conditioned", f"{source}.{i}", f"{destination}.{i}", *limits],
                    stderr=f"{destination}.{i}.log")
    with ThreadPoolExecutor(max_workers=count) as pool:
        list(pool.map(run, range(count)))
    with open(destination, "wb") as out:
        for i in range(count):
            with open(f"{destination}.{i}", "rb") as part:
                shutil.copyfileobj(part, out)


def scratch():
    assert __debug__
    assert all(
        os.environ.get(k) == "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")
    )
    root = Path(os.environ["TMPDIR"]) / "e6"
    root.mkdir(parents=True, exist_ok=True)
    os.chdir(root)
    OUT.mkdir(exist_ok=True)


@cache
def f(c):
    if c == 1:
        return 1
    return sum(factors(c))


@cache
def factors(x):
    a = []
    p = 2
    while p * p <= x:
        while x % p == 0:
            a.append(p)
            x //= p
        p += 1
    if x > 1:
        a.append(x)
    return a


@cache
def z(r, t, k):
    if t < k:
        return 0
    if t == k:
        return 1
    a, l = divmod(t, t - k)
    poly = [1] + [0] * r
    for h in range(t - k):
        for j in range(r, 0, -1):
            poly[j] += poly[j - 1] * (a + (h < l))
    return sum(poly)


@cache
def two(b, c, r, k):
    if c == 0:
        return 0
    t = b - f(c)
    iu = c * H(r, t - 2)
    if k == 0:
        return iu
    turb = c * z(r, t, k)
    ar = 0
    if b - c >= k and c >= 2:
        D = factors(c)[0]
        ar = c // D * (H(r, b - c) + D - 1)
    return max(iu, turb, ar)


@cache
def divs(c):
    return tuple(i for i in range(2, c + 1) if c % i == 0)


@cache
def f2(x):
    return f(x) + (x == 1 or len(factors(x)) == 1)


@cache
def exact3(b, c, c1, r, k):
    # k=0 encodes irreparability. Empty class uses -1.
    if c == 0:
        return 0
    m = c1 - c
    T = b - f(c)
    best = -1
    if m % c == 0:
        j = m // c
        if j <= T - 2:
            best = c * H(r, j)
        if k and T >= k and j <= T:
            p = min(j, T - k)
            if j == 0:
                best = max(best, c)
            elif p > 0:
                best = max(best, c * z(r, j, j - p))
    for A in divs(c):
        if m == 0 or (m * A) % c:
            continue
        j = m * A // c
        v = c + (c // A) * (H(r, j) - 1)
        if b >= A * f2(c // A) + j:
            best = max(best, v)
        if k and b - c >= max(k, j):
            best = max(best, v)
    return best


def join(l, r, product, pad=0):
    size = len(l) * len(r)
    p = [0] * size
    if product:
        for j, y in enumerate(r):
            for i, x in enumerate(l):
                p[len(l) * j + i] = x * y
    else:
        p[0] = l[0] + r[0]
        p[1 : len(l)] = l[1:]
        for i, x in enumerate(r[1:], 1):
            p[len(l) * i] = x
    p[0] += pad
    return tuple(p)


def budget(p):
    return sum(p[i] for i in range(1, len(p)) if not i & (i - 1))


@cache
def grid(n):
    if n == 1:
        return {(a, w) for a in range(3) for w in (1, 2, 3)}
    result = set()
    for k in range(1, n):
        for l, r in itertools.product(grid(k), grid(n - k)):
            for prod, pad in itertools.product((0, 1), (0, 1)):
                p = join(l, r, prod, pad)
                if p[0] <= 5 and budget(p) <= 14 and all(p[1 << i] for i in range(n)):
                    result.add(p)
    return result


@cache
def pool(c, s):
    if s == 1:
        return {c}
    return {i + h for i in range(1, c + 1) if c % i == 0 for h in pool(c // i, s - 1)}


def algebra(a, b, s, u, d, q, t):

    c = q[0]
    h = q[1] if u else 0
    j = q[2] if u >= 2 else 0
    assert s != 1 or d >= 0
    assert c or d < 0
    if d == 0:
        assert t == u and b - u in pool(c, s)
    if not c:
        return
    if s >= 2 and b - u < min(pool(2 * c, s)):
        assert d >= 0
    if t == u and d >= 0 and sum(q[:3]) == c * (1 + u + u * (u - 1) // 2):
        assert d == 0
    if a == 1:
        assert d >= 0
        if h == c * u and j == c * u * (u - 1) // 2:
            assert d == 0


def measure(p):
    n = (len(p) - 1).bit_length()
    full = len(p) - 1
    beta = [p[1 << i] for i in range(n)]
    weights = [1] * len(p)
    rigid = [False] * len(p)
    rigid[0] = True
    for mask in range(1, len(p)):
        bit = mask & -mask
        weights[mask] = weights[mask ^ bit] * beta[bit.bit_length() - 1]
        # Verify the coefficient identity on every nonconstant submonomial.
        sub = mask
        while sub:
            if p[sub] != weights[sub]:
                break
            sub = (sub - 1) & mask
        rigid[mask] = not sub
    for sm in range(1, len(p)):
        s = sm.bit_count()
        u = n - s
        q = [0] * (u + 1)
        best = -1
        for keep in range(len(p)):
            if keep & sm != sm:
                continue
            v = keep ^ sm
            q[v.bit_count()] += p[keep]
            if rigid[keep] and all(beta[i] == 1 for i in range(n) if v >> i & 1):
                d = u - v.bit_count()
                best = d if best < 0 else min(d, best)
        algebra(
            p[0],
            sum(beta),
            s,
            u,
            best,
            q,
            sum(beta[i] for i in range(n) if not (sm >> i & 1)),
        )
        yield (p[0], sum(beta), s, u, best, *q)


def independent_polynomials():
    obs = collections.Counter()
    ps = collections.Counter()
    for n in (3, 4):
        for p in grid(n):
            if not p[0]:
                continue
            ps[n] += 1
            obs.update(measure(p))
    with open("oracle.tsv", "w") as f, open("oracle_mult.tsv", "w") as m:
        for row, count in sorted(obs.items()):
            f.write(" ".join(map(str, row)) + "\n")
            m.write(str(count) + "\n")
    return dict(
        unique_polynomials=ps, queries=obs.total(), unique_signatures_distance=len(obs)
    )


@cache
def allp(n):
    # Unrestricted positive singleton weights, integer constants and integral scalar gates.
    out = {}

    def register(p):
        # Preserve exact higher coefficients; allow all constant padding.
        b = budget(p)
        if not b or b > 6:
            return
        for k in range(1, 6 // b + 1):
            q = tuple(k * x for x in p[1:])
            a = k * p[0]
            if q not in out or out[q] > a:
                out[q] = a

    if n == 1:
        register((0, 1))
        return out
    for nl in range(1, n):
        for (l, ml), (r, mr) in itertools.product(
            allp(nl).items(), allp(n - nl).items()
        ):
            register(join((ml, *l), (mr, *r), 0))
            for al in range(max(1, ml), 7):
                for ar in range(max(1, mr), 7):
                    if ar * budget((0, *l)) + al * budget((0, *r)) <= 6:
                        register(join((al, *l), (ar, *r), 1))
    return out


def check_twins():
    checked = []

    def addc(p, h):
        return (p[0] + h, *p[1:])

    for u in range(5):
        D = (1,)
        for _ in range(u):
            D = join(D, (1, 1), 1)
        rigid = addc(join(join((1, 1), (1, 6), 1), D, 1), 1)
        bad = join((1, 2), addc(join((1, 3), D, 1), 1), 1)
        # Enumeration order visits sm=3 at index two.
        x = list(measure(rigid))[2]
        y = list(measure(bad))[2]
        assert x[:4] == y[:4] and x[5:] == y[5:] and x[4] == 0 and y[4] < 0
        checked.append(
            dict(
                kind="rigid_vs_infinite",
                u=u,
                a=x[0],
                b=x[1],
                s=x[2],
                Q=list(x[5:]),
                distances=[x[4], y[4]],
            )
        )
    D = (1,)
    for _ in range(3):
        D = join(D, (1, 1), 1)
    x = list(measure(addc(join(join((1, 1), (1, 8), 1), D, 1), 1)))[2]
    y = list(measure(join(addc(join((1, 2), (1, 4), 1), 1), D, 1)))[2]
    assert x[:4] == y[:4] and x[5:] == y[5:] and x[4] == 0 and y[4] == 3
    checked.append(
        dict(
            kind="rigid_vs_finite",
            u=3,
            a=x[0],
            b=x[1],
            s=x[2],
            Q=list(x[5:]),
            distances=[x[4], y[4]],
        )
    )
    return checked


def complete_oracle():
    truth = {}
    for n in (1, 2, 3):
        for q, amin in allp(n).items():
            a = max(1, amin)
            for _, b, s, u, d, *h in measure((a, *q)):
                w = -1 if d < 0 else u - d
                key = b, s, u, w, *h
                truth[key] = min(truth.get(key, a), a)
    actual = {}
    for line in open("small_catalog.tsv"):
        b, s, u, w, a, *h = map(int, line.split())
        actual[b, s, u, w, *h] = a
    assert truth == actual, (
        set(truth.items()) - set(actual.items()),
        set(actual.items()) - set(truth.items()),
    )
    return {
        "full_polynomials_mod_constant": {n: len(allp(n)) for n in (1, 2, 3)},
        "catalog_entries_equal": len(truth),
        "budget_max": 6,
        "label_max": 3,
        "s_min": 1,
        "extra": 0,
        "missing": 0,
        "profile_twin_examples": check_twins(),
    }


def slice_product(v, w):
    out = [0] * (len(v) + len(w) - 1)
    for i, x in enumerate(v):
        for j, y in enumerate(w):
            out[i + j] += x * y
    return out


def slice_sum(v, w):
    return [
        (v[i] if i < len(v) else 0) + (w[i] if i < len(w) else 0)
        for i in range(max(len(v), len(w)))
    ]


def explicit_twins():
    with (
        open("legacy_twins.tsv", "w") as out,
        open("profiles.tsv") as profiles,
        gzip.open(ROOT / "results/exp2_landscape_full.csv.gz", "rt") as raw,
    ):
        for seed, rows in groupby(csv.DictReader(raw), lambda row: int(row["seed"])):
            row = next(rows)
            n = int(row["n"])
            rng = random.Random(seed)
            tree = generate(
                n, float(row["p_par"]), 0.35 if int(row["padded"]) else 0, rng
            )
            aa, lo, hi, _, _ = exact_fields(tree)
            tags, L, R = tree.tag, tree.left, tree.right
            pol = []
            for op, li, ri in zip(tags, L, R):
                pol.append(
                    [0, 1]
                    if op == 0
                    else [li]
                    if op == 1
                    else slice_sum(pol[li], pol[ri])
                    if op == 2
                    else slice_product(pol[li], pol[ri])
                )
            for sm in rng.sample(range(1, 1 << n), 6):
                a, b, s, u, d, *q = map(int, next(profiles).split())
                c = q[0]
                m = q[1] if u else 0
                A = 1
                G = [1]
                if c:
                    todo = [len(tags) - 1]
                    while todo:
                        i = todo.pop()
                        if tags[i] < 2:
                            continue
                        for j in (L[i], R[i]):
                            if hi[j] <= lo[j]:
                                continue
                            submask = ((1 << hi[j]) - 1) ^ ((1 << lo[j]) - 1)
                            if sm & submask:
                                todo.append(j)
                            elif tags[i] == 3:
                                A *= aa[j]
                                G = slice_product(G, pol[j])
                    assert c % A == 0 and m * A % c == 0, (seed, sm, c, m, A)
                    assert [x * A for x in q] == [
                        c * (G[h] if h < len(G) else 0) for h in range(u + 1)
                    ]
                    j = m * A // c
                    Bmin = (
                        (f(c) + 2 + j)
                        if A == 1
                        else A
                        * (f(c // A) + int(c // A == 1 or len(factors(c // A)) == 1))
                        + j
                    )
                    twin = b >= Bmin
                else:
                    twin = True
                out.write(f"{int(twin)} {A}\n")


@cache
def F2(x):
    return f(x) + (x == 1 or len(factors(x)) == 1)


@cache
def divisors(c):
    return tuple(i for i in range(1, c + 1) if c % i == 0)


@cache
def nonlin(r, l):
    return sum(math.comb(l, i) for i in range(2, min(l, r) + 1))


def candidates(b, r, dim, cc, m, cr):
    for c in (cc,) if dim >= 2 else range(1, cr + 1):
        if c > cr or f(c) + 2 > b:
            continue
        for A in divisors(c):
            k = c // A
            if (cr - c) % k or (m >= 0 and m % k):
                continue
            cap = b - (f(c) + 2 if A == 1 else A * F2(k))
            if cap < 0:
                continue
            # A>1 can also be absorbed by the retained split if the slice is constant.
            V = A + (cr - c) // k
            for L in (m // k,) if m >= 0 else range(0, min(cap, V - A) + 1):
                H = V - A - L
                if 0 <= L <= cap and 0 <= H <= nonlin(r, L):
                    yield (r, A, L, H)


@cache
def easy(r, L, H):
    if H == 0:
        return True

    # Product of affine linear factors, with optional isolated linear padding.
    def rec(rem, lo, poly):
        cur = sum(poly[2:])
        if cur == H:
            return True
        if cur > H:
            return False
        for w in range(lo, rem + 1):
            q = poly.copy()
            for h in range(r, 0, -1):
                q[h] += w * poly[h - 1]
            if sum(q[2:]) > H:
                break
            if rec(rem - w, w, q):
                return True
        return False

    return rec(L, 1, [1] + [0] * r)


def filters():
    counts = collections.Counter()
    hard = []
    for l in open("legacy_open.tsv"):
        b, i, r, dim, cc, m, cr, mul = map(int, l.split())
        assert i == 2
        options = sorted(
            set(candidates(b, r, dim, cc, m, cr)), key=lambda z: (z[2], z[1])
        )
        # H is relative to a realizable pure block constant one; root may be padded to A.
        if not options:
            out = 1
        elif any(easy(r, L, H) for r, A, L, H in options):
            out = 0
        else:
            out = -1
            hard.append((b, r, dim, cc, m, cr, options))
        counts[out] += 1
        print(b, i, r, dim, cc, m, cr, out)
    print(json.dumps(counts), file=sys.stderr)
    with open("legacy_hard.tsv", "w") as f:
        for b, r, dim, c, m, cr, op in hard:
            f.write(
                " ".join(
                    map(
                        str, (b, r, dim, c, m, cr, len(op), *(j for t in op for j in t))
                    )
                )
                + "\n"
            )


rs = (2, 3, 4, 6)


def catalog(path):
    result = {}
    for l in open(path):
        b, s, u, a, *rest = map(int, l.split())
        q = tuple(rest[: u + 1])
        r, *v = rest[u + 1 :]
        result[b, s, u, a, q, r] = v
    return result


def oldkey(r, c, m, cr, dim):
    return (r, dim, c if dim >= 2 else -1, m if dim >= 3 else -1, cr)


def put_min(vals, key, i, b):
    v = vals.setdefault(key, [10**10] * 3)
    v[i] = min(v[i], b)


def evaldata(oracle=False, initial=False):
    resolved = {}
    if not initial and not oracle:
        for name in ("legacy_filter.tsv", "legacy_hard_exact.tsv"):
            if Path(name).exists():
                for line in open(name):
                    *key, value = map(int, line.split())
                    resolved[tuple(key)] = value
    datafile = "oracle.tsv" if oracle else "profiles.tsv"
    xcat = catalog("oracle_classes.tsv" if oracle else "classifications.tsv")
    records = []
    if not oracle:
        tr = iter(
            csv.DictReader(gzip.open(OUT / "exp6_reconstructed_queries.csv.gz", "rt"))
        )
    twinfile = iter(open("legacy_twins.tsv")) if not oracle else None
    multfile = iter(open("oracle_mult.tsv")) if oracle else None
    # Explicit lower-budget alternatives remain feasible after appending inactive labels.
    minbad = {}
    proofs = collections.Counter()
    for l in open(datafile):
        a, b, s, u, d, *v = map(int, l.split())
        q = tuple(v)
        c = q[0]
        m = q[1] if u else 0
        twin = bool(int(next(twinfile).split()[0])) if twinfile else False
        freq = int(next(multfile)) if multfile else 1
        records.append((b, s, u, a, q, d, freq))
        if not oracle:
            row = next(tr)
            assert tuple(json.loads(row["Q"])) == q and int(row["d"]) == d
            t = int(row["t"])
            algebra(a, b, s, u, d, q, t)
        if not oracle:
            for r in rs:
                cr = sum(q[: r + 1])
                for dim in (1, 2, 3):
                    key = oldkey(r, c, m, cr, dim)
                    for i, p in enumerate((d == 0, 0 <= d <= 1, d >= 0)):
                        if not p or twin:
                            put_min(minbad, key, i, b)
            if twin:
                proofs["explicit_full_twin_queries"] += 1
    cut = 0
    if not oracle and Path("legacy_min.tsv").exists():
        for l in open("legacy_min.tsv"):
            *k, i, b = map(int, l.split())
            put_min(minbad, tuple(k), i, b)
        cut = max(
            (
                int(l.split()[0])
                for l in open("legacy.log")
                if len(l.split()) == 2 and l.split()[0].isdigit()
            ),
            default=0,
        )
    elif not oracle:
        print("Warning legacy min not ready")
    totals = collections.defaultdict(lambda: [[0, 0] for i in range(3)])
    pos = [0] * 3
    unresolved = collections.Counter()
    byr = collections.defaultdict(lambda: [0] * 3)
    extra = collections.Counter()
    union_tp = collections.defaultdict(lambda: [0, 0, 0])
    for b, s, u, a, q, d, freq in records:
        per_record = {}
        c = q[0]
        m = q[1] if u else 0
        truth = (d == 0, 0 <= d <= 1, d >= 0)
        for i in range(3):
            pos[i] += 4 * freq * truth[i]
        if d == 0:
            extra["rigid_query"] += freq
        if s == 1:
            extra["singleton"] += freq
            assert d >= 0
        for r in rs:
            cr = sum(q[: r + 1])
            v = xcat.get((b, s, u, a, q, r))
            v2 = xcat.get((b, s, u, a, q, 2))
            if v is None:
                assert d >= 2 and s == 1 or d < 0
                v = v2 = [4 if s == 1 else 0] * 11

            def add(name, mask):
                if not isinstance(mask, int):
                    mask = sum((1 << i) * bool(p) for i, p in enumerate(mask))
                per_record[name] = per_record.get(name, 0) | mask
                ent = totals[name]
                for i in range(3):
                    if mask >> i & 1:
                        ent[i][0 if truth[i] else 1] += freq
                        if not truth[i]:
                            raise AssertionError((name, i, (b, s, u, a, q, d, r)))
                        byr[name, r][i] += freq

            for dim in (1, 2, 3):
                add("card%d_upper" % dim, v[3 * (dim - 1)])
                add("card%d_exact" % dim, v[3 * (dim - 1) + 1])
                add("card%d_exact_a" % dim, v[3 * (dim - 1) + 2])
            add("mom2", v2[7])
            add("mom2_a", v2[8])
            add("full", v[9])
            add("full_a", v[10])
            if d == 0 and r == 2 and not (v[9] & 1):
                extra["ambiguous_rigid"] += freq
            if d == 0 and r == 2 and not (v[10] & 1):
                extra["ambiguous_rigid_a"] += freq
            if oracle:
                continue
            M, N, T = thresholds(r, b, a == 1)
            baseline = [
                (22 * cr > 21 * M, 11 * cr > 10 * M, 2 * cr > M),
                (cr > N, cr > T, cr > thresholds(r, b - 2, False)[0]),
                tuple(cr > two(b, c, r, k) for k in (1, 2, 0)),
                tuple(cr > exact3(b, c, c + m, r, k) for k in (1, 2, 0)),
            ]
            for nm, mask in zip(
                ("uniform", "parameter", "legacy2_upper", "legacy3_upper"), baseline
            ):
                add(nm, mask)
            for dim in (1, 2, 3):
                k = oldkey(r, c, m, cr, dim)
                lower = minbad.get(k, (10**10,) * 3)
                upper = baseline[dim]
                cert = []
                for i in range(3):
                    if lower[i] <= b:
                        assert not upper[i]
                        cert.append(False)
                    elif upper[i] or b <= cut:
                        cert.append(True)
                    elif resolved.get((b, i, *k), -1) >= 0:
                        cert.append(bool(resolved[b, i, *k]))
                    else:
                        unresolved[(b, i, *k)] += freq
                        cert.append(False)
                add("legacy%d_exact" % dim, cert)
        for name, mask in per_record.items():
            for i in range(3):
                if mask >> i & 1:
                    union_tp[name][i] += freq
    result = {
        "positive": pos,
        "scores": dict(totals),
        "by_radius": {name: {r: byr[name, r] for r in rs} for name in totals},
        "per_query_any_radius": dict(union_tp),
        "extra": extra,
        "proofs": proofs,
        "unresolved_count": sum(unresolved.values()),
        "unresolved_unique": len(unresolved),
        "legacy_budget_cutoff": cut,
    }
    if not oracle:
        with open("legacy_open.tsv" if initial else "unresolved.tsv", "w") as out:
            for k, n in sorted(unresolved.items()):
                out.write(" ".join(map(str, (*k, n))) + "\n")
    return result


def small_legacy_decisions():
    D = {}
    for l in open("legacy_oracle_min.tsv"):
        *key, i, b = map(int, l.split())
        D[*key, i] = b
    tp = [0] * 3
    fp = [0] * 3
    tests = 0
    for line, n in zip(open("oracle.tsv"), open("oracle_mult.tsv"), strict=True):
        a, b, s, u, d, *q = map(int, line.split())
        c = q[0]
        m = q[1] if u else 0
        f = int(n)
        for r in (2, 3, 4, 6):
            for dim in (1, 2, 3):
                for i, truth in enumerate((d == 0, 0 <= d <= 1, d >= 0)):
                    cert = c and b < D.get(
                        (*oldkey(r, c, m, sum(q[: r + 1]), dim), i), 10**10
                    )
                    if cert:
                        (tp if truth else fp)[i] += f
                    tests += f
    assert not any(fp)
    return dict(
        target_decisions=tests,
        false_positives=fp,
        true_positives_aggregated_across_projection_levels=tp,
    )


from fractions import Fraction as F


def edge(w=1, label=0):
    return ("e", F(w), label)


def ser(a, b):
    return ("s", a, b)


def par(a, b):
    return ("p", a, b)


def product_chain(items):
    a = items[0]
    for b in items[1:]:
        a = ser(a, b)
    return a


def counter(n):
    a = edge()
    for bit in bin(n)[3:]:
        a = ser(a, par(edge(), edge()))
        if bit == "1":
            a = par(a, edge())
    return a


def build(Q, n, h, candidate):
    q = F(1, Q)
    if candidate:
        parts = [
            par(edge(q), ser(edge(1, 1 << i), counter(Q ** (n - 1)))) for i in range(n)
        ]
        extra = edge(1 - q)
        for _ in range(n - 1):
            extra = par(edge(1 - q), ser(edge(q), extra))
        return par(extra, product_chain(parts))
    g = product_chain(
        [par(edge(), ser(edge(1, 1 << i), counter(Q**h))) for i in range(n)]
    )
    for _ in range(h):
        g = par(edge(1 - q), ser(edge(q), g))
    return g


def physical_verify(T, Q, n, h, candidate):
    es = []
    nodes = [2]
    constants = []

    def fresh():
        j = nodes[0]
        nodes[0] += 1
        return j

    def walk(a, x, y):
        typ, l, r = a
        if typ == "e":
            mid = fresh()
            es.extend([(x, mid, l, r), (mid, y, F(1), 0)])
            val = l if not r else 0
        elif typ == "s":
            mid = fresh()
            val = walk(l, x, mid) * walk(r, mid, y)
        else:
            val = walk(l, x, y) + walk(r, x, y)
        if val:
            constants.append(val)
        return val

    assert walk(T, 0, 1) == 1
    assert len(set((x, y) for x, y, _, _ in es)) == len(es)
    assert sorted(lab for x, y, w, lab in es if lab) == [1 << i for i in range(n)]
    assert all(0 < w <= 1 and (w * Q).denominator == 1 for x, y, w, l in es)
    inn = [0] * nodes[0]
    out = defaultdict(list)
    for x, y, w, lab in es:
        inn[y] += 1
        out[x].append((y, w, lab))
    queue = deque(i for i, t in enumerate(inn) if not t)
    dp = defaultdict(lambda: defaultdict(F))
    dp[0][0] = F(1)
    seen = 0
    while queue:
        x = queue.popleft()
        seen += 1
        for y, w, label in out[x]:
            for mask, v in dp[x].items():
                dp[y][mask | label] += v * w
            inn[y] -= 1
            if not inn[y]:
                queue.append(y)
    assert seen == nodes[0]
    for mask in range(1 << n):
        val = 1 if not mask else Q ** ((n if candidate else h) * (mask.bit_count() - 1))
        assert dp[1][mask] == val
    assert min(constants) == (F(1, Q**n) if candidate else F(1, Q))
    return nodes[0], len(es), dp[1], min(constants)


def poly_add(f, g):
    h = dict(f)
    for x, v in g.items():
        h[x] = h.get(x, 0) + v
    return {k: v for k, v in h.items() if v}


def poly_mul(f, g):
    return {u | v: x * y for u, x in f.items() for v, y in g.items() if x * y}


def marg(p, m):
    return sum(v for k, v in p.items() if k & m == m)


def stochastic_checks(rows):
    rng = random.Random(20261201)
    bound = 0
    zero = 0
    one = 0
    plus = 0
    for i in range(250):
        n = rng.randint(2, 7)
        nodes = [("v", 1 << j, Fraction(rng.randint(1, 5), 6)) for j in range(n)]
        while len(nodes) > 1:
            rng.shuffle(nodes)
            f, g = nodes.pop(), nodes.pop()
            nodes.append((rng.choice(("s", "p")), f, g, Fraction(rng.randint(1, 5), 6)))

        def calc(node, S):
            if node[0] == "v":
                _, v, z = node
                return {0: 1 - z, v: z}, v, Fraction(1)
            op, f, g, alpha = node
            p, u, x = calc(f, S)
            q, v, y = calc(g, S)
            if op == "s":
                return poly_mul(p, q), u | v, x * y
            counts = ((S & u).bit_count(), (S & v).bit_count())
            poly = poly_add(poly_mul({0: alpha}, p), poly_mul({0: 1 - alpha}, q))
            if all(counts):
                rat = Fraction(0)
            elif counts[0]:
                rat = x * alpha ** (1 - counts[0])
            elif counts[1]:
                rat = y * (1 - alpha) ** (1 - counts[1])
            else:
                rat = Fraction(1)
            return poly, u | v, rat

        before = (zero, one, plus)
        for sm in range(1, 1 << n):
            p, _, res = calc(nodes[0], sm)
            assert sum(p.values()) == 1
            measured = marg(p, sm) / prod(
                marg(p, 1 << j) for j in range(n) if sm >> j & 1
            )
            assert res == measured and (not res or res >= 1)
            zero += res == 0
            one += res == 1
            plus += res > 1
            bound += 1
        rows.append(
            dict(
                row_type="stochastic",
                tree_index=i,
                labels=n,
                sets=(1 << n) - 1,
                J_zero=zero - before[0],
                J_one=one - before[1],
                J_above_one=plus - before[2],
                discrepancies=0,
            )
        )
    assert (bound, zero, one, plus) == (9662, 6067, 2905, 690)
    return dict(
        seed=20261201,
        trees=250,
        sets=bound,
        J_zero=zero,
        J_equal_one=one,
        J_above_one=plus,
        positive_below_one=0,
        recursion_discrepancies=0,
    )


def weight_boundaries():
    rows = []
    mass_checks = 0
    for Q, n in product((2, 3, 5), (2, 3, 4)):
        for h, candidate in [(None, True), *[(j, False) for j in (1, 2, 4, 8)]]:
            vertices, edges, coef, minimum = physical_verify(
                build(Q, n, h, candidate), Q, n, h, candidate
            )
            c1 = sum(
                val
                for mask, val in coef.items()
                if mask & 1 and (mask ^ 1).bit_count() <= 1
            )
            b = sum(coef[1 << i] for i in range(n))
            assert b == n
            if not candidate:
                for s in range(1, n + 1):
                    sm = (1 << s) - 1
                    for r in range(n + 1):
                        actual = sum(
                            val
                            for mask, val in coef.items()
                            if mask & sm == sm and (mask ^ sm).bit_count() <= r
                        )
                        assert actual == sum(
                            comb(n - s, i) * Q ** (h * (s + i - 1))
                            for i in range(min(n - s, r) + 1)
                        )
                        mass_checks += 1
            rows.append(
                dict(
                    row_type="physical",
                    family="candidate" if candidate else "iterated",
                    Q=Q,
                    l=n,
                    h=h,
                    vertices=vertices,
                    edges=edges,
                    a=str(coef[0]),
                    b=str(b),
                    c_full=str(coef[(1 << n) - 1]),
                    C_1=str(c1),
                    minimum_positive_local_constant=str(minimum),
                )
            )
    physical = rows.copy()
    anchor = next(row for row in rows if row["Q"] == row["l"] == 2 and row["h"] == 8)
    assert (
        anchor["vertices"],
        anchor["edges"],
        anchor["b"],
        anchor["c_full"],
        anchor["C_1"],
    ) == (83, 108, "2", "256", "257")
    assert len(physical) == 45 and mass_checks == 456
    stochastic = stochastic_checks(rows)
    delta_cases = []
    for delta in (Fraction(1, 10), Fraction(1, 2), Fraction(1)):
        polynomial = poly_mul({0: 1, 1: 1}, {0: 1 + delta, 2: 1})
        ratio = polynomial[1] * polynomial[2] / polynomial[3]
        assert ratio == 1 + delta
        row = dict(row_type="delta_gap", delta=str(delta), pair_defect_ratio=str(ratio))
        rows.append(row)
        delta_cases.append(row)
    real = []
    p = Fraction(27, 10)
    for h in (10, 100, 500, 2000):
        b = int(h * p + 2)
        # All h marked labels occur. The two optional labels are mutually exclusive.
        cr = 3 * p**h
        for r in rs:
            M = max(g(b - t) * H(r, t) for t in range(b))
            ratio = cr / M
            row = dict(
                row_type="real_p",
                p=str(p),
                h=h,
                b=b,
                r=r,
                d=1,
                C_exact=str(cr),
                M=M,
                response_over_M=float(ratio),
            )
            rows.append(row)
            real.append({k: v for k, v in row.items() if k not in ("C_exact", "M")})
    epsilon = []
    for denom in (10, 1000, 1000000):
        e = Fraction(1, denom)
        poly = poly_mul({0: 1, 1: 2 - e}, {0: 1, 2: 1 + e})
        mass = poly[1] + poly[3]
        assert poly[1] + poly[2] == 3 and mass == 4 - e * e and poly[2] != 1
        row = dict(
            row_type="real_epsilon",
            epsilon=str(e),
            b=3,
            d=1,
            response=str(mass),
            response_over_optimum=str(mass / 4),
        )
        rows.append(row)
        epsilon.append(row)
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / "exp6_rational_stochastic.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)
    return dict(
        physical_graphs=len(physical),
        iterated=36,
        original_candidate=9,
        iterated_radius_checks=mass_checks,
        physical_anchor=anchor,
        physical_discrepancies=0,
        stochastic=stochastic,
        delta_pair_sharpness=delta_cases,
        real_budget_ratios=real,
        continuous_epsilon=epsilon,
        data="results/exp6_rational_stochastic.csv",
    )


LEVELS = [
    ("uniform", "Uniform ratios (21/22, 10/11, 1/2)", "uniform", "legacy1_exact"),
    ("parameter", "Parameter-specific thresholds", "parameter", "legacy1_exact"),
    ("legacy_2", "(b,C0,Cr)", "legacy2_upper", "legacy2_exact"),
    ("legacy_3", "(b,C0,C1,Cr)", "legacy3_upper", "legacy3_exact"),
    ("I", "(b,s,u,Cr)", "card1_upper", "card1_exact"),
    ("II", "(b,s,u,C0,Cr)", "card2_upper", "card2_exact"),
    ("III", "(b,s,u,C0,C1,Cr)", "card3_upper", "card3_exact"),
    ("second_order", "(b,s,u,C0,C1,C2)", "mom2", "mom2"),
    ("IV", "(b,s,u,Q)", "full", "full"),
    ("second_order_a", "(b,s,u,C0,C1,C2,a)", "mom2_a", "mom2_a"),
    ("IV_a", "(b,s,u,Q,a)", "full_a", "full_a"),
]
TARGETS = ("d=0", "d<=1", "d<inf")


def ladder_rows(result):
    assert not result["unresolved_count"]
    rows = []
    for key, description, rule, ceiling in LEVELS:
        for i, target in enumerate(TARGETS):
            for scope in ("all_radius_rows", *rs, "per_query_any_radius"):
                if scope == "all_radius_rows":
                    tp, fp = result["scores"][rule][i]
                    ct, cf = result["scores"][ceiling][i]
                    positive = result["positive"][i]
                    n = 432000
                else:
                    positive = result["positive"][i] // 4
                    n = 108000
                    if scope == "per_query_any_radius":
                        data = result["per_query_any_radius"]
                        tp = data[rule][i]
                        ct = data[ceiling][i]
                    else:
                        data = result["by_radius"]
                        tp = data[rule][scope][i]
                        ct = data[ceiling][scope][i]
                    fp = cf = (
                        0  # Every prediction is checked against its case label before aggregation.
                    )
                assert fp == cf == 0 and tp <= ct <= positive
                rows.append(
                    dict(
                        level=key,
                        observation=description,
                        target=target,
                        scope=scope,
                        total=n,
                        positive=positive,
                        TP=tp,
                        FP=fp,
                        FN=positive - tp,
                        TN=n - positive - fp,
                        recall_pct=100 * tp / positive,
                        ceiling_TP=ct,
                        ceiling_FP=cf,
                        ceiling_FN=positive - ct,
                        ceiling_TN=n - positive - cf,
                        ceiling_recall_pct=100 * ct / positive,
                    )
                )
    return rows


def call_binary(args, stdout=None, stderr=None):
    from contextlib import ExitStack

    with ExitStack() as ctx:
        stream = lambda p: ctx.enter_context(open(p, "w")) if p else None
        subprocess.run(
            ["./frontiers", *args],
            check=True,
            stdout=stream(stdout),
            stderr=stream(stderr),
        )


def auxiliary_experiments():
    explicit_twins()
    small = independent_polynomials()
    assert (
        sum(small["unique_polynomials"].values()) == 32128
        and small["queries"] * 4 == 1859040
    )
    conditioned_shards("oracle.tsv", "oracle_classes.tsv", "15")
    call_binary(["legacy", "16"], stderr="legacy.log")
    Path("small_sample.json").write_text(json.dumps(small))
    Path("aux_affinity.json").write_text(json.dumps(sorted(os.sched_getaffinity(0))))


def finish_experiments():
    from contextlib import redirect_stdout

    small = json.loads(Path("small_sample.json").read_text())
    evaldata(initial=True)
    with open("legacy_filter.tsv", "w") as f, redirect_stdout(f):
        filters()
    call_binary(["inverse"], stdout="legacy_hard_exact.tsv", stderr="inverse.log")
    data = evaldata()
    small_scores = evaldata(oracle=True)
    assert not data["unresolved_count"] and data["positive"] == [10344, 30144, 91932]
    call_binary(["small"], stdout="small_catalog.tsv")
    complete = complete_oracle()
    assert (
        complete["catalog_entries_equal"] == 260
        and len(complete["profile_twin_examples"]) == 6
    )
    call_binary(
        ["legacy", "14", "oracle.tsv", "legacy_oracle_min.tsv"],
        stderr="legacy-oracle.log",
    )
    legacy = small_legacy_decisions()
    assert legacy["target_decisions"] == 16731360
    rows = ladder_rows(data)
    with (OUT / "exp6_ladder_summary.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    weights = weight_boundaries()
    start = float(Path("start.time").read_text())
    end = time.time()
    files = [
        ROOT / "exp6_identifiability_and_weights.py",
        ROOT / "exp6_frontiers.cpp",
        OUT / "exp6_reconstructed_queries.csv.gz",
        OUT / "exp6_ladder_summary.csv",
        OUT / "exp6_rational_stochastic.csv",
        OUT / "exp2_landscape_full.csv.gz",
        ROOT / "trees.py",
        ROOT / "common.py",
    ]

    def sha(p):
        with p.open("rb") as f:
            return hashlib.file_digest(f, "sha256").hexdigest()

    out = dict(
        reconstruction=json.loads(Path("reconstruction.json").read_text()),
        rows=rows,
        fields_per_query="results/exp6_reconstructed_queries.csv.gz",
        per_query_scope="Any of the four separately admissible, known-radius certificates; each query counts once. The ceiling in this scope is the union of the four single-radius ceilings.",
        ceiling_definition="No bad witness in the full integer read-once model class with the same observed key. Computed by exact integer frontier and feasibility recurrences, including unseen counterexamples.",
        legacy_minimum_budget_cutoff=data["legacy_budget_cutoff"],
        unresolved_count=data["unresolved_count"],
        explicit_twin_proofs=data["proofs"],
        small_oracle=dict(
            **small,
            radius_rows=small["queries"] * 4,
            cardinality_counts=small_scores["scores"],
            cardinality_false_positives=sum(
                fp for row in small_scores["scores"].values() for tp, fp in row
            ),
            legacy=legacy,
            complete_states_and_twins=complete,
        ),
        weight_boundaries=weights,
        metadata=dict(
            host=socket.gethostname(),
            python=sys.version,
            gpp=subprocess.check_output(["g++", "--version"], text=True).splitlines()[
                0
            ],
            cpu_model=next(
                l.split(":", 1)[1].strip()
                for l in Path("/proc/cpuinfo").read_text().splitlines()
                if l.startswith("model name")
            ),
            conditioned_shards=int(os.getenv("BENCH_E6_SHARDS", "8")),
            affinity=sorted(os.sched_getaffinity(0)),
            auxiliary_affinity=json.loads(Path("aux_affinity.json").read_text()),
            preparation_affinity=json.loads(Path("prep_affinity.json").read_text()),
            nice=os.nice(0),
            OMP_NUM_THREADS=os.environ["OMP_NUM_THREADS"],
            OPENBLAS_NUM_THREADS=os.environ["OPENBLAS_NUM_THREADS"],
            e2_master_seed=20261130,
            stochastic_seed=20261201,
            start_utc=datetime.fromtimestamp(start, timezone.utc).isoformat(),
            end_utc=datetime.fromtimestamp(end, timezone.utc).isoformat(),
            wall_s=end - start,
            sha256={str(p.relative_to(ROOT)): sha(p) for p in files},
            hash_scope="Sibling scripts, frozen inputs and data. Final JSON digest verified externally.",
        ),
    )
    (OUT / "exp6_identifiability_ladder.json").write_text(
        json.dumps(out, indent=2) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode",
        nargs="?",
        default="all",
        choices=("all", "prepare", "auxiliary", "finish"),
    )
    args = parser.parse_args()
    scratch()
    if args.mode in ("all", "prepare"):
        Path("start.time").write_text(str(time.time()))
        prepare()
    if args.mode in ("all", "auxiliary"):
        auxiliary_experiments()
    if args.mode in ("all", "finish"):
        finish_experiments()
