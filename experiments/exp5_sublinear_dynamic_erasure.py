"""E5 reproducible Steiner-prefix, balanced-HLD, and intervention studies.

Run from the experiment directory with one BLAS/OpenMP thread,
TMPDIR pointing to the dedicated scratch directory. Run `python3 -B
exp5_sublinear_dynamic_erasure.py all` for a complete reproduction, or run shard
0..4 independently, then verify, equality and summarize (see argparse help).
"""

import argparse, csv, gzip, hashlib, json, os, random
import socket, statistics, subprocess, sys, time, tempfile
from array import array
from bisect import bisect_left
from collections import Counter, defaultdict
from datetime import datetime, timezone
from functools import lru_cache
from math import prod
from pathlib import Path
from time import perf_counter_ns
from trees import VAR, CONST, ADD, MUL, generate, repair
from exp1_algorithm_benchmark import sized, idle_cores, pin
from multiprocessing import Pool

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
MASTER = 20261201


class EulerRMQ:
    """Euler +/-1 microblocks with a sparse table of whole-block minima."""

    def __init__(self, t):
        n = len(t.tag)
        self.first = first = array("i", [-1]) * n
        self.euler = tour = array("i")
        self.depth = depth = array("i")
        todo = [(n - 1, 0)]
        while todo:
            v, d = todo.pop()
            if v < 0:
                tour.append(~v)
                depth.append(d)
                continue
            first[v] = len(tour)
            tour.append(v)
            depth.append(d)
            if t.tag[v] >= ADD:
                todo.extend(((~v, d), (t.right[v], d + 1), (~v, d), (t.left[v], d + 1)))
        self.width = b = max(1, (len(tour).bit_length() - 1) // 2)
        self.tabs = tabs = []
        cache = {}
        minima = array("i")
        for start in range(0, len(tour), b):
            k = min(b, len(tour) - start)
            mask = 0
            for j in range(1, k):
                mask = 2 * mask + (depth[start + j] > depth[start + j - 1])
            key = (k, mask)
            tab = cache.get(key)
            if tab is None:
                tab = bytearray(b * b)
                for i in range(k):
                    best = i
                    for j in range(i, k):
                        if depth[start + j] < depth[start + best]:
                            best = j
                        tab[i * b + j] = best
                cache[key] = tab
            tabs.append(tab)
            minima.append(start + tab[k - 1])
        self.levels = [minima]
        step = 1
        while 2 * step <= len(minima):
            prev = self.levels[-1]
            level = array(
                "i",
                (x if depth[x] <= depth[y] else y for x, y in zip(prev, prev[step:])),
            )
            self.levels.append(level)
            step *= 2

    def lca(self, x, y):
        i, j = self.first[x], self.first[y]
        if i > j:
            i, j = j, i
        b = self.width
        p, u = divmod(i, b)
        q, v = divmod(j, b)
        if p == q:
            return self.euler[p * b + self.tabs[p][u * b + v]]
        a = p * b + self.tabs[p][u * b + b - 1]
        c = q * b + self.tabs[q][v]
        dep = self.depth
        if dep[c] < dep[a]:
            a = c
        if q > p + 1:
            k = (q - p - 1).bit_length() - 1
            lev = self.levels[k]
            c, e = lev[p + 1], lev[q - (1 << k)]
            if dep[c] < dep[a]:
                a = c
            if dep[e] < dep[a]:
                a = e
        return self.euler[a]


class Oracle:
    def __init__(self, t, w):
        self.t = t
        self.w = w
        self.total = sum(w)
        n = len(t.tag)
        a = bytearray(n)
        h = bytearray(n)
        out = bytearray(n)
        out[-1] = 1
        self.bad = bad = bytearray(n)
        self.leaf = leaf = array("i", [0]) * t.n
        self.unit = unit = bytearray(t.n)
        for i, (op, l, r) in enumerate(zip(t.tag, t.left, t.right)):
            if op == VAR:
                leaf[l] = i
                h[i] = 1
            elif op == CONST:
                a[i] = min(l, 2)
            else:
                h[i] = h[l] | h[r]
                a[i] = min(2, a[l] + a[r] if op == ADD else a[l] * a[r])
        for i in range(n - 1, -1, -1):
            op, l, r = t.tag[i], t.left[i], t.right[i]
            if op >= ADD:
                bad[i] = h[l] and h[r] and (op == ADD or out[i] * a[l] * a[r] != 1)
                if op == ADD:
                    out[l] = out[r] = out[i]
                else:
                    out[l], out[r] = min(2, out[i] * a[r]), min(2, out[i] * a[l])
            elif op == VAR:
                assert out[i] != 0
                unit[l] = out[i] == 1
        self.z = z = [0] * n
        for i, (op, l, r) in enumerate(zip(t.tag, t.left, t.right)):
            if op == VAR and unit[l]:
                z[i] = w[l]
            elif op == ADD:
                z[i] = max(z[l], z[r])
            elif op == MUL:
                z[i] = z[l] + z[r]
        self.prefix = p = [0] * n
        for i in range(n - 1, -1, -1):
            op, l, r = t.tag[i], t.left[i], t.right[i]
            if op >= ADD:
                if op == MUL and not bad[i]:
                    p[l], p[r] = p[i] + z[r], p[i] + z[l]
                else:
                    p[l] = p[r] = p[i]
        self.rmq = EulerRMQ(t)

    def query(self, S, ordered=False):
        leaves = [self.leaf[i] for i in S]
        if not leaves:
            raise ValueError("empty record")
        if not ordered and len(leaves) > 1:
            leaves.sort(key=self.rmq.first.__getitem__)
        saved = sum(self.prefix[x] for x in leaves)
        for i in range(1, len(leaves)):
            v = self.rmq.lca(leaves[i - 1], leaves[i])
            if self.bad[v]:
                return None
            saved -= self.prefix[v] + self.z[v]
        return self.total - sum(self.w[i] for i in S) - saved


Z = (0, 0)
ID = (Z, None)


def add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def compose(upper, lower):
    # upper(lower(x)), represented as a shift and a constant floor.
    a, b = upper
    c, d = lower
    if d is not None:
        lifted = add(d, a)
        b = lifted if b is None else max(b, lifted)
    return add(a, c), b


def value(f):
    return f[0] if f[1] is None else max(f[0], f[1])


class Spine:
    def __init__(self, t, o, marked):
        n = len(t.tag)
        self.t = t
        self.o = o
        size = [1] * n
        parent = [-1] * n
        heavy = [-1] * n
        light = [-1] * n
        raw = [Z] * n
        for v, (op, l, r) in enumerate(zip(t.tag, t.left, t.right)):
            if op == VAR:
                raw[v] = (1, 0) if marked[l] else (0, o.w[l] if o.unit[l] else 0)
            elif op >= ADD:
                heavy[v], light[v] = (l, r) if size[l] >= size[r] else (r, l)
                size[v] += size[l] + size[r]
                parent[l] = parent[r] = v
                raw[v] = max(raw[l], raw[r]) if o.bad[v] else add(raw[l], raw[r])
        self.local = [ID] * n
        self.seg = [ID] * n
        self.lp = [-1] * n
        self.rp = [-1] * n
        self.bp = [-1] * n
        self.owner = [-1] * n
        for v in range(n):
            if t.tag[v] >= ADD:
                self.set_light(v, raw[light[v]])
            else:
                self.local[v] = (raw[v], None)
        for head in range(n):
            if parent[head] != -1 and heavy[parent[head]] == head:
                continue
            path = []
            pref = [0]
            v = head
            while v != -1:
                path.append(v)
                pref.append(pref[-1] + 1 + (size[light[v]] if light[v] != -1 else 0))
                v = heavy[v]

            def build(lo, hi, p):
                if lo >= hi:
                    return -1
                target = pref[lo] + (pref[hi] - pref[lo] + 1) // 2
                mid = bisect_left(pref, target, lo + 1, hi + 1) - 1
                v = path[mid]
                self.bp[v] = p
                self.lp[v] = build(lo, mid, v)
                self.rp[v] = build(mid + 1, hi, v)
                self.pull(v)
                return v

            br = build(0, len(path), -1)
            self.owner[br] = parent[head]
            if head == n - 1:
                self.root = br
        assert self.score() == raw[-1]

    def set_light(self, v, x):
        self.local[v] = (Z, x) if self.o.bad[v] else (x, None)

    def pull(self, v):
        f = self.local[v]
        l, r = self.lp[v], self.rp[v]
        if r != -1:
            f = compose(f, self.seg[r])
        if l != -1:
            f = compose(self.seg[l], f)
        self.seg[v] = f

    def change(self, v, x):
        self.local[v] = (x, None)
        steps = 0
        while True:
            self.pull(v)
            steps += 1
            p = self.bp[v]
            if p != -1:
                v = p
                continue
            p = self.owner[v]
            if p == -1:
                return steps
            self.set_light(p, value(self.seg[v]))
            v = p

    def score(self):
        return value(self.seg[self.root])

    def subtree(self, v):
        # Suffix from v to the bottom of its heavy path.
        r = self.rp[v]
        f = self.local[v] if r == -1 else compose(self.local[v], self.seg[r])
        while self.bp[v] != -1:
            p = self.bp[v]
            if self.lp[p] == v:
                f = compose(f, self.local[p])
                if self.rp[p] != -1:
                    f = compose(f, self.seg[self.rp[p]])
            v = p
        return value(f)


class Dynamic:
    def __init__(self, t, o, S):
        self.t = t
        self.o = o
        self.w = list(o.w)
        self.members = bytearray(t.n)
        for s in S:
            self.members[s] = 1
        self.m = sum(self.members)
        self.unretained = sum(self.w) - sum(self.w[s] for s in S)
        self.fixed = Spine(t, o, bytearray(t.n))
        self.active = Spine(t, o, self.members)

    def cost(self):
        if not self.m:
            raise ValueError("empty record")
        count, saved = self.active.score()
        return self.unretained - saved if count == self.m else None

    def weight(self, i, w):
        if w < 0:
            raise ValueError("negative weight")
        v = self.o.leaf[i]
        if not self.members[i]:
            self.unretained += w - self.w[i]
        self.w[i] = w
        x = (0, w if self.o.unit[i] else 0)
        a = self.fixed.change(v, x)
        b = 0 if self.members[i] else self.active.change(v, x)
        return max(a, b)

    def toggle(self, i):
        v = self.o.leaf[i]
        if self.members[i] and self.m == 1:
            raise ValueError("empty record")
        if self.members[i]:
            self.m -= 1
            self.unretained += self.w[i]
            x = (0, self.w[i] if self.o.unit[i] else 0)
        else:
            self.m += 1
            self.unretained -= self.w[i]
            x = (1, 0)
        self.members[i] ^= 1
        return self.active.change(v, x)


def feasible_pool(t, o):
    zz = [0] * len(t.tag)
    for i, (op, l, r) in enumerate(zip(t.tag, t.left, t.right)):
        if op == VAR:
            zz[i] = 1
        elif op >= ADD:
            zz[i] = max(zz[l], zz[r]) if o.bad[i] else zz[l] + zz[r]
    todo = [len(t.tag) - 1]
    ids = []
    while todo:
        i = todo.pop()
        op, l, r = t.tag[i], t.left[i], t.right[i]
        if op == VAR:
            ids.append(l)
        elif op >= ADD:
            if o.bad[i]:
                todo.append(l if zz[l] >= zz[r] else r)
            else:
                todo.extend((l, r))
    return ids


def repair_cost(t, S, w, total):
    """Frozen E1 passes through the root score, with a precomputed total cost."""
    tags, ls, rs = t.tag, t.left, t.right
    L = len(tags)
    a, has, Sflag = bytearray(L), bytearray(L), bytearray(L)
    for i, (op, l, r) in enumerate(zip(tags, ls, rs)):
        if op == VAR:
            has[i], Sflag[i] = 1, l in S
        elif op == CONST:
            a[i] = min(2, l)
        else:
            a[i] = min(2, a[l] + a[r] if op == ADD else a[l] * a[r])
            has[i] = has[l] | has[r]
            Sflag[i] = Sflag[l] | Sflag[r]
    out, forced = bytearray(L), bytearray(L)
    out[-1] = 1
    eligible = bytearray(t.n)
    for i in range(L - 1, -1, -1):
        op, l, r = tags[i], ls[i], rs[i]
        if op == VAR:
            assert out[i] >= 1
            eligible[l] = not Sflag[i] and out[i] == 1 and not forced[i]
        elif op >= ADD:
            bad = has[l] and has[r] and (op == ADD or out[i] * a[l] * a[r] != 1)
            if bad and Sflag[l] and Sflag[r]:
                return None
            forced[l] = forced[i] or (bad and Sflag[r])
            forced[r] = forced[i] or (bad and Sflag[l])
            if op == ADD:
                out[l] = out[r] = out[i]
            else:
                out[l], out[r] = min(2, out[i] * a[r]), min(2, out[i] * a[l])
    score = [0] * L
    for i, (op, l, r) in enumerate(zip(tags, ls, rs)):
        if op == VAR and eligible[l]:
            score[i] = w[l]
        elif op == ADD:
            score[i] = max(score[l], score[r])
        elif op == MUL:
            score[i] = score[l] + score[r]
    return total - sum(w[i] for i in S) - score[-1]


def eval_tree(t, bits):
    vals = []
    for op, l, r in zip(t.tag, t.left, t.right):
        vals.append(
            (bits >> l) & 1
            if op == VAR
            else l
            if op == CONST
            else vals[l] + vals[r]
            if op == ADD
            else vals[l] * vals[r]
        )
    return vals[-1]


def ids(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def subsets(mask):
    x = mask
    while True:
        yield x
        if not x:
            break
        x = (x - 1) & mask


def checks():
    rng = random.Random(320261201)
    counts = Counter()
    cases = Counter()
    start = time.time()
    for block in range(1000):
        m = (1, 2, 3, 5, 10, 50)[block % 6]
        n = m + rng.randint(2, 6)
        mode = (block // 6) % 5
        p = [0, 0.75, 0.25, 1, 0.45][mode]
        t = generate(
            n, p, 0.3 if mode in (2, 4) else 0, rng, scale=0 if mode in (0, 3) else 0.22
        )
        perm = list(range(n))
        rng.shuffle(perm)
        for j, op in enumerate(t.tag):
            if op == VAR:
                t.left[j] = perm[t.left[j]]
        if block in (0, 3, 49, 97):
            root = len(t.tag) - 1
            for d in range(2100):
                root = t.node(ADD, t.node(CONST, int(d % 29 == 0)), root)
        U = (1 << n) - 1
        a = eval_tree(t, 0)
        beta = [eval_tree(t, 1 << i) - a for i in range(n)]
        nonunit = sum(1 << i for i, b in enumerate(beta) if b != 1)

        @lru_cache(None)
        def saturated(K):
            return eval_tree(t, K) == (a - 1) + prod(1 + beta[i] for i in ids(K))

        weights = [[1] * n, [rng.randrange(0, 10) for _ in range(n)]]
        weights[1][rng.randrange(n)] = 0
        oracles = [Oracle(t, w) for w in weights]
        for j in range(100):
            reg = j % 2
            w = weights[reg]
            o = oracles[reg]
            S = tuple(rng.sample(range(n), m))
            sm = sum(1 << i for i in S)
            u = U ^ sm
            best = None
            # Enumerate all optional survivor subsets; check polynomial identity on each.
            for opt in subsets(u):
                if opt & nonunit or not saturated(sm | opt):
                    continue
                d = sum(w[i] for i in ids(u ^ opt))
                if best is None or d < best:
                    best = d
            X = repair(t, set(S), w)
            full = None if X is None else sum(w[v] for v in X)
            z = o.query(S)
            assert z == full == repair_cost(t, set(S), w, o.total) == best, (
                block,
                j,
                S,
                z,
                full,
                best,
            )
            ordered = tuple(sorted(S, key=lambda i: o.rmq.first[o.leaf[i]]))
            assert o.query(ordered, True) == best
            label = "infinite" if z is None else "finite"
            cases[(m, label)] += 1
            counts["unit" if not reg else "heterogeneous"] += 1
            counts["deep"] += block in (0, 3, 49, 97)
            counts["queries"] += 1
        saturated.cache_clear()
    return dict(
        seed=320261201,
        counts=counts,
        by_size={
            str(m): [cases[m, "finite"], cases[m, "infinite"]]
            for m in (1, 2, 3, 5, 10, 50)
        },
        mismatches=0,
        elapsed=time.time() - start,
    )


def validate():
    rng = random.Random(320261204)
    counts = Counter()
    mx = 0
    for b in range(120):
        n = rng.randrange(3, 53)
        t = generate(
            n,
            (0, 0.2, 0.5, 0.9)[b % 4],
            0.3 if b % 3 == 2 else 0,
            rng,
            scale=0.15 if b % 4 else 0,
        )
        if b in (0, 1):
            root = len(t.tag) - 1
            for j in range(2500):
                root = t.node(ADD, t.node(CONST, j % 29 == 0), root)
        w = [rng.randrange(0, 20) for _ in range(n)]
        S = {rng.randrange(n)}
        o = Oracle(t, w)
        d = Dynamic(t, o, S)
        for j in range(100):
            i = rng.randrange(n)
            if rng.random() < 0.5 or (len(S) == 1 and i in S):
                w[i] = rng.randrange(0, 25)
                steps = d.weight(i, w[i])
                counts["weight"] += 1
            else:
                steps = d.toggle(i)
                if i in S:
                    S.remove(i)
                    counts["remove"] += 1
                else:
                    S.add(i)
                    counts["insert"] += 1
            X = repair(t, S, w)
            truth = None if X is None else sum(w[v] for v in X)
            assert d.cost() == truth, (b, j, d.cost(), truth)
            counts["infinite" if truth is None else "finite"] += 1
            # Reference every state; test root and four arbitrary subtree scores.
            z = []
            for k, (op, l, r) in enumerate(zip(t.tag, t.left, t.right)):
                z.append(
                    w[l]
                    if op == VAR and o.unit[l]
                    else max(z[l], z[r])
                    if op == ADD
                    else z[l] + z[r]
                    if op == MUL
                    else 0
                )
            assert d.fixed.score() == (0, z[-1])
            for _ in range(4):
                node = rng.randrange(len(z))
                assert d.fixed.subtree(node) == (0, z[node])
            mx = max(mx, steps)
    return dict(
        counts=counts,
        seed=320261204,
        steps_max=mx,
        deep_steps=200,
        chain_levels=2500,
        wrong=0,
    )


def enumerate_polynomials():
    tables = [{} for _ in range(8)]
    out = open("polynomials.bin", "wb")
    counts = {}
    for n in range(1, 8):
        seen = set()
        groups = defaultdict(list)

        def add(core, b):
            for k in range(1, 7 // b + 1):
                a = k * core[0]
                if a > 3:
                    break
                rest = bytes(k * v for v in core[1:])
                for c in range(a, 4):
                    row = bytes((c,)) + rest
                    if row not in seen:
                        seen.add(row)
                        groups[c, b * k].append(row)

        if n == 1:
            add(bytes((0, 1)), 1)
        for left in range(1, n):
            right = n - left
            for (a, b), P in tables[left].items():
                for (c, d), Q in tables[right].items():
                    plus = a + c <= 3 and b + d <= 7
                    mul = a * c <= 3 and a * c > 0 and b * c + a * d <= 7
                    if not (plus or mul):
                        continue
                    for p in P:
                        for q in Q:
                            if plus:
                                row = bytearray(1 << n)
                                row[: len(p)] = p
                                row[0] = a + c
                                for j in range(1, len(q)):
                                    row[j << left] = q[j]
                                add(row, b + d)
                            if mul:
                                add(bytes(y * x for y in q for x in p), b * c + a * d)
        tables[n] = groups
        counts[n] = sum(len(g) for (a, b), g in groups.items() if a)
        for (a, b), arr in sorted(groups.items()):
            if a:
                for row in sorted(arr):
                    out.write(bytes((n,)) + row)
        print(n, counts[n], flush=True)
    out.close()
    return counts


def experiment_seed(block, size, replicate):
    key = f"{MASTER}/{block}/{size}/{replicate}".encode()
    return int.from_bytes(hashlib.sha256(key).digest()[:8], "big")


def quartile(values, fraction):
    values = sorted(values)
    position = (len(values) - 1) * fraction
    i = int(position)
    return values[i] + (position - i) * (
        values[min(len(values) - 1, i + 1)] - values[i]
    )


def distribution(values):
    return dict(
        median=statistics.median(values),
        q1=quartile(values, 0.25),
        q3=quartile(values, 0.75),
        p95=quartile(values, 0.95),
    )


def full_cost(tree, record, costs):
    removed = repair(tree, record, costs)
    return None if removed is None else sum(costs[v] for v in removed)


def measured(f, *args):
    start = perf_counter_ns()
    value = f(*args)
    return value, perf_counter_ns() - start


def online_tree(size, replicate):
    seed = experiment_seed("online", size, replicate)
    tree = sized(size, 0.25, random.Random(seed))
    assert len(tree.tag) == size
    rows = []
    for regime in ("unit", "heterogeneous"):
        weights = random.Random(experiment_seed("weights", size, replicate))
        costs = (
            [1] * tree.n
            if regime == "unit"
            else [weights.randrange(101) for _ in range(tree.n)]
        )
        oracle, prep_ns = measured(Oracle, tree, costs)
        pool = feasible_pool(tree, oracle)
        assert len(pool) >= 100
        for m in (1, 5, 20, 100):
            rng = random.Random(experiment_seed(f"records/{m}", size, replicate))
            queries = [tuple(rng.sample(pool, m)) for _ in range(200)]
            ordered = [
                tuple(sorted(q, key=lambda v: oracle.rmq.first[oracle.leaf[v]]))  # noqa: F821
                for q in queries
            ]
            answers = [oracle.query(q) for q in queries]
            assert None not in answers
            online, presorted = [[] for q in queries], [[] for q in queries]
            for repeat in range(5):
                for i, (q, s) in enumerate(zip(queries, ordered)):
                    modes = [(q, False, online), (s, True, presorted)]
                    if (repeat + i) % 2:
                        modes.reverse()
                    for data, flag, times in modes:
                        val, ns = measured(oracle.query, data, flag)
                        assert val == answers[i]
                        times[i].append(ns)
            unsorted_ns = [statistics.median(x) for x in online]
            sorted_ns = [statistics.median(x) for x in presorted]
            pairs = []
            for j, i in enumerate(rng.sample(range(200), 5)):
                record = set(queries[i])
                funcs = [
                    ("cost", repair_cost, (tree, record, costs, oracle.total)),
                    ("full", full_cost, (tree, record, costs)),
                ]
                if j % 2:
                    funcs.reverse()
                pair = dict(
                    index=i,
                    online_ns=unsorted_ns[i],
                    record=list(queries[i]),
                    value=answers[i],
                )
                for name, func, args in funcs:
                    val, ns = measured(func, *args)
                    assert val == answers[i]
                    pair[name + "_ns"] = ns
                pairs.append(pair)
            row = dict(
                tree_seed=seed,
                L=size,
                regime=regime,
                m=m,
                prep_s=prep_ns / 1e9,
                online_unsorted_us=statistics.median(unsorted_ns) / 1e3,
                online_sorted_us=statistics.median(sorted_ns) / 1e3,
                linear_cost_ms=statistics.median(p["cost_ns"] for p in pairs) / 1e6,
                linear_full_ms=statistics.median(p["full_ns"] for p in pairs) / 1e6,
                paired_speedup_cost=statistics.median(
                    p["cost_ns"] / p["online_ns"] for p in pairs
                ),
                paired_speedup_full=statistics.median(
                    p["full_ns"] / p["online_ns"] for p in pairs
                ),
                replicate=replicate,
                variable_count=tree.n,
                maximum_clique=len(pool),
                cpu=next(iter(os.sched_getaffinity(0)))
                if len(os.sched_getaffinity(0)) == 1
                else -1,
            )
            rows.append(
                dict(
                    row=row,
                    unsorted_median_ns=unsorted_ns,
                    sorted_median_ns=sorted_ns,
                    pairs=pairs,
                )
            )
        del oracle
    return rows


def dynamic_tree(size, replicate):
    seed = experiment_seed("dynamic", size, replicate)
    tree = sized(size, 0.25, random.Random(seed))
    assert len(tree.tag) == size
    rng = random.Random(experiment_seed("operations", size, replicate))
    costs = [1] * tree.n
    record = {0}
    index, static_ns = measured(Oracle, tree, costs)
    dynamic, build_ns = measured(Dynamic, tree, index, record)
    samples = {op: [] for op in ("weight", "insert", "remove")}
    pivots = dict.fromkeys(samples, 0)
    for step in range(2000):
        update = rng.randrange(tree.n)
        weight = rng.randrange(101)
        insert = rng.randrange(1, tree.n)
        for op in samples:
            if op == "weight":
                costs[update] = weight
                start = perf_counter_ns()
                depth = dynamic.weight(update, weight)
            else:
                if op == "insert":
                    record.add(insert)
                else:
                    record.remove(insert)
                start = perf_counter_ns()
                depth = dynamic.toggle(insert)
            answer = dynamic.cost()
            samples[op].append(perf_counter_ns() - start)
            pivots[op] = max(pivots[op], depth)
            if step in (0, 999, 1999):
                assert answer == full_cost(tree, record, costs)
    rows = []
    for op, ns in samples.items():
        stats = distribution([x / 1000 for x in ns])
        row = dict(
            tree_seed=seed,
            L=size,
            replicate=replicate,
            operation=op,
            steps=len(ns),
            build_s=build_ns / 1e9,
            static_preprocessing_s=static_ns / 1e9,
            total_build_s=(static_ns + build_ns) / 1e9,
            median_us=stats["median"],
            q1_us=stats["q1"],
            q3_us=stats["q3"],
            p95_us=stats["p95"],
            max_pivots=pivots[op],
        )
        rows.append(dict(row=row, raw_ns=ns))
    return rows


def shard(index):
    for size in (999999, 99999, 9999):
        for rep in (index, index + 5):
            run_unit(f"online-{size}-{rep}", online_tree, size, rep)
        run_unit(f"dynamic-{size}-{index}", dynamic_tree, size, index)


def timing_job(job):
    name, size, rep = job
    run_unit(f"{name}-{size}-{rep}", online_tree if name == "online" else dynamic_tree, size, rep)


def run_timings():
    jobs = [(name, size, rep) for size in (999999, 99999, 9999)
            for name, count in (("online", 10), ("dynamic", 5)) for rep in range(count)]
    requested = int(os.environ.get("BENCH_TIMING_WORKERS", "1"))
    cpus, _ = idle_cores(sorted(os.sched_getaffinity(0)), requested)
    with Pool(len(cpus), initializer=pin, initargs=(cpus,)) as pool:
        pool.map(timing_job, jobs, 1)


def run_unit(name, func, *args):
    start = time.time()
    payload = func(*args)
    path = Path(os.environ["TMPDIR"]) / (name + ".json")
    temp = path.with_suffix(".part")
    temp.write_text(
        json.dumps(
            dict(
                start=start,
                end=time.time(),
                affinity=sorted(os.sched_getaffinity(0)),
                result=payload,
            )
        )
    )
    temp.replace(path)
    print(name, "completed", flush=True)


def interventions():
    with tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"]) as directory:
        old = Path.cwd()
        os.chdir(directory)
        try:
            counts = enumerate_polynomials()
            subprocess.run(
                [
                    "g++",
                    "-std=c++20",
                    "-O2",
                    ROOT / "exp5_interventions.cpp",
                    "-o",
                    "census",
                ],
                check=True,
            )
            output = subprocess.check_output(["./census"], text=True)
            rows = [
                {k: int(v) for k, v in (word.split("=") for word in line.split())}
                for line in output.splitlines()
            ]
            assert len(rows) == 2
            for row in rows:
                assert (
                    row["polynomials"],
                    row["mixed_assignments"],
                    row["records"],
                ) == (23491, 17441145, 1332019)
            return dict(
                by_variables=counts, seed=320261203, unit=rows[0], heterogeneous=rows[1]
            )
        finally:
            os.chdir(old)


def verify():
    run_unit("static", checks)
    run_unit("dynamic-check", validate)
    run_unit("interventions", interventions)


def equality():
    from exp5_equality_audit import audit_suite

    run_unit("equality", audit_suite)


def write_csv(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def summarize():
    work = Path(os.environ["TMPDIR"])
    loads = []

    def get(name):
        info = json.loads((work / (name + ".json")).read_text())
        loads.append(info)
        return info["result"]

    online = [
        row
        for size in (9999, 99999, 999999)
        for i in range(10)
        for row in get(f"online-{size}-{i}")
    ]
    dynamic = [
        row
        for size in (9999, 99999, 999999)
        for i in range(5)
        for row in get(f"dynamic-{size}-{i}")
    ]
    odata = [e["row"] for e in online]
    ddata = [e["row"] for e in dynamic]
    assert len(odata) == 240 and len(ddata) == 45
    write_csv(OUT / "exp5_online_timing.csv", odata)
    write_csv(OUT / "exp5_dynamic_timing.csv", ddata)
    with gzip.open(OUT / "exp5_timing_samples.json.gz", "wt", encoding="utf-8") as f:
        timing_meta = dict(host=socket.gethostname(),
                           cpu_model=next(x.split(":", 1)[1].strip() for x in
                                          Path("/proc/cpuinfo").read_text().splitlines()
                                          if x.startswith("model name")),
                           wall_s=max(x["end"] for x in loads) - min(x["start"] for x in loads),
                           master_seed=MASTER,
                           sha256={n:sha(ROOT/n) for n in ("exp5_sublinear_dynamic_erasure.py",
                                                           "exp1_algorithm_benchmark.py", "trees.py", "common.py")})
        json.dump(dict(metadata=timing_meta, online=online, dynamic=dynamic), f, separators=(",", ":"))
    og = []
    dg = []
    for size in (9999, 99999, 999999):
        for reg in ("unit", "heterogeneous"):
            for m in (1, 5, 20, 100):
                group = [
                    x for x in odata if (x["L"], x["regime"], x["m"]) == (size, reg, m)
                ]
                og.append(
                    dict(
                        L=size,
                        regime=reg,
                        m=m,
                        trees=len(group),
                        **{
                            k: distribution([x[k] for x in group])
                            for k in list(group[0])[4:11]
                        },
                    )
                )
        for op in ("weight", "insert", "remove"):
            group = [
                x
                for x in dynamic
                if x["row"]["L"] == size and x["row"]["operation"] == op
            ]
            dg.append(
                dict(
                    L=size,
                    operation=op,
                    trees=len(group),
                    operations=sum(len(x["raw_ns"]) for x in group),
                    latency_us=distribution(
                        [v / 1e3 for x in group for v in x["raw_ns"]]
                    ),
                    per_tree_median_us=distribution(
                        [x["row"]["median_us"] for x in group]
                    ),
                    build_s=distribution([x["row"]["build_s"] for x in group]),
                    total_build_s=distribution(
                        [x["row"]["total_build_s"] for x in group]
                    ),
                    max_pivots=max(x["row"]["max_pivots"] for x in group),
                )
            )
    out = dict(
        online=og,
        dynamic=dg,
        static_verification=get("static"),
        dynamic_verification=get("dynamic-check"),
        interventions=get("interventions"),
        all_k_equality=get("equality"),
    )
    assert out["static_verification"]["counts"]["queries"] == 100000
    assert (
        sum(
            out["dynamic_verification"]["counts"][k]
            for k in ("weight", "insert", "remove")
        )
        == 12000
    )
    start = min(x["start"] for x in loads)
    end = time.time()
    files = (
        sorted(ROOT.glob("exp5_*.py"))
        + sorted(ROOT.glob("exp5_*.cpp"))
        + [
            OUT / n
            for n in (
                "exp5_online_timing.csv",
                "exp5_dynamic_timing.csv",
                "exp5_timing_samples.json.gz",
                "exp5_equality_polynomials.tsv.gz",
                "exp5_equality_equalities.tsv.gz",
            )
        ]
    )
    out["metadata"] = dict(
        host=socket.gethostname(),
        cpu_model=next(
            x.split(":", 1)[1].strip()
            for x in Path("/proc/cpuinfo").read_text().splitlines()
            if x.startswith("model name")
        ),
        timing_workers=int(os.environ.get("BENCH_TIMING_WORKERS", "1")),
        affinity_sets=sorted({tuple(x["affinity"]) for x in loads}),
        nice=os.nice(0),
        openblas=os.environ["OPENBLAS_NUM_THREADS"],
        omp=os.environ["OMP_NUM_THREADS"],
        python=sys.version,
        gpp=subprocess.check_output(["g++", "--version"], text=True).splitlines()[0],
        master_seed=MASTER,
        host_context="Shared host, dedicated logical affinity only. Other users or processes can run on sibling hyperthreads and share memory bandwidth.",
        seed_derivation="SHA-256(master/block/L/replicate), first 8 bytes unsigned big-endian",
        p_par=0.25,
        protocol="Same tree and records for both cost regimes. 200 independently drawn feasible records per cell with replacement between records. Five interleaved warm observations per record per online mode, median per record then median across records. Presorting happens outside the sorted timer. Five sampled indices are used for both baselines; speedup is median of their five individual unsorted paired ratios. Across trees: median and linear-interpolated quartiles. Dynamic steps include cost read; max pivots counts a single updated structure. Dynamic build excludes static Oracle, total_build_s includes both.",
        start_utc=datetime.fromtimestamp(start, timezone.utc).isoformat(),
        end_utc=datetime.fromtimestamp(end, timezone.utc).isoformat(),
        wall_s=end - start,
        sha256={str(p.relative_to(ROOT)): sha(p) for p in files},
        frozen_input_sha256={
            n: sha(ROOT / n)
            for n in ("trees.py", "common.py", "exp1_algorithm_benchmark.py")
        },
        hash_scope="Sibling scripts and data. The completed JSON digest is verified externally to avoid recursive self-hashing.",
    )
    (OUT / "exp5_sublinear_dynamic_erasure.json").write_text(
        json.dumps(out, indent=2) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode", choices=("all", "timing", "shard", "verify", "equality", "summarize")
    )
    parser.add_argument("index", type=int, nargs="?", choices=range(5))
    args = parser.parse_args()
    assert __debug__ and all(
        os.environ.get(k) == "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")
    )
    work = Path(os.environ["TMPDIR"])
    work.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    if args.mode in ("all", "timing"):
        run_timings()
    if args.mode == "shard":
        if args.index is None:
            parser.error("shard requires an index")
        cpus, _ = idle_cores(sorted(os.sched_getaffinity(0)), 1)
        os.sched_setaffinity(0, set(cpus))
        shard(args.index)
    if args.mode in ("verify", "all"):
        verify()
    if args.mode in ("equality", "all"):
        equality()
    if args.mode in ("summarize", "all"):
        summarize()
