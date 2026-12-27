#!/usr/bin/env python3
"""Replay the E7 census, exact audits and paired benchmark (Python 3.12+, C++20, Boost).

From the directory containing these four E7 scripts:
    mkdir -p tmp_e7
    env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
        TMPDIR="$PWD/tmp_e7" python3 -B exp7_nonsp_dags.py

Default execution builds fresh binaries and runs the entire suite. --assemble uses
the checked benchmark/compile intermediates from a split run in the same TMPDIR.
Successful runs publish into results/. The dedicated scratch directory must be
empty for a fresh run and may be removed once published outputs have been verified.
"""

import argparse
import csv
import hashlib
import json
import os
import platform
import shutil
import socket
import statistics
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb
from pathlib import Path
from random import Random
from time import perf_counter

import exp7_backbone_solver as solver
from exp7_backbone_solver import (
    bits,
    components,
    prepare,
    oracle,
    repair,
    branch,
    profile_dp,
    partition_tree,
    check_selection,
    best_transitive_chain,
)

ROOT = Path(__file__).resolve().parent
SCRIPTS = (
    "exp7_nonsp_dags.py",
    "exp7_enum.cpp",
    "exp7_planarity.cpp",
    "exp7_backbone_solver.py",
    "exp1_algorithm_benchmark.py",
    "common.py",
    "trees.py",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def paths(n, edges):
    nxt = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        nxt[u].append((v, 1 << i))

    @lru_cache(None)
    def dfs(u):
        if u == n - 1:
            return (0,)
        return tuple((e | p for (v, e) in nxt[u] for p in dfs(v)))

    return dfs(0)


def polynomial(n, es, labels):
    order = sorted(range(n))
    adj = [[] for _ in order]
    for i, (a, b) in enumerate(es):
        adj[a].append((b, labels.get(i, 0)))
    dp = [Counter() for _ in order]
    dp[0][0] = 1
    for u in order:
        for v, label in adj[u]:
            for mask, c in dp[u].items():
                dp[v][mask | label] += c
    return dp[-1]


def comp(n, r):
    g = [1] + list(range(1, n + 1))
    for a in range(1, n + 1):
        g[a] = max((g[j] * (a - j) for j in range(a)))
    return max(
        (g[n - t] * sum((comb(t, i) for i in range(1 + min(t, r)))) for t in range(n))
    )


def binary(N):
    es = [(0, 1), (1, 2)]
    v = 2
    for digit in bin(N)[3:]:
        es += [(v, v + 1), (v + 1, v + 2), (v, v + 2)]
        v += 2
        if digit == "1":
            es.append((1, v))
    t = v + 1
    e_y = len(es)
    es += [(v, t), (1, t), (0, v), (0, t)]
    c = polynomial(t + 1, es, {0: 1, e_y: 2})
    assert c == {0: 1, 1: 1, 2: 1, 3: N} and len(set(es)) == len(es)
    return (t + 1, len(es))


def blocks(k):
    es = []
    labels = {}
    u = 0
    for i in range(k):
        labels[len(es)] = 1 << i
        es.extend([(u, u + 2), (u, u + 1), (u + 1, u + 2)])
        u += 2
    v = u + 1
    w = v
    for i in range(k):
        labels[len(es)] = 1 << i + k
        es.extend([(w, w + 2), (w, w + 1), (w + 1, w + 2)])
        w += 2
    z = 1 << 2 * k
    labels[len(es)] = z
    es.extend([(u, v), (0, v), (u, w)])
    c = polynomial(w + 1, es, labels)
    n = 2 * k + 1
    best = 0
    for keep in range(z):
        remaining = keep | z
        ok = True
        sub = remaining
        while sub:
            if c[sub] != 1:
                ok = False
                break
            sub = sub - 1 & remaining
        if ok:
            best = max(best, keep.bit_count())
    d = 2 * k - best
    C = sum((c[a] for a in c if a & z))
    assert c[0] == 2 and d == k and (C == comp(n, 2 * k) == 2 ** (2 * k))
    return dict(
        k=k,
        vertices=w + 1,
        edges=len(es),
        budget=n,
        r=2 * k,
        C_r=C,
        M_r=comp(n, 2 * k),
        d_res=d,
    )


def clique_test():
    count = 0
    for m in range(1, 6):
        pairs = list(combinations(range(1, m + 1), 2))
        t = 2 * (m + 1) + 1
        for g in range(1 << len(pairs)):
            eg = {(0, j) for j in range(1, m + 1)} | {
                p for (i, p) in enumerate(pairs) if g >> i & 1
            }
            es = [(0, t)]
            lab = {}
            for i in range(m + 1):
                (a, b) = (2 * i + 1, 2 * i + 2)
                es.extend([(0, a), (b, t)])
                lab[len(es)] = 1 << i
                es.append((a, b))
            es.extend(((2 * i + 2, 2 * j + 1) for (i, j) in eg))
            c = polynomial(t + 1, es, lab)
            assert c[0] == 1
            best = best_c = 0
            for raw in range(1 << m):
                keep = raw << 1 | 1
                subset = keep
                while subset and c[subset] == 1:
                    subset = subset - 1 & keep
                if not subset:
                    best = max(best, raw.bit_count())
                if all(
                    (not keep >> i & keep >> j & 1 or (i, j) in eg for (i, j) in pairs)
                ):
                    best_c = max(best_c, raw.bit_count())
            assert best == best_c
            count += 1
    return dict(instances=count, discrepancies=0)


def ttsp(n, arcs):
    e = set(arcs)
    rem = set(range(1, n - 1))
    while rem:
        for v in rem:
            inc = [p for (p, q) in e if q == v]
            out = [q for (p, q) in e if p == v]
            if len(inc) == len(out) == 1:
                break
        else:
            return False
        e.remove((inc[0], v))
        e.remove((v, out[0]))
        e.add((inc[0], out[0]))
        rem.remove(v)
    return e == {(0, n - 1)}


@lru_cache(None)
def classify(A):
    n = len(A)
    universe = (1 << n) - 1
    for i in range(n):
        for j in bits(A[i] & ~((1 << i + 1) - 1)):
            if A[j] & ~((1 << j + 1) - 1) & ~A[i]:
                raise AssertionError("nontransitive")
    parts = components(universe, A)
    if sum((c.bit_count() >= 2 for c in parts)) > 2:
        raise AssertionError("too many components")
    for c in parts:
        pred = [A[i] & (1 << i) - 1 for i in bits(c)]
        pred.sort(key=int.bit_count)
        assert all((a & ~b == 0 for (a, b) in zip(pred, pred[1:]))), (
            "not interval order",
            A,
        )
    flags = set()
    for k in (4, 5):
        for sub in combinations(range(n), k):
            submask = sum((1 << i for i in sub))
            deg = sorted(((A[i] & submask).bit_count() for i in sub))
            if deg == [1, 1, 2, 2]:
                flags.add("P4")
            if deg == [2] * 4:
                flags.add("C4")
            if deg == [2] * 5:
                flags.add("C5")
            if deg == [1] * 4:
                flags.add("2K2")
    return tuple(sorted(flags))


def submasks(m):
    r = m
    while r:
        yield r
        r = r - 1 & m


def checked_output(n, edges, obs, record, w, fix, ref):
    if ref is None:
        assert fix is None
        return
    (cost, deleted) = fix
    assert deleted <= set(obs) - set(record)
    assert (
        cost
        == sum((w[e] for e in deleted))
        == sum((w[e] for e in obs if e not in record)) - ref
    )
    kept = [e for e in obs if e not in deleted]
    byedge = {e: 1 << i for (i, e) in enumerate(kept)}
    graph = [[] for _ in range(n)]
    for e in edges:
        if e not in deleted:
            graph[e[0]].append((e[1], byedge.get(e, 0)))
    hist = Counter()

    def visit(u, m):
        if u == n - 1:
            hist[m] += 1
        for v, b in graph[u]:
            visit(v, m | b)

    visit(0, 0)
    assert hist[0] > 0
    assert all((hist[1 << i] == 1 for (i, e) in enumerate(kept) if e not in record))
    for mask in range(1, 1 << len(kept)):
        target = 1
        for i in bits(mask):
            target *= hist[1 << i]
        assert target == hist[mask]


def small():
    total = Counter()
    sizes = {}
    for n in range(2, 6):
        pairs = list(combinations(range(n), 2))
        E = 2 ** len(pairs)
        masks = [[pairs[j] for j in bits(i)] for i in range(E)]
        back = [i for i in range(1, E) if ttsp(n, masks[i])]
        z = Counter()
        for g in range(1, E):
            avail = [t for t in back if t & g == t]
            if not avail:
                continue
            for ob in submasks(g):
                d = g ^ ob
                if not any((d & t == d for t in avail)):
                    continue
                edges = masks[g]
                obs = masks[ob]
                w = {e: 1 + 7 * i % 9 for (i, e) in enumerate(obs)}
                try:
                    prepare(n, edges, obs, [])
                except ValueError:
                    continue
                z["valid_GO"] += 1
                for s in submasks(ob):
                    rec = masks[s]
                    J = prepare(n, edges, obs, rec)
                    reference = oracle(n, edges, obs, rec, w)
                    fix = repair(n, edges, obs, rec, w)
                    checked_output(n, edges, obs, rec, w, fix, reference)
                    z["record_queries"] += 1
                    if J is None:
                        assert reference is None
                        z["infeasible"] += 1
                        continue
                    (labels, adj) = J
                    for f in classify(tuple(adj)):
                        z[f] += 1
                    weights = [w[e] for e in labels]
                    (a, b, *_) = profile_dp(adj, weights, labels, partition_tree(edges))
                    (x, y, *_) = branch(adj, weights[:], True)
                    (v, h, *_) = branch(adj, weights[:], False)
                    assert a == x == v == reference
                    assert best_transitive_chain(labels, adj, weights)[0] == reference
                    for val, mask in ((a, b), (x, y), (v, h)):
                        check_selection(adj, weights, val, mask)
                    z["feasible"] += 1
        sizes[n] = dict(z)
        total.update(z)
    return dict(by_n=sizes, **total, discrepancies=0)


def chains():
    count = Counter()
    witness = None
    n = 8
    rail = [(i, i + 1) for i in range(n - 1)]
    chords = [e for e in combinations(range(n), 2) if e not in rail]
    for chosen in combinations(chords, 6):
        (labels, adj) = prepare(n, rail + list(chosen), chosen, [])
        for rec in range(6):
            keep = list(bits(adj[rec]))
            sub = tuple(
                (
                    sum((1 << j for (j, k) in enumerate(keep) if adj[i] >> k & 1))
                    for i in keep
                )
            )
            count["record_queries"] += 1
            for f in classify(sub):
                count[f] += 1
                if f == "P4" and witness is None:
                    for subset in combinations(range(len(keep)), 4):
                        mask = sum(1 << v for v in subset)
                        if sorted((sub[v] & mask).bit_count() for v in subset) == [
                            1,
                            1,
                            2,
                            2,
                        ]:
                            witness = dict(
                                chords=chosen,
                                record=labels[rec],
                                induced_P4=[labels[keep[v]] for v in subset],
                            )
                            break
    assert count["C5"] == count["C4"] == 0 and witness
    return dict(
        record_queries=count["record_queries"],
        P4=count["P4"],
        C4=count["C4"],
        C5=count["C5"],
        two_K2=count["2K2"],
        first_P4=witness,
        classification_failures=0,
    )


def random_oracle():
    rng = Random(884206)
    count = Counter()
    for _ in range(3000):
        n = rng.randint(4, 9)
        edges = [
            e
            for e in combinations(range(n), 2)
            if e[1] == e[0] + 1 or rng.random() < 0.27
        ]
        obs = rng.sample(edges, rng.randint(1, min(7, len(edges))))
        record = rng.sample(obs, rng.randint(1, min(3, len(obs))))
        w = {e: rng.randint(1, 15) for e in obs}
        try:
            ref = oracle(n, edges, obs, record, w)
        except ValueError:
            count["inadmissible"] += 1
            continue
        fix = repair(n, edges, obs, record, w)
        checked_output(n, edges, obs, record, w, fix, ref)
        j = prepare(n, edges, obs, record)
        if not j:
            assert ref is None
            count["infeasible"] += 1
            continue
        (labels, adj) = j
        weights = [w[e] for e in labels]
        for val, ch, *_ in (
            profile_dp(adj, weights, labels, partition_tree(edges)),
            branch(adj, weights[:], True),
            branch(adj, weights[:], False),
        ):
            assert val == ref
            check_selection(adj, weights, val, ch)
        count["feasible"] += 1
    return dict(seed=884206, attempted=3000, **count, discrepancies=0)


def modulator(t):
    e = []
    obs = []
    groups = []
    last = 0

    def gate(u, v):
        obs.append((u, v))
        e.append((u, v))
        return (u, v)

    e.extend([(0, 3), (0, 1), (2, 3)])
    record = [gate(1, 2)]
    last = 3
    mid = last + 4 * t + 3
    a_hubs = [mid - 2, mid - 1]
    e.append((last, mid))
    for g in range(2):
        group = []
        for j in range(t):
            p = last + 1 + 2 * (g * t + j)
            e.extend([(last, p), (p + 1, a_hubs[g])])
            group.append(gate(p, p + 1))
        e.append((a_hubs[g], mid))
        groups.append(group)
    b_hubs = [mid + 1, mid + 2]
    end = mid + 4 * t + 3
    e.append((mid, end))
    for g in range(2):
        e.append((mid, b_hubs[g]))
        group = []
        for j in range(t):
            p = mid + 3 + 2 * (g * t + j)
            e.extend([(b_hubs[g], p), (p + 1, end)])
            group.append(gate(p, p + 1))
        groups.append(group)
    e.append((a_hubs[1], b_hubs[1]))
    (labels, adj) = prepare(end + 1, e, obs, record)
    z = {v: i for (i, v) in enumerate(labels)}
    for i in range(t):
        ids = [z[groups[g][i]] for g in (0, 1, 3, 2)]
        assert [
            bool(adj[ids[a]] >> ids[b] & 1) for (a, b) in combinations(range(4), 2)
        ] == [False, True, True, False, True, False]
    assert ttsp(end + 1, e[:-1])
    assert not ttsp(end + 1, e)
    return dict(
        t=t,
        vertices=end + 1,
        edges=e,
        observed=obs,
        record=record,
        hidden_chord=e[-1],
        disjoint_P4s=[[groups[g][i] for g in (0, 1, 3, 2)] for i in range(t)],
    )


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def intersect(a, b, c, d):
    r = sub(b, a)
    s = sub(d, c)
    d0 = cross(r, s)
    if not d0:
        return None
    off = sub(c, a)
    u = F(cross(off, s), d0)
    v = F(cross(off, r), d0)
    if 0 < u < 1 and 0 < v < 1:
        return (u, v)
    return None


def reduce_plane(coords, edges):
    height = max((y for (x, y) in coords)) - min((y for (x, y) in coords))
    points = [(x * (height + 2) + y, y) for (x, y) in coords]
    assert len(set((x for (x, y) in points))) == len(points)
    base = min((y for (x, y) in points)) - 2
    eps = F(
        1,
        100
        * (1 + height) ** 2
        * (2 + max((x for (x, y) in points)) - min((x for (x, y) in points))),
    )
    flanks = []
    events = []
    crossings = {}
    for v in sorted(range(len(points)), key=lambda i: points[i][0]):
        (x, y) = points[v]
        left = (x - eps, base)
        right = (x + eps, base)
        col = len(flanks) // 2
        flanks.extend([(left, (x, y)), ((x, y), right)])
        events.append(((col, 1, 0), ("vertex", v)))
    for eid, (i, j) in enumerate(edges):
        data = []
        for f, (a, b) in enumerate(flanks):
            hit = intersect(points[i], points[j], a, b)
            if hit:
                (u, v) = hit
                token = ("crossing", eid, len(data))
                events.append(((f // 2, 2 * (f % 2), v), token))
                data.append((u, token))
        crossings[eid] = sorted(data)
        assert len(data) % 2 == 0
    assert len(set((k for (k, v) in events))) == len(events)
    position = {}
    pair = set()
    side = []
    M = 0
    for key, token in sorted(events):
        if token[0] == "vertex":
            position[token, "out"] = M
            side.append("out")
            M += 1
        else:
            position[token, "in"] = M
            position[token, "out"] = M + 1
            pair.add((M, M + 1))
            side.extend(["in", "out"])
            M += 2
    ordinary = set()
    H = set(pair)
    for eid, (a, b) in enumerate(edges):
        part = "out"
        prev = position[("vertex", a), part]
        for _, token in crossings[eid]:
            left = position[token, part]
            ordinary.add(tuple(sorted((prev, left))))
            part = "out" if part == "in" else "in"
            prev = position[token, part]
        ordinary.add(tuple(sorted((prev, position[("vertex", b), part]))))
    for i, j in ordinary:
        assert side[i] == side[j]
    for (a, b), (c, d) in combinations(ordinary, 2):
        if side[a] == side[c]:
            assert not (a < c < b < d or c < a < d < b)
    H.update(ordinary)
    L = [10 * i + 1 for i in range(M + 1)]
    R = [10 * i + 8 for i in range(M + 1)]
    for i, j in pair:
        R[i + 1] = 10 * (i + 1) + 14
    s = 0
    t = 10 * (M + 2)
    rail = sorted([s, t] + L + R)
    G = list(zip(rail, rail[1:]))
    gates = []
    for i in range(M + 1):
        p = 10 * i + 3
        q = 10 * i + 5
        G.extend([(L[i], p), (p, q), (q, R[i])])
        gates.append((p, q))
    for i, j in ordinary:
        G.append((gates[i + 1][1], gates[j + 1][0]))
    verts = sorted({v for e in G for v in e})
    idx = {v: i for (i, v) in enumerate(verts)}
    remap = lambda e: (idx[e[0]], idx[e[1]])
    return (
        len(verts),
        list(map(remap, G)),
        list(map(remap, gates)),
        H,
        len(pair),
        pair,
    )


def independence(n, edges):
    adj = [(1 << n) - 1 ^ 1 << i for i in range(n)]
    for a, b in edges:
        adj[a] ^= 1 << b
        adj[b] ^= 1 << a
    return branch(adj, [1] * n, True)[0]


def planar_audit(binary_path):
    rng = Random(19674)
    tests = []
    for count in (3, 4, 5):
        pts = [(i, j) for i in range(count) for j in range(count)]
        base = [
            (a, b)
            for (a, b) in combinations(range(len(pts)), 2)
            if sum((abs(p - q) for (p, q) in zip(pts[a], pts[b]))) == 1
        ]
        diag = [
            (i * count + j, (i + 1) * count + j + 1)
            for i in range(count - 1)
            for j in range(count - 1)
        ]
        for rep in range(7):
            sample = [e for e in base + diag if rng.random() < 0.69]
            tests.append((pts, sample))
    p = [(0, 0), (4, 0), (1, 4), (1, 1)]
    tests += [
        (p, [e for e in combinations(range(4), 2) if rng.random() < 0.76])
        for _ in range(22)
    ]
    jobs = []
    stats = Counter()
    peak = 0
    for pts, h in tests:
        (n, g, o, H, c, zero) = reduce_plane(pts, h)
        jobs.append(
            str(n) + " " + str(len(g)) + "\n" + "\n".join((f"{a} {b}" for (a, b) in g))
        )
        (labs, adj) = prepare(n, g, o, [o[0]])
        assert labs == o[1:]
        unmon = [[] for _ in range(n)]
        observed = set(o)
        for u, v in g:
            if (u, v) not in observed:
                unmon[u].append(v)
        for i, (_, q) in enumerate(labs):
            z = [0] * n
            z[q] = 1
            for u in range(q, n):
                for v in unmon[u]:
                    z[v] += z[u]
            for j in range(i + 1, len(labs)):
                count = z[labs[j][0]]
                assert bool(adj[i] >> j & 1) == ((i, j) not in H)
                assert count == (0 if (i, j) in zero else 2 if (i, j) in H else 1)
                stats["K" + str(count)] += 1
        stats["graphs"] += 1
        stats["pairs"] += len(labs) * (len(labs) - 1) // 2
        stats["crossings"] += c
        peak = max(peak, len(labs))
        if len(labs) <= 30:
            alpha = independence(len(pts), h)
            (v, which, *_) = profile_dp(adj, [1] * len(labs), labs, partition_tree(g))
            assert v == alpha + c
            stats["objective"] += 1
        if len(o) <= 10:
            ref = oracle(n, g, o, [o[0]], dict.fromkeys(o, 1))
            assert ref == independence(len(pts), h) + c
            stats["full_oracle"] += 1
    result = subprocess.run(
        [binary_path],
        input="\n".join(jobs) + "\n",
        text=True,
        check=True,
        capture_output=True,
    ).stdout.split()
    assert result == ["1"] * len(jobs)
    return dict(
        **stats,
        largest_gate_count=peak,
        boost_planar=len(result),
        discrepancies=0,
        seed=19674,
    )


def rails(routes, seq, links, record):
    points = sorted({p for path in seq.values() for p in path})
    idx = {v: i + 1 for (i, v) in enumerate(points)}
    t = len(idx) + 1
    edges = []
    for path in seq.values():
        full = [0] + [idx[p] for p in sorted(path)] + [t]
        edges.extend(zip(full, full[1:]))
    obs = [(idx[p], idx[q]) for (p, q) in links]
    assert all((p < q for (p, q) in obs)) and len(set(edges + obs)) == len(edges) + len(
        obs
    )
    assert ttsp(t + 1, edges)
    rec = [obs[i] for i in record]
    labels, adj = prepare(t + 1, edges + obs, obs, rec)
    return dict(
        vertices=t + 1,
        backbone=edges,
        observed=obs,
        record=rec,
        candidate_edges=labels,
        adjacency_masks=adj,
    ), adj


def builds():
    seq = {"A": list(range(1, 26))}
    (labs, a) = rails(1, seq, [(1, 3), (5, 9), (6, 10), (13, 17), (14, 18)], [0])
    assert classify(tuple(a)) == ("C4",)
    witnesses = {"C4": labs}
    two = {"A": [1, 2, 3, 4, 5, 6, 7, 8, 9, 10], "B": list(range(11, 22))}
    (labs, a) = rails(2, two, [(1, 3), (5, 7), (9, 12), (14, 16), (18, 20)], [2])
    assert classify(tuple(a)) == ("2K2",)
    witnesses["2K2"] = labs
    seq = {
        "X": [1, 2],
        "A": [4, 5, 6, 7, 15, 16, 17, 18],
        "B": [8, 9, 10, 11],
        "C": [12, 13, 14],
        "Y": [19, 20],
    }
    (labs, a) = rails(5, seq, [(2, 4), (7, 8), (11, 12), (14, 15), (18, 19)], [])
    assert all((row.bit_count() == 2 for row in a)) and len(components(31, a)) == 1
    witnesses["empty_record_C5"] = labs
    return witnesses


def profile_lower(m):
    rows = [(i, b) for i in range(m) for b in range(1 << m)]
    e = []
    gate = []
    root = 0
    for i in range(len(rows) + 1):
        p = root + 1
        q = root + 2
        nxt = root + 3
        e.extend([(root, nxt), (root, p), (p, q), (q, nxt)])
        gate.append((p, q))
        root = nxt
    ports = list(range(root + 1, root + 1 + 2 * m))
    h = ports[-1] + 1
    e.append((gate[0][1], h))
    for idx, (a, b) in enumerate(rows):
        q = gate[idx + 1][1]
        e.append((q, ports[a]))
        e.extend(((q, ports[m + k]) for k in bits(b)))
    ext = []
    t = h + 1 + 2 * (1 << 2 * m)
    e.append((root, t))
    for b in range(1 << 2 * m):
        p = h + 1 + 2 * b
        q = p + 1
        ext.append((p, q))
        e.extend([(0, p), (h, p), (p, q), (q, t)])
        e.extend(((ports[k], p) for k in bits(b)))
    obs = gate + ext
    (labels, adj) = prepare(t + 1, e, obs, gate[:1])
    assert labels == obs[1:]
    outside = (1 << len(ext)) - 1 << len(rows)
    distinct = set()
    for a in product(range(1 << m), repeat=m):
        mask = outside
        chosen = 0
        for i, b in enumerate(a):
            v = i * (1 << m) + b
            assert chosen & ~adj[v] == 0
            chosen |= 1 << v
            mask &= adj[v]
        distinct.add(mask)
    assert len(distinct) == 1 << m * m
    return dict(k=m, ports=2 * m, distinct=len(distinct), vertices=t + 1)


def gate_certificate(n, edges, path_masks):
    """Return a minimum-budget I/J/Z coloring certificate in this certificate class."""
    best = None
    for inner in product("IJZ", repeat=n - 2):
        color = ("I",) + inner + ("J",)
        if any((color[u], color[v]) in (("I", "Z"), ("Z", "J")) for u, v in edges):
            continue
        if any(
            color[v] == "I" and not any(y == v and color[x] == "I" for x, y in edges)
            for v in range(1, n)
        ):
            continue
        if any(
            color[u] == "J" and not any(x == u and color[y] == "J" for x, y in edges)
            for u in range(n - 1)
        ):
            continue
        shield = sum(
            1 << i
            for i, (u, v) in enumerate(edges)
            if color[u] != "I" and color[v] != "J"
        )
        if not shield:
            continue
        observed = sum(
            1 << i
            for i, (u, v) in enumerate(edges)
            if color[u] == "I" and color[v] == "J"
        )
        hist = Counter(p & observed for p in path_masks)
        assert hist[0] == 0 and all(hist[1 << i] for i in bits(observed))
        assert all((p & observed).bit_count() >= 2 for p in path_masks if p & shield)
        budget = sum(count for mask, count in hist.items() if mask.bit_count() == 1)
        if best and best[0] <= budget:
            continue
        witness = next(
            p for p in path_masks if p & shield and (p & observed).bit_count() == 2
        )
        a, b = bits(witness & observed)
        pump = next(bits(witness & shield))
        best = (budget, "".join(color), *edges[pump], *edges[a], *edges[b])
    return best


def two_label_amplification(edges, path_masks):
    """Whether a free unmonitored edge can pump a joint path at b=2; optional empty bypass."""
    free_a = fixed_a = False
    for i, j in combinations(range(len(edges)), 2):
        x, y = 1 << i, 1 << j
        observed = x | y
        hist = Counter(p & observed for p in path_masks)
        if hist[x] != 1 or hist[y] != 1:
            continue
        single = empty = joint = 0
        for p in path_masks:
            if p & observed == observed:
                joint |= p
            elif p & observed:
                single |= p
            else:
                empty |= p
        pumps = joint & ~(single | observed)
        free_a |= bool(pumps)
        fixed_a |= hist[0] <= 1 and bool(pumps & ~empty)
    return int(free_a), int(fixed_a)


def finish_census(raw, destination):
    with raw.open() as f:
        rows = [
            {k: int(v) if v.isdigit() else v for k, v in r.items()}
            for r in csv.DictReader(f)
        ]
    host_rows = [r for r in rows if r["scope"] == "host"]
    groups = {}
    order_rows = []
    strata = []
    named = []
    for r in host_rows:
        n, g = r["n"], r["host_mask"]
        edges = [e for i, e in enumerate(combinations(range(n), 2)) if g >> i & 1]
        assert int(ttsp(n, edges)) == r["ttsp"]
        pp = paths(n, edges)
        cert = gate_certificate(n, edges, pp)
        assert bool(cert) == bool(r["nonsp"])
        r["certified_hosts"] = int(bool(cert))
        if cert:
            budget, color, *physical = cert
            pump, x, y = [f"{u}-{v}" for u, v in zip(physical[::2], physical[1::2])]
            r.update(
                certificate_budget=budget,
                coloring_IJZ=color,
                pump_arc=pump,
                record_arc=x,
                second_observed_arc=y,
            )
        amp, amp1 = two_label_amplification(edges, pp)
        r.update(b2_amplifiable=amp, a1_b2_amplifiable=amp1)
        if r["ttsp"]:
            assert not amp and not amp1
        for key in [(n, None), (n, r["kappa"])]:
            z = groups.setdefault(key, Counter())
            z.update(
                certified_hosts=r["certified_hosts"],
                b2_amplifiable=amp,
                a1_b2_amplifiable=amp1,
            )
            if cert:
                z[f"budget_{budget}"] += 1
    for r in rows:
        scope = r["scope"]
        if scope == "order" or scope == "chord_stratum":
            key = (r["n"], None if scope == "order" else r["kappa"])
            z = groups[key]
            r.update(
                {
                    s: z[s]
                    for s in ("certified_hosts", "b2_amplifiable", "a1_b2_amplifiable")
                }
            )
            r.update({s: z[s] for s in z if s.startswith("budget_")})
            (order_rows if scope == "order" else strata).append(r)
        elif scope in ("named", "named_sample"):
            named.append(r)
        assert r["markov_failures"] == r["monitored_bad"] == 0
        if r["monitored_placements"]:
            assert r["monitored_max_rho"] == "1/1"
    order_rows.sort(key=lambda r: r["n"])
    for r, expect in zip(
        order_rows,
        [
            (10, 8, 29, 145, 21, 2, 2),
            (122, 50, 3312, 49627, 1803, 44, 34),
            (3346, 418, 591241, 34764524, 194015, 958, 427),
        ],
    ):
        assert (
            tuple(
                r[k]
                for k in (
                    "hosts",
                    "ttsp",
                    "placements",
                    "queries",
                    "monitored_placements",
                    "b2_amplifiable",
                    "a1_b2_amplifiable",
                )
            )
            == expect
        )
    allcounts = {
        key: sum(r[key] for r in order_rows)
        for key in (
            "hosts",
            "ttsp",
            "nonsp",
            "placements",
            "c_gt_W_placements",
            "C_gt_M_placements",
            "queries",
            "C_gt_M_queries",
            "monitored_placements",
            "monitored_bad",
            "c_gt_W_terms",
            "positive_terms",
            "markov_subsets",
            "markov_failures",
            "certified_hosts",
            "b2_amplifiable",
            "a1_b2_amplifiable",
        )
    }
    from fractions import Fraction

    for key in ("max_rho", "monitored_max_rho"):
        val = max(Fraction(r[key]) for r in order_rows)
        allcounts[key] = f"{val.numerator}/{val.denominator}"
    assert len(host_rows) == allcounts["hosts"] == 3478
    assert allcounts["certified_hosts"] == allcounts["nonsp"] == 3002
    k5 = next(r for r in host_rows if r["n"] == 5 and r["host_mask"] == 1023)
    x, y = (0, 2), (2, 4)
    k5_edges = list(combinations(range(5), 2))
    h = polynomial(5, k5_edges, {k5_edges.index(x): 1, k5_edges.index(y): 2})
    assert (h[0], h[1], h[2]) == (5, 1, 1) and k5["b2_amplifiable"] == 0
    grid = sorted(
        (u, v)
        for u in range(9)
        for v in (u + 1, u + 3)
        if v < 9 and (v == u + 3 or u // 3 == v // 3)
    )
    h_grid = polynomial(9, grid, {grid.index((0, 1)): 1, grid.index((5, 8)): 2})
    assert (
        h_grid == {0: 2, 1: 1, 2: 1, 3: 2}
        and h_grid[1] + h_grid[3] == 3
        and comp(2, 1) == 2
    )
    native = dict(
        labels=[[0, 1], [5, 8]],
        record=[[0, 1]],
        histogram=[h_grid[i] for i in range(4)],
        C1=h_grid[1] + h_grid[3],
        M1=comp(2, 1),
    )
    for r in named:
        if r["scope"] == "named" and r["name"] == "transitive_K5":
            for key in (
                "b2_amplifiable",
                "a1_b2_amplifiable",
                "certified_hosts",
                "certificate_budget",
                "coloring_IJZ",
                "pump_arc",
                "record_arc",
                "second_observed_arc",
            ):
                r[key] = k5[key]
        if r["scope"] == "named" and r["name"] == "3x3_grid":
            r.update(example_C1=native["C1"], example_M1=native["M1"])
    write_csv(destination, [dict(scope="all_orders", **allcounts)] + rows)
    return dict(
        totals=allcounts,
        orders=order_rows,
        chord_strata=strata,
        named=named,
        transitive_K5=dict(
            b2_amplifiable=0,
            labels=[x, y],
            unit_host_coefficients=[h[i] for i in range(4)],
            certificate_budget=k5["certificate_budget"],
            coloring=k5["coloring_IJZ"],
        ),
        native_3x3_grid=native,
    )


def write_csv(path, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def structural_audits(planarity):
    binary_cases = []
    for N in [*range(1, 130), 2**40 - 1, 2**40]:
        n, m = binary(N)
        binary_cases.append(dict(N=N, vertices=n, edges=m, C1=N + 1, M1=comp(2, 1)))
    assert [r["vertices"] for r in binary_cases[-2:]] == [82, 84]
    collapse = [blocks(k) for k in range(1, 5)]
    cliques = clique_test()
    assert cliques["instances"] == 1099
    planar = planar_audit(planarity)
    assert [
        planar[k]
        for k in (
            "graphs",
            "boost_planar",
            "pairs",
            "K0",
            "K1",
            "K2",
            "objective",
            "full_oracle",
        )
    ] == [43, 43, 237434, 1238, 234386, 1810, 22, 5]
    small_dags = small()
    general = random_oracle()
    assert (
        small_dags["record_queries"] == 16732
        and general["feasible"] + general["infeasible"] == 708
    )
    chain = chains()
    assert chain["record_queries"] == 325584 and chain["P4"] == 120
    return dict(
        wheatstone_amplifier=binary_cases,
        monitored_threshold=collapse,
        clique_reduction=cliques,
        planar_reduction=planar,
        small_monitored=small_dags,
        random_general=general,
        full_polynomial_queries=small_dags["record_queries"]
        + general["feasible"]
        + general["infeasible"],
        full_polynomial_discrepancies=0,
        chain8=chain,
        explicit_monitored_witnesses=builds(),
        one_chord_P4s=[modulator(t) for t in (1, 2, 4, 16)],
        treewidth_interfaces=[profile_lower(k) for k in (1, 2, 3)],
    )


def run_audits(work):
    start = datetime.now(timezone.utc).isoformat()
    t = perf_counter()
    chosen = sorted(os.sched_getaffinity(0))
    cc = subprocess.check_output(["g++", "--version"], text=True).splitlines()[0]
    for name in ("enum", "planarity"):
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++20",
                ROOT / f"exp7_{name}.cpp",
                "-o",
                work / name,
            ],
            check=True,
        )
    boost = subprocess.check_output(
        [work / "planarity", "--version"], text=True
    ).strip()
    with (work / "census.csv").open("w") as f:
        subprocess.run([work / "enum"], stdout=f, check=True)
    census = finish_census(work / "census.csv", work / "exp7_host_census.csv")
    audit = structural_audits(work / "planarity")
    payload = dict(
        started_utc=start,
        finished_utc=datetime.now(timezone.utc).isoformat(),
        wall_s=perf_counter() - t,
        cpu=chosen,
        compiler=cc,
        boost_library_version=boost,
        sha256={s: sha(ROOT / s) for s in SCRIPTS},
        census=census,
        audit=audit,
        host_csv_sha256=sha(work / "exp7_host_census.csv"),
    )
    (work / "audits.json").write_text(json.dumps(payload))
    return payload


def quartiles(values):
    if not values:
        return None
    q1, mid, q3 = (
        statistics.quantiles(values, n=4, method="inclusive")
        if len(values) > 1
        else [values[0]] * 3
    )
    return dict(
        n=len(values),
        q1=q1,
        median=mid,
        q3=q3,
        iqr=q3 - q1,
        min=min(values),
        max=max(values),
    )


def group_summary(rows):
    result = dict(n=len(rows))
    for name in (
        "build_s",
        "eligible",
        "pure_dp_s",
        "cograph_dp_s",
        "monitored_chain_s",
        "pure_dp_peak_states",
        "cograph_dp_peak_states",
        "red_bb_s",
        "naive_bb_s",
        "red_bb_nodes",
        "naive_bb_nodes",
        "pure_dp_cost",
    ):
        result[name] = quartiles([r[name] for r in rows if name in r])
    for name in ("red_bb", "naive_bb"):
        completed = [r for r in rows if r[name + "_completed"]]
        result[name + "_completion"] = dict(
            completed=len(completed), total=len(rows), rate=len(completed) / len(rows)
        )
        result[name + "_completed_s"] = quartiles([r[name + "_s"] for r in completed])
    return result


def collect_benchmark(work, output):
    meta = json.loads((work / "benchmark.json").read_text())
    assert meta["script_sha256"] == sha(ROOT / "exp7_backbone_solver.py")
    matrix = solver.cases()
    assert len(matrix) == meta["cases"] == 296
    rows = [
        json.loads((work / f"row-{i:03d}.json").read_text()) for i in range(len(matrix))
    ]
    for case, row in zip(matrix, rows):
        got = tuple(
            row[k] for k in ("family", "size", "kappa", "mode", "replicate", "seed")
        )
        assert (got[0], got[1], got[2] or 0, *got[3:]) == case
        assert row["pure_dp_cost"] == row["cograph_dp_cost"]
        for bb in ("red_bb", "naive_bb"):
            assert (row[bb + "_cost"] is not None) == bool(row[bb + "_completed"])
            if row[bb + "_completed"]:
                assert row[bb + "_cost"] == row["pure_dp_cost"]
    bench = [r for r in rows if r["family"] == "backbone"]
    mon = [r for r in bench if r["mode"] == "monitored"]
    assert len(bench) == 270 and len(mon) == 90
    assert all(r["pure_dp_cost"] == r["monitored_chain_cost"] for r in mon)
    assert all(
        r["backbone_sp"] == r["host_nonsp"] == 1
        and r["single_chords_nonsp"] == r["kappa"]
        for r in bench
    )
    grouped = {}
    for r in bench:
        grouped.setdefault((r["size"], r["kappa"], r["mode"]), []).append(r)
    assert len(grouped) == 54
    for rs in grouped.values():
        assert (
            len(rs)
            == len({r["seed"] for r in rs})
            == len({r["instance_sha256"] for r in rs})
            == 5
        )
    summary = dict(
        totals=group_summary(bench),
        agreement=dict(
            pure_vs_cograph=len(bench), monitored_chain=len(mon), discrepancies=0
        ),
        qualification=dict(
            backbone_ttsp=len(bench),
            full_host_nonsp=len(bench),
            single_chord_nonsp=sum(r["single_chords_nonsp"] for r in bench),
        ),
        unique_weighted_physical_inputs=len({r["instance_sha256"] for r in bench}),
        per_kappa={
            k: group_summary([r for r in bench if r["kappa"] == k])
            for k in solver.KAPPAS
        },
        per_mode={
            m: group_summary([r for r in bench if r["mode"] == m]) for m in solver.MODES
        },
        per_cell=[
            dict(size=s, kappa=k, mode=m, summary=group_summary(rs))
            for (s, k, m), rs in grouped.items()
        ],
        auxiliary={
            name: group_summary([r for r in rows if r["family"] == name])
            for name in ("grid", "layered", "adjacent")
        },
    )
    write_csv(output, rows)
    return meta, summary


def publish(work):
    a = json.loads((work / "audits.json").read_text())
    assert a["sha256"] == {s: sha(ROOT / s) for s in SCRIPTS}
    assert a["host_csv_sha256"] == sha(work / "exp7_host_census.csv")
    b, summary = collect_benchmark(work, work / "exp7_backbone_bench.csv")
    started = min(datetime.fromisoformat(info["started_utc"]) for info in (a, b))
    finished = datetime.now(timezone.utc)
    meta = dict(
        hostname=socket.gethostname(),
        os=platform.platform(),
        python=sys.version,
        cpu_model=next(
            line.split(":", 1)[1].strip()
            for line in Path("/proc/cpuinfo").read_text().splitlines()
            if line.startswith("model name")
        ),
        gpp=a["compiler"],
        boost=a["boost_library_version"],
        compiler_flags=["-O3", "-std=c++20"],
        affinity_at_assembly=sorted(os.sched_getaffinity(0)),
        benchmark_worker_cpus=b["worker_cpus"],
        benchmark_parent_cpus=b["requested_cpus"],
        audit_affinity=a["cpu"],
        nice=os.getpriority(os.PRIO_PROCESS, 0),
        threads={k: os.environ[k] for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
        started_utc=started.isoformat(),
        finished_utc=finished.isoformat(),
        elapsed_wall_s=(finished - started).total_seconds(),
        audit_wall_s=a["wall_s"],
        audit_started_utc=a["started_utc"],
        audit_finished_utc=a["finished_utc"],
        benchmark_wall_s=b["wall_s"],
        benchmark_started_utc=b["started_utc"],
        benchmark_finished_utc=b["finished_utc"],
    )
    payload = dict(
        schema="E7.v1",
        metadata=meta,
        seeds=dict(
            backbone="61000 + m_T + 100003 * (replicate - 1), replicates 1..5",
            chord_offset=579,
            weight_offset=7921,
            named_sample=20261201,
            random_oracle=884206,
            planar=19674,
            layered=[811, 812, 813],
            adjacent=[431, 432, 433],
            grid="77 + side",
            case_shuffle=7210391,
        ),
        conventions=dict(
            census="All simple forward-arc subsets at fixed topological order containing a unique source and sink. Witness labelings and queries are enumerated on the non-SP hosts only. TTSP rows have zero queried configurations.",
            host_mask="Bit i indexes the ith lexicographic pair in combinations(range(n),2). I/J/Z colors are in vertex order. certificate_budget is the minimum among these colorings. pump_arc, record_arc and second_observed_arc certify divergence when a private empty bypass is added.",
            census_kappa="Minimum cardinality of a spanning TTSP deletion set, found by subset DP.",
            benchmark_kappa="Size of the supplied chord deletion set. Every individual chord destroys TTSP. Global minimum is not computed.",
            sampling="Five independently seeded backbones per size. Within each replicate, sizes of chord sets use nested prefixes and modes share the backbone and weight stream. The kappa=1 mixed and monitored inputs coincide.",
            timing="Monotonic wall seconds on a shared host, one Python process on each sampled-idle worker CPU. All methods use the same frozen candidate graph per row; execution order is deterministically shuffled. build_s measures candidate construction; preprocessing, qualification and solution checks are outside solve timers.",
            peaks="Maximum number of distinct simultaneous profiles at one DP tree node (leaves included). For cograph DP, zero means the cotree resolved the entire input without a profile table.",
            baselines="Both exact branch-and-bound variants use a maximum-conflict pivot, clique shortcut and remaining-weight upper bound. Reduced also uses join/union and weighted true/false twins. Both sample elapsed time every 128 recursive calls at a 0.50 s soft cutoff. Timed-out optimal costs are empty; timings and node counts include censored runs.",
            quartiles="Inclusive linear sample quantiles (type 7). Per-kappa summaries pool 3 sizes x 3 modes x 5 replicates; monitored-chain timings cover only the monitored mode.",
            auxiliary="Grid sides 4,5,6,8,10; three seeds per cross-stage family at 6,10,16,24 stages and per strict adjacent family at 5,8,12 levels. No TTSP-backbone qualification is claimed for auxiliary rows.",
            integrity="Source and CSV SHA-256 values cover their exact bytes. JSON self_sha256 covers its canonical UTF-8 JSON with self_sha256=null, sorted keys and compact separators. The distributed JSON byte hash is independently compared between hosts.",
        ),
        host_census=a["census"],
        structural_audits=a["audit"],
        backbone_benchmark=summary,
        sha256={
            **a["sha256"],
            **{
                "results/" + p: sha(work / p)
                for p in ("exp7_host_census.csv", "exp7_backbone_bench.csv")
            },
        },
        self_sha256=None,
    )
    payload = json.loads(json.dumps(payload, ensure_ascii=False))
    canonical = json.dumps(
        payload, sort_keys=True, ensure_ascii=False, separators=(",", ":")
    ).encode()
    payload["self_sha256"] = hashlib.sha256(canonical).hexdigest()
    name = "exp7_nonsp_dags.json"
    (work / name).write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    )
    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    for name in (
        "exp7_host_census.csv",
        "exp7_backbone_bench.csv",
        "exp7_nonsp_dags.json",
    ):
        pending = work / (name + ".publish")
        shutil.copyfile(work / name, pending)
        os.replace(pending, out / name)
    print(
        json.dumps(
            dict(
                backbone=270,
                auxiliary=26,
                hashes={
                    name: sha(out / name)
                    for name in (
                        "exp7_host_census.csv",
                        "exp7_backbone_bench.csv",
                        "exp7_nonsp_dags.json",
                    )
                },
            )
        )
    )


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    phase = p.add_mutually_exclusive_group()
    phase.add_argument(
        "--audits-only",
        action="store_true",
        help="Run and store exact census/audits in TMPDIR",
    )
    phase.add_argument(
        "--assemble",
        action="store_true",
        help="Validate completed split phases and publish",
    )
    p.add_argument(
        "--cpus",
        default=",".join(map(str, sorted(os.sched_getaffinity(0)))),
        help="Candidate idle CPUs for a fresh run or audits",
    )
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O: oracle checks use assertions")
    work = Path(os.environ["TMPDIR"]).resolve()
    if work != ROOT / "tmp_e7":
        raise ValueError("Use TMPDIR=the E7 script directory/tmp_e7")
    cpus = list(map(int, args.cpus.split(",")))
    assert cpus and set(cpus) <= os.sched_getaffinity(0)
    assert all(
        os.environ[k] == "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")
    )
    work.mkdir(exist_ok=True)
    if not args.assemble:
        if not args.audits_only:
            if any(work.iterdir()):
                raise FileExistsError("Fresh run requires an empty tmp_e7")
            solver.run_benchmark(work, cpus)
        run_audits(work)
    if not args.audits_only:
        publish(work)


if __name__ == "__main__":
    main()
