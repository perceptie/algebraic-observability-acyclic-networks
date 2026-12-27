"""E7 exact repair solvers, replayable physical generators, and paired measurements.

Vertices are numbered in topological order. Label IDs are physical edges. Inputs
and outputs use exact integers throughout; times are monotonic wall seconds.
The physical TTSP parse tree is supplied for the backbone family. The other
families use an edge-order tree and have no claimed chord-parameter guarantee.
"""

import argparse
import csv
import hashlib
import json
import os
import random
import sys
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from time import perf_counter, process_time

sys.setrecursionlimit(20000)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def partition_tree(items):
    if not items:
        return None
    if len(items) == 1:
        return items[0]
    mid = len(items) // 2
    return partition_tree(items[:mid]), partition_tree(items[mid:])


def prepare(n, edges, obs, record):
    # All multiplicities are exact, including record tests of nonunit singletons.
    obs = sorted(obs)
    labels = set(obs)
    out = [[] for _ in range(n)]
    for u, v in edges:
        assert u < v
        if (u, v) not in labels:
            out[u].append(v)

    def counts(start):
        ways = [0] * n
        ways[start] = 1
        for u in range(start, n):
            value = ways[u]
            if value:
                for v in out[u]:
                    ways[v] += value
        return ways

    prefix = counts(0)
    suffix = [0] * n
    suffix[-1] = 1
    for u in reversed(range(n - 1)):
        suffix[u] = sum(suffix[v] for v in out[u])
    if not prefix[-1] or any(prefix[u] * suffix[v] == 0 for u, v in obs):
        raise ValueError("missing empty/singleton witness")
    rec = set(record)
    eligible = [e for e in obs if e in rec or prefix[e[0]] * suffix[e[1]] == 1]
    rows = [0] * len(eligible)
    for i, (p, q) in enumerate(eligible):
        ways = counts(q)
        for j in range(i + 1, len(eligible)):
            u, v = eligible[j]
            if ways[u] == suffix[q] * prefix[u]:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
    rbits = sum(1 << i for i, e in enumerate(eligible) if e in rec)
    if any((rows[i] | 1 << i) & rbits != rbits for i in bits(rbits)):
        return None
    keep = [
        i for i, e in enumerate(eligible) if e not in rec and rows[i] & rbits == rbits
    ]
    if keep == list(range(len(eligible))):
        adj = rows
    else:
        # Reindex the induced graph after the protected-record filter.
        adj = [
            sum(1 << k for k, j in enumerate(keep) if rows[i] >> j & 1) for i in keep
        ]
    return [eligible[i] for i in keep], adj


def profile_dp(adj, weights, labels, tree):
    """Boundary DP on any binary leaf hierarchy; a backbone SP hierarchy proves the kappa bound."""
    index = {e: i for i, e in enumerate(labels)}
    allmask = (1 << len(adj)) - 1
    peak = 0
    joins = 0

    def visit(node):
        nonlocal peak, joins
        if node is None:
            return 0, {}
        if isinstance(node, tuple) and len(node) == 2 and isinstance(node[0], int):
            i = index.get(node)
            if i is None:
                return 0, {}
            bit = 1 << i
            states = {allmask ^ bit: (0, 0)}
            if weights[i] >= 0:
                states[adj[i]] = (weights[i], bit)
            peak = max(peak, len(states))
            return bit, states
        a, sa = visit(node[0])
        b, sb = visit(node[1])
        if not a:
            return b, sb
        if not b:
            return a, sa
        mask = a | b
        result = {}
        for left, (wl, kl) in sa.items():
            for right, (wr, kr) in sb.items():
                joins += 1
                if kr & ~left:
                    continue
                ext = left & right & ~mask
                w = wl + wr
                if ext not in result or result[ext][0] < w:
                    result[ext] = (w, kl | kr)
        peak = max(peak, len(result))
        return mask, result

    mask, states = visit(tree)
    assert mask == allmask
    return (*states.get(0, (0, 0)), peak, joins)


def components(mask, adj):
    parts = []
    while mask:
        seen = wave = mask & -mask
        while wave:
            nxt = 0
            for v in bits(wave):
                nxt |= adj[v]
            wave = nxt & mask & ~seen
            seen |= wave
        parts.append(seen)
        mask ^= seen
    return parts


def branch(adj, w, structured, limit=None):
    # Weighted clique. Integrates join/union and weighted true/false twins when enabled.
    full = (1 << len(w)) - 1
    conflict = [full & ~(a | 1 << i) for i, a in enumerate(adj)]
    calls = 0
    prime = 0
    until = perf_counter() + limit if limit is not None else float("inf")

    def solve(mask):
        nonlocal calls, prime
        calls += 1
        if calls % 128 == 0 and perf_counter() > until:
            raise TimeoutError
        if not mask:
            return (0, 0)
        if mask & (mask - 1) == 0:
            v = mask.bit_length() - 1
            return w[v], mask
        if structured:
            ps = components(mask, conflict)
            if len(ps) > 1:
                total = chosen = 0
                for c in ps:
                    a, b = solve(c)
                    total += a
                    chosen |= b
                return total, chosen
            ps = components(mask, adj)
            if len(ps) > 1:
                return max(solve(c) for c in ps)
            # Collapse one adjacent true-twin pair or independent false-twin pair.
            for closed in (False, True):
                seen = {}
                for i in bits(mask):
                    sig = (adj[i] | ((1 << i) if closed else 0)) & mask
                    if sig in seen:
                        j = seen[sig]
                        if not closed:
                            drop = i if w[i] <= w[j] else j
                            return solve(mask ^ (1 << drop))
                        old = w[j]
                        w[j] += w[i]
                        try:
                            val, choice = solve(mask ^ (1 << i))
                        finally:
                            w[j] = old
                        return val, (choice | (1 << i) if choice >> j & 1 else choice)
                    seen[sig] = i
            prime += 1
        # Both variants use identical pivot and complete-graph shortcut.
        v = max(bits(mask), key=lambda j: (conflict[j] & mask).bit_count())
        if not conflict[v] & mask:
            return sum(w[i] for i in bits(mask)), mask
        bit = 1 << v
        x, which = solve(mask & adj[v])
        incumbent = x + w[v], which | bit
        # Dropping v leaves at most the sum of all other available weights.
        # Both variants use this same admissible upper bound.
        rest = mask ^ bit
        if incumbent[0] >= sum(w[i] for i in bits(rest)):
            return incumbent
        return max(incumbent, solve(rest))

    try:
        val, chosen = solve(full)
    except TimeoutError:
        return None, None, calls, prime
    return val, chosen, calls, prime


def oracle(n, edges, obs, record, weight):
    """Enumerate physical paths, then every surviving variable set and every coefficient."""
    idx = {e: i for i, e in enumerate(obs)}
    out = [[] for i in range(n)]
    for e in edges:
        out[e[0]].append((e[1], 1 << idx[e] if e in idx else 0))
    hist = {}

    def dfs(u, mask):
        if u == n - 1:
            hist[mask] = hist.get(mask, 0) + 1
        for v, b in out[u]:
            dfs(v, mask | b)

    dfs(0, 0)
    beta = [hist.get(1 << i, 0) for i in range(len(obs))]
    if not hist.get(0) or 0 in beta:
        raise ValueError("invalid")
    fixed = sum(1 << idx[e] for e in record)
    best = None
    for subset in range(1 << len(obs)):
        if subset & fixed != fixed or any(beta[i] != 1 for i in bits(subset ^ fixed)):
            continue
        m = subset
        while m:
            prod = 1
            for i in bits(m):
                prod *= beta[i]
            if hist.get(m, 0) != prod:
                break
            m = (m - 1) & subset
        if not m:
            val = sum(weight[obs[i]] for i in bits(subset ^ fixed))
            best = val if best is None else max(best, val)
    return best


def check_selection(adj, w, value, choice):
    if value is None:
        return
    assert sum(w[i] for i in bits(choice)) == value
    assert all(choice & ~(adj[i] | 1 << i) == 0 for i in bits(choice))


def kernel_profile(adj, w, labels, tree):
    full = (1 << len(w)) - 1
    conflict = [full & ~(row | 1 << i) for i, row in enumerate(adj)]
    counts = [
        0,
        0,
        0,
        0,
    ]  # cotree nodes, prime DP calls, largest terminal prime, peak DP profiles

    def solve(mask):
        counts[0] += 1
        if not mask:
            return 0, 0
        if mask & (mask - 1) == 0:
            return w[mask.bit_length() - 1], mask
        parts = components(mask, conflict)
        if len(parts) > 1:
            weight = choice = 0
            for part in parts:
                v, c = solve(part)
                weight += v
                choice |= c
            return weight, choice
        parts = components(mask, adj)
        if len(parts) > 1:
            return max(solve(part) for part in parts)
        ids = list(bits(mask))
        counts[1] += 1
        counts[2] = max(counts[2], len(ids))
        if mask == full:
            subJ, subw, sube = adj, w, labels
        else:
            subJ = [
                sum(1 << j for j, u in enumerate(ids) if adj[i] >> u & 1) for i in ids
            ]
            subw = [w[i] for i in ids]
            sube = [labels[i] for i in ids]
        val, c, peak, joins = profile_dp(subJ, subw, sube, tree)
        counts[3] = max(counts[3], peak)
        return val, sum(1 << ids[i] for i in bits(c))

    val, chosen = solve(full)
    return val, chosen, counts


def repair(n, edges, obs, record, weight, tree=None):
    """Return (minimum cost, physical deleted edge set), or None for an infeasible protected record."""
    j = prepare(n, edges, obs, record)
    if j is None:
        return None
    labels, adj = j
    if tree is None:
        tree = partition_tree(edges)
    w = [weight[e] for e in labels]
    if any(v < 0 for v in weight.values()):
        raise ValueError("nonnegative costs required")
    val, chosen, _ = kernel_profile(adj, w, labels, tree)
    check_selection(adj, w, val, chosen)
    deleted = set(obs) - set(record) - {labels[i] for i in bits(chosen)}
    return sum(weight[e] for e in deleted), deleted


def best_transitive_chain(labels, adj, w):
    # labels from prepare() are already sorted by a compatible topological order.
    if not labels:
        return 0, 0
    opt = []
    prev = []
    for j, row in enumerate(adj):
        earlier = row & ((1 << j) - 1)
        k = max(bits(earlier), key=opt.__getitem__, default=None)
        opt.append(w[j] + (0 if k is None else opt[k]))
        prev.append(k)
    j = max(range(len(opt)), key=opt.__getitem__)
    value = opt[j]
    choice = 0
    while j is not None:
        choice |= 1 << j
        j = prev[j]
    return value, choice


def stages(count, k, mode, seed):
    # One spine edge and three detour edges per alternative in each S/P stage.
    rng = random.Random(seed)
    edges = []
    obs = []
    trees = []
    groups = []
    u = 0
    for width in count:
        v = u + 2 * width + 1
        base = (u, v)
        edges.append(base)
        group = []
        children = [base]
        for a in range(width):
            p = u + 2 * a + 1
            gate = (p, p + 1)
            triple = [(u, p), gate, (p + 1, v)]
            edges += triple
            obs.append(gate)
            group.append(gate)
            children.append(partition_tree(triple))
        groups.append(group)
        trees.append(partition_tree(children))
        u = v
    chords = []
    used = set(edges)
    for z in range(k):
        for attempt in range(50000):
            i, j = sorted(
                rng.sample([i for i in range(1, len(groups)) if groups[i]], 2)
            )
            monitored = mode == "mon" or mode == "mix" and z % 2 == 0
            if monitored:
                c = rng.choice(groups[i])[0], rng.choice(groups[j])[1]
            else:
                c = rng.choice(groups[i])[1], rng.choice(groups[j])[0]
            if c in used:
                continue
            used.add(c)
            chords.append(c)
            if monitored:
                obs.append(c)
            break
        else:
            raise RuntimeError("saturated generator")
    return (
        u + 1,
        edges + chords,
        obs,
        [obs[0]],
        partition_tree(trees)
        if not chords
        else (partition_tree(trees), partition_tree(chords)),
    )


def sample_backbone(target, k, mode, seed):
    rng = random.Random(seed)
    # Target spine size exactly, with the final single-edge stages filling any remainder.
    widths = [1]
    size = 4
    while target - size >= 4:
        width = rng.randint(1, min(4, (target - size - 1) // 3))
        widths.append(width)
        size += 1 + 3 * width
    widths += [0] * (target - size)
    # Zero alternatives go at the beginning after the protected record; chord endpoints use nonempty groups.
    if 0 in widths:
        widths = [1] + [0] * widths.count(0) + [w for w in widths[1:] if w]
    return stages(widths, k, mode, seed + 579)


def grid(k):
    edges = []
    obs = []
    for r in range(k):
        for c in range(k):
            u = r * k + c
            if c + 1 < k:
                edges.append((u, u + 1))
            if r + 1 < k:
                e = (u, u + k)
                edges.append(e)
                if 0 < c < k - 1:
                    obs.append(e)
    record = [((k // 2 - 1) * k + k // 2, (k // 2) * k + k // 2)]
    return k * k, edges, obs, record, partition_tree(edges)


def layered(layers, width, seed):
    rng = random.Random(seed)
    widths = [1] + [rng.randint(2, width) for _ in range(layers)]
    n, edges, obs, record, tree = stages(widths, 0, "hid", seed)
    ptr = 0
    groups = []
    for w in widths:
        groups.append(obs[ptr : ptr + w])
        ptr += w
    extra = []
    for i in range(1, len(groups)):
        for j in range(i + 1, min(len(groups), i + 4)):
            for a in groups[i]:
                for b in groups[j]:
                    if rng.random() < 0.23:
                        extra.append((a[1], b[0]))
    return (
        n,
        edges + extra,
        obs,
        record,
        (tree, partition_tree(extra)) if extra else tree,
    )


def reducible(n, edges):
    inc = [set() for _ in range(n)]
    out = [set() for _ in range(n)]
    for u, v in edges:
        inc[v].add(u)
        out[u].add(v)
    todo = deque(v for v in range(1, n - 1) if len(inc[v]) == len(out[v]) == 1)
    removed = 0
    while todo:
        v = todo.popleft()
        if len(inc[v]) != 1 or len(out[v]) != 1:
            continue
        u = inc[v].pop()
        w = out[v].pop()
        out[u].remove(v)
        inc[w].remove(v)
        out[u].add(w)
        inc[w].add(u)
        removed += 1
        for z in (u, w):
            if 0 < z < n - 1 and len(inc[z]) == len(out[z]) == 1:
                todo.append(z)
    return removed == n - 2 and out[0] == {n - 1}


def adjacent(h, width, seed):
    rng = random.Random(seed)
    levels = [list(range(1 + i * width, 1 + (i + 1) * width)) for i in range(h)]
    t = 1 + h * width
    e = [(0, v) for v in levels[0]] + [(u, t) for u in levels[-1]]
    o = []
    for i, (a, b) in enumerate(zip(levels, levels[1:])):
        for j, u in enumerate(a):
            for k, v in enumerate(b):
                if j == k:
                    e.append((u, v))
                    continue
                x = rng.random()
                if x < 0.33:
                    ed = (u, v)
                    e.append(ed)
                    if x >= 0.025:
                        o.append(ed)
    middle = [ed for ed in o if ed[0] in levels[(h - 1) // 2]]
    s = [rng.choice(middle if middle else o)]
    return t + 1, e, o, s, partition_tree(e)


KAPPAS = (1, 2, 4, 8, 12, 16)
MODES = {"monitored": "mon", "unmonitored": "hid", "mixed": "mix"}
CAP = 0.50


def cases():
    """Common random numbers pair the modes and nested chord prefixes within a replicate."""
    out = []
    for size in (1000, 2500, 5000):
        for replicate in range(5):
            seed = 61000 + size + 100003 * replicate
            for k in KAPPAS:
                for mode in MODES:
                    out.append(("backbone", size, k, mode, replicate + 1, seed))
    out += [("grid", k, 0, "interior_vertical", 0, 77 + k) for k in (4, 5, 6, 8, 10)]
    out += [
        ("layered", h, 0, "random", i, s)
        for h in (6, 10, 16, 24)
        for i, s in enumerate((811, 812, 813), 1)
    ]
    out += [
        ("adjacent", h, 0, "random", i, s)
        for h in (5, 8, 12)
        for i, s in enumerate((431, 432, 433), 1)
    ]
    return out


def fingerprint(n, edges, obs, record, weights, tree):
    data = [n, edges, obs, record, [weights[e] for e in obs], tree]
    return hashlib.sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest()


def measure(case):
    family, size, k, mode, replicate, seed = case
    if family == "backbone":
        data = sample_backbone(size, k, MODES[mode], seed)
    elif family == "grid":
        data = grid(size)
    elif family == "layered":
        data = layered(size, {6: 4, 10: 5, 16: 6, 24: 7}[size], seed)
    else:
        data = adjacent(size, {5: 4, 8: 6, 12: 8}[size], seed)
    n, edges, obs, record, tree = data
    assert len(edges) == len(set(edges))
    assert len(obs) == len(set(obs)) and set(record) <= set(obs) <= set(edges)
    row = dict(
        family=family,
        size=size,
        kappa=k if family == "backbone" else None,
        mode=mode,
        replicate=replicate,
        seed=seed,
        n=n,
        m=len(edges),
        observed=len(obs),
        record_size=len(record),
    )
    if family == "backbone":
        base, chords = edges[:size], edges[size:]
        assert len(chords) == k
        base_ok = reducible(n, base)
        host_nonsp = not reducible(n, edges)
        singles = sum(not reducible(n, base + [e]) for e in chords)
        assert base_ok and host_nonsp and singles == k
        monitored = sum(e in set(obs) for e in chords)
        assert (
            monitored == {"monitored": k, "unmonitored": 0, "mixed": (k + 1) // 2}[mode]
        )
        row.update(
            backbone_sp=int(base_ok),
            host_nonsp=int(host_nonsp),
            single_chords_nonsp=singles,
            monitored_chords=monitored,
        )
    rng = random.Random(seed + 7921)
    weights = {e: rng.randint(1, 19) for e in obs}
    row["instance_sha256"] = fingerprint(n, edges, obs, record, weights, tree)
    affinity = os.sched_getaffinity(0)
    assert len(affinity) == 1
    row.update(cpu=min(affinity), started_utc=datetime.now(timezone.utc).isoformat())
    wall = perf_counter()
    cpu = process_time()
    start = perf_counter()
    labels, adj = prepare(n, edges, obs, record)
    row.update(build_s=perf_counter() - start, eligible=len(labels))
    w = [weights[e] for e in labels]
    total = sum(weights[e] for e in obs if e not in record)
    row["outside_record_weight"] = total
    methods = ["pure_dp", "cograph_dp", "red_bb", "naive_bb"]
    if family == "backbone" and mode == "monitored":
        methods.append("monitored_chain")
    order_seed = 1009 * seed + 31 * size + 7 * k + sum(map(ord, mode))
    random.Random(order_seed).shuffle(methods)
    row["solver_order"] = " ".join(methods)
    for method in methods:
        start = perf_counter()
        if method == "pure_dp":
            value, chosen, peak, joins = profile_dp(adj, w, labels, tree)
            row.update(pure_dp_peak_states=peak, pure_dp_merge_pairs=joins)
        elif method == "cograph_dp":
            value, chosen, stats = kernel_profile(adj, w, labels, tree)
            row.update(
                cograph_dp_peak_states=stats[3],
                cotree_nodes=stats[0],
                prime_dp_calls=stats[1],
                largest_prime=stats[2],
            )
        elif method == "monitored_chain":
            value, chosen = best_transitive_chain(labels, adj, w)
        else:
            value, chosen, nodes, _ = branch(adj, w[:], method == "red_bb", CAP)
            row[method + "_completed"] = int(value is not None)
            row[method + "_nodes"] = nodes
        row[method + "_s"] = perf_counter() - start
        check_selection(adj, w, value, chosen)
        row[method + "_cost"] = None if value is None else total - value
    assert row["pure_dp_cost"] == row["cograph_dp_cost"]
    if "monitored_chain_cost" in row:
        assert row["monitored_chain_cost"] == row["pure_dp_cost"]
    for method in ("red_bb", "naive_bb"):
        if row[method + "_completed"]:
            assert row[method + "_cost"] == row["pure_dp_cost"]
    row.update(cpu_s=process_time() - cpu, wall_s=perf_counter() - wall)
    return row


def bench_shard(arg):
    cpu, chunk, work = arg
    os.sched_setaffinity(0, {cpu})
    for index, case in chunk:
        row = measure(case)
        path = work / f"row-{index:03d}.json"
        pending = path.with_suffix(".part")
        pending.write_text(json.dumps(row))
        pending.replace(path)
    return len(chunk)


def run_benchmark(work, cpus):

    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    assert cpus and set(cpus) <= os.sched_getaffinity(0)
    assert all(
        os.environ.get(k) == "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")
    )
    assert Path(os.environ["TMPDIR"]).resolve() == work.resolve()
    work.mkdir(exist_ok=True)
    if (work / "benchmark.json").exists() or list(work.glob("row-*.json")):
        raise FileExistsError("Use an empty, dedicated work directory")
    started = datetime.now(timezone.utc).isoformat()
    t = perf_counter()
    from exp1_algorithm_benchmark import idle_cores
    chosen, _ = idle_cores(cpus, int(os.environ.get("BENCH_TIMING_WORKERS", "1")))
    # Interleave sizes and replicates deterministically to balance the long-tail runs.
    tasks = list(enumerate(cases()))
    random.Random(7210391).shuffle(tasks)
    shards = [(cpu, tasks[i :: len(chosen)], work) for i, cpu in enumerate(chosen)]
    with ProcessPoolExecutor(max_workers=len(chosen)) as pool:
        assert sum(pool.map(bench_shard, shards)) == len(tasks)
    info = dict(
        started_utc=started,
        finished_utc=datetime.now(timezone.utc).isoformat(),
        wall_s=perf_counter() - t,
        worker_cpus=chosen,
        requested_cpus=cpus,
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        cases=len(tasks),
    )
    (work / "benchmark.json").write_text(json.dumps(info))
    return info


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--cpus",
        default=",".join(map(str, sorted(os.sched_getaffinity(0)))),
        help="Idle candidate CPUs inside the assigned mask",
    )
    p.add_argument(
        "--work", type=Path, default=Path(os.environ.get("TMPDIR", "tmp_e7"))
    )
    args = p.parse_args()
    print(
        json.dumps(run_benchmark(args.work, list(map(int, args.cpus.split(","))))),
        flush=True,
    )
