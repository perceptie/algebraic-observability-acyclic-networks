"""Reconstruct the article's empirical summaries from the archived observations.

Use without -O. No timing runs and no files are written. E8 log-gamma decisions
come from the original platform and are not portable evaluations of libm.
"""

import csv
import gzip
import json
import math
from collections import defaultdict
from statistics import median, mean
from pathlib import Path

from exact_split import maximum

DATA = Path(__file__).resolve().parents[1] / "experiments" / "results"


def read(name):
    with (gzip.open if name.endswith(".gz") else open)(DATA / name, "rt", encoding="utf-8") as stream:
        if ".json" in name:
            return json.load(stream)
        return list(csv.DictReader(stream))


def quantile(seq, f):
    data = sorted(seq)
    pos = f * (len(data) - 1)
    lo = int(pos)
    return data[lo] + (pos - lo) * (data[math.ceil(pos)] - data[lo])


def stats(seq):
    data = list(seq)
    return f"{median(data):.6g} [{quantile(data, 0.25):.6g}, {quantile(data, 0.75):.6g}]"


def rounding():
    print(
        "Tables 2, S1. Ties, then (first failure budget, count) for division, ratio product, cross product, lgamma"
    )
    rows = read("exp8_float64_failure.csv")
    for tree, radius in ((True, "2"), (False, "2"), (False, "unrestricted")):
        for level in ("21/22", "10/11"):
            nu, mu = map(int, level.split("/"))
            selected = [
                v
                for v in rows
                if v["test"] == "rounding"
                and v["radius"] == radius
                and v["threshold"] == level
                and (not tree or int(v["b"]) % 3 == 0)
            ]
            assert len(selected) == (98 if tree else 292)
            outcomes = [[] for _ in range(4)]
            ties = 0
            for v in selected:
                C, M, b, r = map(lambda k: int(v[k]), ("C", "M", "b", "r"))
                assert M == maximum(b, r)[0] and C == nu * M // mu and not int(v["exact_certified"])
                x, y, t = float(C), float(M), float(nu / mu)
                if tree:
                    assert nu * M == mu * C and int(v["capped_dp_distance"]) in (1, 2)
                bad = [x / y > t, x > t * y, mu * x > nu * y, bool(int(v["lgamma_fp"]))]
                eq = mu * C < nu * M and x / y == t
                assert eq == int(v["strict_below_tie"])
                assert bad[:2] == [bool(int(v[key])) for key in ("division_fp", "multiplication_fp")]
                ties += eq
                for j, flag in enumerate(bad):
                    if flag:
                        outcomes[j].append(b)
            print(
                "tree" if tree else "all",
                radius,
                level,
                ties,
                *[(min(v, default=None), len(v)) for v in outcomes],
            )
    boundary = 2**1024 - 2**970
    for v in rows:
        if v["test"] != "overflow":
            continue
        b = int(v["b"])

        def value(x):
            return maximum(x, x - 2 if v["radius"] == "unrestricted" else int(v["r"]))[0]

        assert value(b - 1) == int(v["previous_M"]) < boundary <= value(b) == int(v["M"])
        print("overflow", v["radius"], b)


def ladder():
    print("Table S2. Positives, cutoff TP and recall, membership TP and recall")
    data = read("exp6_ladder_summary.csv")
    top = [v for v in data if v["scope"] == "all_radius_rows"]
    assert len(top) == 33 and len(set((v["level"], v["target"]) for v in top)) == 33
    for v in top:
        sub = [
            x
            for x in data
            if x["level"] == v["level"]
            and x["target"] == v["target"]
            and x["scope"] in ("2", "3", "4", "6")
        ]
        assert len(sub) == 4 and int(v["total"]) == 432000
        for key in (
            "positive",
            "TP",
            "FP",
            "TN",
            "FN",
            "ceiling_TP",
            "ceiling_FP",
            "ceiling_TN",
            "ceiling_FN",
        ):
            assert int(v[key]) == sum(int(x[key]) for x in sub)
        pos = int(v["positive"])
        output = []
        for prefix in ("", "ceiling_"):
            tp = int(v[prefix + "TP"])
            assert int(v[prefix + "FP"]) == 0 and tp + int(v[prefix + "FN"]) == pos
            assert math.isclose(100 * tp / pos, float(v[prefix + "recall_pct"]))
            output.extend((tp, f"{100 * tp / pos:.2f}"))
        print(v["level"], v["target"], pos, *output)


def tree_costs():
    print("Tables 3, S3. Median [Q1, Q3] at 999999 nodes")
    e1 = read("exp1_scalability.csv")
    e5 = read("exp5_timing_samples.json.gz")
    for record in e5["online"]:
        row = record["row"]
        for key in ("sorted", "unsorted"):
            sample = record[key + "_median_ns"]
            assert len(sample) == 200 and median(sample) / 1000 == row["online_" + key + "_us"]
        for baseline in ("cost", "full"):
            assert len(record["pairs"]) == 5
            for p in record["pairs"]:
                assert record["unsorted_median_ns"][p["index"]] == p["online_ns"]
            assert (
                median(p[baseline + "_ns"] / p["online_ns"] for p in record["pairs"])
                == row["paired_speedup_" + baseline]
            )
    for record in e5["dynamic"]:
        row = record["row"]
        assert len(record["raw_ns"]) == row["steps"] == 2000
        # The dynamic experiment converts every step to microseconds before aggregation.
        assert median(v / 1000 for v in record["raw_ns"]) == row["median_us"]
    assert (len(e5["online"]), len(e5["dynamic"])) == (240, 45)
    for regime in ("unit", "heterogeneous"):
        full = [
            float(v["time_ms"]) / 1000
            for v in e1
            if v["regime"] == regime
            and v["L_actual"] == "999999"
            and v["algorithm"] == "TreeRepair-Exact"
        ]
        assert len(full) == 30
        print(regime, "full s", stats(full))
        for m in (1, 5, 20, 100):
            group = [
                v
                for v in e5["online"]
                if v["row"]["L"] == 999999 and v["row"]["regime"] == regime and v["row"]["m"] == m
            ]
            assert len({v["row"]["tree_seed"] for v in group}) == len(group) == 10
            if m == 1:
                print("build s", stats(v["row"]["prep_s"] for v in group))
                for base in ("cost", "full"):
                    be = [
                        math.ceil(v["row"]["prep_s"] * 1e9 / (p[base + "_ns"] - p["online_ns"]))
                        for v in group
                        for p in v["pairs"]
                    ]
                    print(
                        base,
                        "paired speedup",
                        median(v["row"]["paired_speedup_" + base] for v in group),
                        "break-even",
                        min(be),
                        max(be),
                        "pairs",
                        len(be),
                    )
            print(
                "query us",
                m,
                *[stats(v["row"]["online_" + s + "_us"] for v in group) for s in ("unsorted", "sorted")],
            )
    dy = [v for v in e5["dynamic"] if v["row"]["L"] == 999999]
    for kind in sorted(set(v["row"]["operation"] for v in dy)):
        group = [v for v in dy if v["row"]["operation"] == kind]
        assert len(group) == 5
        print(
            kind,
            "build s",
            median(v["row"]["total_build_s"] for v in group),
            "pooled us",
            stats(v / 1000 for d in group for v in d["raw_ns"]),
            "tree medians us",
            stats(v["row"]["median_us"] for v in group),
        )


def interventions():
    print("Table S4. Heterogeneous excess (percent), erasure outcomes")
    gaps = read("exp1_gaps.csv.gz")
    for kind in ("Greedy-Degree", "Greedy-WeightRatio"):
        e = [
            100 * (int(v["cost"]) - int(v["optimal_cost"])) / int(v["optimal_cost"])
            for v in gaps
            if v["regime"] == "heterogeneous" and v["algorithm"] == kind
        ]
        assert len(e) == 1800 and min(e) >= 0
        print(
            kind,
            *(
                f"{x:.2f}"
                for x in (100 * sum(v > 0 for v in e) / len(e), mean(e), quantile(e, 0.95), max(e))
            ),
        )
    report = read("exp5_sublinear_dynamic_erasure.json")["interventions"]
    for kind in ("unit", "heterogeneous"):
        v = report[kind]
        counts = [
            v[k] for k in ("both_infinite", "only_deletion_finite", "strict_finite", "equal_finite")
        ]
        assert sum(counts) == v["records"] and v["erasure_cheaper"] == v["hybrid_difference"] == 0
        print(kind, *counts)


def backbones():
    print("Table S5. Median solver ms, peak states, branch-and-bound completions")
    data = read("exp7_backbone_bench.csv")
    assert len(data) == 296
    runs = [v for v in data if v["family"] == "backbone"]
    assert len(runs) == 270 and len(set(v["instance_sha256"] for v in runs)) == 255
    for v in runs:
        assert v["cograph_dp_cost"] == v["pure_dp_cost"]
        if v["monitored_chain_cost"]:
            assert v["pure_dp_cost"] == v["monitored_chain_cost"]
        if int(v["red_bb_completed"]):
            assert v["pure_dp_cost"] == v["red_bb_cost"]
    for k in ("1", "2", "4", "8", "12", "16", "all"):
        group = [v for v in runs if k == "all" or v["kappa"] == k]
        assert len(group) == (270 if k == "all" else 45)
        times = [
            median(float(v[mode + "_s"]) * 1000 for v in group if v[mode + "_s"])
            for mode in ("pure_dp", "cograph_dp", "monitored_chain")
        ]
        peak = [max(int(v[m + "_dp_peak_states"]) for v in group) for m in ("pure", "cograph")]
        done = [sum(int(v[m + "_bb_completed"]) for v in group) for m in ("red", "naive")]
        print(k, *(f"{t:.2f}" for t in times), *peak, *done)
        if k == "all":
            print("Common construction ms", median(1000 * float(v["build_s"]) for v in group))
            continue
        for mode in ["all", "unmonitored", "monitored", "mixed"] if k == "16" else ["all"]:
            by_input = defaultdict(list)
            for v in group:
                if mode != "all" and v["mode"] != mode:
                    continue
                c, p, g = [float(v[key]) for key in ("cograph_dp_s", "pure_dp_s", "build_s")]
                by_input[v["instance_sha256"]].append(
                    (
                        c / p,
                        (c + g) / (p + g),
                        int(v["cograph_dp_peak_states"]) / int(v["pure_dp_peak_states"]),
                    )
                )
            data = [[median(row[i] for row in obs) for obs in by_input.values()] for i in range(3)]
            print(
                mode,
                "inputs",
                len(by_input),
                "faster",
                sum(v < 1 for v in data[0]),
                "medians for solver, with build, states",
                *(f"{median(col):.6g}" for col in data),
            )
    print("Table S6. Fixed-order host census")
    records = read("exp7_host_census.csv")
    for v in records:
        if v["scope"] in ("order", "all_orders"):
            hosts = [
                x
                for x in records
                if x["scope"] == "host" and (v["scope"] == "all_orders" or v["n"] == x["n"])
            ]
            fields = "hosts nonsp placements monitored_placements C_gt_M_placements queries C_gt_M_queries".split()
            assert all(int(v[k]) == sum(int(x[k]) for x in hosts) for k in fields)
            print(v["n"] or "all", *(v[k] for k in fields))


def slope(data, x, y):
    u = [math.log(float(row[x])) for row in data]
    v = [math.log(float(row[y])) for row in data]
    a, b = mean(u), mean(v)
    return sum((i - a) * (j - b) for i, j in zip(u, v)) / sum((i - a) ** 2 for i in u)


def scaling():
    rows = read("exp8_asymptotic_convergence.csv")
    print("Figures 4, 5 and S2. Log-log slopes")
    for tag, scale in (("saddle", "r"), ("window_saddle", "r"), ("window_central", "b")):
        grp = sorted([v for v in rows if v["study"] == tag], key=lambda v: int(v[scale]))
        assert len(grp) == (12 if tag == "saddle" else 9)
        for metric in ("error", "lattice_corrected_error", "rich_error"):
            points = [v for v in grp if v[metric]]
            if points:
                print(
                    tag,
                    metric,
                    len(points),
                    f"all {slope(points, scale, metric):.5f}, last five {slope(points[-5:], scale, metric):.5f}",
                )
    grid = read("exp8_frontier_scaling.csv")
    assert len(grid) == 15 and sum(int(v["false_positives"]) for v in grid) == 0
    print(
        "Figure S4. Witness records, tests and positives",
        *(
            sum(int(v[k]) for v in grid)
            for k in ("oracle_rows", "certificate_checks", "certificate_positives")
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    rounding()
    ladder()
    tree_costs()
    interventions()
    backbones()
    scaling()
