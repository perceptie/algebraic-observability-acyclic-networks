"""Read-only checks of the eight plotting extracts against the archived runs."""
import csv
import gzip
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "raw"
RESULTS = ROOT / "experiments/results"
DATA = Path(__file__).resolve().parent.parent / "JCAM/data"


def records(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def raw(name):
    return records(RESULTS / name)


def extract(name):
    return json.loads((DATA / (name + ".json")).read_bytes())


def same(label, observed, source):
    """Compare all selected fields as multisets, preserving multiplicities."""
    keys = sorted(observed[0])
    assert all(sorted(row) == keys for row in observed), label
    def project(rows):
        return Counter(json.dumps([x[k] for k in keys], ensure_ascii=False) for x in rows)
    left, right = project(observed), project(source)
    if left != right:
        raise ValueError((label, len(observed), len(source), str(next(iter(left-right), ""))[:125],
                          str(next(iter(right-left), ""))[:125]))
    print(label, len(observed), "records,", len(keys), "fields")


def main():
    if not __debug__:
        raise SystemExit("Leave Python assertions enabled.")
    e3 = json.loads((RESULTS / "exp3_phase_and_hierarchy.json").read_bytes())["phase"]
    phase, finite = extract("phase"), extract("finite")
    for kind in ("phase", "exact_third", "window_half", "window_p"):
        rows = [x for x in phase if x["kind"] == kind]
        if kind == "phase":
            rows.extend([dict(x, kind=kind) for x in finite["additional"]])
        same("4/S2 " + kind, rows, [x for x in e3 if x["kind"] == kind])
    same("S2 window maxima", finite["error"], records(ROOT / "code/window_errors.csv"))
    e8 = raw("exp8_asymptotic_convergence.csv")
    same("5 saddle", extract("saddle"), [x for x in e8 if x["study"] == "saddle"])
    same("6 recall", extract("ladder"), [x for x in raw("exp6_ladder_summary.csv")
                                        if x["scope"] == "all_radius_rows"])
    cross = extract("cross")
    same("S3 brackets", cross["bracket"], [x for x in e8 if x["study"] == "crossover"])
    fields = ("k", "r", "T_turan_k", "A_arith_finite_k", "U_unrep", "M")
    original = [[int(row[k]) for k in fields] for row in raw("exp3_crossover.csv.gz")
                if row["b"] == "480" and 24 <= int(row["r"]) <= 384]
    assert len(original) == 2888 and sorted(original) == sorted(cross["base"]), "crossover"
    print("S3 counts", len(original), "records,", len(fields), "fields")
    for z in cross["bracket"]:
        assert int(z["r_lo"]) + 1 == int(z["r_hi"])
        assert int(z["turan_minus_arithmetic_lo"]) > 0 > int(z["turan_minus_arithmetic_hi"])
    same("S4 states", extract("states"), raw("exp8_frontier_scaling.csv"))
    trees = extract("tree")
    same("S5 full", trees["repair"], [x for x in raw("exp1_scalability.csv") if x["regime"] == "unit"])
    same("S5 static", trees["static"], [x for x in raw("exp5_online_timing.csv") if x["regime"] == "unit"])
    same("S5 dynamic", trees["dynamic"], raw("exp5_dynamic_timing.csv"))
    series = [{x["seed"]: float(x["time_ms"]) for x in trees["repair"]
               if x["algorithm"] == method and x["L_actual"] == "9999"}
              for method in ("PairGraph-Exact", "TreeRepair-Exact")]
    pair, tree = series
    assert pair.keys() == tree.keys() and len(tree) == 30
    median = statistics.median
    divisor = median(pair.values()) / median(tree.values())
    paired = median(pair[k]/tree[k] for k in tree)
    assert round(divisor, 1) == 88.5 and round(paired, 2) == 88.38
    print("S5 ratio of medians and median paired ratio:", divisor, paired)
    runs = extract("backbone")
    same("S8 backbone", runs, [x for x in raw("exp7_backbone_bench.csv") if x["family"] == "backbone"])
    groups = defaultdict(list)
    for r in runs:
        p, c, b = [float(r[k]) for k in ("pure_dp_s", "cograph_dp_s", "build_s")]
        ratio = (c/p, (c+b)/(p+b), int(r["cograph_dp_peak_states"])/int(r["pure_dp_peak_states"]))
        groups[r["instance_sha256"]].append(ratio)
    assert (len(runs), len(groups)) == (270, 255)
    agg = {k: tuple(map(median, zip(*rows))) for k, rows in groups.items()}
    for k, count, wins in zip((1, 2, 4, 8, 12, 16), (30, 45, 45, 45, 45, 45), (27, 27, 4, 1, 6, 12)):
        ids = {r["instance_sha256"] for r in runs if int(r["kappa"]) == k}
        vals = [agg[i] for i in ids]
        assert len(vals) == count and sum(v[0] < 1 for v in vals) == wins
        print("S8", k, "chords,", len(ids), "inputs,", sum(v[0] < 1 for v in vals), "wins, medians",
              [round(median(v), 4) for v in zip(*vals)])
    print("All eight plotting extracts agree with the recorded fields.")


if __name__ == "__main__":
    main()
