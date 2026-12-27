"""Compare the two-candidate rule with a short interval and an incremental scan.

No dependency outside Python's standard library. Use --run FILE for a new
timing run (new files only), or --check to verify the shipped measurements,
including all maximizing splits, without comparing machine-specific times.
"""

import argparse
import hashlib
import json
import platform
import subprocess
import time
from datetime import datetime, timezone
from itertools import permutations
from math import comb
from pathlib import Path
from statistics import median, quantiles

from exact_split import as_integer, maximum, partition, prefix_with_last, saddle_floor

HERE = Path(__file__).resolve().parent
PLAN = [(32, 1024), (128, 256), (512, 48), (2048, 4), (8192, 1)]
BLOCKS = 12


def progression_scan(b, r):
    """Advance a single Pascal sum. Only evaluate products at progression peaks.

    When n>=2 the weight changes by exactly 3 at distance three.
    H(t+3)/H(t) decreases weakly, including the initial binary run.
    A strict decrease on any progression therefore ends the scan globally.
    """
    b, r = as_integer(b), as_integer(r)
    if b < 1 or r < 0:
        raise ValueError("positive b and nonnegative r required")
    if b == 1:
        return 1, (0,)
    if r >= b - 2:
        return 1 << (b - 1), (b - 2, b - 1) if r >= b - 1 else (b - 2,)
    # n=1 loses to n=2, and 2**t g(b-t) increases through t=r.
    h = 1 << r
    last = 1
    records = [[] for _ in range(3)]
    for t in range(r, b - 1):
        group = records[t % 3]
        if group:
            previous = 3 * group[-1][1]
            if h < previous:
                break
            if h > previous:
                group.clear()
        group.append((t, h))
        if t < b - 2:
            h = 2 * h - last
            last = last * (t + 1) // (t + 1 - r)
    peaks = [(t, partition(b - t) * value) for group in records for t, value in group]
    best = max(value for _, value in peaks)
    return best, tuple(sorted(t for t, value in peaks if value == best))


def short_interval(b, r):
    """Apply the general mode bound with the budget clipped as in S1, for r >= 3.

    This is a consequence of the Glasby–Paseman bound, not a solver from their paper.
    The n=1 plateau is checked separately. For n >= 2 the interval has at most nine
    consecutive points. Adjacent values use Pascal updates from one short prefix.
    """
    b, r = as_integer(b), as_integer(r)
    if b < 1 or r < 3:
        raise ValueError("need b >= 1 and r >= 3")
    if b == 1:
        return 1, (0,)
    if r >= b - 2:
        return 1 << (b - 1), (b - 2, b - 1) if r >= b - 1 else (b - 2,)
    k = saddle_floor(r)
    lo, hi = max(r, min(k - 7, b - 4)), min(k + 1, b - 2)
    h, last = prefix_with_last(lo, r)
    # Remove the common power of three so only one large product is needed.
    common = (b - hi - 2) // 3
    best, points = -1, []
    for t in range(lo, hi + 1):
        score = partition(b - t - 3 * common) * h
        if score > best:
            best, points = score, [t]
        elif score == best:
            points.append(t)
        if t < hi:
            h = 2 * h - last
            last = last * (t + 1) // (t + 1 - r)
    return 3**common * best, tuple(points)


ORDERS = list(permutations((maximum, short_interval, progression_scan))) * 2
assert len(ORDERS) == BLOCKS


def digest(value):
    return hashlib.sha256(value).hexdigest()


def fingerprints():
    return {
        name: digest((HERE / name).read_bytes()) for name in ("benchmark_split.py", "exact_split.py")
    }


def preflight():
    # Verify the baseline itself against an explicit optimization.
    nchecks = 0
    for r in range(33):
        for b in range(1, 4 * r + 7):
            values = [partition(b - t) * sum(comb(t, j) for j in range(min(t, r) + 1)) for t in range(b)]
            score = max(values)
            target = score, tuple(i for i, v in enumerate(values) if v == score)
            assert target == progression_scan(b, r) == maximum(b, r)
            if r >= 3:
                assert short_interval(b, r) == target
            nchecks += 1
    return nchecks


def cases():
    for r, repetitions in PLAN:
        for b in (2 * r + 2, 3 * r + 2, 4 * r + 4):
            yield r, b, repetitions


def signature(b, r):
    value, points = maximum(b, r)
    assert progression_scan(b, r) == short_interval(b, r) == (value, points)
    size = value.bit_length()
    return {
        "maximizing_t": list(points),
        "M_bits": size,
        "M_unsigned_big_endian_sha256": digest(value.to_bytes((size + 7) // 8, "big")),
    }


def paired(b, r, reps):
    pair = []
    for order in ORDERS:
        row = {}
        for f in order:
            start = time.process_time_ns()
            for _ in range(reps):
                result = f(b, r)
            row[f.__name__] = time.process_time_ns() - start
            assert result[0] > 0
        pair.append(row)
    return pair


def run(checks):
    cpu = platform.processor() or platform.machine()
    if platform.system() == "Darwin":
        cpu = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    header = {
        "date_utc": datetime.now(timezone.utc).isoformat(),
        "system": platform.system(),
        "release": platform.mac_ver()[0] or platform.release(),
        "machine": platform.machine(),
        "cpu": cpu,
        "runtime": platform.python_implementation() + " " + platform.python_version(),
        "clock": "process_time_ns",
        "unit": "ns per block",
        "order": "all six permutations twice",
        "orders": [[f.__name__ for f in order] for order in ORDERS],
        "load": "shared workstation, unpinned process",
        "warmup": "one call per method and case via signature, after small exhaustive check",
        "sources": fingerprints(),
        "preflight": checks,
        "blocks": BLOCKS,
        "data": [],
    }
    for r, b, reps in cases():
        row = {"r": r, "b": b, "calls_per_block": reps, **signature(b, r)}
        row["times"] = paired(b, r, reps)
        header["data"].append(row)
    return header


def check(report, checks):
    assert report["sources"] == fingerprints() and checks == report["preflight"]
    assert report["blocks"] == BLOCKS and len(report["data"]) == len(list(cases()))
    assert report["orders"] == [[f.__name__ for f in order] for order in ORDERS]
    print("r b M_bits direct_us window_us scan_us W/D S/D W/D_Q1 W/D_Q3 S/D_Q1 S/D_Q3")
    for (r, b, reps), row in zip(cases(), report["data"]):
        assert (row["r"], row["b"], row["calls_per_block"]) == (r, b, reps)
        for k, v in signature(b, r).items():
            assert row[k] == v
        values = row["times"]
        assert len(values) == BLOCKS
        for i, t in enumerate(values):
            assert set(t) == set(report["orders"][i])
            assert all(isinstance(x, int) and x > 0 for x in t.values())
        medians = [
            median(t[k] for t in values) / reps / 1000
            for k in ("maximum", "short_interval", "progression_scan")
        ]
        ratios, quartiles = [], []
        for k in ("short_interval", "progression_scan"):
            rel = [t[k] / t["maximum"] for t in values]
            ratios.append(median(rel))
            quartiles.extend(quantiles(rel, method="inclusive")[::2])
        print(r, b, row["M_bits"], *(f"{x:.5f}" for x in medians + ratios + quartiles))
    print(
        f"PASS {checks} preflight cases and {len(report['data'])} timed inputs, {BLOCKS} matched triples each."
    )


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--run", type=Path, metavar="FILE")
    mode.add_argument("--check", nargs="?", type=Path, const=HERE / "split_timings.json")
    args = parser.parse_args()
    checks = preflight()
    if args.run:
        if args.run.exists():
            raise FileExistsError(args.run)
        data = run(checks)
        check(data, checks)
        with args.run.open("x", encoding="utf-8") as f:
            json.dump(data, f, ensure_ascii=False, indent=2)
            f.write("\n")
    else:
        check(json.loads(args.check.read_text(encoding="utf-8")), checks)


if __name__ == "__main__":
    main()
