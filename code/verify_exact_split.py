"""Independent scans for the finite two-candidate theorem, followed by E8 replay."""

import csv
import sys
from pathlib import Path
from math import comb
from exact_split import FixedRadius, maximum, candidates, certify, saddle_floor
from path_counts import display, parse_count
from benchmark_split import short_interval

ROOT = Path(__file__).resolve().parents[1]


def scan(limit):
    # Build partition products by trying every first part. No residue formula.
    top = 4 * limit + 6
    g = [1]
    for n in range(1, top + 1):
        g.append(max(i * g[n - i] for i in range(1, n + 1)))
    tests = one = two = ties = intervals = periodic = early = stable = 0
    h = [1] * (top + 1)
    for r in range(limit + 1):
        if r:
            # Pascal's identity, with the previous radius kept in memory.
            prev = h
            h = [1]
            for t in range(1, top + 1):
                h.append(h[-1] + prev[t - 1])
        if r >= 3:
            k = saddle_floor(r)
            assert 3 * (k - r) ** 3 < k**3 and (k + 1) ** 3 < 3 * (k + 1 - r) ** 3
            k += int(r == 3)
            assert h[k - 2] > 3 * h[k - 5] and h[k] < 3 * h[k - 3]
            table = FixedRadius(r)
            assert k == table.k
            answers = []
            assert h[3 * r - 4] > 2 * comb(3 * r - 4, r)
            assert (h[3 * r - 3] < 2 * comb(3 * r - 3, r)) == (r >= 6)
        for b in range(1, 4 * r + 7):
            values = [g[b - t] * h[t] for t in range(b)]
            m = max(values)
            splits = tuple(t for t, v in enumerate(values) if v == m)
            assert (m, splits) == maximum(b, r), (b, r, (m, splits), maximum(b, r))
            tests += 1
            if r >= 3:
                assert short_interval(b, r) == (m, splits), (b, r)
                intervals += 1
                assert table.maximum(b) == (m, splits), (b, r)
                answers.append((m, splits))
                if b >= k:
                    assert maximum(b + 3, r) == (3 * m, splits)
                    periodic += 1
                size = len(candidates(b, r))
                assert 1 <= size <= 2
                one += size == 1
                two += size == 2
                ties += len(splits) > 1
        if r >= 3:
            # Recover the first stable value and the first stable optimizer set
            # directly from all pairs b and b+3 in the full scans.
            unstable_value = unstable_pair = 0
            for b, ((m, opt), (m3, opt3)) in enumerate(zip(answers, answers[3:]), 1):
                assert m3 >= 3 * m
                if m3 != 3 * m:
                    unstable_value = b
                if (m3, opt3) != (3 * m, opt):
                    unstable_pair = b
            assert table.value_start == unstable_value + 1
            assert table.start == unstable_pair + 1
            assert k - 1 <= table.value_start <= table.start <= k
            stable += 1
            early += table.start < k
    print(f"Complete values and argmax sets: {tests} (0<=r<={limit}, 1<=b<=4r+6)")
    print(f"Exact period checks for b>=K: {periodic}")
    print(f"Fixed-radius lookups: {intervals}. First stable budgets: {stable}, of which {early} at K-1.")
    print(f"Short-interval comparisons with a complete scan: {intervals}")
    print(f"r>=3: {one} single candidates, {two} double candidates, {ties} tied maxima")


def replay():
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)  # local, known integer table
    count = 0
    with (ROOT / "experiments/results/exp8_asymptotic_convergence.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            if row["study"] != "saddle":
                continue
            b, r = int(row["b"]), int(row["r"])
            value, choices = maximum(b, r)
            assert FixedRadius(r).maximum(b) == (value, choices)
            assert value == int(row["M"]) and int(row["maximizing_t"]) in choices
            count += 1
    assert count == 12
    for b in range(9, 301, 3):
        h = 3 ** ((b - 6) // 3)
        assert certify(b, 2, 21 * h) == (False, True)
        assert certify(b, 2, 20 * h) == (False, False)
        assert certify(b, 2, 21 * h + 1) == (True, True)
        assert certify(b, 2, 20 * h + 1) == (False, True)
        for score in (21 * h, 20 * h):
            try:
                certify(b, 2, float(score))
            except TypeError:
                pass
            else:
                raise AssertionError("certify accepted a floating-point count")
    assert maximum(9, 3)[0] == 128 and maximum(12, 3)[0] == 390
    for offset, (r, b) in enumerate([(12, 41), (4, 16), (3, 14), (3, 12)], start=-4):
        assert maximum(b, r)[1] == (saddle_floor(r) + int(r == 3) + offset,)
    assert maximum(24, 5) == (133488, (15,))
    long_count = maximum(32772, 8192)[0]
    assert parse_count(display(long_count)) == long_count
    assert certify(32772, 8192, long_count) == (True, True)
    print(
        f"Rejected 196 floating-point inputs. Exact input round trip: {len(display(long_count))} digits."
    )
    print(f"E8 dyadic values and recorded maximizers: {count}. Radius-two margins: 392.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    scan(256)
    replay()
