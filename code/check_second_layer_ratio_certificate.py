#!/usr/bin/env python3
"""Finite exact certificate for the scalar second-layer ratio.

The accompanying note proves a 4r+2 maximizer window for both M and T and
periodicity after b >= 4r+4.  This script checks the remaining radii
r=2,...,14 and the finite budget range b=4,...,4r+6 using integer arithmetic.
It is an arithmetic certificate, not a substitute for the window proof.
"""

from fractions import Fraction
from functools import lru_cache
from math import comb
import json


def g(n: int) -> int:
    if n < 1:
        raise ValueError(n)
    if n <= 4:
        return n
    q, rem = divmod(n, 3)
    if rem == 0:
        return 3 ** q
    if rem == 1:
        return 4 * 3 ** (q - 1)
    return 2 * 3 ** q


@lru_cache(maxsize=None)
def H(r: int, t: int) -> int:
    if r < 0 or t < 0:
        return 0
    return sum(comb(t, j) for j in range(min(r, t) + 1))


def J(r: int, t: int) -> int:
    return H(r, t) - 2 * H(r - 2, t - 2) + H(r - 3, t - 3)


def argmax_M(r: int, b: int) -> tuple[int, list[int]]:
    values = [(g(b - t) * H(r, t), t) for t in range(b)]
    best = max(value for value, _ in values)
    return best, [t for value, t in values if value == best]


def argmax_T(r: int, b: int) -> tuple[int, list[int]]:
    values = [(g(b - t) * J(r, t), t) for t in range(3, b)]
    best = max(value for value, _ in values)
    return best, [t for value, t in values if value == best]


def main() -> None:
    # Independently recover partition products from the choice of first part.
    dynamic = [1]
    for n in range(1, 63):
        dynamic.append(max(k*dynamic[n-k] for k in range(1, n+1)))
        if dynamic[n] != g(n):
            raise ValueError(f"Partition product differs at n={n}")
    rows = []
    equality = []
    for r in range(2, 15):
        for b in range(4, 4 * r + 7):
            mv, ms = argmax_M(r, b)
            tv, ts = argmax_T(r, b)
            ratio = Fraction(tv, mv)
            row = {"r": r, "b": b, "M": mv, "T": tv,
                   "M_t": ms, "T_t": ts, "ratio": str(ratio)}
            margin = 10 * mv - 11 * tv
            if margin < 0:
                raise ValueError(f"Negative margin at (r,b)={(r,b)}: {margin}")
            rows.append({**row, "margin": margin})
            if margin == 0:
                equality.append(row)

    equality_pairs = [(row["r"], row["b"]) for row in equality]
    if len(rows) != 455 or equality_pairs != [(2, 9), (2, 12)]:
        raise ValueError(f"Unexpected certificate: {len(rows)} rows, equality at {equality_pairs}")
    # The nonnegative margins and the attained zero margin determine the maximum.
    result = {
        "status": "PASS",
        "scope": "exact finite arithmetic after the proved 4r+2 window and period",
        "r_range": [2, 14],
        "b_range_by_r": "4 <= b <= 4r+6",
        "rows": len(rows),
        "partition_dp_agrees_through": 62,
        "max_ratio": str(max(Fraction(row["T"], row["M"]) for row in rows)),
        "max_ratio_examples": equality,
        "equality_examples": equality,
        "certificate_rows": rows,
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
