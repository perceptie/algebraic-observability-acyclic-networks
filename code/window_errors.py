"""Replay both complete E8 window grids with the one-sum rule and the corrections in S3.

Print an 18-row CSV to stdout with --csv. With no arguments compare with
window_errors.csv and show the fitted exponents. Never write to E8.
"""

import csv
from decimal import Decimal as D, localcontext
from pathlib import Path
from math import log
import sys

from exact_split import maximum

HERE = Path(__file__).resolve().parent
OBSERVED = HERE.parent / "experiments/results/exp8_asymptotic_convergence.csv"
DERIVED = HERE / "window_errors.csv"
PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986")
WIDTH = D("3.5")
if not __debug__:
    raise RuntimeError("Run without -O")


def normal(z):
    """Phi(z), phi(z) on [-3.5, 3.5] via a positive series for (Phi(z)-1/2)/phi(z) at z>=0."""
    phi = (-z * z / 2).exp() / (2 * PI).sqrt()
    s = term = z
    for j in range(1, 250):
        term *= z * z / (2 * j + 1)
        s += term
        if abs(term) < D("1e-79"):
            return D("0.5") + s * phi, phi
    raise ArithmeticError("The normal integral did not converge")


def replay(ref):
    rho = D(3) ** (D(1) / 3)
    q, p = 1 / rho, 1 - 1 / rho
    c, u = 1 / p, p / q
    A = q.sqrt() / ((2 * q - 1) * (2 * PI).sqrt())
    a0 = p * p / (2 * q)
    third = (2 * c - 1) / (c * c * (c - 1) ** 2)
    saddle = ref["study"] == "window_saddle"
    fixed = "r" if saddle else "b"
    scale = int(ref[fixed])
    root = D(scale if saddle else scale - 2).sqrt()
    center = c * scale if saddle else D(scale - 2) / 2
    half = WIDTH * root if saddle else WIDTH * root / 2
    lo = int((center - half).to_integral_value(rounding="ROUND_CEILING"))
    hi = int((center + half).to_integral_value(rounding="ROUND_FLOOR"))
    assert [lo, hi, hi + 1 - lo] == [int(ref[k]) for k in ("grid_lo", "grid_hi", "grid_points")]
    worst = after = None
    flat = {}
    for j in range(lo, hi + 1):
        b, r = (j, scale) if saddle else (scale, j)
        count, opts = maximum(b, r)
        height = None
        if saddle:
            z = (b - c * r) / root
            y = min(z, D(0))
            val = D(count) * root * u**r / (A * rho**b)
            if z >= 0:
                # Both predictions equal 1 here. Equal normalized heights must
                # share a residue. Scale to the last grid budget of that residue
                # using integers, so rounding cannot break an exact tie.
                height = (b % 3, count * 3 ** ((hi - b) // 3))
                value, indices = flat.setdefault(height, (val, []))
                indices.append(j)
                val = value
            pred = (-a0 * y * y).exp()
            corr = pred * ((5 * a0 - u * u / (1 - u)) * y + third * y**3 / 6) / root
        else:
            z = (2 * r - b + 2) / root
            val = D(count) / D(1 << (b - 1))
            pred, phi = normal(z)
            corr = phi / root
        assert abs(z) <= WIDTH
        raw, rem = abs(val - pred), abs(val - pred - corr)
        if worst is None or raw > worst[0]:
            worst = raw, j, count, opts, z
        if after is None or rem > after[0]:
            after = rem, j, height
    tied = flat[after[2]][1] if after[2] is not None else [after[1]]
    assert after[1] == tied[0]
    assert tied == list(range(tied[0], tied[-1] + 1, 3))
    err, j, m, opt, x = worst
    assert abs(err - D(ref["error"])) < D("1e-70")
    assert abs(x - D(ref["z"])) < D("1e-70")
    assert D(m) == D(ref["M"]) and int(ref["maximizing_t"]) in opt
    assert j == int(ref["b" if saddle else "r"])
    return dict(
        window="budget" if saddle else "central",
        fixed=fixed,
        scale=str(scale),
        lo=str(lo),
        hi=str(hi),
        size=str(hi + 1 - lo),
        raw_max_at=str(j),
        raw=f"{err:.24E}",
        corrected_max_at=str(tied[0]),
        corrected_last_at=str(tied[-1]),
        corrected_hits=str(len(tied)),
        corrected=f"{after[0]:.24E}",
    )


def compute():
    with localcontext() as ctx, OBSERVED.open(newline="") as f:
        ctx.prec = 80
        return [replay(row) for row in csv.DictReader(f) if row["study"].startswith("window_")]


def slope(rows, key):
    x = [log(int(row["scale"])) for row in rows]
    y = [log(float(row[key])) for row in rows]
    xm = sum(x) / len(x)
    return sum((v - xm) * w for v, w in zip(x, y)) / sum((v - xm) ** 2 for v in x)


def check_windows():
    rows = compute()
    with DERIVED.open(newline="") as f:
        assert rows == list(csv.DictReader(f))
    for label in ("budget", "central"):
        a = [row for row in rows if row["window"] == label]
        assert len(a) == 9
        print(label, len(a), "scales,", sum(int(row["size"]) for row in a), "integer points")
        for key in ("raw", "corrected"):
            print(
                key,
                "last error",
                a[-1][key],
                "last five scales, log-log slope",
                f"{slope(a[-5:], key):.7f}",
            )


if __name__ == "__main__":
    if sys.argv[1:] == ["--csv"]:
        rows = compute()
        out = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys(), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)
    elif len(sys.argv) == 1:
        check_windows()
    else:
        raise SystemExit("usage: python3 window_errors.py [--csv]")
