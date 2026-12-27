"""Independently verify the 455 historical rows for the one-exclusion bound.

The optional legacy table is checked only when present.

Run from any directory. All paths are relative to the extracted archive.
This program does not import the producer or its binomial/partition formulas.
"""

from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent
CERTIFICATE = ROOT / "results" / "check_second_layer_ratio_certificate.json"
TABLE = ROOT.parent / "source" / "sections" / "finite_certificate_summary.tex"


@lru_cache(maxsize=None)
def subsets(t, r):
    """Count subsets of at most r labels by separating the last label."""
    if r < 0:
        return 0
    if t == 0:
        return 1
    return subsets(t - 1, r) + subsets(t - 1, r - 1)


def optimum(values, first_t):
    best = max(values)
    return best, [t for t, value in enumerate(values, first_t) if value == best]


def recompute_row(r, b, products):
    m, mt = optimum([products[b - t] * subsets(t, r) for t in range(b)], 0)
    candidates = []
    for t in range(3, b):
        # Forbid two pairs with a common endpoint. Their three labels allow
        # one empty choice, three singletons and one pair of outer endpoints.
        free = t - 3
        kernel = subsets(free, r) + 3 * subsets(free, r - 1) + subsets(free, r - 2)
        candidates.append(products[b - t] * kernel)
    upper, tt = optimum(candidates, 3)
    return {
        "r": r,
        "b": b,
        "M": m,
        "T": upper,
        "M_t": mt,
        "T_t": tt,
        "ratio": str(Fraction(upper, m)),
        "margin": 10 * m - 11 * upper,
    }


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    # A first part k leaves an arbitrary optimal partition of n-k.
    products = [1]
    for n in range(1, 63):
        products.append(max(k * products[n - k] for k in range(1, n + 1)))

    saved = json.loads(CERTIFICATE.read_text(encoding="utf-8"))
    rows = saved["certificate_rows"]
    if len(rows) != 455 or saved["rows"] != len(rows):
        raise ValueError(f"Expected 455 rows, found {len(rows)}")

    index = 0
    equality_rows = []
    table_rows = []
    for r in range(2, 15):
        ratios = []
        equality_b = []
        for b in range(4, 4 * r + 7):
            expected = recompute_row(r, b, products)
            if rows[index] != expected:
                raise ValueError(f"Row {index + 1}, (r,b)={(r, b)} differs from {expected}")
            if expected["margin"] < 0:
                raise ValueError(f"Negative integer margin at {(r, b)}")
            if expected["margin"] == 0:
                equality_b.append(b)
                equality_rows.append({k: v for k, v in expected.items() if k != "margin"})
            ratios.append(Fraction(expected["T"], expected["M"]))
            index += 1
        maximum_b = 4 * r + 6
        equality_cell = "$b=" + ",".join(map(str, equality_b)) + "$" if equality_b else "--"
        table_rows.append(
            [str(r), rf"$4\text{{--}}{maximum_b}$", str(len(ratios)), f"${max(ratios)}$", equality_cell]
        )

    pairs = [(row["r"], row["b"]) for row in equality_rows]
    if pairs != [(2, 9), (2, 12)]:
        raise ValueError(f"Unexpected equality budgets: {pairs}")
    if (
        saved["equality_examples"] != equality_rows
        or saved["max_ratio_examples"] != equality_rows
        or saved["max_ratio"] != "10/11"
        or saved["status"] != "PASS"
    ):
        raise ValueError("Certificate header disagrees with the computed equalities")

    if TABLE.exists():
        printed = []
        for line in TABLE.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if line and line[0].isdigit():
                if not line.endswith(r"\\"):
                    raise ValueError(f"Malformed Appendix A table row: {line}")
                printed.append([cell.strip() for cell in line[:-2].split("&")])
        if printed != table_rows:
            raise ValueError("Appendix A differs from the computed per-radius results")
        print(
            "PASS: 455 rows and all maximizing budgets; zero margins at (2,9), (2,12); 13 appendix rows"
        )
    else:
        print(
            "PASS: 455 rows and all maximizing budgets; zero margins at (2,9), (2,12) (standalone certificate, analytic proof in the article)"
        )


if __name__ == "__main__":
    main()
