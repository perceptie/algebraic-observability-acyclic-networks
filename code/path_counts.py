"""Compute exact path-count ceilings under the assumptions of Sections 2 and 3.

Example: python3 code/path_counts.py 12 6 --distance 3 --empty-paths 2 --table
The layer calculation scans the budget splits. The unrestricted rule does not.
"""

import argparse
from decimal import Decimal
from typing import NamedTuple, Optional

from exact_split import _strict_tests, as_integer, binomial_prefix, maximum, partition


class Split(NamedTuple):
    t: int
    balanced: int
    exact_arithmetic: Optional[int]
    tail_arithmetic: Optional[int]

    @property
    def exact(self):
        return max(self.balanced, self.exact_arithmetic or 0)

    @property
    def finite_tail(self):
        return max(self.balanced, self.tail_arithmetic or 0)


def balanced_sum(t, m, r):
    """Z_r(t,m). Use the logarithmic derivative of the two-size product."""
    t, m, r = map(as_integer, (t, m, r))
    if t < 0 or not 0 <= m <= t or r < 0:
        raise ValueError("need t,r >= 0 and 0 <= m <= t")
    if m == 0:
        return 1
    l, s = divmod(t, m)
    if r >= m:
        return (l + 1) ** (m - s) * (l + 2) ** s
    prev, term, total = 0, 1, 1
    for j in range(r):
        value = (t - (2 * l + 1) * j) * term + l * (l + 1) * (m + 1 - j) * prev
        prev, term = term, value // (j + 1)
        total += term
    return total


def split_rows(b, r, k, a):
    """Both finite envelopes in Theorem 3.3, one row per feasible split."""
    b, r, k, a = map(as_integer, (b, r, k, a))
    if min(a, b, k) < 1 or r < 0:
        raise ValueError("need a,b,k >= 1 and r >= 0")
    if k >= b:
        return
    # A(V) is largest at the smallest admissible divisor of n.
    limit = b - k
    first = [None] * (limit + 1)
    for d in range(2, min(a, limit) + 1):
        if first[d] is None:
            for n in range(d, limit + 1, d):
                if first[n] is None:
                    first[n] = d
    for t in range(k, b):
        n = b - t
        balanced = partition(n) * balanced_sum(t, t - k, r)
        d = first[n]
        if d is None:
            yield Split(t, balanced, None, None)
        else:
            exact = n + (n // d) * (balanced_sum(t, k, r) - 1)
            tail = n + (n // d) * (binomial_prefix(t, r) - 1)
            yield Split(t, balanced, exact, tail)


def irreparable(b, r, a):
    """Maximum at infinite distance, or None for an empty class."""
    b, r, a = map(as_integer, (b, r, a))
    if min(a, b) < 1 or r < 0:
        raise ValueError("need a,b >= 1 and r >= 0")
    if b == 1:
        return None
    if a == 1 or b == 2:
        return 0
    return maximum(b - 2, r)[0]


def display(x):
    # Decimal converts an integer exactly, including very long integer outputs.
    return "-" if x is None else str(Decimal(x))


def parse_count(text):
    """Allow long exact count strings without changing Python's global digit limit."""
    if not text.isascii() or not text.isdecimal():
        raise argparse.ArgumentTypeError("use nonnegative decimal digits for the path count")
    return int(Decimal(text))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("budget", type=int, help="total singleton count b >= 1")
    parser.add_argument("radius", type=int, help="maximum missing reports r >= 0")
    parser.add_argument(
        "--count", type=parse_count, help="test a supplied count with the two strict rules (r >= 2)"
    )
    parser.add_argument(
        "--distance", type=int, metavar="K", help="also compute the maxima at d=K and K<=d<infinity"
    )
    parser.add_argument(
        "--empty-paths",
        type=int,
        metavar="A",
        default=1,
        help="empty count for distance calculations (default 1)",
    )
    parser.add_argument("--table", action="store_true", help="print split rows with --distance")
    args = parser.parse_args()
    b, r, a, k = args.budget, args.radius, args.empty_paths, args.distance
    if b < 1 or r < 0 or a < 1 or (k is not None and k < 1):
        parser.error("need b, A, K >= 1 and r >= 0")
    if k is None and args.table:
        parser.error("--table requires --distance")
    m, times = maximum(b, r)
    if args.count is not None and (r < 2 or not 0 <= args.count <= m):
        parser.error("--count requires r >= 2 and a value in [0,M]")
    print("Maximum", display(m))
    print("All optimal outside budgets", *times)
    if args.count is not None:
        rigid, one = _strict_tests(m, args.count)
        print("Strict certificates (False is inconclusive): d=0", rigid, "d<=1", one)
    if k is not None:
        print("k", k, "a", a, "(- means infeasible)")
        if args.table:
            print("t T A_exact A_finite_tail")
        exact = finite = None
        for row in split_rows(b, r, k, a):
            if args.table:
                print(*(display(v) for v in row))
            exact = max(exact or 0, row.exact)
            finite = max(finite or 0, row.finite_tail)
        infinite = irreparable(b, r, a)
        print("d = k", display(exact))
        print("k <= d < infinity", display(finite))
        print("d = infinity", display(infinite))
        print("d >= k", display(max((v for v in (finite, infinite) if v is not None), default=None)))


if __name__ == "__main__":
    main()
