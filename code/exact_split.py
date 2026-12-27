"""Exact maximum path counts. No floating-point choice of a split.

The output lists every maximizing outside budget t in increasing order.
The partition factors and binomial sums are integers. Python 3.9+.
"""

from operator import index


def as_integer(value):
    """Require an integer input, including when an inexact float looks integral."""
    if isinstance(value, bool):
        raise TypeError("an integer is required, not a Boolean")
    return int(index(value))


def partition(n):
    """Largest product of positive integer parts summing to n."""
    n = as_integer(n)
    if n < 1:
        raise ValueError("positive retained budget required")
    if n == 1:
        return 1
    q, rem = divmod(n, 3)
    if rem == 1:
        return 4 * 3 ** (q - 1)
    return (1 if rem == 0 else 2) * 3**q


def prefix_with_last(t, r):
    """H_r(t) and binom(t,r) from the shorter end, with exact divisions."""
    t, r = as_integer(t), as_integer(r)
    if t < 0 or r < 0:
        return 0, 0
    if r >= t:
        return 1 << t, int(r == t)
    last = min(r, t - r - 1)
    term = total = 1
    for j in range(1, last + 1):
        term = term * (t - j + 1) // j
        total += term
    if last == r:
        return total, term
    return (1 << t) - total, term * (t - last) // (last + 1)


def binomial_prefix(t, r):
    return prefix_with_last(t, r)[0]


def saddle_floor(r):
    """floor(r/(1-3**(-1/3))) via the sign of an integer cubic."""
    r = as_integer(r)
    if r < 0:
        raise ValueError("need a nonnegative radius")
    if r == 0:
        return 0
    lo, hi = 3 * r, 4 * r
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**3 > 3 * (mid - r) ** 3:
            lo = mid
        else:
            hi = mid
    return lo


def candidates(b, r):
    """A superset of all maximizing t. For r>=3 its size is at most two."""
    b, r = as_integer(b), as_integer(r)
    if b < 1 or r < 0:
        raise ValueError("b must be positive and r nonnegative")
    if b == 1:
        return (0,)
    if r <= 2:
        return tuple(range(min(b, 4 * r + 3)))
    if b < 3 * r + int(r <= 5):
        return (b - 2, b - 1) if r >= b - 1 else (b - 2,)
    k = max(3 * r + int(r <= 5), saddle_floor(r))
    if b < k:
        return (b - 3,)
    # Filter k-4,...,k-1 by residue. Only b = k-1 (mod 3) admits two candidates.
    shift = (b - k) % 3
    return (k - 4, k - 1) if shift == 2 else (k - 3 + shift,)


def maximum(b, r):
    """Return (M, tuple(t for all maximizing splits))."""
    b, r = as_integer(b), as_integer(r)
    options = candidates(b, r)
    if r >= 3 and len(options) == 2:
        lo, hi = options
        if hi - lo == 1:  # binary plateau
            return 1 << (b - 1), options
        # Three Pascal steps from one truncated sum and its last term.
        h, z = prefix_with_last(lo, r)
        w = z * r // (lo - r + 1)
        v = w * (r - 1) // (lo - r + 2)
        right = 8 * h - 7 * z - 4 * w - v
        best = max(3 * h, right)
        return partition(b - hi) * best, tuple(t for t, a in ((lo, 3 * h), (hi, right)) if a == best)
    values = [(t, partition(b - t) * binomial_prefix(t, r)) for t in options]
    best = max(v for _, v in values)
    return best, tuple(t for t, v in values if v == best)


class FixedRadius:
    """One truncated sum supplies all large budgets for a fixed radius r >= 3.

    rows contains the three base answers at k, k+1 and k+2. The fields
    value_start and start give the first budgets from which tripling
    preserves the value rule alone and also all maximizing t, respectively.
    """

    def __init__(self, r):
        self.r = r = as_integer(r)
        if r < 3:
            raise ValueError("fixed-radius table requires r >= 3")
        switch = 3 * r + int(r <= 5)
        self.k = k = max(switch, saddle_floor(r))
        h, last = prefix_with_last(k - 4, r)
        h0 = h
        values = []
        for t in range(k - 4, k - 1):
            h = 2 * h - last
            values.append(h)
            if t < k - 2:
                last = last * (t + 1) // (t + 1 - r)
        h1, h2, h3 = values
        best = max(3 * h0, h3)
        points = tuple(t for t, score in ((k - 4, 3 * h0), (k - 1, h3)) if score == best)
        self.rows = ((3 * h1, (k - 3,)), (3 * h2, (k - 2,)), (3 * best, points))
        self.value_start = k - int(k > switch and 3 * h0 >= h3)
        self.start = k - int(k > switch and 3 * h0 > h3)

    def maximum(self, b):
        """Return the same value and complete optimizer set as maximum(b, r)."""
        b = as_integer(b)
        if b < self.start:
            return maximum(b, self.r)
        exponent, j = divmod(b - self.k, 3)
        m, points = self.rows[j]
        if exponent == -1:  # The last residue already stabilizes at k-1.
            return m // 3, points
        return m * 3**exponent, points


def certify(b, r, count):
    """Return the two sufficient conclusions (rigid, repairable in <=1 exclusion).

    The caller supplies a witnessed integer TTSP instance's count.
    False means that this particular strict test gives no certificate.
    """
    count, r = as_integer(count), as_integer(r)
    if r < 2 or count < 0:
        raise ValueError("strict certificates require r>=2 and a nonnegative count")
    m, _ = maximum(b, r)
    return _strict_tests(m, count)


def _strict_tests(m, count):
    """Compare against an already computed integer maximum for r >= 2."""
    m, count = as_integer(m), as_integer(count)
    if not 0 <= count <= m:
        raise ValueError("count outside the witnessed integer TTSP bound")
    return 22 * count > 21 * m, 11 * count > 10 * m
