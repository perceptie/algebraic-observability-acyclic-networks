"""Exact verification of five polynomial identities for the small-radius gap.

This is a supporting check of displayed algebraic identities, not an expanded
search or a replacement for the general proof. No project file is modified.
"""
from fractions import Fraction
from math import comb
import hashlib
import json
import platform
from pathlib import Path


def add(a, b):
    out = [Fraction(0)] * max(len(a), len(b))
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    return out


def scale(a, c):
    return [c*x for x in a]


def mul(a, b):
    out = [Fraction(0)] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def choose_poly(shift, j):
    p = [Fraction(1)]
    for i in range(j):
        p = scale(mul(p, [Fraction(shift-i), Fraction(1)]),
                  Fraction(1, i+1))
    return p


def H_poly(r, shift):
    p = [Fraction(0)]
    for j in range(r+1):
        p = add(p, choose_poly(shift, j))
    return p


def K_poly(r, shift):
    return add(H_poly(r, shift), scale(H_poly(r-2, shift-2), -1))


def H(r, t):
    return sum(comb(t, j) for j in range(min(r, t)+1))


TABLE = {
    3: [36, 42, 15, 2],
    4: [156, 209, 93, 21, 2],
    5: [696, 1083, 553, 162, 27, 2],
    6: [3099, 5766, 3255, 1122, 249, 33, 2],
    7: [13332, 31284, 19146, 7401, 1970, 354, 39, 2],
}
EXPECTED = [Fraction(9,176), Fraction(67,1093), Fraction(94,1377),
            Fraction(1607,21898), Fraction(217,2806)]

rows = []
for (r, coefficients), expected in zip(TABLE.items(), EXPECTED):
    lhs = add(scale(K_poly(r, 3*r-1), 3),
              scale(K_poly(r, 3*r+2), -1))
    rhs = [Fraction(0)]
    for j, coefficient in enumerate(coefficients):
        rhs = add(rhs, scale(choose_poly(0, j), coefficient))
    assert lhs == rhs, (r, lhs, rhs)
    assert len(coefficients) == r+1 and all(c > 0 for c in coefficients)
    endpoint = Fraction(H(r-2, 3*r-1), H(r, 3*r+1))
    assert endpoint == expected and endpoint > Fraction(1, 22)
    rows.append({"r": r, "binomial_coefficients": coefficients,
                 "rational_identity_pass": True,
                 "delta_endpoint": str(endpoint),
                 "ratio_upper_bound": str(1-endpoint),
                 "strict_cross_product": 22*endpoint.numerator-endpoint.denominator})

# Independent expansion of the large-radius positivity certificate at r=x+8.
r_poly = [Fraction(8), Fraction(1)]
r_minus = lambda k: [Fraction(8-k), Fraction(1)]
three_r_plus = lambda k: [Fraction(24+k), Fraction(3)]
denominator = mul(mul(three_r_plus(3), three_r_plus(4)), three_r_plus(5))
q_poly = add(denominator, mul(mul(r_minus(2), three_r_plus(4)), three_r_plus(5)))
q_poly = add(q_poly, mul(mul(r_minus(2), r_minus(3)), three_r_plus(5)))
q_poly = add(q_poly, mul(mul(r_minus(2), r_minus(3)), r_minus(4)))
positive_poly = add(scale(mul(mul(r_poly, r_minus(1)), q_poly), 18),
                    scale(mul(mul(three_r_plus(2), [Fraction(49), Fraction(6)]),
                              denominator), -1))
large_expected = [77112, 1322718, 602757, 104292, 8055, 234]
assert positive_poly == [Fraction(c) for c in large_expected]
print(json.dumps({
    "status": "PASS",
    "scope": "Full rational coefficient identities, not sample evaluation or budget enumeration",
    "python": platform.python_version(),
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "small_radius_rows": rows,
    "large_radius_positive_coefficients_ascending": large_expected,
    "customer_data": False
}, indent=2))


