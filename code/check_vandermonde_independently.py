"""Independent Vandermonde reconstruction; does not import another checker."""
from fractions import Fraction
from math import comb
from pathlib import Path
import hashlib
import json
import platform

displayed = {
    3: [36, 42, 15, 2],
    4: [156, 209, 93, 21, 2],
    5: [696, 1083, 553, 162, 27, 2],
    6: [3099, 5766, 3255, 1122, 249, 33, 2],
    7: [13332, 31284, 19146, 7401, 1970, 354, 39, 2],
}
expected_endpoints = {
    3: (9, 176), 4: (67, 1093), 5: (94, 1377),
    6: (1607, 21898), 7: (217, 2806),
}
rows = []
for radius in range(3, 8):
    rebuilt = []
    for j in range(radius+1):
        value = 0
        for q in range(radius+1):
            weight = (2 + int(q <= radius-1) - 9*int(q <= radius-2)
                      - 7*int(q <= radius-3) - 2*int(q <= radius-4))
            k = q-j
            if 0 <= k <= 3*radius-3:
                value += weight*comb(3*radius-3, k)
        rebuilt.append(value)
    assert rebuilt == displayed[radius] and all(c > 0 for c in rebuilt)
    num = sum(comb(3*radius-1, j) for j in range(radius-1))
    den = sum(comb(3*radius+1, j) for j in range(radius+1))
    reduced = Fraction(num, den)
    assert reduced == Fraction(*expected_endpoints[radius])
    assert 22*num > den
    rows.append({"r": radius, "vandermonde_coefficients": rebuilt,
                 "delta": str(reduced), "raw_cross_product": 22*num-den})
print(json.dumps({
    "status": "PASS",
    "scope": "Direct Pascal-Vandermonde algebra, independent of power-basis implementation",
    "python": platform.python_version(),
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "rows": rows,
    "budget_search_performed": False,
    "customer_data": False
}, indent=2))


