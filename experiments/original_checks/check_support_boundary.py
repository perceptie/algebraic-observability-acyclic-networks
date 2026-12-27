"""Direct coefficient control for support versus arithmetic information."""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import hashlib
import json
import platform

def add(left, right):
    result = defaultdict(int, left)
    for term, count in right.items():
        result[term] += count
    return dict(result)

def multiply(left, right):
    result = defaultdict(int)
    for a, c in left.items():
        for b, d in right.items():
            assert a.isdisjoint(b), "This control uses variable-disjoint products"
            result[a | b] += c*d
    return dict(result)

def leaf(variable, weight=1):
    return {frozenset(): 1, frozenset([variable]): weight}

one = {frozenset(): 1}
core = multiply(leaf("x"), leaf("y"))
fa = add(one, multiply(core, leaf("z", 2)))
fb = multiply(add(one, core), leaf("z"))
variables = ("x", "y", "z")
def profile(poly):
    return [poly[frozenset([v])] for v in variables]
def pair_support(poly):
    return [list(pair) for pair in combinations(variables, 2)
            if poly.get(frozenset(pair), 0) > 0]
assert fa[frozenset()] == fb[frozenset()] == 2
assert profile(fa) == profile(fb) == [1, 1, 2]
assert set(fa) == set(fb) and len(fa) == 8
assert pair_support(fa) == pair_support(fb) == [list(p) for p in combinations(variables, 2)]
s = frozenset(["z"])
response_a = sum(c for term, c in fa.items() if s <= term)
response_b = sum(c for term, c in fb.items() if s <= term)
assert (response_a, response_b) == (8, 5)
coefficients = [{"term": "".join(sorted(term)) or "1",
                 "F_A": fa[term], "F_B": fb[term]}
                for term in sorted(fa, key=lambda term: (len(term), sorted(term)))]
print(json.dumps({
    "status": "PASS",
    "scope": "One exact equal-budget example for all r>=2; no graph enumeration",
    "python": platform.python_version(),
    "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "constant": 2, "singleton_weights": profile(fa), "budget": 4,
    "pair_support": pair_support(fa), "coefficients": coefficients,
    "query": "z", "response_F_A": response_a, "response_F_B": response_b,
    "customer_data": False
}, indent=2))


