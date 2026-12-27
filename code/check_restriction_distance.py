"""Check the constructive restriction algorithm against the full definition.

Bounded exhaustive coefficient screen (<=3 variables, coefficient cap 4),
plus a deterministic sample of formulas with <=6 variables. The reference
enumerates restrictions and compares *all* surviving coefficients to the
rigid product, without using pair saturation or the distance formula.
"""
from functools import lru_cache
from itertools import combinations
from math import comb
from pathlib import Path
from random import Random
import hashlib
import json
import platform

from restriction_distance import solve


def H(r, t):
    return 0 if r < 0 or t < 0 else sum(comb(t, j) for j in range(min(r, t) + 1))


def expand(tree):
    op = tree[0]
    if op == 'var':
        return {1 << tree[1]: 1}
    if op == 'const':
        return {0: tree[1]}
    left, right = expand(tree[1]), expand(tree[2])
    out = dict(left) if op == 'add' else {}
    if op == 'add':
        for mask, value in right.items():
            out[mask] = out.get(mask, 0) + value
    else:
        for i, x in left.items():
            for j, y in right.items():
                assert not i & j
                out[i | j] = out.get(i | j, 0) + x * y
    return {m: v for m, v in out.items() if v}


def rigid_after(p, variables, retained, removed):
    remaining = variables - removed
    if any(p[1 << i] != 1 for i in remaining - retained):
        return False
    indices = sorted(remaining)
    for k in range(1, len(indices) + 1):
        for subset in combinations(indices, k):
            mask, product = 0, 1
            for i in subset:
                mask |= 1 << i
                product *= p[1 << i]
            if p.get(mask, 0) != product:
                return False
    return True


def brute_distance(p, variables, retained):
    unretained = sorted(variables - retained)
    for count in range(len(unretained) + 1):
        for removed in combinations(unretained, count):
            if rigid_after(p, variables, retained, set(removed)):
                return count
    return None


def capped_formulas(n=3, cap=4):
    """Store a realizing expression for each polynomial in the bounded class."""
    size = 1 << n

    def close(values, tree):
        answer = {}
        for scale in range(1, cap + 1):
            scaled = tuple(scale * v for v in values)
            if max(scaled) > cap:
                continue
            for pad in range(cap + 1 - scaled[0]):
                result = (scaled[0] + pad,) + scaled[1:]
                expression = tree if scale == 1 else ('mul', ('const', scale), tree)
                if pad:
                    expression = ('add', ('const', pad), expression)
                answer.setdefault(result, expression)
        return answer

    @lru_cache(None)
    def family(mask):
        if bin(mask).count('1') == 1:
            values = tuple(int(i == mask) for i in range(size))
            return close(values, ('var', mask.bit_length() - 1))
        out = {}
        left = (mask - 1) & mask
        while left:
            right = mask ^ left
            if left < right:
                for p, p_tree in family(left).items():
                    for q, q_tree in family(right).items():
                        summed = tuple(x + y for x, y in zip(p, q))
                        if max(summed) <= cap:
                            out.update(close(summed, ('add', p_tree, q_tree)))
                        multiplied = [0] * size
                        for i, x in enumerate(p):
                            if x:
                                for j, y in enumerate(q):
                                    if y:
                                        assert not i & j
                                        multiplied[i | j] += x * y
                        if max(multiplied) <= cap:
                            out.update(close(tuple(multiplied), ('mul', p_tree, q_tree)))
            left = (left - 1) & mask
        return out

    for mask in range(1, size):
        variables = {i for i in range(n) if mask & (1 << i)}
        for values, tree in family(mask).items():
            if values[0] and all(values[1 << i] for i in variables):
                yield tree, variables


def sampled_formulas(seed=20261010, count=600):
    rng = Random(seed)

    def build(indices):
        if len(indices) == 1:
            tree = ('var', indices[0])
        else:
            cut = rng.randrange(1, len(indices))
            tree = (rng.choice(('add', 'mul')), build(indices[:cut]), build(indices[cut:]))
        if rng.randrange(3) == 0:
            tree = ('mul', ('const', rng.choice((1, 2, 3))), tree)
        return ('add', ('const', rng.randrange(4)), tree)

    for _ in range(count):
        n = rng.randrange(4, 7)
        yield build(list(range(n))), set(range(n))


def main():
    deep = ('add', ('const', 1), ('var', 0))
    for _ in range(2000):
        deep = ('add', ('const', 3), deep)
    assert solve(deep, {0}) == set()
    counts = {'bounded_formulas': 0, 'sampled_witness_formulas': 0,
              'queries': 0, 'finite_queries': 0, 'infinite_queries': 0,
              'new_local_bound_checks': 0, 'small_residual_bound_checks': 0}
    distance_counts = {}
    family_counts = {}
    for source, stream in [('bounded', capped_formulas()), ('sampled', sampled_formulas())]:
        family = {'formulas': 0, 'queries': 0, 'finite_queries': 0,
                  'infinite_queries': 0, 'distance_ge_two_queries': 0,
                  'general_budget_distance_ge_two_queries': 0,
                  'algorithm_reference_mismatches': 0,
                  'invalid_returned_restrictions': 0}
        for tree, variables in stream:
            p = expand(tree)
            if p.get(0, 0) < 1 or any(p.get(1 << i, 0) < 1 for i in variables):
                continue
            counts['bounded_formulas' if source == 'bounded' else 'sampled_witness_formulas'] += 1
            family['formulas'] += 1
            budget = sum(p[1 << i] for i in variables)
            ordered = sorted(variables)
            for k in range(1, len(ordered) + 1):
                for subset in combinations(ordered, k):
                    retained = set(subset)
                    actual = solve(tree, retained)
                    expected = brute_distance(p, variables, retained)
                    mismatch = ((actual is None) != (expected is None)
                                or (actual is not None and len(actual) != expected))
                    family['algorithm_reference_mismatches'] += int(mismatch)
                    assert (actual is None) == (expected is None), (tree, retained, actual, expected)
                    if actual is not None:
                        valid = (set(actual) <= variables - retained
                                 and rigid_after(p, variables, retained, set(actual)))
                        family['invalid_returned_restrictions'] += int(not valid)
                        assert set(actual) <= variables - retained
                        assert len(actual) == expected
                        assert rigid_after(p, variables, retained, set(actual))
                    counts['queries'] += 1
                    counts['infinite_queries' if actual is None else 'finite_queries'] += 1
                    family['queries'] += 1
                    family['infinite_queries' if expected is None else 'finite_queries'] += 1
                    key = 'infinity' if expected is None else str(expected)
                    distance_counts[key] = distance_counts.get(key, 0) + 1
                    if expected is None or expected >= 2:
                        family['distance_ge_two_queries'] += 1
                        family['general_budget_distance_ge_two_queries'] += int(budget >= 6)
                        received_mask = sum(1 << i for i in retained)
                        t = sum(p[1 << i] for i in variables - retained)
                        product = 1
                        for i in retained:
                            product *= p[1 << i]
                        for radius in range(2, len(variables) + 2):
                            response = sum(value for mask, value in p.items()
                                           if mask & received_mask == received_mask
                                           and bin(mask ^ received_mask).count('1') <= radius)
                            if t >= 4:
                                kernel = H(radius, t) - 2*H(radius-2, t-2) + H(radius-4, t-4)
                                assert response <= product*kernel, (tree, retained, radius, response, product, t)
                                counts['new_local_bound_checks'] += 1
                            else:
                                numerator = {0: 1, 1: 2, 2: 5, 3: 9}[t]
                                if t == 2 and len(variables - retained) == 1:
                                    numerator = 3
                                assert 2*response <= numerator*product, (tree, retained, radius, t, response)
                                counts['small_residual_bound_checks'] += 1
        family_counts[source] = family
    result = {'status': 'PASS', 'scope': 'bounded full-coefficient distance and local-kernel check; not a proof',
              'bounded_variables': 3, 'coefficient_cap': 4,
              'sample_seed': 20261010, 'sample_formula_attempts': 600,
              'sample_variables': [4, 6], **counts,
              'deep_formula_padding_layers': 2000,
              'family_counts': family_counts,
              'outcome_totals': {key: sum(family[key] for family in family_counts.values())
                                 for key in next(iter(family_counts.values()))},
              'outcome_counting': 'query means one formula-record/retained-set pair; infinity is included in distance >= 2; general budget means b >= 6',
              'distance_counts': distance_counts, 'python': platform.python_version(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'algorithm_sha256': hashlib.sha256(Path(__file__).with_name('restriction_distance.py').read_bytes()).hexdigest()}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
