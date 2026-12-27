"""Exact bounded checks of the new kernel and attaining TTSP polynomials.

Uses integer-partition dynamic programming for g, direct polynomial
multiplication for the two blocks, and the constructive distance solver.
Analytic proofs in the manuscript cover the unbounded parameter range.
"""
from fractions import Fraction
from math import comb
from pathlib import Path
import hashlib
import json
import platform

from restriction_distance import solve


def H(r, t):
    return 0 if r < 0 or t < 0 else sum(comb(t, j) for j in range(min(r, t) + 1))


def partition_products(limit):
    values, parts = [1], [[]]
    for n in range(1, limit + 1):
        value, part = max((k*values[n-k], k) for k in range(1, n+1))
        values.append(value)
        parts.append([part] + parts[n-part])
    return values, parts


def kernel(r, t):
    return H(r, t)-2*H(r-2, t-2)+H(r-4, t-4)


def multiply(left, right):
    out = [0]*(len(left)+len(right)-1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i+j] += x*y
    return out


def block_polynomial(t):
    result = multiply([1, 2], [1, 2])
    for _ in range(t-4):
        result = multiply(result, [1, 1])
    return result


def attaining_formula(a, retained_parts, t, missing_blocks):
    def const(k): return ('const', k)
    def var(i): return ('var', i)
    def add(p, q): return ('add', p, q)
    def mul(p, q): return ('mul', p, q)
    tree, next_id = const(1), 0
    retained = set()
    for weight in retained_parts:
        retained.add(next_id)
        tree = mul(tree, add(const(1), mul(const(weight), var(next_id))))
        next_id += 1
    for block in range(2):
        if block < missing_blocks:
            factor = add(const(1), add(var(next_id), var(next_id+1)))
            next_id += 2
        else:
            factor = add(const(1), mul(const(2), var(next_id)))
            next_id += 1
        tree = mul(tree, factor)
    for _ in range(t-4):
        tree = mul(tree, add(const(1), var(next_id)))
        next_id += 1
    return add(const(a-1), tree), retained


def main():
    g, parts = partition_products(64)
    identities = 0
    for t in range(4, 65):
        polynomial = block_polynomial(t)
        for r in range(2, t+2):
            A, B, C = H(r-2, t-2), H(r-3, t-3), H(r-4, t-4)
            assert sum(polynomial[:r+1]) == kernel(r, t)
            assert 3*A-2*B == 2*A-C+H(r-2, t-4)
            mixed_excess = Fraction(H(r-1, t-3)+2*H(r-2, t-3), 2)-(A-C)
            assert mixed_excess == Fraction(H(r-1, t-4)+H(r-2, t-4), 2)-H(r-3, t-4)
            assert mixed_excess >= 0
            for k in range(1, t+1):
                component_bound = H(r, t-k)+Fraction(H(r, k)-1, 2)
                assert component_bound <= H(r, t-1)+Fraction(1, 2)
                assert component_bound < kernel(r, t)
            identities += 1
    parameter_rows, constructions = [], 0
    for r in range(2, 11):
        for b in range(6, 51):
            values = [(g[b-t]*kernel(r, t), t) for t in range(4, b)]
            value, t = max(values)
            old = max(g[b-u]*(H(r, u)-2*H(r-2, u-2)+H(r-3, u-3))
                      for u in range(3, b))
            assert value <= old
            if r == 2:
                assert value == old
            for a in (1, 2, 5):
                for missing_blocks in range(3):
                    formula, retained = attaining_formula(a, parts[b-t], t, missing_blocks)
                    removed = solve(formula, retained)
                    assert removed is not None and len(removed) == 2
                    response = g[b-t]*sum(block_polynomial(t)[:r+1])
                    assert response == value
                    constructions += 1
            parameter_rows.append({'r': r, 'b': b, 'exact': value, 'old_envelope': old, 't': t})
    example = next(row for row in parameter_rows if (row['r'], row['b']) == (3, 9))
    assert example['exact'] == 104 and example['old_envelope'] == 106
    result = {'status': 'PASS', 'scope': 'bounded exact identities and attaining constructions; not a proof',
              'python': platform.python_version(), 'kernel_t_range': [4, 64],
              'kernel_r_range': '2 <= r <= t+1', 'identity_parameter_pairs': identities,
              'extremum_r_range': [2, 10], 'extremum_b_range': [6, 50],
              'extremum_parameter_pairs': len(parameter_rows), 'attaining_queries': constructions,
              'external_constants': [1, 2, 5], 'block_types': ['two coefficient-two', 'mixed', 'two missing pairs'],
              'strict_improvement_example': example,
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'algorithm_sha256': hashlib.sha256(Path(__file__).with_name('restriction_distance.py').read_bytes()).hexdigest()}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
