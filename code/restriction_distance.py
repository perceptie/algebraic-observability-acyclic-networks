"""Exact restriction distance for an integer witness read-once formula.

AST: ('var', hashable_id), ('const', nonnegative_int),
     ('add', left, right), ('mul', left, right).
solve returns a minimum-cardinality set of unretained variables to set to
zero, or None if a retained-side defective pair makes rigidity impossible.
All numerical formula evaluations are capped at two.

All traversals are iterative, including recovery of an optimal set.  For a
formula with L nodes and n numbered variables, the tree algorithm uses
O(L) word operations, O(L) space, capped constant states in {0, 1, 2}, and
clique sizes of at most n.  Reading B bits of constant encodings is an
additional input cost; no expanded path count is computed.  A conservative
bit-operation bound for the tree arithmetic is O(B + L log(n + 1)).

This Python interface also accepts arbitrary hashable variable identifiers
and uses dictionaries/sets rather than indexed membership arrays.  Its
linear operation bound assumes usual constant-time identifier hashing and
equality; adversarial collisions or expensive user-defined identifiers are
outside that runtime bound.  Numbered identifiers permit an array-based
implementation of the stated word-operation bound.
"""

def solve(ast, retained):
    retained = set(retained)
    nodes = []
    variables = {}

    # Preorder indices place every parent before both of its subtrees.
    # Reversing this list is therefore a valid bottom-up evaluation order.
    pending = [(ast, None, None)]
    while pending:
        x, parent, child_slot = pending.pop()
        tag = x[0]
        node = {'tag': tag}
        idx = len(nodes)
        nodes.append(node)
        if parent is not None:
            nodes[parent][child_slot] = idx
        if tag == 'var':
            v = x[1]
            if v in variables:
                raise ValueError('variables must occur exactly once')
            variables[v] = idx
            node.update(v=v, a=0, has_vars=True, has_s=v in retained)
        elif tag == 'const':
            k = x[1]
            if not isinstance(k, int) or k < 0:
                raise ValueError('constants must be nonnegative integers')
            node.update(a=min(2, k), has_vars=False, has_s=False)
        elif tag in ('add', 'mul'):
            pending.append((x[2], idx, 'right'))
            pending.append((x[1], idx, 'left'))
        else:
            raise ValueError('unknown AST node')

    root = 0
    for node in reversed(nodes):
        if node['tag'] in ('add', 'mul'):
            l, r = nodes[node['left']], nodes[node['right']]
            a = l['a'] + r['a'] if node['tag'] == 'add' else l['a'] * r['a']
            node.update(a=min(2, a), has_vars=l['has_vars'] or r['has_vars'],
                        has_s=l['has_s'] or r['has_s'])

    if not retained or not retained <= variables.keys():
        raise ValueError('retained must be a nonempty subset of variables')
    if nodes[root]['a'] == 0:
        raise ValueError('root constant must be positive')

    impossible = False
    forced = set()

    nodes[root].update(outside=1, bad_cross=False)
    for node in nodes:
        tag = node['tag']
        outside, bad_cross = node['outside'], node['bad_cross']
        if node['has_vars'] and outside == 0:
            raise ValueError('every variable must have a singleton witness')
        if tag == 'var':
            v = node['v']
            if v not in retained and (outside != 1 or bad_cross):
                forced.add(v)
            continue
        if tag == 'const':
            continue
        li, ri = node['left'], node['right']
        l, r = nodes[li], nodes[ri]
        # Only cross pairs between two variable-bearing children matter.
        bad_split = (tag == 'add' or min(2, outside*l['a']*r['a']) != 1)
        if l['has_vars'] and r['has_vars'] and bad_split and l['has_s'] and r['has_s']:
            impossible = True
        loutside = outside if tag == 'add' else min(2, outside*r['a'])
        routside = outside if tag == 'add' else min(2, outside*l['a'])
        l.update(outside=loutside, bad_cross=bad_cross or (bad_split and r['has_s']))
        r.update(outside=routside, bad_cross=bad_cross or (bad_split and l['has_s']))

    if impossible:
        return None

    for node in reversed(nodes):
        tag = node['tag']
        if tag == 'var':
            score = int(node['v'] not in retained and node['v'] not in forced)
        elif tag == 'const':
            score = 0
        else:
            ls = nodes[node['left']]['score']
            rs = nodes[node['right']]['score']
            score = max(ls, rs) if tag == 'add' else ls + rs
        node['score'] = score

    keep = set()

    pending = [root]
    while pending:
        idx = pending.pop()
        node = nodes[idx]
        if not node['score']:
            continue
        if node['tag'] == 'var':
            keep.add(node['v'])
        elif node['tag'] == 'add':
            li, ri = node['left'], node['right']
            pending.append(li if nodes[li]['score'] >= nodes[ri]['score'] else ri)
        elif node['tag'] == 'mul':
            pending.append(node['right'])
            pending.append(node['left'])

    return set(variables) - retained - keep


if __name__ == '__main__':
    V = lambda x: ('var', x)
    C = lambda x: ('const', x)
    A = lambda x, y: ('add', x, y)
    M = lambda x, y: ('mul', x, y)
    affine = lambda v, p=1: A(C(1), M(C(p), V(v)))
    assert solve(affine('s'), {'s'}) == set()
    assert solve(M(affine('s'), affine('u', 2)), {'s'}) == {'u'}
    assert solve(M(affine('s'), A(C(1), A(V('u'), V('v')))), {'s'}) in ({'u'}, {'v'})
    assert solve(A(C(1), A(V('s'), V('t'))), {'s','t'}) is None
    assert solve(M(affine('s'), M(affine('u', 2), affine('v', 2))), {'s'}) == {'u','v'}
    # Zero-constant child at a sum gate is permitted.
    assert solve(A(C(1), A(V('s'), V('u'))), {'s'}) == {'u'}
    # Constant padding preserves nonempty coefficients.
    assert solve(A(C(5), M(affine('s'), affine('u'))), {'s'}) == set()
    # Internal constant padding creates a positive arithmetic defect.
    assert solve(M(affine('s'), A(C(1), M(affine('u'), affine('v')))), {'s'}) == {'u','v'}
    # A legal, deeply nested input must not depend on Python's recursion limit.
    deep = affine('s')
    for _ in range(2000):
        deep = A(C(1), deep)
    assert solve(deep, {'s'}) == set()
    print('PASS: eight direct examples and a 2000-layer padding chain')
