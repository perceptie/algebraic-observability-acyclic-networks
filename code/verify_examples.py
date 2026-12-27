"""Check the small examples by polynomial expansion and enumerate every deletion."""
import csv
import sys
from collections import Counter
from itertools import combinations
from math import inf, prod, comb
from pathlib import Path

ONE = {frozenset(): 1}


def alternatives(*terms):
    result = Counter()
    for term in terms:
        result.update(term)
    return dict(result)


def stage(**weights):
    return alternatives(ONE, {frozenset([k]): v for k, v in weights.items()})


def series(*factors):
    f = ONE
    for factor in factors:
        assert not set().union(*f).intersection(set().union(*factor))
        f = {a | b: x*y for a, x in f.items() for b, y in factor.items()}
    return f


def subsets(labels):
    for i in range(len(labels)+1):
        yield from map(frozenset, combinations(sorted(labels), i))


def inspect(f, record, budget, empty):
    labels = frozenset().union(*f)
    S = frozenset(record)
    U = labels - S
    beta = {i: f[frozenset([i])] for i in labels}
    assert S <= labels and f[frozenset()] == empty and sum(beta.values()) == budget
    q = [sum(v for a, v in f.items() if S <= a and len(a-S) == j)
         for j in range(len(U)+1)]
    # Test the full factorization, including unreachable sets.
    bad = [a for a in subsets(labels) if a and f.get(a,0) != prod(beta[i] for i in a)]
    bad += [frozenset([i]) for i in U if beta[i] != 1]
    good = [x for x in subsets(U) if all(a & x for a in bad)]
    distance = min(map(len,good), default=inf)
    return q, distance, [x for x in good if len(x) == distance]


def examples():
    free = [stage(**{"u"+str(i):1}) for i in range(10)]
    blocks = [stage(**{"u"+str(i):1, "u"+str(i+1):1}) for i in (0,2,4)]
    for k in range(3):
        f = alternatives(ONE,series(stage(s=3),*blocks[:k],*free[2*k:6]))
        q, d, masks = inspect(f,"s",9,2)
        assert (q[:3],d,len(masks)) == ([3,18,45-3*k],k,2**k)
        for mask in masks:
            left = sum(v for a,v in f.items() if "s" in a and len(a)<=3 and not a & mask)
            assert left == (66,48,33)[k]
    for f,want in [(alternatives(ONE,series(stage(x=2),stage(y=3),*free[:4])),(66,0)),
                   (series(stage(x=1),alternatives(ONE,series(stage(y=3),*free[:4]))),(33,inf))]:
        q,d,_ = inspect(f,"xy",9,2)
        assert (sum(q[:3]),d)==want
    three = [alternatives(ONE,series(stage(x=1),stage(y=6),*free[:2])),
             series(alternatives(ONE,series(stage(x=2),stage(y=3))),*free[:2]),
             series(stage(x=2),alternatives(ONE,series(stage(y=3),*free[:2])))]
    for f,want in zip(three,[0,2,inf]):
        q,d,_ = inspect(f,"xy",9,2)
        assert q == [6,12,6] and d == want
    t = alternatives(ONE,series(stage(s=2),*blocks,*free[6:]))
    a = series(stage(s=1),alternatives(ONE,series(*free)))
    for f,want in [(t,(760,88,3)),(a,(639,210,10))]:
        q,d,_ = inspect(f,"s",12,2)
        assert (sum(q[:6]),q[6],d)==want
    left,right=stage(x=1),stage(y=1)
    f=alternatives(left,right,series(left,{frozenset("z"):1},right))
    q,d,_=inspect(f,"z",3,2)
    assert sum(q[:3])==4 and d==1
    print("PASS expanded examples and optimal restriction sets")


def all_distances():
    # Compare every labeled extension, then enumerate every possible repair.
    for u in range(1, 5):
        S = {"x"} | {t+str(i) for t in "pq" for i in range(u)}
        U = ["z"+str(i) for i in range(u)]
        free = [stage(**{z:1}) for z in U]
        def block(j):
            return series(*(stage(**{name+str(i):weight})
                            for i in range(u)
                            for name, weight in zip("pq", (2,2) if i < j else (1,4))))
        for j in [*range(u+1),inf]:
            if j == inf:
                f = series(stage(x=1), alternatives(ONE, series(block(1), *free)))
            else:
                f = series(*free[:j], alternatives(ONE, series(stage(x=1), block(j), *free[j:])))
            assert all(f[frozenset(S) | ext] == 4**u for ext in subsets(U))
            q,d,masks = inspect(f,S,1+6*u,2)
            assert q == [4**u*comb(u,i) for i in range(u+1)] and d == j
            assert masks == ([] if j == inf else [frozenset(U[:j])])
    print("PASS all labeled extensions and distances in 18 networks, u=1..4")


def boundary():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"experiments"))
    from common import thresholds
    witness = stage(s=1,u=1,v=1)
    q,d,_ = inspect(witness,"s",3,1)
    assert sum(q) == 1 and d == 2
    for r in range(2,8):
        for pure in [True,False]:
            assert thresholds(r,3,pure)[2] == sum(q)
            assert [thresholds(r,b,pure)[2] for b in range(1,7)] == [0,0,1,4 if pure else 5,9,18]
    for r,b in [(1,6),(0,3),(2,0)]:
        try:
            thresholds(r,b,False)
        except ValueError:
            continue
        raise AssertionError((r,b))
    print("PASS threshold boundaries and the three-label equality witness")


def rounding():
    path=Path(__file__).resolve().parents[1]/"experiments/results/exp8_float64_failure.csv"
    first={}
    count=trees=0
    with path.open() as stream:
        for v in csv.DictReader(stream):
            if v["test"]!="rounding":
                continue
            count+=1
            M,C,b=map(int,(v["M"],v["C"],v["b"]))
            n,m=map(int,v["threshold"].split("/"))
            assert C==n*M//m and n*M-m*C==int(v["integer_margin"])
            if v["radius"]!="2":
                assert M==2**(b-1) and m*float(C)<=n*float(M)
                continue
            bad=m*float(C)>n*float(M)
            if bad:
                first.setdefault((n,"floor"),b)
            if b%3==0:
                trees+=1
                assert M==22*3**((b-6)//3) and n*M==m*C
                if bad:
                    first.setdefault((n,"tree"),b)
            if b==99 and n==21:
                assert m*float(C)-n*float(M)==32
                print("b=99:",(m*float(C)).hex(),">",(n*float(M)).hex())
    assert count==1168 and trees==196
    assert first=={(21,"floor"):99,(10,"floor"):103,(21,"tree"):99,(10,"tree"):105}
    print("PASS 1168 rounding probes, including 196 equality trees")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    examples()
    all_distances()
    boundary()
    rounding()
