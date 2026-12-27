"""Finite falsification screen for second-layer equality classification.

The reference distance checks every coefficient after every restriction.
The classification detector reconstructs a candidate full polynomial and
compares all its coefficients, rather than accepting its support graph.
This screen is not a proof of the unbounded classification theorem.
"""
from functools import lru_cache
from itertools import combinations
from math import comb
from random import Random
from pathlib import Path
import hashlib
import json
import platform


def H(r, t):
    return 0 if min(r, t) < 0 else sum(comb(t, j) for j in range(min(r, t)+1))


def kernel(r, t):
    return H(r,t)-2*H(r-2,t-2)+H(r-4,t-4)


def mul(p, q):
    out = {}
    for i,x in p.items():
        for j,y in q.items():
            assert not i & j
            out[i|j] = out.get(i|j,0)+x*y
    return out


def expand(tree):
    if tree[0] == 'v': return {1 << tree[1]: 1}
    if tree[0] == 'c': return {0:tree[1]} if tree[1] else {}
    p,q = expand(tree[1]),expand(tree[2])
    if tree[0] == '*': return mul(p,q)
    out = dict(p)
    for m,c in q.items(): out[m] = out.get(m,0)+c
    return out


def bounded(n,cap):
    """Same coefficient-capped expression grammar as the v0.7 screen.

    Every node has disjoint variable children, nonnegative integer scalar
    multiplication and constant padding. Deduplication is by full coefficient
    vectors. The family is exhaustive for this grammar and coefficient cap.
    """
    size=1<<n
    def close(p):
        for scale in range(1,cap+1):
            scaled=tuple(scale*x for x in p)
            if max(scaled)>cap: break
            for pad in range(cap-scaled[0]+1):
                yield (scaled[0]+pad,)+scaled[1:]
    @lru_cache(None)
    def family(mask):
        if mask & (mask-1)==0:
            return set(close(tuple(int(m==mask) for m in range(size))))
        out=set()
        left=(mask-1)&mask
        while left:
            right=mask^left
            if left<right:
                for p in family(left):
                    for q in family(right):
                        added=tuple(x+y for x,y in zip(p,q))
                        if max(added)<=cap: out.update(close(added))
                        prod=[0]*size
                        for i,x in enumerate(p):
                            if x:
                                for j,y in enumerate(q):
                                    if y: prod[i|j]+=x*y
                        if max(prod)<=cap: out.update(close(tuple(prod)))
            left=(left-1)&mask
        return out
    for mask in range(1,size):
        for p in sorted(family(mask)):
            if p[0]>0 and all(p[1<<i]>0 for i in range(n) if mask&(1<<i)):
                yield {m:c for m,c in enumerate(p) if c},mask,None


def candidate_polynomial(p, full, retained):
    U=full^retained
    ids=[i for i in range(full.bit_length()) if full&(1<<i)]
    units=[i for i in ids if U&(1<<i) and p[1<<i]==1]
    twos=[i for i in ids if U&(1<<i) and p[1<<i]==2]
    if len(twos)>2 or len(units)+len(twos)!=bin(U).count('1'): return None
    missing=[(i,j) for i,j in combinations(units,2) if p.get((1<<i)|(1<<j),0)==0]
    if len(missing)!=2-len(twos): return None
    paired=[i for edge in missing for i in edge]
    if len(set(paired))!=len(paired): return None
    q={0:1}
    for i in ids:
        if retained&(1<<i) or i in twos:
            q=mul(q,{0:1,1<<i:p[1<<i]})
    for i,j in missing: q=mul(q,{0:1,1<<i:1,1<<j:1})
    for i in units:
        if i not in paired: q=mul(q,{0:1,1<<i:1})
    q[0]=p[0]
    return q,len(missing)


def coefficient_products(p,full):
    prod=[1]*(full+1)
    for m in range(1,full+1):
        if m & ~full: continue
        bit=m&-m
        prod[m]=prod[m^bit]*p[bit]
    return prod


def brute_distance(p,full,retained,prod):
    U=full^retained
    best=None
    kept=U
    while True:
        if all(p[1<<i]==1 for i in range(full.bit_length()) if kept&(1<<i)):
            surviving=retained|kept
            m=surviving
            good=True
            while m:
                if p.get(m,0)!=prod[m]: good=False;break
                m=(m-1)&surviving
            if good:
                removed=bin(U^kept).count('1')
                best=removed if best is None else min(best,removed)
        if kept==0: break
        kept=(kept-1)&U
    return best


def random_formulas(seed=20261011,attempts=5000):
    rng=Random(seed)
    def build(ids):
        if len(ids)==1:
            q=('v',ids[0])
            if rng.randrange(3)==0: q=('*',('c',rng.choice((2,3))),q)
        else:
            k=rng.randrange(1,len(ids))
            q=(rng.choice(('+','*')),build(ids[:k]),build(ids[k:]))
        if rng.randrange(4): q=('+',('c',rng.choice((0,1,1,1,2,3))),q)
        return q
    for _ in range(attempts):
        n=rng.randrange(4,8)
        p=expand(build(list(range(n))))
        if p.get(0,0)>0 and all(p.get(1<<i,0)>0 for i in range(n)):
            if sum(p[1<<i] for i in range(n))<=80:
                yield p,(1<<n)-1,None


def targeted():
    """Three proposed types, perturbed by local padding or scaling.

    Each mutant is checked at the original received set. No claim of
    exhaustive formula coverage is made for this targeted family.
    """
    def modify(q,path,mode):
        if not path:
            return ('+',('c',mode),q) if mode in (1,2) else ('*',('c',2),q)
        child=path[0]
        return (q[0],modify(q[1],path[1:],mode),q[2]) if child==1 else (q[0],q[1],modify(q[2],path[1:],mode))
    def paths(q):
        yield ()
        if q[0] in ('+','*'):
            for child in (1,2):
                for p in paths(q[child]): yield (child,)+p
    for t in range(4,7):
        for parts in [(1,),(2,),(3,),(2,2),(3,2),(3,3)]:
            for missing in range(3):
                q=('c',1);next_id=0;retained=0
                for weight in parts:
                    retained|=1<<next_id
                    q=('*',q,('+',('c',1),('*',('c',weight),('v',next_id))))
                    next_id+=1
                for block in range(2):
                    if block<missing:
                        factor=('+',('c',1),('+',('v',next_id),('v',next_id+1)))
                        next_id+=2
                    else:
                        factor=('+',('c',1),('*',('c',2),('v',next_id)))
                        next_id+=1
                    q=('*',q,factor)
                for _ in range(t-4):
                    q=('*',q,('+',('c',1),('v',next_id)))
                    next_id+=1
                full=(1<<next_id)-1
                # Including all constant nodes catches changed internal
                # normalization without changing variable disjointness.
                seen=set()
                for tree in [q]+[modify(q,path,mode) for path in paths(q) for mode in (1,2,3)]:
                    p=expand(tree)
                    if not p.get(0,0) or any(not p.get(1<<i,0) for i in range(next_id)): continue
                    if sum(p[1<<i] for i in range(next_id))>80: continue
                    key=tuple(sorted(p.items()))
                    if key not in seen:
                        seen.add(key)
                        yield p,full,[retained]


def main():
    g=[1]
    for n in range(1,81): g.append(max(k*g[n-k] for k in range(1,n+1)))
    @lru_cache(None)
    def extremum(r,b): return max(g[b-t]*kernel(r,t) for t in range(4,b))
    counts={}
    equality_types={str(i):0 for i in range(3)}
    local_equality_types={str(i):0 for i in range(3)}
    equality_query_types={str(i):0 for i in range(3)}
    local_equality_query_types={str(i):0 for i in range(3)}
    examples={}
    for source,stream in [('bounded_n3_cap8',bounded(3,8)),('bounded_n4_cap3',bounded(4,3)),
                          ('bounded_n5_cap2',bounded(5,2)),('sample',random_formulas()),('targeted',targeted())]:
        c={'formulas':0,'queries':0,'distance_ge_two_queries':0,'radius_comparisons':0,
           'local_equalities':0,'global_equalities':0,'candidate_form_queries':0,
           'infinite_distance_queries':0,'general_budget_distance_ge_two_queries':0,
           'general_budget_radius_comparisons':0,'local_radius_comparisons':0,
           'local_equality_queries':0,'global_equality_queries':0,
           'local_bound_violations':0,'global_bound_violations':0,
           'local_classification_mismatches':0,'global_classification_mismatches':0}
        for p,full,queries in stream:
            c['formulas']+=1
            prod=coefficient_products(p,full)
            n=bin(full).count('1');b=sum(p[1<<i] for i in range(full.bit_length()) if full&(1<<i))
            if queries is None:
                queries=[];s=full
                while s: queries.append(s);s=(s-1)&full
            for S in queries:
                c['queries']+=1
                d=brute_distance(p,full,S,prod)
                c['infinite_distance_queries']+=int(d is None)
                if d is not None and d<2: continue
                c['distance_ge_two_queries']+=1
                c['general_budget_distance_ge_two_queries']+=int(b>=6)
                local_equal,global_equal=False,False
                U=full^S;t=sum(p[1<<i] for i in range(full.bit_length()) if U&(1<<i))
                P=prod[S]
                candidate=candidate_polynomial(p,full,S)
                form=candidate is not None and candidate[0]==p
                c['candidate_form_queries']+=int(form)
                bydegree=[0]*(n+1)
                for mask,value in p.items():
                    if mask&S==S: bydegree[bin(mask^S).count('1')]+=value
                response=sum(bydegree[:2])
                for r in range(2,n+2):
                    if r<=n: response+=bydegree[r]
                    c['radius_comparisons']+=1
                    if t>=4:
                        c['local_radius_comparisons']+=1
                        local=P*kernel(r,t)
                        c['local_bound_violations']+=int(response>local)
                        assert response<=local,(source,'local_bound',p,S,r,response,local)
                        if response==local:
                            local_equal=True
                            c['local_equalities']+=1
                            c['local_classification_mismatches']+=int(not form or d!=2)
                            assert form,(source,'local_classification',p,S,r,d)
                            assert d==2
                            local_equality_types[str(candidate[1])]+=1
                    if b>=6:
                        c['general_budget_radius_comparisons']+=1
                        bound=extremum(r,b)
                        c['global_bound_violations']+=int(response>bound)
                        assert response<=bound,(source,'global_bound',p,S,r,response,bound)
                        numerical=form and P==g[b-t] and P*kernel(r,t)==bound
                        c['global_classification_mismatches']+=int((response==bound)!=numerical)
                        assert (response==bound)==numerical,(source,'global_iff',p,S,r,response,bound,form)
                        if response==bound:
                            global_equal=True
                            c['global_equalities']+=1
                            equality_types[str(candidate[1])]+=1
                            examples.setdefault(str(candidate[1]),{'a':p[0],'b':b,'r':r,'t':t,'S_mask':S,'distance':d,'response':response,'coefficients':p})
                if local_equal:
                    c['local_equality_queries']+=1
                    local_equality_query_types[str(candidate[1])]+=1
                if global_equal:
                    c['global_equality_queries']+=1
                    equality_query_types[str(candidate[1])]+=1
        counts[source]=c
    result={'status':'PASS','scope':'finite full-coefficient falsification screen; not a proof',
            'bounded_grammar':'read-once integer expressions with positive singleton coefficients; every coefficient at most the stated cap',
            'bounded_scopes':[{'maximum_variables':3,'coefficient_cap':8},{'maximum_variables':4,'coefficient_cap':3},{'maximum_variables':5,'coefficient_cap':2}],
            'random_seed':20261011,'random_attempts':5000,'random_variables':[4,7],'random_budget_limit':80,
            'radius_range':'2 through number_of_variables+1','reference_distance':'all restriction sets, all surviving nonempty coefficients',
            'classification_test':'reconstruct entire candidate polynomial and compare every coefficient',
            'counts':counts,'global_equality_counts_by_missing_pair_blocks':equality_types,
            'local_equality_counts_by_missing_pair_blocks':local_equality_types,'global_equality_examples':examples,
            'outcome_totals':{key:sum(c[key] for c in counts.values()) for key in next(iter(counts.values()))},
            'global_equality_query_counts_by_missing_pair_blocks':equality_query_types,
            'local_equality_query_counts_by_missing_pair_blocks':local_equality_query_types,
            'outcome_counting':'query means one formula-record/retained-set pair; equality_queries counts each such pair once if any tested radius is equal; equalities counts query/radius pairs; counts are not globally deduplicated across records or families',
            'python':platform.python_version(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    print(json.dumps(result,indent=2))


if __name__=='__main__': main()
