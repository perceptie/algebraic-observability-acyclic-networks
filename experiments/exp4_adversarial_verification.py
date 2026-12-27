"""Expanded screens with direct coefficient evaluation and physical DAG path enumeration."""
import hashlib
import math
import multiprocessing as mp
import os
import random
import subprocess
import sys
from collections import Counter,defaultdict
from functools import lru_cache
from common import SEED,ROOT,OUT,begin,finish,H,g,parts,thresholds,csv_rows
from exp3_phase_and_hierarchy import turan,arith_candidates
from trees import Tree,generate,coefficients,repair,response,brute,VAR,CONST,ADD,MUL

sys.path.insert(0,str(ROOT/'original_checks'))
from check_second_layer_boundary import bounded


RADII = (2, 3, 4, 6)
BATCHES = 200
SEED_OFFSETS = {'pure': 1000000, 'padded': 2000000, 'singleton': 3000000, 'multiple': 4000000}


def scalar(r):
    rows=[]
    for b in range(4,401):
        m,n,tt=thresholds(r,b,False)
        aux=max(g(b-t)*(H(r,t)-2*H(r-2,t-2)+H(r-3,t-3)) for t in range(3,b))
        margins=dict(margin_first=21*m-22*n, margin_second_aux=10*m-11*aux,
                     margin_second_exact=10*m-11*tt)
        expected=r==2 and b>=9 and b%3==0
        assert all(v>=0 and (v==0)==expected for v in margins.values()),(b,r,margins)
        rows.append(dict(r=r,b=b,M=m,N=n,T=aux,T_tilde=tt,
                         old_margin=margins['margin_second_aux'],exact_margin=margins['margin_second_exact'],**margins))
    return rows


@lru_cache(maxsize=32768)
def zbound(r,t,k):
    assert 1<=k<=t
    return turan(r,t,k)


@lru_cache(maxsize=32768)
def maximum_response(r,b):
    return max(g(b-t)*H(r,t) for t in range(b))


@lru_cache(maxsize=32768)
def master_b(r,a,n,t,k):
    block=g(n)*zbound(r,t,k)
    arithmetic=((n//D)*(H(r,t)+D-1) for D in range(2,min(n,a)+1) if n%D==0)
    return max(block,max(arithmetic,default=0))


def check_query(poly,beta,S,d,mode,counts):
    sm=sum(1<<v for v in S)
    n=sum(beta[i] for i in S)
    b=sum(beta)
    t=b-n
    P=math.prod(beta[i] for i in S)
    if mode=='padded_repairable':
        units=[u for u in range(len(beta)) if u not in S and beta[u]==1]
        defects=sum(0<poly.get((1<<s)|(1<<u),0)<beta[s] for s in S for u in units)
        counts['unit_cross_pairs']+=len(S)*len(units)
        counts['positive_unit_cross_pairs']+=defects
        counts['queries_with_positive_unit_cross']+=bool(defects)
        if len(S)>=2:
            counts['saturation_queries']+=1
            assert not defects,(poly,S,d,defects)
    for r in RADII:
        cr=response(poly,sm,r)
        if mode=='pure':
            bound=P*zbound(r,t,d)
            assert cr<=bound,(poly,S,r,d,cr,bound)
            counts['equalities']+=cr==bound
        elif mode=='padded':
            exact=maximum_response(r,b-2) if b>=3 else 0
            m=maximum_response(r,b)
            assert cr<=exact and 2*cr<=m,(poly,S,r,cr,exact,m)
            counts['master_a_equalities']+=cr==exact
            counts['equalities']+=2*cr==m
        else:
            bound=master_b(r,poly[0],n,t,d)
            assert cr<=bound,(poly,S,r,d,cr,bound)
            counts['master_b_equalities']+=cr==bound
        counts['radius_checks']+=1
    counts['tested_queries']+=1


def singleton_family(n,rng):
    # The internal constant makes every outside unit positively defective
    # against the distinguished retained singleton. Vary its label and scale.
    s=rng.randrange(n)
    D,weight=rng.randint(2,5),rng.randint(1,3)
    tree=Tree()
    outer=tree.node(MUL,tree.node(CONST,weight),tree.node(VAR,s))
    outer=tree.affine(outer)
    inner=tree.node(CONST,1)
    for u in range(n):
        if u!=s:
            inner=tree.node(MUL,inner,tree.affine(tree.node(VAR,u)))
    root=tree.node(MUL,outer,tree.affine(inner,D-1))
    if rng.randrange(2):
        tree.affine(root,rng.randint(1,4))
    return tree,[1<<s]


def candidate_tree(stream,rng):
    n=rng.randrange(4,9)
    if stream=='singleton' and rng.randrange(3)==0:
        return singleton_family(n,rng)
    par=rng.choice((.25,.5,.75))
    pad=0 if stream=='pure' else .35
    if stream in ('singleton','multiple'):
        pad=rng.choice((.35,.6,.8))
    tree=generate(n,par,pad,rng,scale=.19)
    if stream=='singleton':
        masks=rng.sample([1<<i for i in range(n)],n)
    elif stream=='multiple':
        possible=[s for s in range(1,1<<n) if s.bit_count()>=2]
        masks=rng.sample(possible,min(18,len(possible)))
    else:
        masks=rng.sample(range(1,1<<n),min(18,(1<<n)-1))
    return tree,masks


def sampled(args):
    stream,idx=args
    mode='padded_repairable' if stream in ('singleton','multiple') else stream
    quota=1250 if mode=='padded_repairable' else 2500
    rng=random.Random(SEED+SEED_OFFSETS[stream]+idx)
    counts=Counter(); strata=Counter()
    while counts['tested_queries']<quota:
        tree,masks=candidate_tree(stream,rng)
        poly=coefficients(tree); beta=[poly[1<<v] for v in range(tree.n)]
        assert min(beta)>=1 and (poly[0]==1 if mode=='pure' else poly[0]>=2)
        counts['trees']+=1
        for sm in masks:
            counts['candidate_queries']+=1
            S={i for i in range(tree.n) if sm>>i&1}
            X=repair(tree,S,[1]*tree.n)
            if (mode=='padded' and X is not None) or (mode!='padded' and not X):
                continue
            d=None if X is None else len(X)
            strata[str(d) if d is not None else 'inf']+=1
            check_query(poly,beta,S,d,mode,counts)
            if counts['tested_queries']==quota: break
    return stream,counts,strata


def exhaustive():
    total=Counter()
    groups=defaultdict(Counter)
    by_size=defaultdict(Counter)
    for poly,full,_ in bounded(3,3):
        labels=[i for i in range(3) if full>>i&1]
        dense={sum(1<<j for j,v in enumerate(labels) if m>>v&1):c for m,c in poly.items()}
        n=len(labels); beta=[dense[1<<v] for v in range(n)]
        for sm in range(1,1<<n):
            S={i for i in range(n) if sm>>i&1}; X=brute(dense,n,S,[1]*n)
            total['all_queries']+=1
            if X is None:
                mode='padded' if dense[0]>=2 else 'pure_irreparable'
            elif not X:
                mode='padded_distance_zero' if dense[0]>=2 else 'pure_distance_zero'
            else:
                mode='padded_repairable' if dense[0]>=2 else 'pure'
            if mode in ('pure','padded','padded_repairable'):
                dest=by_size['singleton' if len(S)==1 else 'multiple'] if mode=='padded_repairable' else groups[mode]
                check_query(dense,beta,S,None if X is None else len(X),mode,dest)
            else:
                total[mode+'_queries']+=1
    groups['padded_repairable']=by_size['singleton']+by_size['multiple']
    for mode,row in groups.items():
        for field,value in row.items():
            total[mode+'_'+('queries' if field=='tested_queries' else field)]=value
    return total,by_size


def physical(t):
    adjacency=defaultdict(list)
    next_node=2
    def fresh():
        nonlocal next_node
        v=next_node;next_node+=1;return v
    stack=[(len(t.tag)-1,0,1)]
    while stack:
        i,s,e=stack.pop(); op,l,r=t.tag[i],t.left[i],t.right[i]
        if op in (VAR,CONST):
            for _ in range(1 if op==VAR else l):
                mid=fresh()
                adjacency[s].append((mid,1<<l if op==VAR else 0));adjacency[mid].append((e,0))
        elif op==MUL:
            mid=fresh();stack.extend(((l,s,mid),(r,mid,e)))
        else: stack.extend(((l,s,e),(r,s,e)))
    counts=Counter(); stack=[(0,0)]
    edges=[(s,v) for s,row in adjacency.items() for v,_ in row]
    assert len(edges)==len(set(edges))
    labels=[m for row in adjacency.values() for _,m in row if m]
    assert len(labels)==t.n==len(set(labels))
    while stack:
        v,sm=stack.pop()
        if v==1: counts[sm]+=1;continue
        for w,bit in adjacency[v]: stack.append((w,sm|bit))
    assert dict(counts)==coefficients(t)
    labeled_edges=sorted((s,v,m) for s,row in adjacency.items() for v,m in row)
    graph_id=hashlib.sha256(repr(labeled_edges).encode('ascii')).hexdigest()
    return counts,next_node,len(edges),graph_id


def witness(mode,n,t,k):
    tree=Tree(); S=set()
    def variable(weight=1,ret=False):
        v=tree.n
        if ret: S.add(v)
        x=tree.node(VAR,v)
        if weight>1: x=tree.node(MUL,x,tree.node(CONST,weight))
        return x
    def factors(weights,ret):
        x=tree.node(CONST,1)
        for w in weights: x=tree.node(MUL,x,tree.affine(variable(w,ret)))
        return x
    if mode=='infinite':
        outer=tree.affine(variable(ret=True))
        inner=factors(parts(n-2),True)
        inner=tree.node(MUL,inner,factors([1]*t,False))
        tree.node(MUL,outer,tree.affine(inner))
    elif mode=='arith':
        c=next((d for d in range(2,n+1) if n%d==0))
        outer=tree.affine(variable(n//c,True));inner=factors([1]*t,False)
        tree.node(MUL,outer,tree.affine(inner,c-1))
    else:
        root=factors(parts(n),True)
        size,larger=divmod(t,t-k)
        for j in range(t-k):
            factor=tree.node(CONST,1)
            for _ in range(size+int(j<larger)): factor=tree.node(ADD,factor,variable())
            root=tree.node(MUL,root,factor)
    return tree,S


def physical_checks():
    ex=[]
    for b,r,mode in ([(b,2,'infinite') for b in (9,12,15)]+
                     [(12,r,mode) for r in (5,6,7) for mode in ('turan','arith')]):
        k=3
        if mode=='infinite':
            val,n=max((g(n-2)*H(r,b-n),n) for n in range(3,b+1))
        elif mode=='turan':
            val,n=max((g(n)*turan(r,b-n,k),n) for n in range(1,b-k))
        else:
            val,n=max((arith_candidates(n,b-n,H(r,b-n),k),n) for n in range(2,b-k+1))
        t=b-n;tree,S=witness(mode,n,t,k)
        poly,V,E,graph_id=physical(tree); got=response(poly,sum(1<<v for v in S),r)
        X=brute(poly,tree.n,S,[1]*tree.n)
        assert sum(poly[1<<u] for u in range(tree.n))==b and got==val
        m=thresholds(r,b,False)[0]
        if mode=='infinite': assert X is None and 2*got==m
        elif mode=='turan': assert X is not None and len(X)==k
        else: assert X is not None and len(X)==t>=k
        ex.append(dict(b=b,r=r,mode=mode,graph_id=graph_id,retained_budget=n,M=m,C=got,
                       d=None if X is None else len(X),vertices=V,edges=E,paths=sum(poly.values())))
    return ex


def main():
    st=begin()
    checker=subprocess.Popen([sys.executable,'run_all.py'],cwd=ROOT/'original_checks',
                            stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    ex,ex_by_size=exhaustive()
    pc=physical_checks()
    tally=defaultdict(Counter); strata=defaultdict(Counter); by_size={}
    with mp.Pool(int(os.getenv('BENCH_WORKERS','10'))) as pool:
        sr=[z for rows in pool.map(scalar,range(2,41)) for z in rows]
        jobs=[(stream,j) for j in range(BATCHES) for stream in SEED_OFFSETS]
        for stream,count,hist in pool.imap_unordered(sampled,jobs):
            tally[stream].update(count)
            mode='padded_repairable' if stream in ('singleton','multiple') else stream
            strata[mode].update(hist)
    for stream in ('singleton','multiple'):
        by_size[stream]=tally.pop(stream)
        tally['padded_repairable'].update(by_size[stream])
    out=checker.communicate()[0]
    assert checker.returncode==0 and 'PASS: seven checks; saved mathematical fields agree' in out,out
    assert all(x['tested_queries']==500000 and x['radius_checks']==2000000 for x in tally.values())
    assert all(x['tested_queries']==250000 for x in by_size.values())
    assert by_size['multiple']['saturation_queries']==250000 and by_size['multiple']['positive_unit_cross_pairs']==0
    assert by_size['singleton']['queries_with_positive_unit_cross']>0
    distinct=len({x['graph_id'] for x in pc})
    assert (distinct,len(pc))==(5,9)
    csv_rows(OUT/'exp4_scalar.csv.gz',sr)
    originals=sorted(str(p.relative_to(ROOT)) for p in (ROOT/'original_checks').glob('*.py'))
    originals+=sorted(str(p.relative_to(ROOT)) for p in (ROOT/'original_checks/results').glob('*.json'))
    equalities={field:sum(row[field]==0 for row in sr) for field in
                ('margin_first','margin_second_aux','margin_second_exact')}
    finish('exp4_adversarial_verification.py',st,
        dict(original_checks=7,scalar_pairs=len(sr),scalar_inequalities=3*len(sr),
             equality_per_inequality=equalities['margin_first'],scalar_equalities=equalities,
             sampled=tally,sampled_by_retained_size=by_size,
             sampled_radius_checks=sum(x['radius_checks'] for x in tally.values()),
             exhaustive=ex,exhaustive_by_retained_size=ex_by_size,
             distinct_graphs=distinct,graph_radius_checks=len(pc),violations=0),
        dict(original_checker_output=out,exhaustive_grammar='archived bounded(3,3), all nonempty S',
             radii=RADII,seed_offsets=SEED_OFFSETS,seed_batches=BATCHES,
             tested_distance_counts=strata,physical_graphs=pc,
             degenerate_Z='t=k: the empty unretained extension contributes 1'),
        ['trees.py','exp3_phase_and_hierarchy.py','results/exp4_scalar.csv.gz',*originals])


if __name__=='__main__': main()

