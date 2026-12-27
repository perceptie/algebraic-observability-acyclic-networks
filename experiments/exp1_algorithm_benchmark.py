"""Single-thread per query, pinned worker processes; sizes are nominal node ceilings."""
import csv
import multiprocessing as mp
import os
import random
import signal
import statistics
import time
from collections import defaultdict
from fractions import Fraction

from common import SEED, OUT, begin, finish, qtile, csv_rows
from trees import (Tree, generate, repair, pair_graph, graph_exact, greedy, brute,
                   coefficients, exact_fields, response_tree, VAR,CONST,ADD,MUL)

SIZES=(100,250,500,1000,2500,5000,10000,25000,50000,100000,250000,500000,1000000)
PROBS=(.25,.5,.75)
CUTOFF=10000
DEADLINE=30


def sized(size,p,rng,scale=0):
    # A full binary tree has odd size. Use the largest legal odd size.
    target=(size-1)|1
    def scale_weight():
        return rng.choice((2,3)) if scale and rng.random()<scale else 1
    weights=[scale_weight()]
    gates=bytearray()
    length=3+2*(weights[0]>1)
    while True:
        add=rng.random()<p; w=scale_weight()
        extra=(2 if add else 4)+2*(w>1)
        if length+extra>target: break
        gates.append(add); weights.append(w); length+=extra
    tree=generate(len(weights),p,0,rng,gates=iter(gates),weights=weights)
    assert len(tree.tag)==length
    root=length-1
    while len(tree.tag)<target:
        root=tree.node(ADD,tree.node(CONST,0),root)
    assert len(tree.tag)==target
    return tree


def idle_cores(allowed,n):
    from pathlib import Path
    def counters():
        data={}
        for line in Path('/proc/stat').read_text().splitlines():
            f=line.split()
            if not f[0].startswith('cpu') or not f[0][3:].isdigit(): continue
            v=list(map(int,f[1:9])); data[int(f[0][3:])]=(sum(v),v[3]+v[4])
        return data
    before=counters();time.sleep(2);after=counters()
    load={i:1-(after[i][1]-before[i][1])/max(1,after[i][0]-before[i][0]) for i in allowed}
    groups={}
    for i in allowed:
        topo=Path(f'/sys/devices/system/cpu/cpu{i}/topology')
        key=(topo.joinpath('physical_package_id').read_text(),topo.joinpath('core_id').read_text())
        groups.setdefault(key,[]).append(i)
    best=sorted(groups.values(),key=lambda vs:(max(load[v] for v in vs),sum(load[v] for v in vs)))
    return [min(vs,key=lambda v:(load[v],v)) for vs in best[:n]],load


def pin(cpus):
    idx=mp.current_process()._identity[0]-1
    os.sched_setaffinity(0,{cpus[idx%len(cpus)]})


class Timeout(Exception): pass


def timeout(*unused):
    raise Timeout()


def measured(func,limit=False):
    if limit:
        signal.signal(signal.SIGALRM,timeout)
        signal.setitimer(signal.ITIMER_REAL,DEADLINE)
    t=time.perf_counter_ns(); c=time.process_time_ns()
    try: value=func()
    except Timeout: return None,(time.perf_counter_ns()-t)/1e6,(time.process_time_ns()-c)/1e6,'timeout'
    finally:
        if limit: signal.setitimer(signal.ITIMER_REAL,0)
    return value,(time.perf_counter_ns()-t)/1e6,(time.process_time_ns()-c)/1e6,'ok'


def scale_job(args):
    size,j=args
    seed=SEED+10000000*size+j
    rng=random.Random(seed); p=PROBS[j%3]
    tree=sized(size,p,rng); S={rng.randrange(tree.n)}
    rows=[]
    for regime in ('unit','heterogeneous'):
        w=[1]*tree.n if regime=='unit' else [rng.randrange(1,101) for _ in range(tree.n)]
        methods={'TreeRepair-Exact':lambda:repair(tree,S,w)}
        if size<=CUTOFF:
            methods['PairGraph-Exact']=lambda:graph_exact(tree,S,w,pair_graph(tree,S))
            methods['Greedy-Degree' if regime=='unit' else 'Greedy-WeightRatio']=lambda:greedy(
                tree,S,w,pair_graph(tree,S),regime!='unit')
        opt=None
        for alg,func in methods.items():
            X,ms,cpu_ms,status=measured(func,alg!='TreeRepair-Exact')
            cost=sum(w[v] for v in X) if status=='ok' else None
            if alg=='TreeRepair-Exact': opt=cost
            if alg=='PairGraph-Exact' and status=='ok': assert cost==opt
            rows.append(dict(L_nominal=size,L_actual=len(tree.tag),variables=tree.n,p_par=p,
                             seed=seed,regime=regime,algorithm=alg,status=status,time_ms=ms,
                             process_cpu_ms=cpu_ms,cpu=next(iter(os.sched_getaffinity(0))),cost=cost))
    return rows


def gap_job(args):
    size,pi,j=args; seed=SEED+100000000*size+10000*pi+j
    rng=random.Random(seed); p=PROBS[pi]; attempts=0
    while True:
        attempts+=1; tree=sized(size,p,rng,scale=.12); S={rng.randrange(tree.n)}
        if repair(tree,S,[1]*tree.n): break
    beta=exact_fields(tree)[-1]
    graph=pair_graph(tree,S)
    c0=response_tree(tree,S,2,set())
    rows=[]
    for regime,w in [('unit',[1]*tree.n),('budget',beta),('heterogeneous',[rng.randint(1,100) for _ in beta])]:
        schedules=[('TreeRepair-Exact',repair(tree,S,w)),
                   ('Greedy-Degree',greedy(tree,S,w,graph,False)),
                   ('Greedy-WeightRatio',greedy(tree,S,w,graph,True))]
        opt=sum(w[v] for v in schedules[0][1])
        for alg,X in schedules:
            cost=sum(w[v] for v in X)
            assert cost>=opt>0
            cr=response_tree(tree,S,2,X)
            rows.append(dict(L_nominal=size,L_actual=len(tree.tag),variables=tree.n,p_par=p,seed=seed,
                generation_attempts=attempts,regime=regime,algorithm=alg,cost=cost,optimal_cost=opt,
                relative_overhead_pct=100*(cost-opt)/opt,removed=len(X),radius=2,
                response_before=c0,response_after=cr,residual_ratio=cr/c0))
    return rows


def brute_job(j):
    rng=random.Random(SEED+9000000+j)
    counts=defaultdict(int)
    for it in range(125):
        n=4+(it+j)%4; p=PROBS[(it+j)%3]
        tree=generate(n,p,.35 if it%2 else 0,rng,scale=.22)
        poly=coefficients(tree)
        mask=rng.randint(1,(1<<n)-1); S={i for i in range(n) if mask>>i&1}
        for reg,w in [('unit',[1]*n),('weighted',[Fraction(rng.randrange(0,101),rng.randint(1,9)) for _ in range(n)])]:
            expected=brute(poly,n,S,w)
            actual=repair(tree,S,w)
            assert (actual is None)==(expected is None)
            if actual is not None:
                assert sum(w[v] for v in actual)==sum(w[v] for v in expected)
                # Full support has to be rigid after the returned restriction,
                # including when a zero-cost vertex can be gratuitously removed.
                kept=set(range(n))-actual
                assert all(poly[1<<v]==1 for v in kept-S)
                for subset in range(1,1<<n):
                    if any(subset>>v&1 for v in actual): continue
                    prod=1
                    for v in kept:
                        if subset>>v&1: prod*=poly[1<<v]
                    assert poly.get(subset,0)==prod
            counts[reg]+=1
            counts['infinite_'+reg]+=actual is None
    return dict(counts)


def main():
    started=begin()
    allowed=sorted(os.sched_getaffinity(0))
    workers=int(os.getenv('BENCH_WORKERS','8'))
    timing_workers=int(os.getenv('BENCH_TIMING_WORKERS','1'))
    cpus,preload=idle_cores(allowed,timing_workers)
    if os.getenv('BENCH_CPUS'): cpus=list(map(int,os.environ['BENCH_CPUS'].split(',')))
    assert set(cpus)<=set(allowed) and len(cpus)>=timing_workers
    with mp.Pool(timing_workers,initializer=pin,initargs=(cpus,)) as pool:
        rows=[r for batch in pool.imap_unordered(scale_job,[(l,j) for l in SIZES for j in range(30)]) for r in batch]
    with mp.Pool(workers) as pool:
        gaps=[r for batch in pool.imap_unordered(gap_job,[(l,i,j) for l in (100,500,2000) for i in range(3) for j in range(200)],chunksize=5) for r in batch]
        checks=list(pool.imap_unordered(brute_job,range(240)))
    rows.sort(key=lambda x:(x['L_nominal'],x['seed'],x['regime'],x['algorithm']))
    gaps.sort(key=lambda x:(x['L_nominal'],x['p_par'],x['seed'],x['regime'],x['algorithm']))
    csv_rows(OUT/'exp1_scalability.csv',rows);csv_rows(OUT/'exp1_gaps.csv.gz',gaps)
    groups=defaultdict(list); gap_groups=defaultdict(list)
    for row in rows:
        if row['status']=='ok':
            groups[(row['L_nominal'],row['algorithm'],row['regime'])].append(row['time_ms'])
    for row in gaps:
        for key in [(row['L_nominal'],row['p_par'],row['regime'],row['algorithm']),
                    ('all','all',row['regime'],row['algorithm'])]:
            gap_groups[key].append(row)
    summary=[]
    for (size,alg,reg),a in sorted(groups.items()):
        a.sort(); summary.append(dict(L=size,algorithm=alg,regime=reg,n=len(a),median_ms=qtile(a,.5),
            q25_ms=qtile(a,.25),q75_ms=qtile(a,.75),mean_ms=statistics.mean(a),std_ms=statistics.stdev(a) if len(a)>1 else None))
    gap_summary=[]
    for key,rr in gap_groups.items():
        a=sorted(x['relative_overhead_pct'] for x in rr)
        gap_summary.append(dict(L=key[0],p_par=key[1],regime=key[2],algorithm=key[3],n=len(a),
            suboptimal_pct=100*sum(x>0 for x in a)/len(a),mean_overhead_pct=statistics.mean(a),
            p95_overhead_pct=qtile(a,.95),maximum_overhead_pct=max(a),
            mean_residual_ratio=statistics.mean(x['residual_ratio'] for x in rr)))
    totals={key:sum(c[key] for c in checks) for key in checks[0]}
    deep=Tree(); root=deep.affine(deep.node(VAR,0))
    while len(deep.tag)<999999: root=deep.node(ADD,deep.node(CONST,0),root)
    assert repair(deep,{0},[1])==set()
    assert totals['unit']==totals['weighted']==30000
    finish('exp1_algorithm_benchmark.py',started,dict(scale_instances=390,timed_rows=len(rows),
        gap_instances=1800,gap_rows=len(gaps),brute=totals,brute_mismatches=0,deep_chain_nodes=len(deep.tag)),
        dict(scalability=summary,gaps=gap_summary,timeout_seconds=DEADLINE,baseline_size_cap=CUTOFF,
             timeouts=sum(r['status']=='timeout' for r in rows),isolated_cpu_reservation=False,
             used_cpus=cpus[:timing_workers],timing_workers=timing_workers,cpu_busy_before=preload,seed_scheme='see scale_job, gap_job, brute_job'),
        ['trees.py','results/exp1_scalability.csv','results/exp1_gaps.csv.gz'])


if __name__=='__main__': main()

