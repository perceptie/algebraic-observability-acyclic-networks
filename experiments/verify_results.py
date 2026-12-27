"""Reread the archived measurements and independently check selected algorithmic identities."""
import csv
import gzip
import hashlib
import json
import math
import multiprocessing as mp
import os
import random
import statistics
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from common import ROOT,OUT,SEED,begin,finish,digest,g,H,qtile
from trees import generate,coefficients,brute,repair,pair_graph,graph_exact,greedy,VAR
from exp3_phase_and_hierarchy import turan


def verify_solver():
    rng=random.Random(SEED+91000000)
    count=0
    for i in range(640):
        n=4+i%4
        tree=generate(n,(.25,.50,.75)[i%3],0 if i%2 else .35,rng,scale=.25)
        perm=list(range(n));rng.shuffle(perm)
        for j,op in enumerate(tree.tag):
            if op==VAR: tree.left[j]=perm[tree.left[j]]
        p=coefficients(tree);beta=[p[1<<v] for v in range(n)]
        S={v for v in range(n) if rng.random()<.4} or {rng.randrange(n)}
        defect=lambda u,v:p.get((1<<u)|(1<<v),0)!=beta[u]*beta[v]
        pg=pair_graph(tree,S)
        assert (pg is None)==any(defect(u,v) for u,v in combinations(S,2))
        if pg is not None:
            adj,vs=pg
            assert all(bool(adj[u][v])==defect(u,v) for u,v in combinations(range(n),2))
            assert set(vs)=={v for v in range(n) if v not in S and beta[v]==1 and not any(defect(v,u) for u in S)}
        for w in ([1]*n,beta,[Fraction(rng.randrange(8),rng.randint(1,4)) for _ in beta]):
            truth=brute(p,n,S,w); X=repair(tree,S,w); Y=graph_exact(tree,S,w,pg)
            assert (truth is None)==(X is None)==(Y is None)
            cost=lambda xs:sum(w[v] for v in xs)
            if truth is not None:
                assert cost(truth)==cost(X)==cost(Y)
                for sol in (X,Y,greedy(tree,S,w,pg,True),greedy(tree,S,w,pg,False)):
                    kept=set(range(n))-sol
                    assert S<=kept and all(beta[v]==1 for v in kept-S)
                    for mask in range(1,1<<n):
                        if not any(mask>>v&1 for v in sol):
                            assert p.get(mask,0)==math.prod(beta[v] for v in kept if mask>>v&1)
            count+=1
    return count


def canonical(data):
    return json.dumps(data,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode()


@lru_cache(None)
def verify_crossing(k,value,regime):
    if k in (1,2) or k>=8:
        expected='none_turan_dominates' if k<=2 else 'arithmetic_dominates_all_gamma'
        assert value=='' and regime==expected
    elif k<=5:
        assert regime=='finite_arithmetic_above_one_third'
        x=Fraction(value)
        assert Fraction(1,3)<x<Fraction(1,2) and abs(2*(1-x*x)**k-1)<Fraction(1,10**14)
    else:
        assert regime=='finite_arithmetic_in_p_to_one_third'
        x=Fraction(value)
        # Strict rational sign change brackets the true root to 2e-22.
        eps=Fraction(1,10**22)
        lo,hi=x-eps,x+eps
        assert 3*(1-lo)**3<1 and hi<Fraction(1,3)
        assert 3*(1-lo)*(1-lo*lo)**k>1>3*(1-hi)*(1-hi*hi)**k


def verify_scalar(data):
    # Directly multiply the allowed local factors for one missing pair,
    # two overlapping missing pairs, and two disjoint missing pairs.
    G=[1]
    for n in range(1,401):
        G.append(max(i*G[n-i] for i in range(1,n+1)))
    hits=defaultdict(set)
    seen=set()
    fields=('margin_first','margin_second_aux','margin_second_exact')
    with gzip.open(OUT/'exp4_scalar.csv.gz','rt') as f:
        for row in csv.DictReader(f):
            b,r=int(row['b']),int(row['r'])
            assert 4<=b<=400 and 2<=r<=40 and (r,b) not in seen
            seen.add((r,b))
            def envelope(min_t,poly):
                return max(G[b-t]*sum(c*H(r-j,t-min_t) for j,c in enumerate(poly))
                           for t in range(min_t,b))
            m=envelope(0,(1,))
            n=envelope(2,(1,2))
            aux=envelope(3,(1,3,1))
            exact={4:5,5:9}.get(b) if b<=5 else envelope(4,(1,4,4))
            assert (m,n,aux,exact)==tuple(int(row[key]) for key in ('M','N','T','T_tilde'))
            margins=(21*m-22*n,10*m-11*aux,10*m-11*exact)
            assert tuple(int(row[key]) for key in fields)==margins and min(margins)>=0
            assert tuple(int(row[key]) for key in ('old_margin','exact_margin'))==margins[1:]
            for name,margin in zip(fields,margins):
                if margin==0: hits[name].add((r,b))
    assert len(seen)==data['scalar_pairs']==15483 and data['scalar_inequalities']==3*len(seen)
    expected={(2,b) for b in range(9,400,3)}
    assert data['equality_per_inequality']==len(expected)
    assert all(hits[name]==expected and data['scalar_equalities'][name]==len(expected) for name in fields)


def coefficient_distance(poly,beta):
    # Test the full coefficient of every nonempty submask of a surviving set.
    # A feasible set can be extended only by a unit outside the retained set.
    n=len(beta)
    @lru_cache(None)
    def product(mask):
        if not mask: return 1
        bit=mask&-mask
        return beta[bit.bit_length()-1]*product(mask^bit)
    @lru_cache(None)
    def saturated(mask):
        if mask.bit_count()<=1: return True
        if poly.get(mask,0)!=product(mask): return False
        bits=mask
        while bits:
            bit=bits&-bits
            if not saturated(mask^bit): return False
            bits^=bit
        return True
    units=sum(1<<u for u,weight in enumerate(beta) if weight==1)
    @lru_cache(None)
    def distance(mask):
        if not saturated(mask): return None
        best=n-mask.bit_count()
        choices=units&~mask
        while choices:
            bit=choices&-choices
            extended=distance(mask|bit)
            if extended is not None:
                best=min(best,extended)
            choices^=bit
        return best
    return distance


@lru_cache(maxsize=8192)
def audit_maximum(r,b):
    return max((g(n)*H(r,b-n) for n in range(1,b+1)),default=0)


@lru_cache(maxsize=32768)
def audit_balanced(r,t,k):
    if t==k: return 1
    if t>=2*k:
        return sum((-1)**i*math.comb(k,i)*H(r-2*i,t-2*i) for i in range(min(k,r//2)+1))
    q,extra=divmod(t,t-k)
    poly=[1]+[0]*r
    for i in range(t-k):
        for j in range(r,0,-1):
            poly[j]+=(q+(i<extra))*poly[j-1]
    return sum(poly)


@lru_cache(maxsize=32768)
def audit_repairable(r,a,n,t,k):
    # Scan factor pairs by the complementary divisor n/D.
    values=[j*(H(r,t)-1)+n for j in range(1,n//2+1) if n%j==0 and n//j<=a]
    return max([g(n)*audit_balanced(r,t,k),*values])


def audit_query(poly,beta,mask,d,mode,total):
    ids=range(len(beta))
    n=sum(beta[i] for i in ids if mask>>i&1)
    t=sum(beta)-n
    product=math.prod(beta[i] for i in ids if mask>>i&1)
    responses=[0]*7
    for subset,value in poly.items():
        if subset&mask==mask:
            degree=(subset^mask).bit_count()
            if degree<=6: responses[degree]+=value
    if mode=='padded_repairable':
        pairs=positive=0
        for u in ids:
            if mask>>u&1 or beta[u]!=1: continue
            for s in ids:
                if mask>>s&1:
                    value=poly.get((1<<s)|(1<<u),0)
                    assert 0<=value<=beta[s]
                    pairs+=1
                    positive+=value not in (0,beta[s])
        total['unit_cross_pairs']+=pairs
        total['positive_unit_cross_pairs']+=positive
        total['queries_with_positive_unit_cross']+=bool(positive)
        if mask.bit_count()>=2:
            assert positive==0
            total['saturation_queries']+=1
    for r in (2,3,4,6):
        c=sum(responses[:r+1])
        if mode=='padded':
            exact=audit_maximum(r,n+t-2) if n+t>=3 else 0
            m=audit_maximum(r,n+t)
            assert c<=exact and 2*c<=m
            total['master_a_equalities']+=c==exact
            total['equalities']+=2*c==m
        else:
            if mode=='pure':
                bound=product*audit_balanced(r,t,d)
                field='equalities'
            else:
                bound=audit_repairable(r,poly[0],n,t,d)
                field='master_b_equalities'
            assert c<=bound,(poly,beta,mask,d,c,bound)
            total[field]+=c==bound
        total['radius_checks']+=1
    total['tested_queries']+=1


def audit_batch(job):
    from exp4_adversarial_verification import candidate_tree
    stream,idx,offset=job
    mode=stream if stream in ('pure','padded') else 'padded_repairable'
    quota=2500 if stream==mode else 1250
    rng=random.Random(SEED+offset+idx)
    tally=Counter();hist=Counter()
    while tally['tested_queries']<quota:
        tree,masks=candidate_tree(stream,rng)
        poly=coefficients(tree)
        beta=[poly[1<<i] for i in range(tree.n)]
        assert min(beta)>0 and (poly[0]==1)==(mode=='pure')
        distance=coefficient_distance(poly,beta)
        tally['trees']+=1
        for mask in masks:
            tally['candidate_queries']+=1
            d=distance(mask)
            if mode=='padded':
                if d is not None: continue
            elif d is None or d==0: continue
            if stream=='singleton': assert mask.bit_count()==1
            if stream=='multiple': assert mask.bit_count()>=2
            hist['inf' if d is None else str(d)]+=1
            audit_query(poly,beta,mask,d,mode,tally)
            if tally['tested_queries']==quota: break
    return stream,tally,hist


def verify_stress(receipt,counts):
    offsets={'pure':1000000,'padded':2000000,'singleton':3000000,'multiple':4000000}
    assert receipt['seed_offsets']==offsets and receipt['seed_batches']==200 and receipt['radii']==[2,3,4,6]
    jobs=[(stream,j,offset) for j in range(200) for stream,offset in offsets.items()]
    streams=defaultdict(Counter); hist=defaultdict(Counter)
    with mp.Pool(int(os.getenv('BENCH_WORKERS','1'))) as pool:
        for stream,tally,h in pool.imap_unordered(audit_batch,jobs):
            streams[stream].update(tally)
            mode='padded_repairable' if stream in ('singleton','multiple') else stream
            hist[mode].update(h)
    by_size={s:streams.pop(s) for s in ('singleton','multiple')}
    for row in by_size.values(): streams['padded_repairable'].update(row)
    assert by_size==counts['sampled_by_retained_size'] and streams==counts['sampled']
    assert hist==receipt['tested_distance_counts']
    assert all(v['tested_queries']==250000 for v in by_size.values())
    assert by_size['multiple']['saturation_queries']==250000 and by_size['multiple']['positive_unit_cross_pairs']==0
    assert by_size['singleton']['queries_with_positive_unit_cross']>0
    assert all(v['radius_checks']==2000000 and v['tested_queries']==500000 for v in streams.values())
    assert sum(v['radius_checks'] for v in streams.values())==counts['sampled_radius_checks']==6000000
    frozen={'pure':(84732,1472767,400236),'padded':(35937,623663,2)}
    for mode,baseline in frozen.items():
        assert tuple(streams[mode][k] for k in ('trees','candidate_queries','equalities'))==baseline


def verify_grammar(counts):
    from exp4_adversarial_verification import bounded
    all_groups=defaultdict(Counter); by_size=defaultdict(Counter)
    for poly,full,_ in bounded(3,3):
        bits=[1<<i for i in range(3) if full>>i&1]
        dense={m:poly[orig] for m in range(1<<len(bits))
               if (orig:=sum(x for j,x in enumerate(bits) if m>>j&1)) in poly}
        beta=[dense[1<<j] for j in range(len(bits))]
        distance=coefficient_distance(dense,beta)
        for mask in range(1,1<<len(bits)):
            d=distance(mask)
            if d==0:
                mode='pure_distance_zero' if dense[0]==1 else 'padded_distance_zero'
            elif d is None:
                mode='pure_irreparable' if dense[0]==1 else 'padded'
            else:
                mode='pure' if dense[0]==1 else 'padded_repairable'
            if mode in ('pure','padded','padded_repairable'):
                audit_query(dense,beta,mask,d,mode,all_groups[mode])
                if mode=='padded_repairable':
                    audit_query(dense,beta,mask,d,mode,by_size['singleton' if mask.bit_count()==1 else 'multiple'])
            else: all_groups[mode]['tested_queries']+=1
    expected={'pure':510,'padded':1932,'padded_repairable':2100,'pure_irreparable':336,
              'pure_distance_zero':73,'padded_distance_zero':146}
    assert {m:v['tested_queries'] for m,v in all_groups.items()}==expected
    flat={'all_queries':sum(expected.values())}
    for mode,row in all_groups.items():
        for key,value in row.items():
            flat[mode+'_'+('queries' if key=='tested_queries' else key)]=value
    assert flat==counts['exhaustive'] and flat['all_queries']==5097
    assert by_size==counts['exhaustive_by_retained_size']


def verify_all():
    started=begin()
    ds={}
    for i in range(1,5):
        [path]=OUT.glob(f'exp{i}_*.json');d=json.loads(path.read_text());ds[i]=d
        m=d['metadata'];assert m['random_seed']==SEED
        for rel,h in m['sha256'].items():
            if rel.startswith('results/'): assert digest(ROOT/rel)==h,(path,rel)
        assert m['wall_seconds']>0 and m['python'].startswith('3.12.')
    with (OUT/'exp1_scalability.csv').open() as f:
        rows=list(csv.DictReader(f))
    levels=Counter((x['L_nominal'],x['p_par']) for x in rows if x['algorithm']=='TreeRepair-Exact' and x['regime']=='unit')
    assert len(levels)==39 and set(levels.values())=={10}
    assert all(int(x['L_actual'])==int(x['L_nominal'])-1 for x in rows)
    assert sum(x['status']=='timeout' for x in rows)==ds[1]['timeouts']
    with gzip.open(OUT/'exp1_gaps.csv.gz','rt') as f:
        gaps=list(csv.DictReader(f))
    levels=Counter((x['L_nominal'],x['p_par'],x['regime'],x['algorithm']) for x in gaps)
    assert len(levels)==81 and set(levels.values())=={200}
    assert all(int(x['L_actual'])==int(x['L_nominal'])-1 and int(x['cost'])>=int(x['optimal_cost'])>0 for x in gaps)
    counts=Counter();th=Counter();full=0
    with gzip.open(OUT/'exp2_landscape_full.csv.gz','rt') as f:
        for row in csv.DictReader(f):
            d,c,m,n,t=[int(row[k]) for k in ('d','C','M','N','T_tilde')]
            assert not ((22*c>21*m or c>n) and d!=0)
            assert not ((11*c>10*m or c>t) and d not in (0,1))
            assert not (2*c>m and d<0)
            assert row['unit_mask']==row['budget_mask']
            if row['r']=='2': counts[(row['p_par'],row['padded'],row['n'])]+=1
            full+=1
    assert full==432000 and len(counts)==36 and set(counts.values())=={3000}
    with (OUT/'exp2_landscape_samples.csv').open() as f: assert sum(1 for _ in csv.DictReader(f))==6000
    # Canonical pre-revision fingerprints cover every old scientific field.
    phase_data={k:v for k,v in ds[3].items() if k!='metadata'}
    assert hashlib.sha256(canonical(phase_data)).hexdigest()=='6815c903c59f9798f26057224e75dfa02378caeb5feed23ff7c7ceb97aa686f4'
    phase=ds[3]['phase']
    for b in (100,400,1600,6400):
        assert len({x['r'] for x in phase if x['kind']=='phase' and x['b']==b})>=60
    for row in phase:
        if row['kind']!='phase' or row['b']!=100: continue
        b,r=row['b'],row['r']
        cand=[g(b-t)*sum(math.comb(t,j) for j in range(min(t,r)+1)) for t in range(b)]
        assert int(row['M'])==max(cand) and row['maximizing_t']==[t for t,v in enumerate(cand) if v==max(cand)]
    old_cross=hashlib.sha256(); crossing_counts=Counter()
    with gzip.open(OUT/'exp3_crossover.csv.gz','rt') as f:
        for row in csv.DictReader(f):
            b,r,k=[int(row[x]) for x in ('b','r','k')]
            verify_crossing(k,row['theoretical_cross'],row['crossing_regime'])
            crossing_counts[k]+=1
            old_cross.update(canonical({x:v for x,v in row.items() if x not in ('theoretical_cross','crossing_regime')})+b'\n')
            c,d,t=[int(row[x]) for x in ('c_arith','d_arith','t_arith')]
            assert c*d+t==b and t>=k and int(row['A_arith_finite_k'])==d*(H(r,t)+c-1)
            assert int(row['U_unrep'])*2<=int(row['M'])
            for kind,local in [('turan','Z_turan_k'),('tilde','J_tilde_k')]:
                u=int(row['t_'+kind]); assert int(row['T_'+kind+'_k'])==g(b-u)*int(row[local])
            if b==60 and r in (3,9,18,24,30,48):
                candidates=[d*(H(r,b-c*d)+c-1) for c in range(2,b-k+1)
                            for d in range(1,(b-k)//c+1)]
                assert max(candidates)==int(row['A_arith_finite_k'])
                assert max(g(b-u)*turan(r,u,k) for u in range(k,b))==int(row['T_turan_k'])
    assert crossing_counts=={k:679 for k in range(1,9)}
    assert old_cross.hexdigest()=='1cfcdfee7d1175c416d7a138a34cfcdff0b639a753ea4b2db88978dd7386a068'
    with gzip.open(OUT/'exp3_hierarchy.csv.gz','rt') as f:
        compact=list(csv.DictReader(f))
    assert len(compact)==8*115*5
    for row in compact:
        if row['k']=='1': assert row['N']==row['T_tilde_k']
        if row['k']=='2': assert row['T_tilde']==row['T_tilde_k']
        if row['T_tilde_k']: assert int(row['T_turan_k'])>=int(row['T_tilde_k'])
    e4=ds[4]['metadata']['sample_counts']
    graphs=ds[4]['physical_graphs']
    frozen_graphs=[{k:v for k,v in row.items() if k!='graph_id'} for row in graphs]
    assert hashlib.sha256(canonical(frozen_graphs)).hexdigest()=='de980a5b992aa89e7ef442699ee1404c7c1b93067972c7cd826726a7c602399a'
    assert len({row['graph_id'] for row in graphs})==e4['distinct_graphs']==5
    assert len({(row['graph_id'],row['r']) for row in graphs})==len(graphs)==e4['graph_radius_checks']==9
    for row in graphs:
        if row['mode']=='infinite':
            assert 2*row['C']==row['M'] and row['C']==audit_maximum(row['r'],row['b']-2)
    assert e4['original_checks']==7==sum(s.startswith('PASS check_') for s in ds[4]['original_checker_output'].splitlines())
    verify_scalar(e4)
    verify_grammar(e4)
    verify_stress(ds[4],e4)
    assert e4['violations']==0
    print('PASS independent scalar grid, full grammar, and all six million seeded radius comparisons')
    print('PASS four host receipts, input/output SHA-256, raw grids and threshold claims')
    additional=verify_solver()
    print('PASS direct binomial enumeration at b=100 and',additional,'additional permuted-label exact and feasibility checks')
    paired=defaultdict(dict); timings=defaultdict(list); occupancy=[]
    for row in rows:
        if row['status']!='ok': continue
        L=int(row['L_nominal']); reg=row['regime']; alg=row['algorithm'];ms=float(row['time_ms'])
        paired[L,reg,row['seed']][alg]=ms
        timings[L,reg,alg].append(ms)
        if L==1000000:
            occupancy.append(float(row['process_cpu_ms'])/ms)
    speed=defaultdict(list)
    for (L,reg,_),times in paired.items():
        if 'PairGraph-Exact' in times:
            speed[L,reg].append(times['PairGraph-Exact']/times['TreeRepair-Exact'])
    speed_table=[dict(L=L,regime=reg,matched=len(v),median_paired_speedup=statistics.median(v),
                      ratio_of_medians=statistics.median(timings[L,reg,'PairGraph-Exact'])/
                      statistics.median(timings[L,reg,'TreeRepair-Exact'])) for (L,reg),v in sorted(speed.items())]
    clean=[]
    for reg in ('unit','heterogeneous'):
        subset=[row for row in rows if row['L_nominal']=='1000000' and row['regime']==reg
                and float(row['process_cpu_ms'])>=.95*float(row['time_ms'])]
        clean.append(dict(regime=reg,count=len(subset),median_wall_ms=(statistics.median(float(v['time_ms']) for v in subset) if subset else None)))
    opts=[row for row in ds[1]['gaps'] if row['L']=='all' and row['algorithm']!='TreeRepair-Exact']
    strata=Counter();conf=defaultdict(Counter)
    for info in ds[2]['strata'].values():
        for cl,v in info.items():strata[cl]+=v['count']
    for info in ds[2]['threshold_confusion'].values():
        for name,v in info.items():
            conf[name].update({k:v[k] for k in ('TP','FP','TN','FN')})
    phase_summary={}
    for typ,bound in [('window_p','r'),('window_half','b')]:
        rr=[v for v in phase if v['kind']==typ]
        last=max(v[bound] for v in rr)
        phase_summary[typ]=dict(largest=last,max_absolute_error=max(abs(v['ratio']-v['prediction'])
                                                               for v in rr if v[bound]==last))
    phase_summary['largest_saddle']=next(v['ratio'] for v in phase if v['kind']=='saddle' and v['r']==4096)
    with gzip.open(OUT/'exp3_hierarchy_joint.csv.gz','rt') as f:
        phase_summary['joint_r4096']=[dict(k=v['k'],value=float(v['T_tilde_k_ratio']),limit=float(v['joint_limit']))
                                     for v in csv.DictReader(f) if v['r']=='4096']
    occ=sorted(occupancy)
    assert hashlib.sha256(canonical(phase_summary)).hexdigest()=='c6bface568214860184c609466d798be408a5ce579928fca4e8daaede5b7fadb'
    metrics=dict(largest_tree_median_ms={k:statistics.median(timings[1000000,k,'TreeRepair-Exact'])
                 for k in ('unit','heterogeneous')},paired_speedups=speed_table,
                 largest_tree_cpu_wall_at_least_95pct=clean,largest_tree_cpu_wall_fraction=dict(p10=qtile(occ,.1),median=qtile(occ,.5)),
                 greedy=opts,ensemble_counts=strata,threshold_confusion=conf,
                 extra_above_N=sum(sum(v.values()) for v in ds[2]['gap_N_to_uniform'].values()),
                 phase=phase_summary,scalar_equality_count=ds[4]['metadata']['sample_counts']['equality_per_inequality'])
    finish('verify_results.py',started,dict(verified_block_receipts=4,independent_solver_checks=additional,
              full_landscape_rows=full,independent_small_crossover_rows=48,checked_crossover_metadata=sum(crossing_counts.values()),
              independent_scalar_inequalities=e4['scalar_inequalities'],independent_grammar_queries=e4['exhaustive']['all_queries'],
              independent_sampled_radius_checks=e4['sampled_radius_checks'],independent_saturation_queries=e4['sampled_by_retained_size']['multiple']['saturation_queries']),
           metrics,['trees.py','exp3_phase_and_hierarchy.py','exp4_adversarial_verification.py',*[str(next(OUT.glob(f'exp{i}_*.json')).relative_to(ROOT)) for i in range(1,5)]])
    print('PASS verified summary written to results/verify_results.json')


if __name__=='__main__':verify_all()

