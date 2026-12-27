"""Six seeded witness ensembles, exact full-coefficient response and exact integer tests."""
import csv
import gzip
import math
import multiprocessing as mp
import os
import random
from collections import Counter, defaultdict
from fractions import Fraction
from common import SEED,OUT,begin,finish,thresholds,csv_rows
from trees import generate,coefficients,repair,response


def batches(args):
    pi,padded,n,chunk=args
    par=(.25,.5,.75)[pi]
    rows=[]
    for j in range(25*chunk,25*chunk+25):
        seed=SEED+10**7*pi+10**6*padded+10000*n+j
        rng=random.Random(seed)
        tree=generate(n,par,.35 if padded else 0,rng)
        poly=coefficients(tree)
        a=poly[0]; beta=[poly[1<<v] for v in range(n)]; b=sum(beta)
        assert (a>=2 if padded else a==1) and min(beta)>=1
        for sm in rng.sample(range(1,1<<n),6):
            S={i for i in range(n) if sm>>i&1}
            xu=repair(tree,S,[1]*n); xw=repair(tree,S,beta)
            # Mandatory costs are fixed, every eligible vertex has beta=1.
            assert xu==xw
            d=-1 if xu is None else len(xu)
            um=None if xu is None else sum(1<<v for v in xu)
            wm=None if xw is None else sum(1<<v for v in xw)
            wc=None if xw is None else sum(beta[v] for v in xw)
            for r in (2,3,4,6):
                m,nn,tt=thresholds(r,b,a==1)
                cr=response(poly,sm,r)
                ru=None if xu is None else response(poly,sm,r,um)
                rw=None if xw is None else response(poly,sm,r,wm)
                assert 0<=cr<=m and (ru is None or 0<=ru<=cr and rw==ru)
                rows.append(dict(p_par=par,padded=padded,n=n,seed=seed,S=sm,r=r,a=a,b=b,
                    C=cr,M=m,N=nn,T_tilde=tt,d=d,unit_mask=um,budget_mask=wm,
                    unit_card=None if xu is None else d,budget_card=None if xw is None else len(xw),
                    unit_solution_budget=wc,budget_opt_cost=wc,unit_C_after=ru,budget_C_after=rw))
    return rows


def group(d): return 'inf' if d<0 else str(d) if d<3 else '3+'


def main():
    st=begin()
    jobs=[(pi,pad,n,j) for pi in range(3) for pad in (0,1) for n in range(5,11) for j in range(20)]
    totals=Counter(); hist=defaultdict(Counter); detail=defaultdict(Counter)
    perf=defaultdict(Counter); gap=defaultdict(Counter); gap_second=defaultdict(Counter)
    quant=defaultdict(list); trade=defaultdict(Counter); trade_ratios=defaultdict(list)
    reservoirs=defaultdict(list); seen=Counter(); sampler=random.Random(SEED+789)
    file=OUT/'exp2_landscape_full.csv.gz'
    with mp.Pool(int(os.getenv('BENCH_WORKERS','8'))) as pool, gzip.open(file,'wt',newline='',compresslevel=5) as f:
        writer=None
        for batch in pool.imap(batches,jobs,chunksize=1):
            if writer is None:
                writer=csv.DictWriter(f,fieldnames=batch[0]);writer.writeheader()
            writer.writerows(batch)
            for row in batch:
                p,pad,r,d,c,m,nn,tt=[row[k] for k in ('p_par','padded','r','d','C','M','N','T_tilde')]
                en=f'{p:.2f}/'+('padded' if pad else 'pure'); cl=group(d); key=(en,cl)
                detail[en]['inf' if d<0 else str(d) if d<4 else '4+']+=int(r==2)
                hist[en][cl]+=int(r==2); totals[en]+=int(r==2)
                quant[key].append(Fraction(c,m))
                label= lambda met,truth,pred:perf[(en,met)].update(
                    [ ('TP' if truth else 'FP') if pred else ('FN' if truth else 'TN') ])
                label('21/22',d==0,22*c>21*m)
                label('N',d==0,c>nn)
                label('10/11',0<=d<=1,11*c>10*m)
                label('T_tilde',0<=d<=1,c>tt)
                label('1/2',d>=0,2*c>m)
                if d>=0:
                    trade[en]['finite_query_radii']+=1
                    trade[en]['cost_exceeds_cardinality']+=row['budget_opt_cost']>d
                    trade[en]['sum_budget_cost']+=row['budget_opt_cost']
                    trade[en]['sum_cardinality']+=d
                    if c: trade_ratios[en].append(Fraction(row['unit_C_after'],c))
                if c>tt and 11*c<=10*m:
                    gap_second[en][cl]+=1
                if c>nn and 22*c<=21*m:
                    gap[en][cl]+=1
                # Stratified reservoir, balanced over observed ensemble/distance;
                # final deterministic round robin fills sparse strata.
                seen[key]+=1; bucket=reservoirs[key]
                if len(bucket)<1100: bucket.append(row)
                else:
                    j=sampler.randrange(seen[key])
                    if j<1100: bucket[j]=row
    picked=[]; keys=sorted(reservoirs)
    for key in keys: sampler.shuffle(reservoirs[key])
    for j in range(1100):
        for key in keys:
            if j<len(reservoirs[key]) and len(picked)<6000: picked.append(reservoirs[key][j])
        if len(picked)==6000: break
    assert len(picked)==6000
    for row in picked:
        row['normalized_C']=row['C']/row['M']
        row['residual_ratio']=None if row['unit_C_after'] is None or not row['C'] else row['unit_C_after']/row['C']
    csv_rows(OUT/'exp2_landscape_samples.csv',picked)
    qs={}
    for (en,cl),vs in quant.items():
        vs.sort(); ent={}
        for q in (0,10,25,50,75,90,95,99,100):
            i,j=divmod((len(vs)-1)*q,100)
            v=vs[i] if not j else (vs[i]*(100-j)+vs[i+1]*j)/100
            ent[str(q)]=dict(exact=str(v),value=float(v))
        qs.setdefault(en,{})[cl]=ent
    conf={}
    for (en,rule),counts in perf.items():
        tp,fp,fn,tn=[counts[k] for k in ('TP','FP','FN','TN')]
        assert fp==0,(en,rule,fp)
        conf.setdefault(en,{})[rule]=dict(TP=tp,FP=fp,FN=fn,TN=tn,
            precision=tp/(tp+fp) if tp+fp else None,recall=tp/(tp+fn) if tp+fn else None)
    strata={en:{cl:dict(count=hh[cl],fraction=hh[cl]/totals[en]) for cl in ('0','1','2','3+','inf')}
            for en,hh in hist.items()}
    finish('exp2_rigidity_landscape.py',st,dict(formulas=18000,formula_retained_queries=sum(totals.values()),
            query_radii=4*sum(totals.values()),stratified_rows=len(picked),bound_violations=0),
           dict(strata=strata,detailed_counts=detail,normalized_quantiles=qs,threshold_confusion=conf,
                gap_N_to_uniform={en:{cl:gap[en][cl] for cl in ('0','1','2','3+','inf')} for en in totals},
                gap_Ttilde_to_uniform={en:{cl:gap_second[en][cl] for cl in ('0','1','2','3+','inf')} for en in totals},
                tradeoff_counts=trade,mean_residual_ratio={en:float(sum(vals)/len(vals)) for en,vals in trade_ratios.items()},
                budget_and_unit_optimal_sets_identical=True,post_repair_ratio_undefined_when_C_zero=True),
           ['trees.py','results/exp2_landscape_full.csv.gz','results/exp2_landscape_samples.csv'])


if __name__=='__main__': main()

