"""Exact discrete extrema; floats are used only for displayed normalized quantities."""
import math
import multiprocessing as mp
import os
from functools import lru_cache
from fractions import Fraction
from decimal import Decimal
from common import SEED,begin,finish,g,H,OUT,csv_rows
from trees import Tree,VAR,CONST,MUL,coefficients,brute,response

RHO=3**(1/3); Q=1/RHO; P=1-Q; C=1/P; KAPPA=Q/P
A=Q/((Q-P)*math.sqrt(2*math.pi*Q))


def hrow(r,b):
    if r<0: return [0]*(b+1)
    h=1; choose=0; a=[1]
    for t in range(b):
        if t==r: choose=1
        h=2*h-choose
        a.append(h)
        if t>=r: choose=choose*(t+1)//(t+1-r)
    return a


def gs(b):
    a=[1,1,2,3,4][:b+1]
    for n in range(5,b+1): a.append(3*a[n-3])
    return a


def maximum(values):
    v=max(values);return v,[i for i,x in enumerate(values) if x==v]


def envelope(b,r):
    h=hrow(r,b); G=gs(b)
    return maximum([G[b-t]*h[t] for t in range(b)])


def psi(gamma):
    if gamma<=P: return math.log(RHO)+gamma*math.log(KAPPA)
    if gamma>=.5: return math.log(2)
    return -gamma*math.log(gamma)-(1-gamma)*math.log1p(-gamma)


def phase(arg):
    kind,b,r,z=arg
    m,ts=envelope(b,r);ga=r/b
    row=dict(kind=kind,b=b,r=r,gamma=ga,z=z,M=str(m),maximizing_t=ts,
             maximizing_s=sorted(b-t for t in ts),logM_per_b=math.log(m)/b,Psi=psi(ga))
    row['rate_error']=row['logM_per_b']-row['Psi']
    if kind in ('saddle','window_p'):
        ratio=math.exp(math.log(m)-math.log(A)-b*math.log(RHO)-r*math.log(KAPPA)+.5*math.log(r))
        actual_z=(b-C*r)/math.sqrt(r)
        row.update(ratio=ratio,z_actual=actual_z,
                   prediction=math.exp(-P**2*min(actual_z,0)**2/(2*Q)),
                   t_offset=[t-C*r for t in ts])
    elif kind=='window_half':
        actual_z=(r-(b-2)/2)/(math.sqrt(b-2)/2)
        row.update(ratio=m/(1<<(b-1)),z_actual=actual_z,
                   prediction=(1+math.erf(actual_z/math.sqrt(2)))/2)
    return row


def turan(r,t,k):
    # Z_r(t,t-k): balanced (t-k)-partite clique polynomial, degrees up to r.
    if t<=k: return int(t==k)
    p=t-k
    small,nlarge=divmod(t,p)
    poly=[1]
    for size,num in [(small,p-nlarge),(small+1,nlarge)]:
        coeff=[math.comb(num,j)*size**j for j in range(min(r,num)+1)]
        new=[0]*min(r+1,len(poly)+len(coeff)-1)
        for i,x in enumerate(poly):
            for j in range(min(len(coeff),len(new)-i)): new[i+j]+=x*coeff[j]
        poly=new
    return sum(poly)


def krow(b,r,k,hs):
    out=[0]*(b+1)
    if k<=b: out[k]=1
    for t in range(k+1,min(b+1,2*k)): out[t]=turan(r,t,k)
    # When t>=2k the missing pairs are disjoint; inclusion-exclusion.
    for t in range(2*k,b+1):
        out[t]=sum((-1)**j*math.comb(k,j)*hs[j][t-2*j] for j in range(k+1))
    return out


def hierarchy(arg):
    b,r=arg; G=gs(b); H=hrow(r,b)
    m=max(G[b-t]*H[t] for t in range(b))
    hs=[hrow(r-2*j,b) for j in range(6)]
    row=dict(b=b,r=r,M=m)
    for k in range(1,6):
        vals=krow(b,r,k,hs)
        value=max((G[b-t]*vals[t] for t in range(k,b)),default=0)
        row['Turan_'+str(k)]=value
        row['t_turan_'+str(k)]=next(t for t in range(k,b) if G[b-t]*vals[t]==value)
        disjoint=max((G[b-t]*vals[t] for t in range(2*k,b)),default=0)
        row['disjoint_'+str(k)]=disjoint
        row['t_disjoint_'+str(k)]=next((t for t in range(2*k,b) if G[b-t]*vals[t]==disjoint),None)
        row['disjoint_ratio_'+str(k)]=disjoint/m
        row['ratio_'+str(k)]=value/m
        row['asymptotic_joint_'+str(k)]=(1-P*P)**k
    return row


def arith_candidates(n,t,h,k):
    # c*d=n, so C=n+d*(H-1) is maximized by the largest proper divisor d.
    # n=c*d. For prescribed n, choose the smallest divisor c>=2.
    if t<k: return 0
    c=next((d for d in range(2,math.isqrt(n)+1) if n%d==0),n)
    return n+(n//c)*(h-1)


@lru_cache(maxsize=None)
def theoretical_crossing(k):
    if k <= 2:
        return '', 'none_turan_dominates'
    if k <= 5:
        return math.sqrt(1-2**(-1/k)), 'finite_arithmetic_above_one_third'
    if k >= 8:
        return '', 'arithmetic_dominates_all_gamma'
    # 0.307 > p; the polynomial is strictly decreasing up to 1/3.
    lo, hi = Fraction(307,1000), Fraction(1,3)
    def residual(x):
        return 3*(1-x)*(1-x*x)**k-1
    assert 3*(1-lo)**3 < 1 and residual(lo) > 0 > residual(hi)
    while hi-lo >= Fraction(1,10**23):
        mid = (lo+hi)/2
        if residual(mid) > 0:
            lo = mid
        else:
            hi = mid
    mid = (lo+hi)/2
    return format(Decimal(mid.numerator)/Decimal(mid.denominator), '.22f'), 'finite_arithmetic_in_p_to_one_third'


def cross(arg):
    b,r=arg; G=gs(b)
    hs=[hrow(r-2*j,b) for j in range(9)]
    m=max(G[b-t]*hs[0][t] for t in range(b))
    # A positive defective retained pair loses at least one prime factor
    # ell of a singleton beta. Replacing beta by beta/ell costs >=2 budget
    # unless beta=ell=2, when its resulting factor 1 can be discarded.
    # Thus P/ell <= g(n-2) for n>=3. Attain with
    # (1+y)[1+prod_i(1+p_i*x_i)prod_j(1+u_j)], S={y,x_i}.
    unrep=max(G[b-t-2]*hs[0][t] for t in range(b-2))
    rows=[]
    for k in range(1,9):
        K=krow(b,r,k,hs)
        tv,zt=max((G[b-t]*K[t],t) for t in range(k,b))
        tt,jt=max((G[b-t]*K[t],t) for t in range(2*k,b))
        av,at=max((arith_candidates(b-t,t,hs[0][t],k),t) for t in range(k,b-1))
        n=b-at
        c=next((i for i in range(2,math.isqrt(n)+1) if n%i==0),n)
        special=hs[0][b-2]+1
        crossing,regime=theoretical_crossing(k)
        rows.append(dict(b=b,r=r,gamma=r/b,k=k,M=m,T_turan_k=tv,T_tilde_k=tt,
                         t_turan=zt,Z_turan_k=K[zt],t_tilde=jt,J_tilde_k=K[jt],
                         A_arith_finite_k=av,t_arith=at,c_arith=c,d_arith=n//c,
                         A_arith_finite_k_ratio=av/m,A_arith_c2d1=special,A_arith_c2d1_ratio=special/m,
                         U_unrep=unrep,U_unrep_over_half_M=f'{2*unrep}/{m}',
                         U_unrep_over_half_M_decimal=2*unrep/m,U_unrep_ratio=unrep/m,T_turan_k_ratio=tv/m,T_tilde_k_ratio=tt/m,
                         comparison=(tv>av)-(tv<av),
                         theoretical_cross=crossing,crossing_regime=regime))
    return rows


def hierarchy_long(rows):
    table=[]
    for row in rows:
        b,r=row['b'],row['r']
        for k in range(1,6):
            key=str(k);t=row['t_turan_'+key];u=row['t_disjoint_'+key]
            m=row['M'];ts=row['Turan_'+key];ds=row['disjoint_'+key] if u is not None else None
            # Integer division at the winning t recovers the local kernel
            # without a second high-degree polynomial calculation.
            table.append(dict(b=b,r=r,k=k,M=m,N=row['disjoint_1'],T_tilde=row['disjoint_2'],
                T_turan_k=ts,t_turan=t,Z_turan_k=ts//g(b-t),T_turan_k_ratio=ts/m,
                T_tilde_k=ds,t_tilde=u,J_tilde_k=None if u is None else ds//g(b-u),
                T_tilde_k_ratio=None if ds is None else ds/m,joint_limit=(1-P*P)**k))
    return table


def finite_family_checks():
    records=[]
    for c in (2,3,4,5):
        for d in (1,2,3):
            for t in range(1,7):
                f=Tree(); sv=f.node(VAR,0)
                if d>1: sv=f.node(MUL,sv,f.node(CONST,d))
                outer=f.affine(sv); inner=f.node(CONST,1)
                for _ in range(t): inner=f.node(MUL,inner,f.affine(f.node(VAR,f.n)))
                f.node(MUL,outer,f.affine(inner,c-1))
                p=coefficients(f); beta=[p[1<<v] for v in range(f.n)]
                X=brute(p,f.n,{0},[1]*f.n)
                assert beta==[c*d]+[1]*t and X==set(range(1,t+1))
                for r in (2,3,4,6):
                    assert response(p,1,r)==d*(H(r,t)+c-1)
                records.append(dict(c=c,d=d,t=t,a=p[0],b=sum(beta),distance=len(X)))
    return records


def main():
    st=begin(); jobs=[]; budgets=(100,400,1600,6400)
    for b in budgets:
        radii={round(b*(.02+.83*j/100)) for j in range(101)}
        for center in (P,1/3,.5):
            radii.update(round(b*center)+d for d in range(-5,6))
        jobs.extend(('phase',b,r,None) for r in sorted(radii) if .02<=r/b<=.85)
        n3=b-b%3
        jobs.append(('exact_third',n3,n3//3,None))
        for j in range(25):
            z=-3.5+7*j/24
            jobs.append(('window_half',b,round((b-2)/2+z*math.sqrt(b-2)/2),z))
    jobs.extend(('saddle',4*r+4,r,None) for r in (8,16,32,64,128,256,512,1024,2048,4096))
    for r in (128,512,2048,4096):
        for j in range(25):
            z=-3.5+7*j/24
            jobs.append(('window_p',round(C*r+z*math.sqrt(r)),r,z))
    with mp.Pool(int(os.getenv('BENCH_WORKERS','8'))) as pool:
        rows=pool.map(phase,jobs,3)
        hr=pool.map(hierarchy,[(b,r) for r in (2,3,4,5,6,8,12,20) for b in range(6,121)],8)
        joint=pool.map(hierarchy,[(4*r+4,r) for r in (32,64,128,256,512,1024,2048,4096)])
        cr=[row for batch in pool.map(cross,[(b,r) for b in (60,120,240,480)
                            for r in range(math.ceil(.05*b),math.floor(.8*b)+1)],3) for row in batch]
    transitions=[]
    for b in (60,120,240,480):
        for k in range(3,6):
            seq=[v for v in cr if v['b']==b and v['k']==k]
            brackets=[(u['r'],v['r']) for u,v in zip(seq,seq[1:]) if u['comparison']!=v['comparison']]
            transitions.append(dict(b=b,k=k,brackets_r=brackets,target=seq[0]['theoretical_cross']))
    periodic=[]
    for r in (2,3,4,5,6,8,12,20):
        rr={row['b']:row for row in hr if row['r']==r}
        for k in range(1,6):
            bad=[b for b in range(6,118) if rr[b]['Turan_'+str(k)]*rr[b+3]['M']!=rr[b+3]['Turan_'+str(k)]*rr[b]['M']]
            periodic.append(dict(r=r,k=k,first_permanent_budget_on_grid=1+max(bad) if bad else 6,last_comparison_budget=117))
    kernel_rows=[]
    for r in (2,3,4,5,6,8,12,20):
        for k in range(1,6):
            for t in range(k,120):
                z=turan(r,t,k)
                j=sum((-1)**m*math.comb(k,m)*H(r-2*m,t-2*m) for m in range(k+1)) if t>=2*k else None
                if j is not None: assert j==z
                kernel_rows.append(dict(r=r,k=k,t=t,Z_turan_k=z,J_tilde_k=j))
    csv_rows(OUT/'exp3_kernels.csv.gz',kernel_rows)
    csv_rows(OUT/'exp3_hierarchy_joint.csv.gz',hierarchy_long(joint))
    csv_rows(OUT/'exp3_hierarchy.csv.gz',hierarchy_long(hr));csv_rows(OUT/'exp3_crossover.csv.gz',cr)
    finish('exp3_phase_and_hierarchy.py',st,dict(phase_and_windows=len(rows),hierarchy_b_r_pairs=len(hr),hierarchy_rows=5*len(hr),supplemental_joint=5*len(joint),kernel_rows=len(kernel_rows),finite_arithmetic_family_audits=72,
           crossover=len(cr),saddle=10,first_window=100,second_window=100),
           dict(constants=dict(rho=RHO,p=P,q=Q,c=C,kappa=KAPPA,A=A),phase=rows,transitions=transitions,finite_periodicity=periodic,finite_arithmetic_polynomial_audit=finite_family_checks(),
                hierarchy_file='exp3_hierarchy.csv.gz',crossover_file='exp3_crossover.csv.gz'),
           ['trees.py','results/exp3_kernels.csv.gz','results/exp3_hierarchy.csv.gz','results/exp3_crossover.csv.gz','results/exp3_hierarchy_joint.csv.gz'])


if __name__=='__main__': main()

