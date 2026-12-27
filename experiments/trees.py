"""Postorder binary trees with numbered variables and disjoint variable subtrees."""
import math
from array import array
from itertools import combinations

VAR, CONST, ADD, MUL = range(4)


class Tree:
    def __init__(self):
        self.tag = bytearray()
        self.left = array('i')
        self.right = array('i')
        self.n = 0

    def node(self, tag, left, right=-1):
        i = len(self.tag)
        self.tag.append(tag)
        self.left.append(left)
        self.right.append(right)
        if tag == VAR:
            self.n = max(self.n, left+1)
        return i

    def affine(self, child, c=1):
        return self.node(ADD, self.node(CONST,c), child)


def generate(n, par, pad, rng, scale=.15, *, gates=None, weights=None):
    """A Bernoulli gate at every variable split. Addition appends one
    zero-constant weighted variable to a normalized subtree. Multiplication
    splits at a uniformly random interior cut into two normalized subtrees."""
    t=Tree(); stack=[(0,n,True,None)]; result=[]
    while stack:
        lo,hi,pos,op=stack.pop()
        if op is not None:
            b,a=result.pop(),result.pop()
            root=t.node(op,a,b)
            if pad and rng.random()<pad: root=t.affine(root)
            result.append(root)
        elif hi-lo==1:
            v=t.node(VAR,lo)
            w=weights[lo] if weights is not None else (
                rng.choice((2,3)) if scale and rng.random()<scale else 1)
            if w>1: v=t.node(MUL,t.node(CONST,w),v)
            result.append(t.affine(v) if pos else v)
        else:
            add=next(gates) if gates is not None else rng.random()<par
            if add:
                left_spine=bool(rng.randrange(2))
                mid=hi-1 if left_spine else lo+1
                left_pos,right_pos=left_spine,not left_spine
            else:
                mid=rng.randrange(lo+1,hi)
                left_pos=right_pos=True
            stack.append((lo,hi,pos,ADD if add else MUL))
            stack.append((mid,hi,right_pos,None))
            stack.append((lo,mid,left_pos,None))
    if pad and constant(t)==1:
        t.affine(result[0])
    return t


def constant(t):
    a=[]
    for tag,l,r in zip(t.tag,t.left,t.right):
        a.append(0 if tag==VAR else l if tag==CONST else a[l]+a[r] if tag==ADD else a[l]*a[r])
    return a[-1]


def coefficients(t):
    polys=[]
    for tag,l,r in zip(t.tag,t.left,t.right):
        if tag==VAR: p={1<<l:1}
        elif tag==CONST: p={0:l} if l else {}
        elif tag==ADD:
            p=polys[l].copy()
            for m,v in polys[r].items(): p[m]=p.get(m,0)+v
        else: p={a|b:x*y for a,x in polys[l].items() for b,y in polys[r].items()}
        polys.append(p)
    return polys[-1]


def repair(t, S, w):
    """Four iterative passes; scores use the supplied weight arithmetic."""
    tags,ls,rs=t.tag,t.left,t.right
    L=len(tags)
    a,has,Sflag=bytearray(L),bytearray(L),bytearray(L)
    for i,(op,l,r) in enumerate(zip(tags,ls,rs)):
        if op==VAR: has[i],Sflag[i]=1,l in S
        elif op==CONST: a[i]=min(2,l)
        else:
            a[i]=min(2,a[l]+a[r] if op==ADD else a[l]*a[r])
            has[i]=has[l]|has[r]
            Sflag[i]=Sflag[l]|Sflag[r]
    out,forced=bytearray(L),bytearray(L)
    out[-1]=1
    eligible=bytearray(t.n)
    for i in range(L-1,-1,-1):
        op,l,r=tags[i],ls[i],rs[i]
        if op==VAR:
            assert out[i]>=1
            eligible[l]=not Sflag[i] and out[i]==1 and not forced[i]
        elif op>=ADD:
            bad=has[l] and has[r] and (op==ADD or out[i]*a[l]*a[r]!=1)
            if bad and Sflag[l] and Sflag[r]: return None
            forced[l]=forced[i] or (bad and Sflag[r])
            forced[r]=forced[i] or (bad and Sflag[l])
            if op==ADD: out[l]=out[r]=out[i]
            else: out[l],out[r]=min(2,out[i]*a[r]),min(2,out[i]*a[l])
    score=[0]*L
    for i,(op,l,r) in enumerate(zip(tags,ls,rs)):
        if op==VAR and eligible[l]: score[i]=w[l]
        elif op==ADD: score[i]=max(score[l],score[r])
        elif op==MUL: score[i]=score[l]+score[r]
    todo=[L-1]
    removed=set(range(t.n)).difference(S)
    while todo:
        i=todo.pop()
        if not score[i]: continue
        op,l,r=tags[i],ls[i],rs[i]
        if op==VAR: removed.discard(l)
        elif op==ADD: todo.append(l if score[l]>=score[r] else r)
        elif op==MUL: todo.extend((l,r))
    return removed


def exact_fields(t):
    """Uncapped constants, singleton coefficients and leaf ranges for LCA pairs."""
    a=[]; lo=[]; hi=[]
    for op,l,r in zip(t.tag,t.left,t.right):
        if op<ADD:
            a.append(l if op==CONST else 0)
            lo.append(l if op==VAR else t.n); hi.append(l+1 if op==VAR else 0)
        else:
            a.append(a[l]+a[r] if op==ADD else a[l]*a[r])
            lo.append(min(lo[l],lo[r])); hi.append(max(hi[l],hi[r]))
    outside=[1]*len(a); beta=[0]*t.n
    for i in range(len(a)-1,-1,-1):
        op,l,r=t.tag[i],t.left[i],t.right[i]
        if op==VAR: beta[l]=outside[i]
        if op==MUL: outside[l],outside[r]=outside[i]*a[r],outside[i]*a[l]
        if op==ADD: outside[l]=outside[r]=outside[i]
    return a,lo,hi,outside,beta


def pair_graph(t,S):
    """Every cross pair is assigned at its unique LCA. Dense boolean matrix
    holds all exact defect indicators; coefficients use the exact LCA ratio."""
    a,lo,hi,out,beta=exact_fields(t)
    # DFS order gives contiguous position intervals for arbitrary label numbering.
    order=[]; todo=[len(t.tag)-1]
    while todo:
        i=todo.pop()
        if t.tag[i]==VAR: order.append(t.left[i])
        elif t.tag[i]>=ADD: todo.extend((t.right[i],t.left[i]))
    rank={v:i for i,v in enumerate(order)}
    for i,(op,l,r) in enumerate(zip(t.tag,t.left,t.right)):
        if op==VAR: lo[i],hi[i]=rank[l],rank[l]+1
        elif op>=ADD: lo[i],hi[i]=min(lo[l],lo[r]),max(hi[l],hi[r])
    rows=[bytearray(t.n) for _ in range(t.n)]
    for i,(op,l,r) in enumerate(zip(t.tag,t.left,t.right)):
        if op<ADD or hi[l]<=lo[l] or hi[r]<=lo[r]: continue
        defective=op==ADD or out[i]*a[l]*a[r]!=1
        for j in range(lo[l],hi[l]):
            u=order[j]
            for k in range(lo[r],hi[r]):
                v=order[k]
                rows[u][v]=rows[v][u]=defective
    if any(rows[u][v] for u,v in combinations(S,2)): return None
    V=[u for u in order if u not in S and beta[u]==1 and not any(rows[u][s] for s in S)]
    return rows,V


def graph_exact(t,S,w,graph):
    """The cotree leaf order transitively orients all edges forward: at a
    join every left-to-right edge exists, and at a union none exists.
    A heaviest clique is therefore a heaviest directed path in the
    explicit adjacency matrix. This path DP scans O(|V|^2) entries."""
    if graph is None: return None
    rows,V=graph; score=[]; previous=[]
    for j,v in enumerate(V):
        best=0; pred=-1
        for i in range(j):
            if not rows[v][V[i]] and score[i]>best: best,pred=score[i],i
        score.append(best+w[v]); previous.append(pred)
    removed=set(range(t.n))-S
    if V:
        j=max(range(len(V)),key=score.__getitem__)
        while j>=0:
            removed.discard(V[j]); j=previous[j]
    return removed


def greedy(t,S,w,graph,ratio):
    if graph is None: return None
    rows,V=graph
    alive=set(V)
    deg={u:sum(rows[u][v] for v in V) for u in V}
    while True:
        bad=[v for v in alive if deg[v]]
        if not bad: break
        u=min(bad)
        for v in bad:
            # All benchmark weights are integers; cross multiplication avoids rounding.
            lv,ru=(w[v],w[u]) if ratio else (1,1)
            left,right=lv*deg[u],ru*deg[v]
            if left<right or (left==right and v<u): u=v
        alive.remove(u)
        for v in alive: deg[v]-=rows[u][v]
    return set(range(t.n))-S-alive


def brute(p,n,S,w):
    sm=sum(1<<i for i in S); U=((1<<n)-1)^sm
    prod=[1]*(1<<n)
    for m in range(1,1<<n):
        bit=m&-m; prod[m]=prod[m^bit]*p[bit]
    best=None; rem=U
    while True:
        keep=U^rem
        if all(p[1<<v]==1 for v in range(n) if keep>>v&1):
            m=sm|keep; valid=True
            while m:
                if p.get(m,0)!=prod[m]: valid=False; break
                m=(m-1)&(sm|keep)
            if valid:
                ids={v for v in range(n) if rem>>v&1}
                cost=sum(w[v] for v in ids)
                if best is None or cost<best[0]: best=cost,ids
        if rem==0: break
        rem=(rem-1)&U
    return None if best is None else best[1]


def response(p,sm,r,removed=0):
    return sum(v for m,v in p.items() if m&sm==sm and not(m&removed) and (m^sm).bit_count()<=r)


def response_tree(t,S,r,X):
    """Coefficient extraction with formal mandatory retained leaves; truncate
    only the unretained degree. A missing required child zeros a sum term."""
    polys=[]; has=[]
    for op,l,q in zip(t.tag,t.left,t.right):
        if op==VAR:
            h=l in S
            a=[1] if h else [0] if l in X else [0,1]
        elif op==CONST: h=False; a=[l]
        else:
            f,g=polys[l],polys[q]; h=has[l] or has[q]
            if op==ADD:
                if has[l] and has[q]: a=[0]
                elif has[l]: a=f
                elif has[q]: a=g
                else:
                    a=[0]*max(len(f),len(g))
                    for j,v in enumerate(f): a[j]+=v
                    for j,v in enumerate(g): a[j]+=v
            else:
                a=[0]*min(r+1,len(f)+len(g)-1)
                for j,v in enumerate(f):
                    for k in range(min(len(g),len(a)-j)): a[j+k]+=v*g[k]
        polys.append(a); has.append(h)
    return sum(polys[-1])

