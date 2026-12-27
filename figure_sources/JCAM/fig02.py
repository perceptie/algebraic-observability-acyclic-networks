"""Residue test at two budgets. Evaluate every possible split in exact integers."""
from plates import *
from math import comb,floor
p=1-3**(-1/3)
g=[1]
for n in range(1,78):g.append(max(k*g[n-k]for k in range(1,n+1)))
d=Board(128,texwidth(468))
for j,(r,b)in enumerate([(22,73),(23,77)]):
    K=floor(r/p);assert K+2==b
    v=[g[b-t]*sum(comb(t,i)for i in range(r+1)) for t in range(b)]
    peak=max(v);assert v.count(peak)==1 and v.index(peak)==[70,71][j]
    x=j*237
    d.head(x+1,10.25,['(a)','(b)'][j]+r'\enspace $r='+str(r)+r',\quad b='+str(b)+'$')
    d.label(x+226,10.25,r'$g(b-t)H_r(t)/M_r(b)$ (\%)','base east')
    with d.axes('radius'+str(r),x+23.5,29,202.5,70,(K-4.47,K-.53),(92,100.7))as a:
        a.frame(range(K-4,K),[92,94,96,98,100],grid='')
        for y in (94,96,98):a.rule(K-4.47,y,K-.53,y,'rule',.36,dot)
        a.rule(K-4.47,100,K-.53,100,'ink',.47,dash)
        for t in range(K-4,K):
            q=v[t]*100/peak
            cand=t in (K-4,K-1);best=v[t]==peak
            if not best:a.rule(t,100,t,q,'gold',1.04 if cand else .69,'',True)
            if cand:
                a.mark(t,q,2.8 if best else 2.45,'info','o' if best else 's','info'if best else 'white',1)
                a.label(t,q,('100' if best else f'{q:.3f}'), 'north','b','info',dy=6.4,ex='fill=white,inner sep=.7bp')
            else:a.mark(t,q,2.55,'muted','x','',1.04)
    d.label(x+125,121.5,r'Outside budget $t$')
# Shared symbol key between the panel headers and their axes.
for xp,m,col,word in [(147,'o','info','Winner'),(196,'s','info','Other candidate'),(278,'x','muted','Excluded')]:
    d.mark(xp,18.9,2.11,col,m,'white'if m=='s'else col,.94)
    d.label(xp+6,18.9,word,'west','s',col)
d.write()

