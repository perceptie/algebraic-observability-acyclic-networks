"""Equal support, different pair deficits. Explicit pair ratios and path coefficients."""
from plates import *
from fractions import Fraction
from collections import Counter
from itertools import product
d=Board(144,texwidth(468))
def node(x,y,name,report=False):
    d.mark(x,y,8.22,'info','o','wash'if report else 'white',.84)
    if report:d.mark(x,y,6,'info','o','wash',.61)
    d.label(x,y-.4,'$'+name+'$')
def edge(a,b,num,den):
    r=Fraction(num,den)
    assert r in [1,Fraction(1,2)]
    c='info'if r==1 else 'ink'
    d.line([a,b],c,.86,''if r==1 else dash)
    d.label((a[0]+b[0])/2,(a[1]+b[1])/2,'$'+str(r)+'$','center','s',c,ex='fill=white,inner sep=1.4bp')
d.head(1,10.4,r'(a)\enspace One reported label')
d.head(324,10.4,r'(b)\enspace Both labels reported')
d.rule(315,3,315,141,'rule',.55)
for t,x in enumerate([76,235]):
    p,q,z=(x-48,72),(x+48,72),(x,30)
    F=Counter(a+b+c for a,b,c in product(['','x'],['','y'],['','z']if t else['','z','z']))
    F.update(['','z']if t else[''])
    assert F['']==2 and [F[k] for k in ['x','y','z']]==[1,1,2]
    for xy,k in [(p,'xz'),(q,'yz')]:edge(xy,z,F[k],2)
    edge(p,q,F['xy'],1)
    node(*z,'z',True);node(*p,'x');node(*q,'y')
    co=['z','xz','yz','xyz']
    assert sum(F[k]for k in co)==[8,5][t]and sum(F[k]<2 for k in co[1:3])==t*2
    for i,k in enumerate(co):
        h=x+(i-1.5)*28
        d.label(h,94,'$'+k+'$')
        for j in range(F[k]):d.mark(h+6.6*(j-(F[k]-1)*.5),107,2.25,'info')
    d.label(x,129,r'$C_2='+str(sum(F[k]for k in co))+r',\qquad d='+str(t*2)+'$','center','h')
p,q=(340,51),(441,51)
edge(p,q,6,4*3)
for a,k,n in [(p,'x',4),(q,'y',3)]:
    node(*a,k,True)
    d.label(a[0],29,'$c('+k+')='+str(n)+'$')
d.label(390.5,76,r'$c(xy)=6$')
d.label(390.5,98,r'$b=11,\qquad C_2=6H_2(4)$')
d.label(390.5,129,r'$C_2=66=M_2(11-2),\quad d=\infty$','center','h')
# The residual budget is 11 minus the two reported labels.
from math import comb
g=[1]
for b in range(1,10):g.append(max(k*g[b-k]for k in range(1,b+1)))
H=lambda t:sum(comb(t,i) for i in range(3))
assert max(g[9-t]*H(t)for t in range(10))==6*H(4)==66
d.write()

