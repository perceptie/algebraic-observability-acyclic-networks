"""Intervals give a pair graph. Directed gaps between private ports give different counts."""
from links import *
from itertools import combinations
d=Graph(237,texwidth(468))
d.head(1,10.5,r'(a)\enspace Two chains joined by the reported edge')
d.head(347,10.5,r'Ratio-one pairs in $J[V^{\prime}]$')
d.head(1,128,r'(b)\enspace Port order on a single spine')
d.head(347,128,r'Unmonitored routes')
d.rule(1,113,464,113,'rule',.48)
entrance=(5,61);exit=(321,61)
for y in [43,79]:
    left=(27,y);right=(299,y)
    d.segment(entrance,left,pos=0);d.segment(left,right,pos=.77 if y==43 else .28);d.segment(right,exit,pos=0)
    for p in (left,right):d.vertex(p,1.46)
d.label(252,36,'$A$');d.label(56,71,'$B$')
for p in [entrance,exit]:d.vertex(p,1.95)
stages=[(34,85,43,-1),(61,109,43,1),(123,171,43,-1),(218,263,79,1),(243,289,79,-1)]
for i,(x,x1,y,sign)in enumerate(stages,1):
    mid=y+sign*13.7
    a=(x,y);b=(x+12,mid);c=(x1-12,mid);e=(x1,y)
    d.segment(a,b,pos=0);d.segment(b,c,'m');d.segment(c,e,pos=0)
    d.vertex(a,1.48);d.vertex(e,1.48)
    d.label((x+x1)/2,y+sign*21.2,'$'+str(i)+'$','center','','info')
a=(182,43);b=(206,79);d.segment(a,b,'s')
d.vertex(a);d.vertex(b);d.label(204,58,'$s$')
P=[(359,33),(359,85),(394,59),(440,33),(440,85)]
g=[(i,j)for i,j in combinations(range(5),2)if stages[i][2]==stages[j][2] and stages[i][1]<stages[j][0]]
assert g==[(0,2),(1,2)]
for i,j in g:d.line([P[i],P[j]],'info',1.05)
for k,(x,y)in enumerate(P,1):
    d.mark(x,y,7.95,'info','o','wash',.71);d.label(x,y,str(k))
d.label(376,103,'$A$');d.label(440,103,'$B$')
X=lambda r:5+7.94*r
def ranks(i):return (10*i+1,10*i+3,10*i+5,10*i+(14 if i==2 else 8))
y=181
d.box(X(31),y-5,X(34),y+5,'wash')
d.rule(X(0),y,X(40),y,'ink',.87,arrow)
for k in range(4):
    l,p,q,r=ranks(k);u=159 if k!=3 else 202
    a,b,c,e=(X(l),y),(X(p),u),(X(q),u),(X(r),y)
    d.segment(a,b,pos=0);d.segment(b,c,'m' if k else 's');d.segment(c,e,pos=0)
    for f in [a,b,c,e]:d.vertex(f,1.6)
    d.label((X(p)+X(q))/2,u+(7.6 if k==3 else -7.6),'$'+(str(k)if k else's')+'$')
d.bow((X(15),159),(X(23),159),(X(16),135),(X(22),135),'muted',1.03,dash)
d.label(X(15.9),160,'$q_1$','west');d.label(X(22.1),160,'$p_2$','east')
d.label(X(25.9),157,'$q_2$','west')
d.label(X(32.2),203,'$p_3$','east')
d.label(X(31),165,r'$\ell_3$');d.label(X(34),192,'$r_2$')
d.rule(X(1),218,X(38),218,'rule',.58)
for t in sorted(q for i in range(4)for q in ranks(i)[::3]):
    d.rule(X(t),218,X(t),221,'muted',.55);d.label(X(t),228,str(t),'center','b'if t in (31,34)else's')
d.label(X(16),207,'Anchor rank')
for m,word in enumerate(['Spine','Link']):d.label(402+32*m,148,word,'center','s','muted')
d.label(455,148,'Total','center','s','muted')
for k,(i,j)in enumerate([(1,2),(2,3),(1,3)]):
    gap=int(ranks(i)[3]<ranks(j)[0]);link=int((i,j)==(1,2))
    assert gap+link==[2,0,1][k]
    y=165+23*k
    d.label(343,y,'$q_'+str(i)+r'\to p_'+str(j)+'$','west')
    for m,available in enumerate([gap,link]):
        d.mark(402+32*m,y,2.65,'info','o','info'if available else 'white',.72)
    d.label(455,y,str(gap+link),'center','h')
d.write()

