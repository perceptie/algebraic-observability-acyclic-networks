"""An absent pair is one missing triple. Pair lists are enumerated from the stages."""
from plates import *
from itertools import product,combinations
from collections import Counter
from fractions import Fraction as Q
d=Board(222,texwidth(468))
def cubic(a,b,c,e,col='ink',lw=.72):
    d.put(r'\draw['+col+',line width='+num(lw)+'bp] '+coord(*a)+' .. controls '+coord(*b)+' and '+coord(*c)+' .. '+coord(*e)+';')
def vertex(x,y,r=1.55):
    d.mark(x,y,r,'ink','o','ink',.44)
d.head(.8,10.2,r'Record $\{s\}$')
d.head(292,10.2,r'Pairs $(i,j)$')
d.head(366,10.2,r'Radius two')
for x,c,lw,t in [(83,'info',2.85,'Monitored edge'),(183,'muted',.72,'Unmonitored edge')]:
    d.rule(x,7.6,x+16,7.6,c,lw)
    d.label(x+21,7.6,t,'west','s')
for level in range(3):
    stages=[[1,2],[3,4]][:level]+[[i]for i in range(1+level*2,7)]
    paths=Counter(tuple(z for z in r if z)for r in product(*[[0,*s]for s in stages])for _ in range(3))
    counts=[sum(n for labels,n in paths.items()if len(labels)==t)for t in range(3)]
    total=sum(counts);ratio=Q(total,66)
    assert counts==[3,18,45-3*level] and ratio==[1,Q(21,22),Q(10,11)][level]
    y=48+68*level
    if level:d.rule(.8,y-34,464,y-34,'rule',.39)
    d.label(1,y-7,r'('+chr(97+level)+')','west','h')
    d.label(1,y+7,'$d='+str(level)+'$','west')
    x0=31;u=90;end=279
    d.rule(x0,y,end,y,'ink',.68)
    h=y-15
    d.line([(x0,y),(42,h),(58,h)],'ink',.76)
    for j in (-1,0,1):cubic((58,h),(69,h+11*j),(78,h-1+8*j),(u,y))
    d.rule(44,h,56,h,'ink',3)
    d.label(50,h-7,'$s$')
    for z in [42,58]:vertex(z,h,1.5)
    cubic((x0,y),(x0+3,y+13),(x0+8,y+26),(x0+21,y+26),'muted')
    d.rule(x0+21,y+26,end-21,y+26,'muted',.72)
    cubic((end-21,y+26),(end-8,y+26),(end-3,y+13),(end,y),'muted')
    x=u
    for stage in stages:
        dx=len(stage)*(end-u)/6;z=x+dx
        for j,i in enumerate(stage):
            sign=2*j-1;v=y+sign*11
            a=x+.31*dx;b=z-.31*dx
            cubic((x,y),(x+4,y),(a-5,v),(a,v),'info',.98)
            d.rule(a,v,b,v,'info',2.85)
            cubic((b,v),(b+5,v),(z-4,y),(z,y),'info',.98)
            d.label((x+z)/2,v+7.4*sign,'$'+str(i)+'$','center','','info')
        vertex(x,y);x=z
    vertex(x0,y,1.94);vertex(end,y,1.94)
    # i is the row, j the column. Crosses and holes have distinct shapes in monochrome.
    for i in range(1,6):
        d.label(294,y-14+(i-1)*9.6,str(i),'center','s','muted')
        d.label(305+(i-1)*9.6,y-24.75,str(i+1),'center','s','muted')
    for pair in combinations(range(1,7),2):
        i,j=pair;X=305+9.6*(j-2);Y=y-14+9.6*(i-1)
        if paths[pair]==3:d.mark(X,Y,2.03,'info')
        else:
            assert pair in [(1,2),(3,4)][:level]
            d.mark(X,Y,2.7,'ink','x','',1.18)
    d.label(366,y-14,r'$3(1+6+'+str(counts[2]//3)+r')$','west')
    d.label(366,y+1,r'$C_2='+str(total)+'$','west','h','info')
    d.label(366,y+17,r'$C_2/M_2='+str(ratio)+'$','west')
d.write()

