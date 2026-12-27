"""Two series-parallel networks and their cumulative difference, with S={x}."""
from plates import *
from math import comb
from itertools import product,accumulate
from collections import Counter
def count(blocks,copies,extra):
    paths=Counter(sum(bool(y)for y in choice) for choice in product(*(range(j+1)for j in blocks)))
    return [copies*paths[i]+int(i==0)*extra for i in range(7)]
a=count([2,2,2,1,1,1,1],2,0);b=count([1]*10,1,1)
assert a==[2*sum(comb(3,j)*2**j*comb(4,k-j) for j in range(min(3,k)+1))for k in range(7)]
assert b==[comb(10,h)+int(h==0)for h in range(7)]
delta=[v-u for u,v in zip(a,b)]
acc=list(accumulate(delta));assert sum(a)==848 and sum(b)==849 and acc==[0,-10,-49,-121,-169,-121,1]
w=texwidth(468);d=Board(168,w)
def knot(x,y,r=1.42):
    d.mark(x,y,r,'ink','o','ink',.56)
def path(a,p,q,b,color='ink',width=.72):
    d.put(r'\draw['+color+',line width='+num(width)+'bp] '+coord(*a)+' .. controls '+coord(*p)+' and '+coord(*q)+' .. '+coord(*b)+';')
for i in (0,1):
    y=39+i*84;start=5;u=53;end=217
    d.head(.5,y-28.85,('('+('a','b')[i]+r')\enspace ')+[r'$d=3$',r'$d=10$'][i])
    d.label(end,y-28.85,[r'$1+(1+2x)B$',r'$(1+x)(1+D_{10})$'][i],'base east')
    # Labels are thick subedges. Private subdivisions along curved alternatives are suppressed.
    d.rule(start,y,end,y,'ink',.64)
    rise=y-11.5
    d.line([(start,y),(14,rise),(29,rise)],'ink',.76)
    d.rule(16,rise,27,rise,'ink',2.85)
    d.label(21.5,rise-7,'$x$')
    if i==0:
        path((29,rise),(39,rise-9),(49,rise-6),(u,y))
        path((29,rise),(36,rise+8),(43,y-4),(u,y))
    else:path((29,rise),(40,rise),(45,y-5),(u,y))
    knot(14,rise,1.18);knot(29,rise,1.18)
    x=u
    for k in range(7 if not i else 10):
        pair=not i and k<3
        z=x+(end-u)*(2 if pair else 1)/10
        for branch in ((-1,1)if pair else(-1,)):
            v=y+branch*10.2
            left=x+.38*(z-x);right=z-.38*(z-x)
            path((x,y),(x+2,y),(x+1.5,v),(left,v),'info',.9)
            d.rule(left,v,right,v,'info',2.7)
            path((right,v),(z-1.5,v),(z-2,y),(z,y),'info',.9)
        knot(x,y);x=z
    assert abs(end-x)<.001
    # Long bypass: around the whole network in (a), only the ten stages in (b).
    bypass=u if i else start
    z=y+18
    path((bypass,y),(bypass+2.5,y+8),(bypass+5,z),(bypass+14,z),'muted')
    d.rule(bypass+14,z,end-14,z,'muted',.73)
    path((end-14,z),(end-5,z),(end-2.5,y+8),(end,y),'muted')
    knot(start,y,1.94);knot(end,y,1.94)
    d.label(1,y+32,[r'$Q(z)=2(1+2z)^3(1+z)^4$',r'$Q(z)=1+(1+z)^{10}$'][i],'base west')
    d.label(end,y+32,r'$C_6='+str(sum([a,b][i]))+'$','base east','b','info')
d.head(241,10.15,r'(c)\enspace Cumulative difference, (b) minus (a)')
with d.axes('by_order',261,28,202,109,(-.55,6.55),(-182,5))as h:
    h.frame(range(7),[-150,-100,-50,0],grid='y',sides='lb')
    for j,value in enumerate(delta):
        prev=acc[j-1]if j else 0
        if j:h.rule(j-1+.36,prev,j-.36,prev,'muted',.62,'',True)
        if j==0:h.rule(-.36,0,.36,0,'ink',1.55,'',True)
        else:
            fill='info' if value>0 else'black!16'
            h.box(j-.36,prev,j+.36,acc[j],fill,'info'if value>0 else'muted',.46)
        if j>=2:h.label(j,(prev+acc[j])/2,'$'+format(value,'+d')+'$','center','s','white'if value>0 else'ink')
        if j==1:h.label(j,acc[j],'$-10$','north','s','ink',dy=3.1)
    h.label(5,acc[5],r'$\Sigma=%+d$'%acc[5],'south east','b','info',dx=10.4,dy=-4.8,ex='fill=white,inner sep=.7bp')
    h.label(6,acc[6],r'$\Sigma=%+d$'%acc[6],'south','b','info',dy=-3.8)
d.label(362,160,r'Additional labels $j$')
d.write()
