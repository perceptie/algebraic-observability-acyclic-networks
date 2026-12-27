"""Finite-size departures on a separate linear scale in the two critical windows."""
from plates import *
def grouped(n):return format(n,',').replace(',','{,}')
import math
rows=json.loads(Path('data/phase.json').read_bytes())
p=1-3**(-1/3);q=1-p;c=1/p;alpha=.5*p**2/q
def psi(t):
    if t<=p:return -math.log(q)+t*math.log(q/p)
    if t<.5:return -t*math.log(t)-(1-t)*math.log(1-t)
    return math.log(2)
def sample(N,x,y):return [x+(y-x)*i/N for i in range(N+1)]
w=texwidth(468);d=Board(280,w)
def key(x,y,text,big):
    col='info'if big else'ink'
    d.rule(x,y,x+16,y,col,.9,dash if not big else'')
    d.mark(x+8,y,1.66 if big else 1.82,col,'o'if big else's','white',.9)
    d.label(x+20,y,text,'west','s')
# Identical radius scales for the macroscopic limits.
L=24;W=201
def series(a,points,big,idx):
    color='info' if big else'ink'
    a.line(points,color,1.0 if big else.86,''if big else dash)
    for k in idx:a.mark(*points[k],1.61 if big else 1.75,color,'o'if big else's','white',.85)
for mode in range(2):
    name=['growth','retained'][mode];y=[41,165][mode];h=[79,85][mode]
    title=[r'(a)\enspace Growth rate',r'(b)\enspace Retained fraction'][mode]
    d.head(1,y-(30 if mode==0 else 12),title)
    d.label(225,y-(30 if mode==0 else 12),[r'$\log M_r(b)/b$',r'$n^*/b$'][mode],'base east','b')
    if not mode:
        d.rule(25,25,42,25,'gold',2.4)
        d.label(46,25,'Limit','west','s')
        key(85,25,r'$b=100$',False)
        key(156,25,r'$b=6{,}400$',True)
    low,high,yt=((.34,.725,[.4,.5,.6,.7]),(-.067,1.04,[0,.25,.5,.75,1]))[mode]
    with d.axes(name,L,y,W,h,(0,.85),(low,high))as a:
        a.box(p,low,.5,high,'light',data=False)
        a.frame([0,.15,(p,r'{\fontsize{9.6bp}{10.6bp}\selectfont $p$}'),(.5,'$1/2$'),.65,.85],yt,grid='')
        for q0 in ([.4,.5,.6,.7] if not mode else[0,.5,1]):
            a.rule(0,q0,.85,q0,'black!15',.36)
        for q0 in [p,.5]:a.rule(q0,low,q0,high,'hint',.52,dot)
        target=lambda g:psi(g) if not mode else max(1-g/p,0.)
        grid=[0,p,.85]if mode else[0]+sample(100,p,.5)+[.85]
        a.line([(v,target(v))for v in grid],'gold',2.58)
        for b in [6400,100]:
            vals=sorted([v for v in rows if v['kind']=='phase'and v['b']==b],key=lambda z:z['r'])
            assert len(vals)==len(set(t['r']for t in vals))==(134 if b==6400 else 84)
            assert all(len(k['maximizing_s'])==1 and abs(k['Psi']-psi(k['r']/b))<1e-12 for k in vals)
            pts=[(u['r']/b,u['logM_per_b']if not mode else u['maximizing_s'][0]/b)for u in vals]
            # All observations enter the line. Every marker is centred on an observed pair.
            ref=([.05,.16,.27,.39,.53,.67,.81]if b==6400 else[.1,.215,.33,.455,.60,.74])
            idx=sorted({min(range(len(pts)),key=lambda j:abs(pts[j][0]-g))for g in ref})
            series(a,pts,b==6400,idx)
d.label(L,274,r'Radius fraction $r/b$','base west')
d.label(L+W,274,r'$p=1-3^{-1/3}$','base east','s','muted')
# Integer split. The zero column is a different set of budgets.
pairs=sorted((3*r['r']-6400,r['maximizing_s'][0])for r in rows if r['kind']=='phase'and r['b']==6400 and 2128<=r['r']<=2138)
thirds=[r for r in rows if r['kind']=='exact_third']
assert pairs==[(j,3 if j<0 else 2)for j in range(-16,15,3)]
assert all(r['maximizing_s']==[3] and 3*r['r']==r['b']for r in thirds)and sorted(r['b']for r in thirds)==[99,399,1599,6399]
d.box(83,163,227,229,'white','rule',.5)
d.label(90,172,r'$n^*$','west','s')
d.label(221,173,'Integer split','east','bs','info')
with d.axes('third',99,179,121,25,(-17.5,17.5),(1.75,3.35))as a:
    a.frame([(-15,'$-15$'),0,15],[2,3],grid='',ticks=1.7,sep=2)
    a.rule(0,1.75,0,3.35,'muted',.5,dot)
    for u,v in pairs:a.mark(u,v,1.48,'info','o','info',.5)
    a.cap(0,3,3.58,'ink',1.54)
d.label(160,222,r'$3r-b$')
# Critical windows. Do not stack three almost coincident full-scale curves:
# display their limits and preserve ALL finite observations as signed residuals.
for i,kind in enumerate(['window_p','window_half']):
    keyvar=['r','b'][i];sizes=[(128,4096),(100,6400)][i]
    pred=lambda z:(.5*(1+math.erf(z/math.sqrt(2))) if i else math.exp(-alpha*min(0,z)**2))
    x=276;wid=183;Y=i*142
    d.head(250,Y+11,[r'(c)\enspace Budget boundary',r'(d)\enspace Central window'][i])
    d.label(459,Y+11,[r'$R$',r'$M_r(b)/2^{b-1}$'][i],'base east')
    bot,top,yt=([(.35,1.055,[.4,.7,1]),(-.052,1.055,[0,.5,1])][i])
    with d.axes(kind+'_limit',x,Y+20,wid,41,(-3.7,3.7),(bot,top))as a:
        a.box(-3.7,bot,0,top,'light',data=False)
        a.frame([(-3,''),(0,''),(3,'')],yt,grid='',ticks=2,sep=2.1)
        a.rule(0,bot,0,top,'hint',.52,dot)
        grid=sample(140,-3.7,3.7)
        a.line([(v,pred(v))for v in grid],'info',1.55)
        a.label(3.47,.55 if not i else .22,[r'$\exp(-a_0 z_-^2)$',r'$\Phi(z_2)$'][i],'east','','info')
    d.label(x,Y+70,r'Error $\times\,10^2$','west','s')
    for j,n in enumerate(sizes):key(x+61+65*j,Y+70,'$'+keyvar+'='+grouped(n)+'$',j)
    with d.axes(kind+'_residual',x,Y+79,wid,29,(-3.7,3.7),[( -2.82,.32),(-.55,4.65)][i])as a:
        a.frame(range(-3,4),[-2,0]if not i else[0,2,4],grid='',ticks=1.9,sep=2.2)
        a.rule(-3.7,0,3.7,0,'rule',.5)
        a.rule(0,a.yb[0],0,a.yb[1],'hint',.52,dot)
        for j,n in enumerate(sizes):
            sample_pts=[]
            for r in rows:
                if r['kind']!=kind or r[keyvar]!=n:continue
                b,r0=r['b'],r['r'];N=b-2
                z=(2*r0-N)/math.sqrt(N) if i else(b-c*r0)/math.sqrt(r0)
                assert abs(z-r['z_actual'])<1e-11 and abs(pred(z)-r['prediction'])<1e-11
                value=100*(r['ratio']-pred(z))
                assert a.yb[0]<value<a.yb[1] and abs(z)<3.7
                sample_pts.append((z,value))
            assert len(sample_pts)==25
            series(a,sorted(sample_pts),j,range(2*j,25,4))
    d.label(x+wid*.5,Y+130,[r'$z_1=(b-cr)/\sqrt{r}$',r'$z_2=(2r-N)/\sqrt{N},\quad N=b-2$'][i])
d.write()
