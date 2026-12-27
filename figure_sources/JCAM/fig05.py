"""Two almost symmetric offsets and the false minimum in extrapolation."""
from plates import *
import math
from decimal import Decimal as D,localcontext
rows=json.loads(Path('data/saddle.json').read_bytes())
q=3**(-1/3);p=1-q;u=p/q;a0=p*p/(2*q)
def B(t):return -a0*(t*t+t)+(p-1-u)/12-u*u*((1+u)/(1-u)**2+(t+1)/(1-u))
zstar=-.5-1/(2*q-1)
assert [int(z['r']) for z in rows]==[2**j for j in range(3,15)]
with localcontext()as ctx:
    ctx.prec=90
    c=1/(1-D(3)**(-D(1)/3))
    for t in rows:
        assert abs(D(t['t_minus_cr'])-(D(t['maximizing_t'])-D(t['r'])*c))<D('1e-70')
        assert abs(float(t['lattice_first_coefficient'])-B(float(t['t_minus_cr'])))<1e-13
d=Board(192,texwidth(468))
d.head(1,10.3,r'(a)\enspace Lattice coefficient')
d.head(189,10.3,r'(b)\enspace Absolute error')
for x,kind,fill,m,t in [(290,'ink','ink','o','Raw'),(334,'info','white','s','Richardson'),(402,'info','info','d','Corrected')]:
    d.mark(x,7.8,2.4 if m=='d' else 2,kind,m,fill,.85)
    d.label(x+6,10.3,t,'base west','s',kind)
with d.axes('offset',27,24,145,141,(-4.65,-1.45),(-.911,-.683))as a:
    a.frame([-4,-3,-2],[(j/10,r'$-'+f'{-j/10:.1f}'+'$')for j in (-9,-8,-7)],grid='')
    a.rule(zstar,-.911,zstar,B(zstar),'gold',.61,dash)
    a.label(zstar,-.894,r'$\delta^*$','west','','muted',dx=3.4)
    a.line([(t,B(t))for t in [-4.65+3.2*i/140 for i in range(141)]],'ink',.94)
    a.label(zstar,-.755,r'$B(\delta)$','center','','ink',ex='fill=white,inner sep=1bp')
    for z in rows:
        v=float(z['t_minus_cr']);y=B(v);r=int(z['r'])
        if r in (1024,512):
            s=1 if r==1024 else -1
            a.rule(v,y,v+.64*s,y,'info',.64)
            a.mark(v,y,2.85,'info','o','white',1.18)
            a.label(v+.64*s,y-.005,'$r='+format(r,',').replace(',','{,}')+'$','north','s','info')
        else:a.mark(v,y,1.88,'info','o','info',.36)
d.label(100,185.5,r'Offset $\delta=t^*-cr$')
with d.axes('errors',218,23,245,90,(2.6,14.4),(-8.12,-.86))as a:
    a.box(8.56,-8.12,10.44,-.86,'wash',data=False)
    a.frame([],[(k,'$10^{'+str(k)+'}$')for k in [-8,-6,-4,-2]],hair='black!17')
    results=[]
    for key,m,col,fill,ex,s in [('error','o','ink','ink','',1.92),('rich_error','s','info','white',dash,2.68),('lattice_corrected_error','d','info','info','',1.92)]:
        pts=[(3+j,math.log10(float(z[key])))for j,z in enumerate(rows)if z[key]]
        a.line(pts,col,.82,ex)
        results.extend((x,y,s,col,m,fill)for x,y in pts)
    for x,y,s,col,m,fill in results:a.mark(x,y,s,col,m,fill,.72 if m=='s' else .36)
d.head(189,128,r'(c)\enspace Corrected absolute error $\times\,r^2$')
with d.axes('scaled',218,133,245,32,(2.6,14.4),(0,4.86))as a:
    a.box(8.56,0,10.44,4.86,'wash',data=False)
    a.frame(range(3,15),[0,1.5,3,4.5],sep=2.1,ticks=1.7)
    for k,z in enumerate(rows):a.box(2.76+k,0,3.24+k,float(z['scaled_lattice_corrected_error']),'info')
d.label(342,185.5,r'$\log_2 r$')
d.write()

