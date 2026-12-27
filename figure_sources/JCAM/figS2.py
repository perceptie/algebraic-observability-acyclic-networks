"""Macroscopic residuals, finite-window corrections and grid maxima. Unrounded observations."""
from plates import *
def grouped(n):return format(n,',').replace(',','{,}')
from math import log,log10 as lg,exp,sqrt,erf,pi
rows=json.loads(Path('data/phase.json').read_bytes())
tab=json.loads(Path('data/finite.json').read_bytes())
p=1-3**(-1/3);q=1-p;c=1/p;u=p/q;alpha=p*p/(2*q);b0=(2*c-1)/(6*c*c*(c-1)**2)
d=Board(359,texwidth(468))
def lt(E):return [(v,'$10^{'+str(v)+'}$')for v in E]
def sample(x,y,n):return [x+(y-x)*i/n for i in range(n+1)]
budgets=[100,400,1600,6400]
data={s:sorted([(v['r']/s,lg(v['Psi']-v['logM_per_b']),lg(n/s-max(1-v['r']/s/p,0))) for v in rows+tab['additional'] if v.get('kind','phase')=='phase' and v['b']==s for n in v['maximizing_s']])for s in budgets}
assert [len(a) for a in data.values()]==[84,123,132,134]
d.label(1,7.5,'(a) and (b)','west','s')
for j,s in enumerate(budgets):
    x=84+99*j
    d.rule(x,7.5,x+19,7.5,'ink'if j%2==0 else 'info',.86,dash if j%2==0 else '')
    d.mark(x+9.5,7.5,1.9,'ink'if not j%2 else'info','so^d'[j],'white',.86)
    d.label(x+24,7.5,'$b='+grouped(s)+'$','west')
for mode in [0,1]:
    o=235*mode;L=o+28;W=198
    d.head(o+1,27,[r'(a)\enspace Growth error',r'(b)\enspace Allocation error'][mode])
    d.label(L+W,27,[r'$\Psi-\log M_r(b)/b$',r'$n^*/b-\max(1-r/(bp),0)$'][mode],'base east','s')
    with d.axes('macro'+str(mode),L,36,W,69,(0,.865),(-4.15,-1.18))as a:
        a.box(p,-4.15,.5,-1.18,'light',data=False)
        a.frame([0,.15,(p,r'{\fontsize{9.6bp}{10.6bp}\selectfont $p$}'),(.5,'$1/2$'),.65,.85],lt([-4,-3,-2]),grid='')
        for xx in [p,.5]:a.rule(xx,-4.15,xx,-1.18,'rule',.62,dot)
        for j,s in enumerate(budgets):
            col='ink'if not j%2 else'info';sty=dash if not j%2 else''
            raw=[(t,row[mode+1])for row in data[s] for t in [row[0]]]
            if not mode:
                a.line(raw,col,.76,sty)
                for f in [.082,.262,.42,.60,.796]:
                    a.mark(*min(raw,key=lambda z:abs(z[0]-f)),1.91,col,'so^d'[j],'white',.79)
            else:
                # Six radius bins before p. Draw the full sampled range in each.
                for h in range(6):
                    g=[v for t,v in raw if h*p/6<=t<(h+1)*p/6]
                    x=(h+.5)*p/6+(.0118 if j%2 else -.0118)
                    a.rule(x,min(g),x,max(g),col,.75,'',True)
                    # Identical to the global budget key. Endpoints are the two sampled extrema.
                    spread=abs(a.Y(max(g))-a.Y(min(g)))
                    r=min((1.42,1.59,1.92,1.93)[j],(spread-.68)/2)
                    for v in [min(g),max(g)]:a.mark(x,v,r,col,'so^d'[j],'white',.69)
                right=[(x,y)for x,y in raw if x>=p]
                assert all(abs(10**y*s-(3 if x<1/3 else 2))<1e-8 for x,y in right)
                a.line(right,col,.82,sty)
                for f in [.41,.6,.796]:
                    a.mark(*min(right,key=lambda z:abs(z[0]-f)),1.91,col,'so^d'[j],'white',.79)
    d.label(L,126,r'Radius fraction $r/b$','base west')
    d.label(L+W,126,r'$p=1-3^{-1/3}$','base east','s','muted')
    d.head(o+1,145,[r'(c)\enspace Budget correction',r'(d)\enspace Central correction'][mode])
    d.label(L+W,145,[r'$\sqrt r\,(R-R_0)$',r'$\sqrt N\,[F(N)-\Phi(z_2)]$'][mode],'base east')
    case,key,scales=[('window_p','r',[512,2048]),('window_half','b',[400,1600])][mode]
    low,hi,ticks=[(-.42,.052,[-.4,-.2,0]),(-.023,.45,[0,.2,.4])][mode]
    with d.axes('window'+str(mode),L,155,W,67,(-3.74,3.74),(low,hi))as a:
        a.frame(range(-3,4),ticks)
        a.rule(0,low,0,hi,'rule',.64,dash)
        def lead(t):return (1+erf(t/sqrt(2)))/2 if mode else exp(-alpha*min(t,0)**2)
        def pred(t):
            v=min(t,0)
            return exp(-t*t/2)/sqrt(2*pi) if mode else lead(t)*((5*alpha-u*u/(1-u))*v+b0*v**3)
        a.line([(x,pred(x))for x in sample(-3.65,3.65,160)],'gold',2.05)
        for j,s in enumerate(scales):
            obs=sorted((z['z_actual'],z) for z in rows if z['kind']==case and z[key]==s)
            assert len(obs)==25
            pts=[]
            for t,z in obs:
                assert abs((2*z['r']-s+2)/sqrt(s-2)-t if mode else(z['b']-c*s)/sqrt(s)-t)<1e-10
                m=sqrt(s-2*mode)*(z['ratio']-lead(t))
                assert low<m<hi
                pts.append((t,m))
            col='info'if j else 'ink'
            a.line(pts,col,.89,''if j else dash)
            for t,v in pts[::4]:a.mark(t,v,1.76 if j else 2.36,col,'o'if j else's',col if j else'white',.72)
    for j,s in enumerate(scales):
        x=L+10 if mode else L+126;y=169+j*12.2 if mode else 198+j*13
        col='info'if j else'ink'
        d.rule(x,y,x+16,y,col,.92,''if j else dash)
        d.mark(x+8,y,1.75 if j else 2.13,col,'o'if j else's',col if j else'white',.68)
        d.label(x+20,y,'$'+key+'='+grouped(s)+'$','west','s')
    d.label(L+W/2,244,[r'$z_1=(b-cr)/\sqrt r$',r'$z_2=(2r-N)/\sqrt N,\quad N=b-2$'][mode])
    d.head(o+1,264,[r'(e)\enspace Budget window',r'(f)\enspace Central window'][mode])
    for j,t in enumerate(['Leading','Corrected']):
        x=L+91+j*54
        d.mark(x,261.4,2,'info' if j else 'ink','o'if j else's','info'if j else'white',.78)
        d.label(x+6,261.4,t,'west','s')
    entry=sorted((int(z['scale']),lg(float(z['raw'])),lg(float(z['corrected'])))for z in tab['error'] if z['window']==['budget','central'][mode])
    assert len(entry)==9
    with d.axes('maxima'+str(mode),L,274,W,57,(-.4,8.4),(-5.47,-1.05))as a:
        a.frame([(i,f'{s:,}')for i,(s,_,_)in enumerate(entry)if not i%2],lt([-5,-4,-3,-2]))
        for i,(s,y,z) in enumerate(entry):
            assert y>z and s==2**(5+mode+i)
            a.rule(i,y,i,z,'gold',1.28,'',True)
            a.mark(i,y,2.58,'ink','s','white',.78);a.mark(i,z,2.00,'info','o','info',.42,'preaction={draw=white,line width=1.4bp}')
    d.label(L+W/2,352,[r'Radius $r$',r'Budget $b$'][mode])
d.write()

