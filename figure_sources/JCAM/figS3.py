"""From global counts to signed gaps and exact neighboring integers. Magnify the last two rows."""
from plates import *
raw=json.loads(Path('data/cross.json').read_bytes())
vec={k:[] for k in range(1,9)}
for k,r,T,A,U,M in sorted(raw['base']):
    vec[k].append((r/480,T/M,A/M,U/M))
assert all(len(v)==361 and [(x,a,u) for x,t,a,u in v]==[(x,a,u) for x,t,a,u in vec[1]]for v in vec.values())
d=Board(314,texwidth(468))
# Reduce only collinear/screen-collinear runs, then check every omitted ordinate.
def segment(pts,eps):
    def f(k,l):
        if k+1>=l:return [k]
        x,y=pts[k];a,b=pts[l]
        error,index=max((abs(pts[j][1]-(y+(pts[j][0]-x)*(b-y)/(a-x))),j)for j in range(k+1,l))
        return f(k,index)+f(index,l) if error>eps else[k]
    use=f(0,len(pts)-1)+[len(pts)-1]
    for k,l in zip(use,use[1:]):
        x,y=pts[k];a,b=pts[l]
        assert all(abs(v-(y+(u-x)*(b-y)/(a-x)))<eps*1.001 for u,v in pts[k+1:l])
    return [pts[i]for i in use]
d.head(1,10.2,r'(a)\enspace Counts relative to $M_r(480)$')
d.head(235,10.2,r'(b)\enspace Signed gap $(T_k-A_k)/M_r(480)$')
style={1:('info',''),2:('muted',dash),3:('ink',''),4:('info',dash),5:('info',''),6:('muted',dot),7:('ink',dash)}
with d.axes('counts',26,21,194,118,(-.015,.873),(-.025,1))as a:
    a.frame([.1,.3,.5,.7],[0,.25,.5,.75,1],grid='')
    for tick in [0,.25,.5,.75,1]:a.rule(.05,tick,.8,tick,'black!15',.37)
    for k in range(1,6):
        series=[(x,t) for x,t,_,_ in vec[k]]
        col,sty=style[k]
        a.line(segment(series,.00012),col,.85,sty)
        a.label(.05,series[0][1],'$T_'+str(k)+'$','east','s',col,dx=-1.7)
    for col,idx,t,dy in [('ink',2,'$A_k$',0),('muted',3,'$U$',6.5)]:
        series=[(v[0],v[idx]) for v in vec[1]]
        a.line(segment(series,.00012),col,1.24,''if idx==2 else dot)
        a.label(.8,series[-1][1],t,'west','s',col,dx=2,dy=dy)
with d.axes('gap',262,21,200,118,(.241,.525),(-.41,.446))as a:
    a.frame([.3,.35,.4,.45,.5],[-.4,-.2,0,.2,.4],grid='')
    for tick in [-.4,-.2,.2,.4]:a.rule(.292,tick,.52,tick,'black!15',.37)
    a.rule(.241,0,.525,0,'ink',.62)
    for k in range(3,8):
        series=[(x,t-g)for x,t,g,_ in vec[k] if .29<=x<=.52]
        col,sty=style[k]
        a.line(series,col,.92,sty)
        row=.405-.079*(k-3)
        a.rule(.28,row,*series[0],col,.51)
        a.label(.28,row,'$k='+str(k)+'$','east','s',col,dx=-1)
        for i in range(12,len(series),27):
            a.mark(*series[i],1.76,col,'osd^v'[k-3],'white',.78)
for x in (123,362):d.label(x,158,r'Radius fraction $r/b$')
d.head(1,180,r'(c)\enspace Adjacent radii at the sign change')
d.label(463,180,r'$10^3(r/b-\gamma_k^*)$','base east')
d.label(3,195,'$b$','base west')
for k in range(3,8):
    L=36+(k-3)*87.5;W=76
    d.label(L+W/2,195,'$k='+str(k)+'$','base')
    for j,(y,h,bs,mul)in enumerate([(203,44,[120,240,480,960],1),(267,22,[1920,3840],.1)]):
        with d.axes(f'bracket{k}_{j}',L,y,W,h,(-8*mul,22*mul),(.5,len(bs)+.5))as a:
            a.frame([v*mul for v in (-5,0,10,20)]if not j else [(-.5,'$-0.5$'),0,1,2],
                 [(len(bs)-i,f'{b:,}') for i,b in enumerate(bs)]if k==3 else [],grid='',sides='b',ticks=1.65,sep=2.5)
            a.rule(0,.5,0,len(bs)+.5,'muted',.53,dash)
            for i,b in enumerate(bs):
                z,=[v for v in raw['bracket']if int(v['k'])==k and int(v['b'])==b]
                assert int(z['r_hi'])-int(z['r_lo'])==1 and int(z['turan_minus_arithmetic_hi'])<0<int(z['turan_minus_arithmetic_lo'])
                left,right=[1e3*(int(z[t])/b-float(z['gamma_star'])) for t in ('r_lo','r_hi')]
                assert -8*mul<left<right<22*mul
                y0=len(bs)-i
                a.box(left,y0-.185,right,y0+.185,'info')
                a.cap((left+right)/2,y0,3.15,'ink',.61)
d.label(250,307,r'Last two budgets at $10\times$ horizontal magnification')
d.write()

