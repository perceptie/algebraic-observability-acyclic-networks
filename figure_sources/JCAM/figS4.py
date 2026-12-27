"""Budget by budget, contrast exponential growth with the time actually spent in each step."""
from plates import *
from math import log10 as lg
rows=json.loads(Path('data/states.json').read_bytes())
bs=[int(r['b'])for r in rows]
assert bs==list(range(2,17))
d=Board(179,texwidth(468))
ticks=list(range(2,17,2))
def powers(n):return [(v,'$10^{'+str(v)+'}$' if v else '$1$')for v in n]
d.head(1,10,r'(a)\enspace States and gate trials')
d.head(167,10,r'(b)\enspace Step time (ms)')
d.head(323,10,r'(c)\enspace Peak RSS (MiB)')
for j,(L,W,lo,hi,yv,cols) in enumerate([(25,126,.2,8.4,[2,4,6,8],['states','gate_merge_trials']),
        (191,116,-2.58,4.87,[-2,0,2,4],['dp_ms']),(345,115,.42,3.85,[1,2,3],['peak_rss_mib'])]):
    with d.axes('counts'+str(j),L,24,W,83,(1.5,16.55),(lo,hi)) as a:
        a.frame(ticks,powers(yv))
        for name in cols:
            second=name=='gate_merge_trials';col='ink'if second else'info'
            pts=[(int(z['b']),lg(float(z[name])))for z in rows]
            a.line(pts,col,.83,dash if second else'')
            for x,y in pts:a.mark(x,y,1.78,col,'s'if second else'o','white'if second else col,.7)
            if not j:
                a.label(2,7.3 if second else 6.32,'Trials'if second else'States','west','s',col,dx=17)
                a.rule(2,7.3 if second else 6.32,3.74,7.3 if second else 6.32,col,.8,dash if second else'')
                a.mark(2.85,7.3 if second else 6.32,1.7,col,'s'if second else'o','white'if second else col,.68)
            else:
                a.label(15,pts[-1][1],f"{float(rows[-1][name]):,.2f}",'east','s','info',dx=-2,ex='fill=white,inner sep=1bp')
    d.label(L+W/2,127.5,r'Budget $b$')
times=[float(z['dp_ms'])/1000 for z in rows]
t=sum(times);assert abs(t-38.711257217)<1e-8
d.head(1,150,r'Step times')
d.label(1,165,f'{t:.2f} s in total','base west','s')
with d.axes('time_share',72,149,391,12,(0,t),(0,1))as a:
    x=0
    for tag,v,color in zip([r'$b=2$--$14$',r'$b=15$',r'$b=16$'],[sum(times[:-2]),times[-2],times[-1]],['wash','gold','info']):
        a.box(x,0,x+v,1,color)
        a.label(x+v/2,1,tag,'south','s','ink',dy=-3.1)
        a.label(x+v/2,0,f'{v:.2f} s','north','s','ink',dy=3.1)
        x+=v
d.write()

