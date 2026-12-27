"""Full repair and operation-level timings. Only one construction measurement per tree."""
from plates import *
from collections import defaultdict
from math import log10 as lg
from statistics import quantiles,median
v=json.loads(Path('data/tree.json').read_bytes())
def group(k,selector,test,column):
    out=defaultdict(list);keys=set()
    for row in v[k]:
        if row[selector]!=test:continue
        size=int(row.get('L',row.get('L_actual')))
        key=size,row.get('seed',row.get('tree_seed'))
        assert key not in keys;keys.add(key)
        out[size].append(float(row[column]))
    assert all(len(a)=={'static':10,'dynamic':5,'repair':30}[k]for a in out.values())
    return dict(sorted(out.items()))
def quarts(vals):return quantiles(vals,method='inclusive')
d=Board(279,texwidth(468))
d.head(1,10.3,r'(a)\enspace Full repair (ms)')
d.rule(29,25,45,25,'ink',.86,dash);d.mark(37,25,2.1,'ink','s','white',.83)
d.label(49,25,'PairGraph-Exact','west','s')
d.rule(133,25,149,25,'info',1);d.mark(141,25,2,'info')
d.label(154,25,'TreeRepair-Exact','west','s')
with d.axes('full',26,41,196,206,(1.91,6.09),(-1.065,3.31))as a:
    a.frame([(k,'$10^'+str(k)+'$')for k in range(2,7)],list(zip(range(-1,4),['0.1','1','10','100','1,000'])))
    ref=lg(9999)
    methods=['TreeRepair-Exact','PairGraph-Exact']
    med=[]
    for j,name in enumerate(methods):
        g=group('repair','algorithm',name,'time_ms')
        assert len(g)==[13,7][j]
        med.append(median(g[9999]))
        z=[(lg(L),*(lg(q)for q in quarts(V)))for L,V in g.items()]
        col=['info','ink'][j]
        path=[(x,u) for x,u,_,_ in z]+[(x,b) for x,_,_,b in reversed(z)]
        a.line(path+[path[0]],'wash' if not j else 'black!15',.4,'fill='+('wash'if not j else 'black!15'))
        a.line([(x,y)for x,_,y,_ in z],col,1.1,dash if j else'')
        for x,lo,y,hi in z:
            a.rule(x,lo,x,hi,col,.68,'',True)
            for b in [lo,hi]:a.cap(x,b,2.31,col,.65,True)
            a.mark(x,y,2.21 if j else 1.98,col,'s'if j else'o','white'if j else col,.89)
    a.rule(ref,lg(med[0])+.093,ref,lg(med[1])-.17,'muted',.56,dot)
    a.label(ref,lg(med[1]),f'{med[1]:.0f}','east','','ink',dx=-7,dy=2.8,ex='fill=white,inner sep=1bp')
    a.label(ref,lg(med[0]),f'{med[0]:.2f}','north west','','info',dx=3,dy=5)
    a.label(ref,2.45,r'$L=9{,}999$','west','','muted',dx=6)
    a.label(ref,2.13,'$'+format(med[1]/med[0],'.1f')+r'\times$','west','h','ink',dx=6)
d.label(125,269,r'Tree size $L$')
sizes=[9999,99999,999999];shapes='ods';cols=['ink','info','muted']
def point(board,j,x,y):
    board.mark(x,y,[1.85,2.11,1.82][j],cols[j],shapes[j],cols[j]if j!=1 else'white',.82)
d.label(244,7.5,r'Size $L$','west')
for j,s in enumerate(sizes):
    x=290+j*59
    point(d,j,x,7.5);d.label(x+6,7.5,f'{s:,}','west','s')
for ix,(y,title,labels,series,tick,xb)in enumerate([
 (29,'Index construction (s)',['Static','Dynamic'],[group('static','m','1','prep_s'),group('dynamic','operation','weight','total_build_s')],[.01,.1,1,10],(-2,1.18)),
 (97,r'Unsorted cost query ($\muup\mathrm{s}$)',['$s=1$','5','20','100'],[group('static','m',str(m),'online_unsorted_us')for m in [1,5,20,100]],[1,10,100],(-.06,2.33)),
 (204,r'Dynamic update ($\muup\mathrm{s}$)',['Insert','Remove','Weight'],[group('dynamic','operation',z,'median_us')for z in ['insert','remove','weight']],[0,20,40,60],(0,60))]):
    d.head(242,y,'('+'bcd'[ix]+r')\enspace '+title)
    X=lg if ix<2 else float
    m=len(labels)
    with d.axes('cost'+str(ix),286,y+6,171,18.8*m,xb,(-.5,m-.5))as a:
        a.frame([(X(n),str(n))for n in tick],[(m-1-k,label)for k,label in enumerate(labels)],grid='x',sides='b',ticks=1.2,sep=3)
        for k,item in enumerate(series):
            assert list(item)==sizes
            mid=m-1-k
            if k:a.rule(xb[0],mid+.5,xb[1],mid+.5,'black!17',.34,dot)
            for j,s in enumerate(sizes):
                y0=mid+(1-j)*.303
                lo,v0,hi=map(X,quarts(item[s]))
                a.rule(lo,y0,hi,y0,cols[j],1.03,'',True)
                for t in (lo,hi):a.cap(t,y0,1.55,cols[j],.58)
                point(a,j,v0,y0)
d.write()

