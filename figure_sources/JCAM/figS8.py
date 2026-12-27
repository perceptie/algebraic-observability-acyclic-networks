"""Raw runs for time; median within each unique input before comparing paired ratios."""
from plates import *
from math import log10 as lg
from statistics import median,quantiles
from collections import defaultdict
raw=json.loads(Path('data/backbone.json').read_bytes())
assert len(raw)==270 and len({v['instance_sha256']for v in raw})==255
ks=[1,2,4,8,12,16]
rows=[[v for v in raw if int(v['kappa'])==k]for k in ks]
rows.extend([[v for v in rows[-1]if v['mode']==key]for key in ['unmonitored','monitored','mixed']])
def ratios(r):
    data=defaultdict(list)
    for z in r:
        x,y,g,l,m=[float(z[t])for t in ['pure_dp_s','cograph_dp_s','build_s','pure_dp_peak_states','cograph_dp_peak_states']]
        assert z['pure_dp_cost']==z['cograph_dp_cost']and min(x,y,l)>0
        data[z['instance_sha256']].append((y/x,(y+g)/(x+g),m/l))
    return [tuple(median(c)for c in zip(*seq))for seq in data.values()]
by_input=list(map(ratios,rows))
assert [len(r)for r in rows]==[45]*6+[15]*3 and [len(r)for r in by_input]==[30]+[45]*5+[15]*3
nfast=[sum(z[0]<1 for z in r)for r in by_input]
assert nfast==[27,27,4,1,6,12,12,0,0]
d=Board(239,texwidth(468))
d.head(.7,10,r'(a)\enspace Solver time (ms)')
d.label(148,10,'270 runs','base east','s')
d.head(164,10,r'(b)\enspace Cograph / Pure')
d.label(398,10,'255 distinct inputs','base east','s')
d.head(437.5,12,'Faster','base')
d.label(38,27,r'$\kappa$','east')
for j,(name,x)in enumerate([('Pure',53),('Cograph',94)]):
    d.mark(x,27,2,'info'if not j else 'ink','o'if not j else's','info'if not j else'white',.8)
    d.label(x+6,27,name,'west','s')
d.head(437.5,22.7,'than Pure','center')
d.rule(155,1,155,235,'rule',.5)
def Y(i):return 44+i*19.25+(14 if i>=6 else 0)
for i,lab in enumerate([*map(str,ks),'Hidden','Monitored','Mixed']):
    d.label(39,Y(i),lab,'east')
d.box(.8,148,465,160,'light')
d.label(3,154,r'$\kappa=16$ by mode','west','s')
state_ratios=[[z[2] for z in block] for block in by_input]
zeros=[sum(t==0 for t in s) for s in state_ratios]
assert zeros==[22,14,2,0,0,0,0,0,0]
hidden=state_ratios[6]
assert (min(hidden),median(hidden),max(hidden))==(3/2048,3/512,3/64)
d.label(98,154,'Peak-state zeros','west','bs','info')
d.label(181,154,r'$\kappa=1$: %d/%d'%(zeros[0],len(state_ratios[0])),'west')
d.label(269,154,r'Hidden ($\kappa=16$): %d/%d, median $%.4f$'%(zeros[6],len(hidden),median(hidden)),'west','','info')
groups=[('time',47,97,(-.3,3),[(0,1),(1,10),(2,100),(3,'$10^3$')]),
        ('solve',168,82,(-2.22,1.90),[(-2,.01),(-1,.1),(0,1),(1,10)]),
        ('built',270,64,(0,1.59),[0,.5,1,1.5]),('states',352,47,(-.065,1.065),[0,.5,1])]
for q,(key,x,w,xb,ticks)in enumerate(groups):
    if q:d.label(x+w/2,27,['','Solve time','With build','Peak states'][q],'center')
    with d.axes(key,x,33,w,191,xb,(0,191))as a:
        a.frame(ticks,[],grid='',sides='b',sep=1.95,ticks=1.8)
        for t in ticks:
            u=t[0]if isinstance(t,tuple)else t
            ref=bool(q and u==(0 if q==1 else 1))
            for low,high in [(0,63),(76,191)]:a.rule(u,low,u,high,'ink'if ref else'black!18',.57 if ref else.34,dot if ref else '')
        for i in range(len(rows)):
            for j in range(2 if not q else 1):
                vals=([1000*float(v[['pure_dp_s','cograph_dp_s'][j]])for v in rows[i]]if not q else[v[q-1] for v in by_input[i]])
                X=lg if q<2 else float
                left,mid,right=map(X,quantiles(vals,method='inclusive'))
                y=224-Y(i)+(3.38*(1-2*j) if not q else 0)
                co='ink' if j or q==3 else'info'
                a.rule(X(min(vals)),y,X(max(vals)),y,'gold',.69,'',True)
                for end in [X(min(vals)),X(max(vals))]:a.cap(end,y,1.53,'muted',.55)
                if left!=right:a.rule(left,y,right,y,co,2.02,'',True)
                a.mark(mid,y,2.13 if not q else 2.67,co,('s'if j else'o')if not q else'd','white',.96)
for i,r in enumerate(by_input):
    v=nfast[i];n=len(r);y=Y(i)
    d.box(413,y+4,462,y+7,'wash')
    if v:d.box(413,y+4,413+49*v/n,y+7,'info')
    d.label(437.5,y-3,f'{v} / {n}','center','s')
d.write()

