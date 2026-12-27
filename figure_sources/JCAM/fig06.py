"""Compare the cutoff with exact membership on identical positive denominators."""
from plates import *
rec={(r['target'],r['level']):r for r in json.loads(Path('data/ladder.json').read_bytes())}
assert len(rec)==33
levels='uniform parameter legacy_2 legacy_3 I II III second_order IV second_order_a IV_a'.split()
labels=['Uniform','Budget','Two counts','Three counts','I','II','III','Order 2','IV',r'Order 2 $+\;a$',r'IV $+\;a$']
d=Board(207,texwidth(468))
d.head(.8,10.2,r'Recall (\%)')
d.box(113,4.5,128,10.5,'ink')
d.label(133,10.2,'Cutoff','base west')
d.box(202,4.5,217,10.5,'wash','info',.58)
d.label(222,10.2,'Additional recall','base west')
d.mark(336,7.5,2.36,'info','o','info')
d.label(342,10.2,'Membership only','base west')
d.label(.8,42,'Observables','west','s','muted')
def Y(j):return 55+j*12.9+4*(j>=4)+9*(j>=7)
for j,label in enumerate(labels):d.label(.8,Y(j),label,'west')
d.rule(.8,102,461,102,'rule',.35,dot)
d.rule(.8,147,461,147,'rule',.55)
for i,(key,title,n)in enumerate(zip(['d=0','d<=1','d<inf'],['$d=0$',r'$d\le 1$',r'$d<\infty$'],[10344,30144,91932])):
    x=66+136.5*i
    d.head(x,28,title)
    d.label(x+118,28,f'{n:,} positives','base east','s')
    with d.axes('recall'+str(i),x,48,118,154,(0,100),(0,154))as a:
        a.frame([0,25,50,75,100],[],grid='',sides='t',ticks=1.75,sep=2.35,top=True)
        for t in (0,25,50,75,100):
            for y,z in [(56,154),(0,52)]:a.rule(t,y,t,z,'rule',.41 if t in (0,100)else .33)
        for j,k in enumerate(levels):
            z=rec[key,k];lo,hi=int(z['TP']),int(z['ceiling_TP']);y=202-Y(j)
            assert int(z['positive'])==n and int(z['total'])==432000 and int(z['FP'])==int(z['ceiling_FP'])==0 and 0<=lo<=hi<=n
            assert int(z['FN'])==n-lo and int(z['ceiling_FN'])==n-hi
            if j<7:
                a.box(0,y-3.2,lo*100/n,y+3.2,'ink')
                if hi>lo:a.box(lo*100/n,y-3.2,hi*100/n,y+3.2,'wash','info',.53)
            else:
                assert lo==hi
                a.rule(0,y,hi*100/n,y,'gold',.88,'',True)
                a.mark(hi*100/n,y,2.55,'info')
d.write()

