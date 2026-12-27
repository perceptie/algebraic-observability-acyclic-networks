"""Terminal-path polynomials for three hosts. Derive the coefficients by edge traversal."""
from links import *
from collections import Counter
d=Graph(244,texwidth(468))
def path_counts(edges,n):
    out=Counter()
    def walk(k,labels,weight):
        if k=='t':out[''.join(sorted(labels))]+=weight
        else:
            for a,b,f,c in edges:
                if a==k:walk(b,labels+f,weight*(n if c=='N' else c))
    walk('s','',1)
    return [out[key]for key in ('','x','y','z','xy','xz','yz','xyz')]
base=[('s','u','x',1),('s','v','',1),('u','t','',1),('v','t','y',1)]
for n in [1,2,3,17,101]:
    assert path_counts(base+[('s','t','',1),('u','v','','N')],n)==[1,1,1,0,n,0,0,0]
assert path_counts(base+[('s','u','',1),('v','t','',1),('u','v','z',1)],1)==[2,1,1,1,0,1,1,1]
d.segment((1,7.5),(22,7.5),'m')
d.label(28,7.5,'Monitored edge','west')
d.segment((113,7.5),(134,7.5),'hidden')
d.label(140,7.5,'Hidden chord','west')
d.head(248,10,r'Path polynomial $F$')
for i,y in enumerate([66,145]):
    d.head(1,y-40,'('+('a','b')[i]+r')\enspace '+['Hidden chord','Monitored chord'][i])
    p=(12,y);q=(222,y);u=(117,y-20);v=(117,y+20)
    if not i:
        d.bow(p,q,(23,y-43),(211,y-43))
        for dx in [-12,0,12]:
            d.bow(u,v,(117+dx,y-9),(117+dx,y+9),'muted')
        d.label(136,y,'$N$')
    else:
        d.bow(p,u,(32,y-32),(80,y-36))
        d.bow(v,q,(154,y+36),(202,y+32))
        d.segment(u,v,'m')
        d.label(125,y,'$z$','west','','info')
    d.segment(p,u,'m');d.segment(u,q)
    d.segment(p,v,'hidden' if not i else '');d.segment(v,q,'m')
    d.label(55,y-.3,'$x$','center','','info')
    d.label(179,y-.3,'$y$','center','','info')
    for r in [p,q,u,v]:d.vertex(r,1.93)
    d.label(3.8,y,r'$\sigma$');d.label(230,y,r'$\tau$')
    d.label(128,y-23,'$u$');d.label(106,y+24,'$v$')
    d.label(248,y-11,[r'$1+x+y+Nxy$',r'$2+x+y+z(1+x)(1+y)$'][i],'west')
    d.rule(248,y,442,y,'rule',.42)
    d.label(248,y+13,[r'$C_1(\{x\})=1+N$',r'$c(\{x,y\})=0,\qquad C_2(\{z\})=4$'][i],'west','h','info')
d.head(1,195,r'(c)\enspace Two hidden chords')
g=[];y=235
for j,k in enumerate('xyz'):
    x=8+j*72;h=y-23
    a=(x,y);b=(x+18,h);c=(x+54,h);e=(x+72,y)
    d.segment(a,b);d.segment(b,c,'m');d.segment(c,e);d.segment(a,e,pos=.45)
    d.label(x+36,h-7,'$'+k+'$','center','','info')
    s,t='s12'[j],'12t'[j]
    g.extend([(s,t,'',1),(s,'p'+k,'',1),('p'+k,'q'+k,k,1),('q'+k,t,'',1)])
    if j<2:
        d.segment(c,(x+90,h),'hidden')
        g.append(('q'+k,'p'+'yz'[j],'',1))
    for f in [a,b,c]:d.vertex(f)
d.vertex(e);assert path_counts(g,1)==[1,1,1,1,2,1,2,4]
d.label(248,201,'$1+x+y+z+2xy+xz+2yz+4xyz$','west')
d.rule(248,212,442,212,'rule',.42)
d.label(248,225,r'$c(\{x,y,z\})=2\times2=4$','west','h','info')
d.write()

