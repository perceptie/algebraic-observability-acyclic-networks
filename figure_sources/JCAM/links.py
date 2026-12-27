"""Directed schematic conventions for the host graphs. Arrows are internal to edges."""
from plates import *
from math import hypot
class Graph(Board):
    def vertex(self,p,r=1.69):self.mark(*p,r,'ink','o','ink',.4)
    def arrowhead(self,x,y,u,v,col='ink',b=1.62):
        n=hypot(u,v);u/=n;v/=n
        self.poly([(x+1.52*b*u,y+1.52*b*v),(x-1.19*b*u-b*v,y-1.19*b*v+b*u),(x-1.19*b*u+b*v,y-1.19*b*v-b*u)],col,col,.35)
    def segment(self,p,q,kind='',pos=.55):
        col,w,ex={'':('ink',.76,''),'m':('info',2.01,''),'hidden':('muted',1.03,dash),'s':('ink',2.03,'')}[kind]
        self.line([p,q],col,w,ex)
        if pos:
            a,b=p;x,y=q
            self.arrowhead(a+(x-a)*pos,b+(y-b)*pos,x-a,y-b,col,2.28 if w>1.5 else 1.56)
    def bow(self,p,q,b,c,clr='ink',w=.73,ex=''):
        self.put(r'\draw['+opt(clr,'line width='+num(w)+'bp',ex)+'] '+coord(*p)+' .. controls '+coord(*b)+' and '+coord(*c)+' .. '+coord(*q)+';')
        x,y=[(s+3*m+3*n+t)/8 for s,m,n,t in zip(p,b,c,q)]
        u,v=[n+t-m-s for s,m,n,t in zip(p,b,c,q)]
        self.arrowhead(x,y,u,v,clr)

