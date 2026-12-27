"""Derive the calibration tables independently of generated TeX or plot traces.
Drawing numbers refer to the matching final one-page PDF and must be rechecked if the drawing changes.
Pass the output JSON files to atlas_tool coordinates with --spec --strict --json.
"""
from pathlib import Path
from collections import defaultdict,Counter
import csv,hashlib,statistics as st,math,io,sys,json,zipfile
from fractions import Fraction
import pymupdf as fitz
if not __debug__:raise RuntimeError('Enable assertions')
here=Path(__file__).resolve().parent
src=here.parent
sys.path.insert(0,str(src))
import build
inputs=src/build.journal/'data'
raw=here/'raw'
folder=Path(sys.argv[1]);target=Path(sys.argv[2]);target.mkdir(parents=True,exist_ok=True)
def table(p):
 with p.open(encoding='utf-8-sig',newline='')as q:return list(csv.DictReader(q))
def data(s):return json.loads((inputs/(s+'.json')).read_bytes())
def setup(n):
 global pdf,d,doc,num
 num=n
 pdf=folder/build.spec[str(n)][1]
 doc=fitz.open(pdf)
 d=doc[0].get_drawings()
def axis(pairs,kind='linear'):return dict(kind=kind,ticks=list(pairs))
def t(i,j=0):return (d[i]['rect'][j]+d[i]['rect'][j+2])/2
def ticks(sequence,ids,j=0,kind='linear'):return axis([(a,t(i,j))for a,i in zip(sequence,ids,strict=True)],kind)
def text_ticks(l,u,xmin,xmax,values):
 labels={a[4]:(a[0]+a[2])/2 for a in doc[0].get_text('words')if l<a[1]<u and xmin<a[0]<xmax and a[4].isdigit()}
 return axis([(str(q),labels[str(q)]) for q in values],'category')
def save(*panels):
 p=target/(build.journal+'-'+str(num)+'.json')
 p.write_text(json.dumps(dict(pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),page=1,tolerance_pt=.04,panels=panels),indent=2)+'\n')
 print(p.name,len(panels),'panels',sum(len(v['points']) for a in panels for v in a['series']),'points')
setup(5)
from decimal import Decimal as D, getcontext
getcontext().prec=80
z=sorted([r for r in table(raw/'experiments/results/exp8_asymptotic_convergence.csv')if r['study']=='saddle'],key=lambda r:int(r['r']))
assert [int(r['r']) for r in z]==[2**j for j in range(3,15)]
pts=[[],[],[]]
for i,r in enumerate(z):
 s=int(r['r']);v=D(r['R']);co=D(r['lattice_first_coefficient'])
 pts[0].append([i+3,float(abs(v-1))])
 if i:pts[1].append([i+3,float(abs(2*v-D(z[i-1]['R'])-1))])
 pts[2].append([i+3,float(abs(v-1-co/s))])
series=[]
for j,name in enumerate(['Raw','Richardson','Corrected']):
 i=[42,54,65][j]
 series.append(dict(name=name,line=39+j,markers=list(range(i,i+len(pts[j]))),points=pts[j]))
save(dict(name='b. Absolute deviations',x=ticks(range(3,15),range(80,92)),y=ticks([1e-8,1e-6,1e-4,1e-2],[32,34,36,38],1,'log'),series=series))
