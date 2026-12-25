# SPDX-License-Identifier: Apache-2.0
"""Make spectrum.svg from the direct outputs, without a finite-size fit."""
from pathlib import Path
from html import escape
from math import log,pi,sqrt
import sys
main=Path(sys.argv[1] if len(sys.argv)>1 else 'output.txt').read_text().splitlines()
extra=Path('larger.txt').read_text().splitlines()
points={}
theory={}
for row in main:
 t=row.split()
 if len(t)==6 and t[1] in ['double','irr'] and t[0].isdigit():
  N,key=int(t[0]),t[1]
  if N<8:continue
  mu=.5 if key=='double' else 1/sqrt(5)
  r,w,s,lead=map(float,t[2:])
  points[key,N]=(-N*log(r),2*pi*N*(mu-w),s,-N*log(lead))
 if len(t)==6 and t[1]=='24' and t[0].startswith(('1.613','2.140')):
  a,b,w,d=map(float,t[2:])
  theory['double' if float(t[0])<2 else 'irr']=(-a,-b,w,d)
for j in range(0,len(extra),2):
 N,key=extra[j].split()[:2]
 r,w,s,lead,a,b,d=map(float,extra[j+1].split())
 points[key,int(N)]=(-a,-b,s,-d)
sizes=sorted({n for key,n in points})
assert len(points)==len(sizes)*2 and len(theory)==2
ink='#193547'
note='#425F72'
grid='#DAE6EB'
white='#FFFFFF'
blue,red='#146C97','#B14B20'
doc=['<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="862" viewBox="0 0 1160 862">',
 '<title>Visible mode and full-channel relaxation, driven collective spin</title>',
 '<desc>Four simultaneous diagnostics of the approach to the elliptic spectral coefficients at two drives. The dashed lines are predictions from an independent differential operator.</desc>',
 '<rect width="1160" height="862" fill="white"/>']
put=doc.append
def text(x,y,t,size=17,col=ink,bold=400,at='start'):
 put(f'<text x="{x:.1f}" y="{y:.1f}" font-family="DejaVu Sans, sans-serif" text-anchor="{at}" font-weight="{bold}" font-size="{size}" fill="{col}">'+escape(t)+'</text>')
def line(x,y,u,v,col=grid,w=1.2,dash=False):
 extra=' stroke-dasharray="7 5"' if dash else ''
 put(f'<path d="M{x:.2f} {y:.2f} L{u:.2f} {v:.2f}" fill="none" stroke="{col}" stroke-width="{w}"{extra}/>')
def mark(x,y,col):
 if col==blue:put(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5.8" fill="{col}" stroke="white" stroke-width="1.2"/>')
 else:put(f'<rect x="{x-5.4:.2f}" y="{y-5.4:.2f}" width="10.8" height="10.8" fill="{col}" stroke="white" stroke-width="1.2"/>')
text(44,49,'From quantum channels to the limiting decay rates',31,ink,700)
text(45,84,'Collective spin with ω₀ / κ = 2 and Ω / κ = 3',19,note)
mark(542,77,blue)
text(559,84,'Period two',18,blue,700)
mark(735,77,red)
text(754,84,'Incommensurate',18,red,700)
settings=[('A   Visible decay   −N log |λ|',4.32,4.80,[4.4,4.5,4.6,4.7,4.8]),
 ('B   Phase lag   2πN (ν − cycles per period)',.15,1.50,[.25,.5,.75,1.,1.25,1.50]),
 ('C   South-pole spin weight',.574,.632,[.58,.59,.6,.61,.62,.63]),
 ('D   Slowest decay   −N log r',2.82,3.36,[2.9,3.,3.1,3.2,3.3])]
for k,(name,lo,hi,ticks) in enumerate(settings):
 dx=568*(k%2)
 dy=318*(k//2)
 x0,x1=dx+106,dx+475
 top,bottom=dy+166,dy+382
 text(dx+45,dy+135,name,20,ink,700)
 def X(j):return x0+19+(x1-x0-38)*j/(len(sizes)-1)
 def Y(v):return bottom-(v-lo)*(bottom-top)/(hi-lo)
 for u in ticks:
  line(x0,Y(u),x1,Y(u))
  text(x0-11,Y(u)+5,'%g'%u,15,note,400,'end')
 for j,n in enumerate(sizes):
  text(X(j),bottom+26,str(n),16,note,400,'middle')
 line(x0,bottom,x1,bottom,note)
 line(x0,top,x0,bottom,note)
 text(x1+13,bottom+26,'N',16,ink,700)
 for key,col in [('double',blue),('irr',red)]:
  prior=None
  for j,n in enumerate(sizes):
   v=points[key,n][k]
   assert lo<v<hi
   curr=X(j),Y(v)
   if prior:line(*prior,*curr,col,2.4)
   prior=curr
  y=Y(theory[key][k])
  line(x0,y,x1,y,col,1.9,True)
  shift=(4 if k!=1 else (10 if key=='double' else -1))
  text(x1+8,y+shift,'%.4f'%theory[key][k] if k==2 else '%.3f'%theory[key][k],16,col,700)
 for key,col in [('double',blue),('irr',red)]:
  for j,n in enumerate(sizes):mark(X(j),Y(points[key,n][k]),col)
line(45,763,1110,763)
text(45,802,'Symbols come from finite quantum channels. Dashed lines come from the averaged operator at cutoff 24.',18,note)
text(45,832,'Each column of points is one spin count. The phase is measured relative to ν = 1/2 or 1/√5.',18,note)
put('</svg>')
Path('spectrum.svg').write_text('\n'.join(doc)+'\n')
