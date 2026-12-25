# SPDX-License-Identifier: Apache-2.0
"""Rebuild the large-angle summary plot."""
from pathlib import Path
import sys,html,math
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from flint import arb as A
from radiation import single,disc,root
import check

z=np.unique(np.r_[np.geomspace(1.,1100.,241), np.linspace(9.5,13.25,151),
    np.linspace(1.74,1.77,8),np.linspace(4.50,4.52,8),np.linspace(15.1,15.2,10),np.linspace(42.8,43.0,10)])
check.red=np.r_[z[::-1],0.]
f,G,_,_,_=check.calculate(0.,256,12,3.e-10)
threshold=f[::-1,None]/G[::-1]
roots=[]
for l in range(2,33):
    x,h,g=single(l)
    q=root(lambda q:disc(q,x,h,g),1/A(8),11/A(5),True)
    roots.append((l,float(1/q)))
assert all(a[1]<b[1] for a,b in zip(roots,roots[1:]))
ink='#163244';muted='#466579';grey='#D7E4E9'
colors=['#833D81','#AD501B','#12668F','#007763']
out=['<svg xmlns="http://www.w3.org/2000/svg" width="1136" height="958" viewBox="0 0 1136 958">',
 '<title>Sky fluctuations versus homogeneous change</title>',
 '<desc>Thresholds versus redshift for a test field with linear potential, plus normalized crossing redshifts for the radiation-only theorem.</desc>',
 '<rect width="1136" height="958" fill="#fff"/>']
put=out.append
def label(x,y,s,size=17,color=ink,w=400,align='start'):
    put(f'<text x="{x:.2f}" y="{y:.2f}" text-anchor="{align}" font-family="DejaVu Sans,sans-serif" font-weight="{w}" font-size="{size}" fill="{color}">{html.escape(str(s))}</text>')
def path(p,c,w=1.4):
    pts=' '.join('%.2f,%.2f'%v for v in p)
    put(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="{w}" stroke-linejoin="round" stroke-linecap="round"/>')
def line(x,y,X,Y,c=grey,w=1.3):path([(x,y),(X,Y)],c,w)
def point(x,y,c,r=5):
    put(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="white" stroke="{c}" stroke-width="2.5"/>')
def dotted(x,y,X,Y,c):
    put(f'<path d="M{x:.2f} {y:.2f} L{X:.2f} {Y:.2f}" fill="none" stroke="{c}" stroke-width="2" stroke-dasharray="6 6"/>')

label(46,48,'When sky fluctuations exceed the cosmic drift',32,ink,700)
label(47,85,'Linear potential and response    /    Scale-invariant field fluctuations    /    A is the initial rms per log interval',18,muted)
label(47,136,'Radiation, matter and Λ',23,ink,700)
label(47,167,'Fluctuations win above each curve in A / L, where L is the total field displacement.',18,muted)
l=121;r=1065;t=204;b=493
X=lambda v:l+(r-l)*math.log(v)/math.log(1100)
Y=lambda v:b-(b-t)*math.log(v/.8)/math.log(800/.8)
for u in [1,2,5,10,20,50,100,200,500,1100]:
    line(X(u),t,X(u),b)
    label(X(u),b+24,str(u),16,muted,400,'middle')
for v in [1,2,5,10,30,100,300,800]:
    line(l,Y(v),r,Y(v))
    label(l-16,Y(v)+6,str(v),16,muted,400,'end')
label((l+r)/2,b+55,'Redshift z',18,ink,400,'middle')
dotted(l,Y(2),r,Y(2),ink)
for j,(ell,c) in enumerate(zip([1,2,5,10],colors)):
    x=646+j*112
    line(x,129,x+26,129,c,3.5)
    label(x+33,135,'ℓ = '+str(ell),17,c,700)
    curve=threshold[:,j]
    path([(X(a),Y(d)) for a,d in zip(z,curve)],c,3.35)
    i,=np.flatnonzero((curve[:-1]>2)&(curve[1:]<2))
    xx=np.interp(2,curve[i:i+2][::-1],z[i:i+2][::-1])
    point(X(xx),Y(2),c)
    label(X(xx)+13,Y(2)-12,('%.2f'%xx if j<3 else '%.1f'%xx),16,c,700,'start')
label(1049,Y(2)-11,'A / L = 2',17,ink,700,'end')
put('<rect x="600" y="212" width="451" height="176" rx="8" fill="white" stroke="#A1BAC5"/>')
label(620,238,'Detail at ℓ = 10',17,colors[3],700)
label(793,238,'Three crossings of A / L = 15',16,ink)
U=lambda v:671+353*(v-9.5)/3.75
V=lambda v:303-140*(v-15)
for u in [9.5,10,11,12,13]:
    line(U(u),254,U(u),353)
    label(U(u),374,str(u),15,muted,400,'middle')
label(1026,374,'z',16,ink)
for v in [14.7,15,15.3]:
    if v==15:dotted(U(9.5),V(v),U(13.25),V(v),ink)
    else:line(U(9.5),V(v),U(13.25),V(v))
    label(656,V(v)+4,str(v),15,ink,400,'end')
p=[(a,d) for a,d in zip(z,threshold[:,3]) if 9.5<=a<=13.25]
assert min(v for u,v in p)>14.64 and max(v for u,v in p)<15.36
path([(U(a),V(d)) for a,d in p],colors[3],3.)
cross=[a+(b-a)*(15-c)/(d-c) for (a,c),(b,d) in zip(p,p[1:]) if (c-15)*(d-15)<0]
assert len(cross)==3
for xx in cross:point(U(xx),V(15),colors[3],4)
line(47,580,1085,580)
label(47,623,'Pure radiation at A / L = 2',23,ink,700)
label(47,656,'Each multipole ℓ ≥ 2 has one crossing. Its redshift divided by √(ℓ(ℓ + 1)) increases to 0.647188…',18,muted)
X=lambda v:l+(r-l)*(v-2)/30
Y=lambda v:864-162*(v-.598)/.054
for u in [.60,.61,.62,.63,.64,.65]:
    line(l,Y(u),r,Y(u))
    label(l-16,Y(u)+6,'%.2f'%u,16,muted,400,'end')
for n in [2,5,10,15,20,25,30,32]:
    label(X(n),893,n,16,muted,400,'middle')
dotted(l,Y(.64718819),r,Y(.64718819),colors[1])
path([(X(a),Y(d)) for a,d in roots],colors[2],2.)
for a,d in roots:point(X(a),Y(d),colors[2],3.7)
label(1048,819,'Normalized crossover redshift',17,colors[2],700,'end')
label((l+r)/2,933,'Multipole ℓ',18,ink,400,'middle')
put('</svg>')
Path('sky.svg').write_text('\n'.join(out)+'\n')
