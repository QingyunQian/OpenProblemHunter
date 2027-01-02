"""Optional extraction from Brown et al., arXiv:1106.6093 PDF (no network).
Reads vector symbols only. Requires pymupdf and numpy. Coordinates in PDF points.
"""
import sys
import numpy as np
import pymupdf as pdf
doc=pdf.open(sys.argv[1])
p4,p5=doc[3].get_drawings(),doc[4].get_drawings()
def points(paths,bounds,color,kind,n,tri=0):
    out=[]
    for t in paths:
        if t['type']!=kind or len(t['items'])!=n:continue
        if tuple(round(c,1) for c in (t['color'] or t['fill']))!=color:continue
        l,u,r,b=t['rect']
        x,y=(l+r)/2,(u+b)/2+tri*(b-u)/6
        if bounds[0]<=x<=bounds[1] and bounds[2]<=y<=bounds[3]:
            out.append([x,y])
    return np.array(sorted(out))
for panel,box,x0,y0,dx,dy,specs in [
    (2,(90,249,62,221),153.872,192.268,31.6136,21.6501,
     [(.282,(.8,0,0),'f',4,0),(.325,(1,.4,0),'s',3,-1),(.336,(.2,1,.2),'f',2,-1)]),
    (5,(355,513,344,501),414.664,459.472,29.5492,20.6051,
     [(.277,(.2,.8,0),'f',2,-1),(.314,(.2,.8,1),'f',1,0),(.326,(.2,0,1),'s',3,1)])]:
    for phi,*spec in specs:
        X,Y=points(p4,box,*spec).T
        lt,le=(X-x0)/dx,(y0-Y)/dy
        print(panel,phi,'stress Pa, median viscosity Pa s, min, max, n within 0.045 decade')
        for tau in [0.3,1.,3.,10.,30.,100.]:
            sample=10**le[abs(lt-np.log10(tau))<.045]
            print('%g %.6g %.6g %.6g %d'%(tau,np.median(sample),min(sample),max(sample),len(sample)))
for color,kind,nn in [((0,0,1),'fs',1),((0,0,0),'f',1)]:
    X,Y=points(p5,(355,550,64,258),color,kind,nn).T
    print('6',color,'x, epsilon')
    for x,y in zip(X,Y):
        print('%.4f %.4f'%(1.-(549.016-x)/321.26,(221.716-y)/142.78))
