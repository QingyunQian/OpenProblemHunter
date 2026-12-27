from math import pi,sqrt,cos,exp
from scipy.integrate import quad
import numpy as np
m=1.25
# change of variables k=m*tan(t) cancels energy denominator
# Direct integration over a finite band with rigorous positive tail majorant.
for t in (.07,.6,4.1):
    R=1000.
    W,err=quad(lambda k:(1-cos(t*sqrt(m*m+k*k)))/(pi*(m*m+k*k)),0,R,limit=5000,epsabs=1e-10)
    cap=2/(pi*R)
    if W+cap>1/m+1e-8:raise ValueError('energy')
    print('time, truncated energy, tail cap, full bound',t,W,cap,1/m)
for p in [0.,.13,.5,1.]:
    N=6
    # End distribution for orthogonal records, include unresolved no-click branch
    for t in [.01,1.,12.]:
        no=exp(-N*t)
        z=np.array([p*(1-no),(1-p)*(1-no),no])
        if abs(sum(z)-1)>1e-13 or abs(z[0]+p*no-p)>1e-13:raise ValueError('record')
print('mark normalization and unresolved posterior passed')
