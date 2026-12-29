"""Exact sliding windows on periodic, piecewise-constant, solenoidal rotations."""
import numpy as np
from math import sqrt
radius=np.geomspace(1.,5.,41)
def slope(v):
    return np.polyfit(np.log(radius),np.log(v),1)[0]

def profile(r,mode,tilt):
    d=.25*r
    v=.04*r
    if mode=='equal':
        a=1+sqrt(1+v)
    else:
        a=1.35*r**(mode/2.)
    p=v/(a*a+v)
    x=np.array([-a,-a,v/a,v/a])
    y=np.sqrt(1+d-(1+x)**2)*np.array([1.,-1.,1.,-1.])
    B=np.column_stack([1+x,y,np.full(4,tilt)])
    t=np.array([0.,p/2,p,(1+p)/2,1.])
    H=np.cumsum(np.diff(t)[:,None]*B,axis=0)
    assert np.allclose(H[-1],[1,0,tilt])
    assert np.ptp(np.linalg.norm(B,axis=1))<1.e-12
    def integral(u):
        k=np.floor(u);f=u-k
        j=np.searchsorted(t,f,side='right')-1
        return k[:,None]*H[-1]+np.vstack([np.zeros(3),H])[j]+(f-t[j])[:,None]*B[j]
    # Period 30 minutes. Sliding box centered at arbitrary phases.
    c=np.linspace(-2.137,3.12,137)
    for width in [1,6,16,24]:
        w=(integral(c+width/2)-integral(c-width/2))/width
        assert abs(w-H[-1]).max()<2.e-13
    def moments(mean,cut):
        hit=np.sum(B*mean,axis=1)<np.cos(np.deg2rad(cut))*np.linalg.norm(B,axis=1)*np.linalg.norm(mean)
        assert list(hit)==[True,True,False,False]
        sq=(B-mean)**2/r**4
        return [p,(np.diff(t)@sq)[0],(np.diff(t)@sq)[1],sq[hit,0].mean(),sq[hit,1].mean()]
    z=moments(w[2],90.)
    assert np.isclose(z[1]*r**4,v)
    assert np.isclose(z[3]*r**4,a*a)
    return z

for mode in ['equal',0.,.1,.2,.4]:
    for guide in [0.,.5]:
        y=np.array([profile(r,mode,guide*r/5) for r in radius])
        slopes=np.array([slope(v) for v in y.T[1:]])
        assert abs(slopes[0]+3)<1.e-10 and abs(slopes[1]+3)<1.e-10
        if mode!='equal':
            assert abs(slopes[2]+4-mode)<1.e-10
        print('mode',mode,'max tilt',guide,'occupancy endpoints',np.round(y[[0,-1],0],5),
              'all r,t / selected r,t slopes',np.round(slopes,5))
