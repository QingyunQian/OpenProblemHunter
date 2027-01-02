"""Test signs and inversion on an angle-averaged SQG triad.
All Fourier products use the exact zero spatial Fourier coefficient.
"""
import numpy as np
from itertools import product
modes=[(1,0),(1,2),(-2,-2)]
modes+= [(-i,-j) for i,j in modes]
a=np.arange(192)*2*np.pi/192
n=np.array([np.cos(a),np.sin(a)])
k=np.array(modes)
r=np.linalg.norm(k,axis=1)
# theta has coefficient one at all six modes
u=1j*np.stack([k[:,1],-k[:,0]],axis=1)/r[:,None]
q=k@n
v=u@n
indices=[(i,j,l) for i,j,l in product(range(len(k)),repeat=3) if not np.any(k[i]+k[j]+k[l])]
def observables(x):
    phase=np.exp(1j*x*q)
    d=phase-1
    diff=1j*q*phase
    g=m=h=gp=0.
    for i,j,l in indices:
        U=v[i]*v[j]*v[l]
        g+=U*d[i]*d[j]*d[l]
        gp+=3*U*diff[i]*d[j]*d[l]
        m+=v[i]*d[i]*d[j]*d[l]
        h+=v[i]*(r[l]-r[j])*r[l]*phase[l].conj()
    return np.real([np.mean(g)/x,np.mean(m)/x,x*np.mean(h),np.mean(gp)])
s,w=np.polynomial.legendre.leggauss(96)
s=(s+1)/2
w=w/2
for ell in [.05,.4,1.,2.]:
    g,m,h,gp=observables(ell)
    _,mm,hh,_=np.array([observables(t*ell) for t in s]).T
    T4=w@(s**3*mm)
    L=w@((1-s*s)**2*hh/s)/8
    R=w@((s-s**3)*hh)/2
    pred=3*T4-12*L
    slope=1+(3*m-12*T4-12*R)/g
    assert abs(g-pred)<2e-12 and abs(g*slope-gp)<3e-12
    assert abs(g-(-3*T4-12*L))>1e-7
    print(ell,'g %.8g  slope %.7g  wrong-sign error %.8g'%(g,slope,abs(g+3*T4+12*L)))
g,m,h,_=observables(.001)
assert abs(h/m-2)<1.e-5
print('a/m at .001 is %.7f'%(h/m))
