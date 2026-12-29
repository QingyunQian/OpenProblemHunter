"""PC-10443. SPDX-License-Identifier: Apache-2.0"""
import numpy as np
from math import sqrt, exp
from scipy.linalg import expm

c,m = 0.8,5.0
def ov(s,R,K):
    return ((R**2+s**2/2)*(K**2+0.5/s**2))**(-1.5)

def population(s,R,K,t,dx=None,dp=0.43):
    if dx is None:
        dx = 0.060*ov(s,2.,0.5)/ov(c,2.,0.5)
    ex,ep = 1.0e-6,3.2e-6
    A = np.array([[-dx,0.,ex*dx],[0.,-dp,ep*dp],[dx,dp,-ex*dx-ep*dp]])
    e = np.array([ex,ep,1.])
    assert np.allclose(A.sum(axis=0),0) and np.allclose(A*e,(A*e).T)
    x,y = 0.10*ov(s,R,K),0.15*ov(c,R,K)
    p = expm(t*A)@np.array([x,y,1-x-y])
    assert abs(p.sum()-1)<1e-12 and np.min(p)>0
    return p
def ratio(p):
    return .15*p[0]/p[1]
for R,t in [(1.6,0.),(2.4,3.5),(3.2,5.),(4.4,7.)]:
    p=population(c,R,R/4,t)
    q=population(m,R,R/4,t)
    assert np.max(abs(q-p))<1.e-15
    print(R,t,p,ratio(p))
for K in (.15,.40,.80,1.2):
    R=4.4
    print("off line", K, ov(m,R,K)/ov(c,R,K),*[ratio(population(s,R,K,7.)) for s in (c,m)])

for mass in (3.872,3.686):
    E = 4.50
    recoil = (E*E-mass*mass)/(2*E)
    print('mass and recoil',mass,recoil)
    assert abs(sqrt(mass**2+recoil**2)+recoil-E)<1e-12
for R in np.linspace(1.5,6.,12):
    for K in np.linspace(.35,1.55,9):
        n2 = ((R**2+m*m/2)*(K*K+.5/m**2)) - ((R**2+c*c/2)*(K*K+.5/c**2))
        assert np.isclose(n2, .5*(m*m-c*c)*(K*K-R*R/(m*c)**2))
        assert R*K>=.5
print("finite resolution at fixed R=4.4")
for eps in [-.1,.1]:
    K = 1.1*(1+eps)
    print(eps,ov(m,4.4,K)/ov(c,4.4,K))
