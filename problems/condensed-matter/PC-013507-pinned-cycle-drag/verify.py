"""Checks of the collision phase space and coherent form factor.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
from scipy.special import j0,j1,zeta
from scipy.integrate import quad

pi=np.pi
def energy(x):
    return (x/(2*np.sinh(x/2)))**2 if x else 1.
def integral(f):
    return quad(f,0.,50.,epsabs=1e-12,epsrel=1e-12)[0]
assert abs(2*integral(energy)-2*pi**2/3)<1e-11
moment=lambda n: integral(lambda x:x**n/np.sinh(x)**2)
assert abs(moment(5)/moment(3)-5*zeta(5)/zeta(3))<1.e-11
print('thermal integral %.8f, distance moment ratio %.8f'%(2*integral(energy),moment(5)/moment(3)))
for v in [-1.8,.2,3.]:
    # Integral of two particle-hole factors after subtracting the reverse process.
    def bose(x):
        return x/(-np.expm1(-x)) if x else 1.
    s=quad(lambda x:bose(x)*bose(v-x)-bose(-x)*bose(x-v),-60,60,epsabs=1e-12)[0]
    assert abs(s-v*(v**2+4*pi**2)/6)<1.e-10
    print('work/T %.1f phase space %.8f'%(v,s))

angles=2*pi*np.arange(2048)/2048
for K,z in [(12,.2),(30,.06),(54,1.)]:
    vertex=np.cos(K*np.sin(angles))*(np.exp(1j*z*np.cos(angles))-1)
    I=vertex.mean()
    assert abs(I-(j0(np.hypot(K,z))-j0(K)))<2.e-14
    # Fixed orientation, arbitrary active factor, inversion-even image probability
    assert abs(np.mean(np.cos(angles)*abs(np.exp(1j*z*np.cos(angles))-1)**2))<1.e-14
    print('K %.1f z %.3f angular average %.10g'%(K,z,I.real))
K=12.
limit=-10*zeta(5)/zeta(3)*j1(K)/K
print('normalized interference limit %.9f'%limit)
for h in [.1,.05,.02]:
    val=4*integral(lambda x:x**3*(j0(np.hypot(K,h*x))-j0(K))/np.sinh(x)**2)/(h*h*moment(3))
    print('a/d %.3f normalized %.9f'%(h,val))
assert abs(val/limit-1)<.001
