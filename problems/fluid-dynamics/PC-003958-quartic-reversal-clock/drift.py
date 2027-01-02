"""Independent modal projection, then a quadrature test of stationary vs event weighting."""
import numpy as np
from math import pi,gamma,exp,sqrt
from scipy.integrate import quad
t=(np.arange(64)+.5)*pi/64
x,y=np.meshgrid(t,t)
def project(a,b,c):
    def phi(i,j):
        return np.sin(i*x)*np.sin(j*y),i*np.cos(i*x)*np.sin(j*y),j*np.sin(i*x)*np.cos(j*y)
    _,ax,ay=phi(*a)
    _,bx,by=phi(*b)
    p,_,_=phi(*c)
    return np.mean(p*(ax*by-ay*bx))/np.mean(p*p)*(np.dot(a,a)-np.dot(b,b))/np.dot(c,c)
G=(1,2)
X=(1,1)
Z=(2,3)
F=(3,5)
v=[project(G,X,Z),project(G,Z,X),project(G,F,Z)]
assert np.allclose(v,[-3/52,-1,-29/52],rtol=0,atol=2e-14)
print("modal coefficients",*(round(y,10) for y in v))
def pref(t,j):
    return 2*quad(lambda u: u**(4*j)*exp(-u**4-.5*u*u/sqrt(t)),0,7)[0]/sqrt(2*pi)
for j in [1,2]:
    target=gamma(j+.25)/2/sqrt(2*pi)
    a,b=[pref(t,j) for t in [1.e4,1.e8]]
    assert abs(b/target-1)<1.e-4 and abs(a-target)>abs(b-target)
    print('j',j,'scaled integral %.8g %.8g limit %.8g'%(a,b,target))
