"""Bose-weighted response compression. Figure 8, upper panel axes, 3 um."""
from math import prod, sqrt
import numpy as np

# First coordinates (ordinate before 90-degree exchange in the transform),
# obtained from the red connecting path at T=80,90,...,260 K.
# Poppler pdftocairo -svg -f 15 -l 15 reid.pdf reid15.svg
ordinate=[489.560836,494.064096,497.966192,500.764334,502.163405,
          501.671544,498.971774,493.867351,486.063158,475.570126,
          462.071276,445.56661,425.968686,403.266573,377.471201,
          348.56071,316.567891,281.470883,243.368058,202.368719,158.265191]
def data(t):
    return (471.569657-ordinate[(t-80)//10])*.020/(471.569657-54.165563)

hot=300.
center=170.
def z(t):
    a,b=1/t-1/hot,1/center-1/hot
    return (a-b)/(a+b)
def rule(temp,nodes):
    x=z(temp)
    zz=list(map(z,nodes))
    D=lambda s:prod(1-u*s for u in zz)
    w=[D(u)/D(x)*prod((x-v)/(u-v) for v in zz if v!=u) for u in zz]
    e=abs(prod((x-u)/(1-u*x) for u in zz))/sqrt(1-x*x)
    return sum(c*data(k) for c,k in zip(w,nodes)),e,sum(map(abs,w)),w

# Normalized Bose-kernel residual with grid-to-continuum control.
def kernel(t,nodes,w):
    h=.0002
    s=np.arange(1,600001)*h
    e0=sum(abs(c)*np.exp(-(hot/k-1)*120) for c,k in zip([1]+w,[t]+nodes))
    curvature=0.
    left=0.
    val=0.
    for c,k in zip([-1.]+w,[t]+nodes):
        r=hot/k
        left+=c/r
        val=val+c*np.exp(-(r-1)*s)*np.expm1(-s)/np.expm1(-r*s)
        curvature+=abs(c)*(r*r+(1.+r*r)/4.)
    return max(e0,max(abs(left),np.max(abs(val)))+curvature*h*h/8)
def zero(f):
    a,b=150.,190.
    assert f(a)<0<f(b)
    for _ in range(60):
        mid=(a+b)/2.
        if f(mid)>0: b=mid
        else: a=mid
    return (a+b)/2

for nodes in [[100,120,140,200,230,260],[90,110,130,140,200,210,230,260],
              [80,100,120,140,200,220,240,260],[100,120,130,140,200,210,220,240]]:
    print('Calibration temperatures',nodes)
    assert all(abs(rule(t,nodes)[0]-data(t))<1.e-14 for t in nodes)
    print('T    predicted       figure        difference     eta       weight-norm   M-limit')
    for t in range(150,200,10):
        p,e,a,w=rule(t,nodes)
        if len(nodes)==6:
            rho=kernel(t,nodes,w)
            assert rho<e
            print('  Bose error factor %.8g   M-limit with Bose factor %.4f'%
                  (rho,(abs(p)-a*1.e-5)/rho))
        assert p*data(t)>0
        print('%3d  % .8f   % .8f  % .8f   %.7f   %.4f   %.5f'%
              (t,p,data(t),p-data(t),e,a,(abs(p)-a*1.e-5)/e))
    print('Predicted zero (K)',round(zero(lambda t:rule(t,nodes)[0]),4))
print('Figure line segment zero (K)',round(170-10*data(170)/(data(180)-data(170)),4))

nodes=[100,120,140,200,230,260]
c=np.polynomial.Polynomial.fit(nodes,list(map(data,nodes)),5)
print('polynomial error and zero',max(abs(c(k)-data(k)) for k in range(150,191,10)),zero(c))
# Null response via an exact rational finite kernel example, u in kelvin.
from fractions import Fraction as F
from math import gcd
unit=1
for t in [2,3,4,5]:unit=unit*t//gcd(unit,t)
def row(t):return [1/F(2**(j*unit//t)-1) for j in range(1,5)]
# frequencies j*unit*log(2)
A=[row(t) for t in [2,3,4]]
for j in range(3):
    d=A[j][j]
    A[j]=[z/d for z in A[j]]
    for i in range(3):
        if i!=j:
            A[i]=[x-A[i][j]*y for x,y in zip(A[i],A[j])]
v=[-a[-1] for a in A]+[1]
def signal(t):return sum(a*x for a,x in zip(row(t),v))
assert all(signal(t)==0 for t in [2,3,4]) and signal(5)!=0
print('rational annihilator check passed')
