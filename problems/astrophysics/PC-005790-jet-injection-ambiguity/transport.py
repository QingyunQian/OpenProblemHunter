from math import log,sqrt
from scipy.optimize import brentq
m=9.10938e-28
c=2.99792458e10
e=4.8032047e-10
A=6.65246e-25/(6*3.141592653589793*m*c)
R=.01*3.085677581e18
B0=.1
a=.85
C=(.40*sqrt(1-a*a)-(1-a))/a
M=a*a*C+1-a*a
f0=(1-a*a)/M
low,high=.018,.080
E=lambda B:m*c**3/(3*e*B*A*B0**2*R**2)
print('Bohm ceiling eta range',E(high),E(low),'old factor',.2/E(low),.2/E(high))
# j = u eta h'. Upper envelope for j(a) positive via core, negative via exterior.
def inner(J):
    b=sqrt(a*a-2*J/C)
    return ((J-C*a*a/2)*log(a/b)+C*(a*a-b*b)/4)/E(low)
def outer(J):
    b=sqrt(a*a+2*J)
    return ((J+a*a/2)*log(b/a)-(b*b-a*a)/4)/E(low)
ip=brentq(lambda j:inner(j)-C*B0**2*(1/low**2-1/high**2),0,.49*C*a*a)
op=brentq(lambda j:outer(j)-B0**2*(C/low**2-1/high**2),0,.49*(1-a*a))
print('outer interval',f0-2*op/M,f0,f0+2*ip/M)
# Attainable examples for eta constant capped at Bohm using h=2 at the axis.
delta=.1
for sign in [-1,1]:
    eta=E(high)
    # j(a)=s, j(u)=s*(u/a)^2 in core and s*(1-u*u)/(1-a*a) outside
    s=sign*delta*eta/(.5+(log(1/a)-(1-a*a)/2)/(1-a*a))
    print('example',f0+2*s/M)
    assert C-2*s/a**2>=0 and 1+2*s/(1-a*a)>=0
    assert B0*sqrt(C/2.1)>=low and B0*sqrt(1/1.9)<=high

# Exact sharp limiting fluxes. U0 is also the upper interface value.
def G(h,c0):return (2/3)*E(B0)*h**1.5/sqrt(c0)
U0=C*(B0/low)**2
L0=C*(B0/high)**2
L1=(B0/high)**2
assert L0<L1<U0
core=G(U0,C)-G(L0,C)
rim=G(U0,1)-G(L1,1)
print('C,L0,L1,U0',C,L0,L1,U0)
jp=brentq(lambda j:inner(j)*E(low)-core,0,.49*C*a*a,xtol=1.e-15)
jm=brentq(lambda j:outer(j)*E(low)-rim,0,.49*(1-a*a),xtol=1.e-15)
from scipy.integrate import quad
b=sqrt(a*a-2*jp/C)
d=sqrt(a*a+2*jm)
assert abs(quad(lambda r:C*(r*r-b*b)/(2*r),b,a)[0]-core)<1.e-17
assert abs(quad(lambda r:(d*d-r*r)/(2*r),a,d)[0]-rim)<1.e-17
print('sharp j-,j+,f-,f+',jm,jp,f0-2*jm/M,f0+2*jp/M)
assert 0<jp<ip and 0<jm<op
for side in [-1,1]:
    for z in [.5,.9,.99,.999]:
        J=z*(jp if side==1 else jm)
        # Center the interface height within its slack, then ramp j down to zero.
        if side==1:
            need=(1.5*sqrt(C)*inner(J)*E(low)/E(B0)+L0**1.5)**(2/3)
            h=(max(need,L1)+U0)/2
            slack=G((B0/low)**2,1)-G(h,1)
            width=min((1-a)/2,a*slack/(2*J))
            assert J*log((a+width)/a)<slack
        else:
            need=(1.5*outer(J)*E(low)/E(B0)+L1**1.5)**(2/3)
            h=(need+U0)/2
            slack=G(U0,C)-G(h,C)
            width=min(a/4,a*slack/(4*J))
            assert J*log(a/(a-width))<slack
        assert max(L1,need)<h<U0
        print('attainable fraction',f0+side*2*J/M,'interface h',h,'ramp width/R',width)
