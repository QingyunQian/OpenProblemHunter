"""Deterministic consistency tests. The limit argument is analytic."""
from math import exp,log,sin,cos,pi,fsum,sqrt
from fractions import Fraction as F

def slope(log_x):
    # e^{-x^2/e^{2j}} in log coordinate, avoiding overflow
    def cut(j):
        t=2*(log_x-j)
        return 0.0 if t>8 else exp(-exp(t))
    lo=max(1,int(log_x)-10)
    return fsum(sin(log(j))*(cut(j+1)-cut(j)) for j in range(lo,int(log_x)+30))

print('r = log of the field amplitude; comparison is to sin(log r)')
for i in (1,3,7,11,17):
    x=exp(1.7*i)
    errors=[abs(slope(x+log(t))-sin(log(x))) for t in (.125,.5,1,2,8)]
    assert max(errors)<5/x
    print('r=%.5g uniform grid error %.4g'%(x,max(errors)))
print('Stationary linear point variance at unit diffusivity, unit noise')
for n in [8,32,128,512]:
    S=4*fsum(fsum(1/(k*k+l*l) for l in range(-k,k)) for k in range(1,n+1))
    # frequency shells have 8k points, corners assigned once
    assert 4*sum(1/k for k in range(1,n+1)) < S < 8*sum(1/k for k in range(1,n+1))
    print(n,'variance/log n = %.6g'%(S/(8*pi*pi*log(n))))

# Check the energy identities exactly on a mean-free discrete torus.
# L is positive -Delta and phi is the H^{-1} test vector.
n=7
def shift(a,i,j):return {(x,y):a[(x+i)%n,(y+j)%n] for x,y in a}
def lap(a):
    nbr=[shift(a,*h) for h in ((0,1),(1,0),(-1,0),(0,-1))]
    return {k:4*a[k]-sum(b[k] for b in nbr) for k in a}
def dot(a,b):return sum(a[k]*b[k] for k in a)
def gain(t):return 2*t+F(t,1)/(1+t*t)
def gainprime(t):return 2+(1-t*t)/(1+t*t)**2
def vec(z):return {(i,j):F((z*i+2*j*i+3*j+4)%17-8,13) for i in range(n) for j in range(n)}
for z in range(1,21):
    phi=vec(z)
    h=vec(z+2)
    D=lap(phi)
    B={k:gain(h[k]+D[k])-gain(h[k]) for k in D}
    C={k:gainprime(h[k])*D[k] for k in D}
    for T in (B,C):
        assert dot(phi,lap(T))==dot(D,T)>=dot(D,D)
print('40 exact nonlinear and tangent H^-1 contraction tests passed')
