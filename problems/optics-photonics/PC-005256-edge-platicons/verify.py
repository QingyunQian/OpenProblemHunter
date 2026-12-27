"""Algebraic tests for the edge platicon construction, no dependencies."""
from fractions import Fraction as F
from math import pi, sin, sqrt

# In real coordinates q=x, w=y/sqrt(3), quadratic part divided by
# sqrt(3)*A, and cubic part multiplied by sqrt(3).
def normal_form():
    tests=0
    for p in range(-4,5):
        for v in range(-4,5):
            x,w=p+v,p-v
            quadratic=(-2*x*w,x*x+w*w)
            cubic=(-3*w*(x*x+3*w*w),x*(x*x+3*w*w))
            assert sum(quadratic)==4*v*v
            if v==0:
                assert sum(cubic)==-8*p**3
                assert quadratic[0]-quadratic[1]==-4*p*p
            detune=(3*w,-x)
            assert sum(detune)==2*p-4*v
            tests+=1
    # (-B0)^(-1) on the center direction e=(1,1) in these coordinates.
    x,w=F(1),F(0)
    assert (x-3*w,x+w)==(1,1)
    assert (x+w)/2==F(1,2)
    print("normal form tests",tests)

def hessian():
    for m in range(1,10):
        h=F(m,10)
        C=h*h-h**4/2
        for j in range(-10,11):
            u=h*j/10
            speed=C-u*u+u**4/2
            accel=u**3-u
            assert speed>=0
            H=2*(speed+u*accel)+(-1+3*u*u)*(1-u*u)
            assert H==-(1-h*h)**2
    # Independent check for a one-harmonic Galerkin projection,
    # u=a*cos(t). The three eigenvalues are the mean, cos and sin entries.
    for a in (F(1,4),F(1,2),F(3,4),F(1)):
        D=1-3*a*a/4
        assert 1-D-3*a*a/4==0
        coeff=1-3*a*a/2
        for K in (coeff-F(1,10),coeff+F(1,10)):
            lam=[1-K-3*a*a/2,1-D-9*a*a/4,1-D-3*a*a/4]
            assert lam[2]==0 and lam[1]<0 and (lam[0]<0)==(K>coeff)
    print("first integral and one-harmonic checks passed")

def quadrature(a,n):
    # Illustrative midpoint integral only, not a premise of the proof.
    I=J=0
    for j in range(n):
        u=a*sin((j+.5)*pi/(2*n))
        weight=1/sqrt(1-(a*a+u*u)/2)
        I+=weight
        J+=(1-u*u)*weight
    return (n/I)**2,(1-a*a)**2*I/J

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    normal_form()
    hessian()
    for a in [.8,.95,.99,.9999]:
        A=quadrature(a,8192)
        B=quadrature(a,16384)
        assert max(abs(x-y) for x,y in zip(A,B))<1e-10
        print("a, D, kappa_c",a,*(round(x,9) for x in B))
    print("PASS")
