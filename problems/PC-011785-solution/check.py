"""Finite diagnostics for the lifts and the ideal-triangle construction."""
import cmath
from math import pi, log, exp, isclose
from fractions import Fraction as F

# f(z) = exp(z-2), exterior of disk of radius 4, slit along negative reals
K = 12
P = 2j*pi
word = (0,2,-1,1,-2,0,1,1,-2,1)*8


def lift(m,v):
    return v+2+P*m


def logh(m,v):
    return cmath.log(lift(m,v+K))


def full(n,v):
    assert n>0
    for m in reversed(word[1:n]):
        v=cmath.log(lift(m,v))
    return lift(word[0],v)


def check(a,b):
    assert abs(a-b)<1e-10*max(1,abs(a),abs(b)), (a,b)


count=0
for r in [log(4)+.2, 6, 100, 800]:
    for t in [-2,0,1.2,7]:
        v=complex(r,t)
        for n,m in enumerate(word[1:],1):
            check(full(n+1,v+K), full(n,logh(m,v)))
            # On Re z > 3 each intermediate logarithm contracts by 1/3.
            for j in range(5):
                delta=abs(full(n+1,v+j*K/4)-full(n+1,v))
                assert delta<=j*K/4*3**(-n)+1e-12
            # A lift of reflection with a nonzero deck translation.
            def T(s): return s.conjugate()+P
            check(T(logh(m,v))-P,logh(-m,T(v)-P))
            count+=1
print("lift joins and deck corrections:",count)

# On the all-zero word compare two finite pullbacks and their shifted endpoints.
for n in (1,4,8,16,32):
    def inv(w):
        for _ in range(n):
            assert w>3
            w=2+log(w)
        return w
    width=inv(40)-inv(4)
    assert -1e-14<=width<=36*3**(-n)+1e-13
    print("zero-word pullback width, n =",n,format(width,".5g"))


# Hyperbolic plane homeomorphism used in the gluing lemma for an ideal-boundary
# map given by a monotone function of real coordinates. Work over the rationals.
def ext(q,x,y):
    a,b=q(x-y),q(x+y)
    return (a+b)/2,(b-a)/2


def forward(x): return 2*x if x<0 else 3*x


def backward(x): return x/2 if x<0 else x/3


cases=0
for i in range(-30,31):
    for j in range(1,11):
        z=F(i,7),F(j,3)
        w=ext(forward,*z)
        assert w[1]>0 and ext(backward,*w)==z
        cases+=1
print("rational ideal-triangle round trips:",cases)
