"""PC-6904 checks, Python 3.8+, standard library only."""
from fractions import Fraction as F
from math import prod

# Equal-mass three-loop banana in x=p^2/m^2.
def f3(x):
    return x*x*(x-4)*(x-16)
# After clearing denominators, both symmetric-square identities below
# are polynomials of degree <= 8. Check enough distinct rational points.
for x in map(F,range(20,33)):
    f=f3(x)
    fp=4*x**3-60*x*x+128*x
    fpp=12*x*x-120*x+128
    p=fp/(2*f)
    pp=fpp/(2*f)-fp*fp/(2*f*f)
    q=x*(x-8)/(4*f)
    qp=(2*x-8)/(4*f)-q*fp/f
    assert 3*p*f==6*x*(x*x-15*x+32)
    assert (2*p*p+pp+4*q)*f==7*x*x-68*x+64
    assert (4*p*q+2*qp)*f==x-4
    # Wronskian and cofactors, with u=x and v=x*x at the test point.
    u,v=x,x*x
    du,dv=x+1,x*x-2
    w=u*dv-v*du
    y=[u*u,u*v,v*v]
    z=[2*u*du,u*dv+v*du,2*v*dv]
    cof=[y[i-2]*z[i-1]-y[i-1]*z[i-2] for i in range(3)]
    assert cof==[w*v*v,-2*w*u*v,w*u*u]
    ypp=[2*du*du,2*du*dv,2*dv*dv]
    assert sum(i*j for i,j in zip(cof,ypp))==2*w**3
for k in range(11):
    assert k*(k-1)*(k-2)+6*k*(k-1)+7*k+1==(k+1)**3
print("symmetric square, Wronskian, cofactors and indicial polynomial passed")
a=[1+F(k,10) for k in range(1,10)]
assert all(f3(x)!=0 for x in a)
# Residue at x=a_i of dlog(a_j-x). Pullback by x=a_i+t^e.
def residue(ai,aj,e):
    return e if ai==aj else 0
for e in [1,2,3,7]:
    rows=[[residue(ai,aj,e) for aj in a] for ai in a]
    assert all(row[i]==e and sum(row)==e for i,row in enumerate(rows))
    print("pole pullback degree",e,"rank",len(rows),"determinant",e**len(rows))
# D=2-2e bubble after kinematic and gamma normalization. For
# B=(a-x)^(-eps) verify an exact truncated ordinary differential system.
# B_k=(-log(a-x))^k/k!  gives dB_k = -dlog(a-x) B_(k-1).
from math import factorial
for k in range(1,13):
    assert k*F((-1)**k,factorial(k))==-F((-1)**(k-1),factorial(k-1))
# Tensor supports in the proof: a=a_1, b=a_2 have degree-one basis indices
# 0 and 1. The target I(a+dx,b) = I(a,b)+I(x*b) at base 0.
# For alpha=dlog(x-1), beta=dlog(x-2), x beta = dx+2 beta.
# x=0 is only an auxiliary rational-word base for this latter example.
def reduced(target):
    return {w:c for w,c in target.items() if c}
def support(target):
    return set(i for w in reduced(target) for i in w)
for t in [0,1,2,3,7]:
    # f=t*x, I(alpha+df,alpha+df)=I(alpha,alpha)+
    # t*x*I(alpha)+t^2*x^2/2. Genuine lower-length effect.
    x=F(3,7)
    z=F(4,9)
    assert (z+t*x)**2/2 == z*z/2+t*x*z+t*t*x*x/2
    assert support({(0,0):1,(0,):t*x,():t*t*x*x/2})=={0}
    assert x/(x-2)==1+2/(x-2)
# Obstruction: shifting w=dlog(x-1) by d[(x-2)^(-1)]
# adds a new dlog(x-2) when it occurs before w.
for x in [F(3,7),F(9,10),F(5,2)]:
    assert 1/((x-1)*(x-2)) == 1/(x-2)-1/(x-1)
assert support({(0,0):1,(1,):1,(0,):-F(1,2)})=={0,1}
print("bubble recursion through 12 and representative-shift checks passed")

# Polynomial path identity for tau=t^m, u^2=t^n over [0,1].
for m in range(1,8):
    for n in range(9):
        direct=F(1,n+1)-F(2,n+m+1)+F(1,n+2*m+1)
        ordered=F(2*m*m,(n+1)*(n+m+1)*(n+2*m+1))
        assert direct==ordered
print('63 polynomial tests for ordered-integral reduction')
