"""Exact variance and conditional-mean checks on the specified link."""
from fractions import Fraction as Q
from math import comb, log10

p=Q(1,16)
v=Q(3,4)
u=(1-p)**2+p*p
T=12
base=v**2*u**T
def powers(n):
    a,b=1,0
    for _ in range(n):
        a,b=15*a+b,15*b-a
    return Q(a,16**n),Q(b,16**n)
def mean(n):
    a,b=0,0
    for k in range(n+1):
        weight=comb(n,k)*p**k*(1-p)**(n-k)
        a+=weight*(1,0,-1,0)[k%4]
        b+=weight*(0,-1,0,1)[k%4]
    if (a,b)!=powers(n):
        raise ArithmeticError("Fourier coefficient")
    return a,b

print("reads  MSE-opt   MSE-cubic  gain-opt_dB gain-cubic_dB")
for B in range(11):
    a,b=mean(T-B)
    explained=v*v*(a*a+b*b)
    cubic=base*(1+B*(1-u)/u)
    if not (base<=cubic<=explained==v*v*u**(T-B)<1):
        raise ArithmeticError("projection order")
    # Exact law of the cubic receiver as a function of Hamming weight.
    c,d=powers(T)
    e,f=powers(T-1)
    h1,h2=-e+f,-f-e
    err=Q(0)
    for k in range(B+1):
        w=comb(B,k)*p**k*(1-p)**(B-k)
        r=v*(c+h1*(k-B*p))
        s=v*(d+h2*(k-B*p))
        if any((x*2**56).denominator!=1 or abs(x)>=128 for x in (r,s,v*a,v*b)):
            raise ArithmeticError("precision")
        for _ in range(k):
            r,s=-s,r
        err+=w*((r-v*a)**2+(s-v*b)**2)
    if err!=explained-cubic:
        raise ArithmeticError("risk decomposition")
    print("%2d   %.8f  %.8f  %.6f  %.6f" %
          (B,1-explained,1-cubic,10*log10((1-base)/(1-explained)),
           10*log10((1-base)/(1-cubic))))
