from math import comb,factorial
from fractions import Fraction as F
def times(a,b,h):
    z=[F(0)]*min(h+1,len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b[:h+1-i]):
            z[i+j]+=x*y
    return z
def poly(c,d,sinc):
    return [sum(F(comb(m,j)*c**(m-j),4**m*factorial(m+sinc))
                for m in range(0,102,2) if j<=m)*d**j for j in range(81)]
Z=10**55
A=[int(u*Z) for u in times(times(poly(1,-1,1),poly(3,1,0),80),poly(4,2,0),80)]
B=A[::2]
C=[0]+A[1::2]
def diff(a):
    return [i*a[i] for i in range(1,len(a))]
def mul(a,b,c):
    return times(times(a,b,130),c,130)
b=diff(B)
c=diff(C)
P=[a-u-2*v+2*w for a,u,v,w in zip(mul(diff(c),B,B),mul(C,diff(b),B),mul(c,B,b),mul(C,b,b))]
upper=P[0]+sum(max(v,0)*9**i for i,v in enumerate(P) if i)
print('direct numerator upper',float(upper/Z**3))
def certify(test):
    if not test: raise ArithmeticError
for j in range(9):
    tab=[sum(a*comb(i,k)*j**(i-k) for i,a in enumerate(P) if i>=k) for k in range(len(P))]
    h=tab[0]+sum(max(t,0) for t in tab[1:])
    print(j,'upper',float(h/Z**3))
    certify(h*1000 < -Z**3)
certify(2*sum(C)*10>9*sum(B)+Z//1000)
certify(5*(sum(c)*sum(B)-sum(C)*sum(b))>2*sum(B)**2+Z**2//1000)
print('endpoint and derivative certified')
