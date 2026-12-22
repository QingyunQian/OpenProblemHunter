"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
check(F(1221,20000)**2*12<F(423,2000)**2)
check(F(1221,20000)>F(1,22))
for v in product((-1,0,1),repeat=4):
 c=[sum((-1j)**(l*j)*v[j] for j in range(4))/4 for l in range(4)]
 for h in product((-1,0,1),repeat=4):
  lhs=sum(abs(c[i-j])**2*(h[i]-h[j])**2 for i,j in product(range(4),repeat=2))
  check(lhs<=sum(x*x for x in v)*sum(x*x for x in h)+1e-12)
# Exact certificate adapted from #4512, Qian and Yu, Apache-2.0.
# Source commit 145a9dcf57e6d2932f0adaafbcd8a1764b085214, verify.py
"""Exact computation over Q(sqrt(2), sqrt(3), i), with no numerical dependencies."""
from fractions import Fraction as Q
from math import comb

class Num(tuple):
    def __new__(cls, x):
        return tuple.__new__(cls, x if isinstance(x,tuple) else (x,)+(0,)*7)

    def __add__(a,b):
        return Num(tuple(x+y for x,y in zip(a,Num(b))))
    __radd__=__add__

    def __neg__(a):
        return Num(tuple(-x for x in a))

    def __mul__(a,b):
        v=[0]*8
        for j,x in enumerate(a):
            if x:
                for k,y in enumerate(Num(b)):
                    if y:
                        v[j^k]+=x*y*(1,2,3,6,-1,-2,-3,-6)[j&k]
        return Num(tuple(v))
    __rmul__=__mul__

    def bar(a):
        return Num(a[:4]+tuple(-t for t in a[4:]))

    def rational(a):
        check(not any(a[1:]))
        return Q(a[0])

def prod(A,B):
    cols=list(zip(*B))
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in A]

def power(x,n):
    z=Num(1)
    for _ in range(n):
        z=z*x
    return z

a,b,i = [Num(tuple(int(k==j) for k in range(8))) for j in (1,2,4)]
z = (a*b+a+i*(a*b+-a))*Q(1,4)
u = b*(1+i*a)*Q(1,3)
def w(k):
    return power(z,k%24)
check(w(6)==i and w(12)==Num(-1) and u*u.bar()==Num(1))

F=[[power(-i,j*k)*Q(1,2) for k in range(4)] for j in range(4)]
masks=[
    [1,1,1,1],
    [1,u,1,u.bar()],
    [1,w(-4),w(8),w(12)],
    [1,i*u.bar(),1,i*u],
    [1,w(9),w(6),w(3)],
    [w(-4),w(5),w(11),w(-4)]]
M=[[Num(int(j==k)) for k in range(4)] for j in range(4)]
rows=[]
for l,mask in enumerate(masks):
    if l:
        M=prod(F,M)
    rows.extend(M)
    M=[[x*v for x in row] for row,v in zip(M,mask)]
check(M==[[Num(int(k==s)) for k in range(4)] for s in (0,1,3,2)])

# Gram of 24 Hermitian rank-one projectors. Compute the first 16
# coefficients of det(tI-G) by Newton identities. At most 16 roots are nonzero.
def overlap(r,s):
    x=sum(a.bar()*b for a,b in zip(r,s))
    return x*x.bar()
G=[[overlap(r,s) for s in rows] for r in rows]
tr=[0]
coef=[Q(1)]
V=G
for k in range(1,17):
    tr.append(sum(row[j] for j,row in enumerate(V)).rational())
    coef.append(-sum(coef[k-j]*tr[j] for j in range(1,k+1))/k)
    if k<16:
        V=prod(V,G)
check(coef[-1]>0)
r=Q(423,2000)
# Coefficient of y^k in det((r-y)I - J J*) is positive for every k.
shifted=[(-1)**k * sum(coef[16-j]*comb(j,k)*r**(j-k) for j in range(k,17))
         for k in range(17)]
check(min(shifted)>0)
print("PC-90515 passed")
