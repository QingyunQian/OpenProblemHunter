# SPDX-License-Identifier: Apache-2.0
from fractions import Fraction as F
def E(i,j):
    return [[int((a,b)==(i,j)) for b in range(5)] for a in range(5)]
def add(*m):return [[sum(z) for z in zip(*r)] for r in zip(*m)]
def scale(c,a):return [[c*x for x in r] for r in a]
def tr(a):return list(zip(*a))
def mul(a,b):return [[sum(x*y for x,y in zip(r,c)) for c in tr(b)] for r in a]
def cm(a,b):return add(mul(a,b),scale(-1,mul(b,a)))
def gen(j,rho):
    M=[]
    for l in [E(1,0),add(E(4,1),E(4,2))]:
        d=cm(l,j)
        for x,y in [(d,l),(l,d)]:
            k=mul(tr(y),x)
            M.extend([mul(mul(x,rho),tr(y)),scale(F(-1,2),add(mul(k,rho),mul(rho,k)))])
    return add(*M)
def A(x):return gen(add(E(2,1),scale(-1,E(1,2))),x)
def B(x):return gen(add(E(3,0),scale(-1,E(0,3))),x)
p=scale(F(1,2),add(E(0,0),E(3,3),scale(-1,E(0,3)),scale(-1,E(3,0))))
x,y=A(B(p))[4][4],B(A(p))[4][4]
assert (x,y)==(2,0)
print("AB, BA, K3:",x,y,(y-x)/2)
