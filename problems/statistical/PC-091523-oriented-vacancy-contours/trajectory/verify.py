"""Directed dual contours. The certificate uses rational arithmetic only."""
from fractions import Fraction as Q
from math import factorial
from itertools import product

# exp(-beta/4) upper bound by positive Taylor sum for exp(+beta/4)
def exp_lower(z):
    return sum(z**j / factorial(j) for j in range(16))

beta = Q(273,100)
x = 1/exp_lower(beta / 4)
assert exp_lower(Q(7,10)) > 2
assert exp_lower(beta/2) > 3
S=(-1,0,1)
E=list(product((-1,1),S))
def w(i,j):
    return x**((i-j)**2)
def r(j):
    return x if j==0 else x**4
def c(i,j):
    return sum(w(i,a)*w(a,j) for a in S)

def entry(u,v):
    i,j = u[:2]
    k,l = v[:2]
    a,b = u[2],v[2]
    common = r(j)*r(l)
    if b==0:
        return common*w(i,k)*w(j,l)
    if b==max(a,0)+1 and i==k:
        return common*c(j,l)
    if b==min(a,0)-1 and j==l:
        return common*c(i,k)
    return 0

# states include the signed run length of turns
U=[e+(a,) for e in E for a in range(-2,3)]
M=[[entry(u,v) for v in U] for u in U]
def apply(y):
    return [sum(t*b for t,b in zip(row,y)) for row in M]
# iterate with rounding to bound intermediate integer sizes
v=[1_000_000]*len(U)
for _ in range(25):
    v=[int(t)+1 for t in apply(v)]
assert min(v)>0
theta=max(t/z for t,z in zip(apply(v),v))
print("maximum row ratio <=",(theta*10**8).__ceil__(),"/10^8")
print("certificate vector",v)
assert theta < Q(9999,10000)
print("verified beta at least 2.73, Delta at most -6.16 suffices")
