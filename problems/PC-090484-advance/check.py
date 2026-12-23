"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
from itertools import permutations
def delta(x,y):return int(x==y)
for d in range(2,6):
    idx=list(product(range(d),repeat=2))
    def M(a,i,c,j):
        return delta(a,c)*delta(i,j)-F(1,2)*delta(a,j)*delta(c,i)
    def L(a,i,c,j):
        return int(i!=0)*delta(a,c)*delta(i,j)-int(i*j!=0)*delta(a,j)*delta(c,i)
    def W(a,i,c,j):return M(a,j,c,i)
    for (a,i),(c,j) in product(idx,repeat=2):
        G=sum(W(a,j,e,0)*(1+(e==0))*W(e,0,c,i) for e in range(d))
        check(M(a,i,c,j)-G==L(a,i,c,j))
        # M^{-1}=4/3 I+2/3 F
        r=sum(L(a,i,e,k)*(F(4,3)*L(e,k,c,j)+F(2,3)*L(k,e,c,j)) for e,k in idx)
        check(r==F(4,3)*L(a,i,c,j))
for k in range(1,101):
    for h in range(k+1):check(1-F(-1,3)**h>=F(8*h,9*k))
print("Exact partial transpose, two-point pencil spectrum and tensor comparison checked")
print("PC-90484 passed")
