"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
from itertools import permutations
def permanent(A):
    return sum(prod(A[i][j] for i,j in enumerate(p)) for p in permutations(range(len(A))))
for n in range(3,8):
    for k in range(1,min(4,n)):
        B=[[F(2+i+j+i*j,23) for j in range(n)] for i in range(k)]
        b=[F(1+j,53) if j<k else F(j+2,11) for j in range(n)]
        direct=permanent(B+[b]*(n-k))
        total=0
        for S in combinations(range(n),k):
            total+=permanent([[row[j] for j in S] for row in B])*prod(b[j] for j in range(n) if j not in S)
        check(direct==factorial(n-k)*total)
        check(direct**2/factorial(n-k)==factorial(n-k)*total**2)
# Evaluate the nonlinear sign amplitudes exactly in Q(sqrt(2)).
def mul(x,y):
    a,b=x
    c,d=y
    return a*c+2*b*d,a*d+b*c
def add(x,y):return tuple(a+b for a,b in zip(x,y))
a=(1,-1)
d=(F(1,8),0)
b2=(0,F(1,8))
check(add(mul(d,a),b2)==d)
check(add(mul(d,mul(a,a)),mul((2,0),mul(a,b2)))==(-d[0],0))
check(3-2*F(7,5)+F(1,64)+2*F(3,2)/8<1)
for t in (20,30,50):
    n=t**8
    check(factorial(t)*(t+n**(t+3))*100*n**(3*t)*2**(7*t)<2**(t**3))
print("Permanent expansion, occupation normalization, nonlinear sign and finite gap budgets checked")
print("PC-4810 passed")
