"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
for d in range(3,17):
    for a,b in product(range(1,d+1),repeat=2):
        if d%a or d%b:continue
        H=set(product(range(0,d,a),range(0,d,b)))
        R=[(x,y) for x,y in H if x*b%d==y*a%d==0]
        s=isqrt(len(H)//len(R))
        m=d//(len(R)*s)
        check(s*s*len(R)==len(H) and s*m*len(R)==d)
        shifts={}
        for x,y in product(range(a),range(b)):
            t=tuple((x*v-y*u)%d for u,v in R)
            shifts[t]=shifts.get(t,0)+1
        check(len(shifts)==len(R) and set(shifts.values())=={m*m})
        if (d,a,b)==(12,2,4):check((len(H),len(R),s,m)==(18,2,3,2))
print("Rectangular subgroup shifts, radical, multiplicity and d=12 example checked")
print("PC-90485 passed")
