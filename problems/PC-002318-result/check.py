def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations
from fractions import Fraction as F
v=[]
for a,b in combinations(range(3),2):
    for sign in (1,-1):
        x=[0]*3
        x[a]=1
        x[b]=sign
        v.append(x)
for i in range(3):
    for j in range(3):
        check(sum(F(x[i]*x[j],4) for x in v)==int(i==j))
print("Six reciprocal axes, normalized tight frame checked exactly")
