"""Example checks, standard library Python 3.10+."""
from fractions import Fraction as F
from math import *
from itertools import product, combinations
def check(b):
    if not b: raise ValueError('failed test')
# primitive directed shift with one branching vertex and cycles D,D-1
for D in range(3,14):
 E={(i,(i+1)%D) for i in range(D)}|{(D-1,1)}
 W=E.copy()
 for k in range(1,D*D+1):
  if len(W)==D*D:break
  W={(i,j) for i,t in W for u,j in E if t==u}
 print(D,k)
 check(k==(D-1)**2+1 and k<=D*D-D+1)
print("PC-13090 passed")
