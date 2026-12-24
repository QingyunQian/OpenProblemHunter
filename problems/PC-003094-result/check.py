def check(value):
    if not value: raise ArithmeticError("test failed")

# Small standard-form model. Two different columns, same second marginal.
from fractions import Fraction as F
from itertools import product
def density(cols):
    return [[sum(v[i]*v[j] for v in cols) for j in range(4)] for i in range(4)]
for t in range(6):
    a,b=F(1-t*t,1+t*t),F(2*t,1+t*t)
    tail=[4*b,0,0,0]
    for col in [[4*a,0,0,3],[0,3,4*a,0]]:
        m=density([col,tail])
        check([[sum(m[2*k+i][2*k+j] for k in range(2)) for j in range(2)] for i in range(2)]==[[16,0],[0,9]])
print("12 exact two-column ensembles, common marginal after normalization by 25")
