def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
# A pair represents a+b*sqrt(5).
def add(*v):
    return tuple(map(sum,zip(*v)))
def mul(x,y):
    a,b=x
    c,d=y
    return a*c+5*b*d,a*d+b*c
z=(Q(-3,2),Q(1,2))
one=(1,0)
g=[(0,Q(1,5))]
for i in range(80):
    g.append(mul(g[-1],z))
check(add(mul((3,0),g[0]),mul((2,0),g[1]))==one)
for i in range(1,80):
    check(add(g[i-1],mul((3,0),g[i]),g[i+1])==(0,0))
    check(g[i][1]!=0)
check(mul(g[0],add(one,z))==mul((Q(1,5),0),add(one,mul((-1,0),z))))
print("Green kernel, irrational coefficients and uniform detector checked")
