def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt
def swap(v,i,j):
    return [v[x^((((x>>i)^(x>>j))&1)*((1<<i)+(1<<j)))] for x in range(8)]
def B(v):return [(a-b)/sqrt(3) for a,b in zip(swap(v,1,2),swap(v,0,2))]
def A(v):return [1j*a for a in swap(B(v),0,1)]
for j in range(8):
    v=[int(i==j) for i in range(8)]
    check(max(abs(a+b) for a,b in zip(A(B(v)),B(A(v))))<1e-12)
    check(max(abs(a-b) for a,b in zip(B(B(B(v))),B(v)))<1e-12)
    check(max(abs(a-b) for a,b in zip(B(B(v)),A(A(v))))<1e-12)
e=.0024
check(.5+.05+3*e+e*e<.75**2 and 1-.2*(1+e)-e>.75)
print("8 columns and both RMS window bounds checked")
