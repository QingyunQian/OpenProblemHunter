from cmath import exp
from math import pi
M=128
h=.02
phase=exp(-2j*pi*5/M)
def B(v):return [phase*x for x in [v[-1]]+v[:-1]]
v=[0j]*M
v[40],v[41]=.6,.8j
a=v[:]
for j in range(M):
    if j<50 and abs(sum(abs(x)**2*exp(-k*h) for k,x in enumerate(v))-exp(-j*h)*sum(abs(x)**2*exp(-k*h) for k,x in enumerate(a)))>1e-12:raise ArithmeticError
    v=B(v)
if max(abs(x-y) for x,y in zip(v,a))>1e-12:raise ArithmeticError
print("cyclic constraint and 50 redshift ticks verified")
