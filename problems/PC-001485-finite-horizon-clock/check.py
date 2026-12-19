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

import math
for Hlam,r0,rho in [(1e-8,0,.95),(.009,.1,.8),(.0001,.5,.7)]:
    alpha=min(math.log(.01/Hlam),math.log((1+rho)/(1+r0)))
    if (1+r0)*math.exp(alpha)-1>rho+1e-12 or Hlam*math.exp(alpha)>.01+1e-12: raise ArithmeticError
    print("physical alpha upper %.8f"%alpha)
for K in [2,4,32]:
    for p in (.05,1-1/K):
        row=[1-p]+[p/(K-1)]*(K-1)
        info=sum(q*math.log(K*q) for q in row)
        bound=math.log(K)+p*math.log(p)+(1-p)*math.log(1-p)-p*math.log(K-1)
        if abs(info-bound)>1e-12: raise ArithmeticError
print("symmetric readout entropy checks passed")
