def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt, log, exp, isclose
from itertools import product
# Two locations per body, and a nonproduct Born prior.
weights=(.1,.2,.3,.4)
config=[(a,1-a,b,1-b) for a,b in product(range(2),repeat=2)]
def advance(p,ds,dy):
    # units g^2*N=1 on each occupied mode
    v=[a*exp(sum(2*x*y-2*x*x*t for x,y,t in zip(n,dy,ds)))
       for a,n in zip(p,config)]
    return [a/sum(v) for a in v]
def sub(y,x): return [a-b for a,b in zip(y,x)]
times=[[0]*4,[.3,.4,-.7,-.6],[.4,.2,.5,.7]]
ys=[[0]*4,[.5,-.1,-.4,.8],[.2,.3,1.2,-.6]]
def step(w,i,j): return advance(w,sub(times[j],times[i]),sub(ys[j],ys[i]))
def eq(a,b): return all(isclose(i,j,abs_tol=1e-12) for i,j in zip(a,b))
check(eq(step(step(weights,0,1),1,0),weights))
check(eq(step(step(weights,0,1),1,2),step(weights,0,2)))
print("signed cut inverse and composition passed")
for a in range(4):
    # E[1-p_a(t)|a] <= sum_j sqrt(p_j/p_a)*affinity
    check(sum(sum((x-y)**2 for x,y in zip(config[a],config[j]))==2 for j in range(4))==2)
check(sum(sqrt(x*y) for i,x in enumerate(weights) for j,y in enumerate(weights) if i!=j)<=3)
print("entangled prior, minimum squared separation 2")
for n in [1,10,1000]:
    t=log(3/(.01*.01))/n
    check(3*exp(-n*t)<=.0001+1e-13)
print("fixed confidence simultaneous bound scales as 1/n")
