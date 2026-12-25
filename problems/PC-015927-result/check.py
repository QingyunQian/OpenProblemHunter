def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from math import sqrt
from cmath import exp
def norm(v):return sqrt(sum(abs(x)**2 for x in v))
def evolve(v,H,t):
    # exp(i t H) by substeps, 26 powers per step
    for _ in range(16):
        u=v[:]
        for k in range(1,27):
            v=[1j*t*x/(16*k) for x in H(v)]
            u=[x+y for x,y in zip(u,v)]
        v=u
    return v
N=13
def hop(v):
    return [sum(v[j] for j in [i-1,i+1] if 0<=j<N) for i in range(N)]
zero=[1]+[0]*(N-1)
t=3.25
b=evolve(zero,hop,-t)
a=evolve(zero,hop,t)
errors=[]
for signs in product((-1,1),repeat=4):
    pref=[sum(s for z,s in enumerate(signs) if x>z//2 and y>z%2)/18
          for x in range(N) for y in range(N)]
    def both(v):
        return [pref[z]*v[z]+sum(v[x*N+y] for x,y in
               [(i-1,j),(i+1,j),(i,j-1),(i,j+1)] if min(x,y)>=0 and max(x,y)<N)
               for z in range(N*N) for i,j in [divmod(z,N)]]
    actual=evolve(b+[0]*(N*N-N),both,t)
    target=[x*y for x in a for y in zero]
    check(abs(norm(actual)-1)<1e-12)
    error=norm([x-exp(1j*t*sum(signs)/18)*y for x,y in zip(actual,target)])
    amp=norm([x-y for x,y in zip(actual,target)])
    check(abs(amp-abs(exp(1j*t*sum(signs)/18)-1))<=error+1e-12)
    errors.append(error**2)
print("echo norm, scalar comparison passed for",len(errors),"sign patterns")
# Exact integer check for ensemble variance of the missing phase generator
for x,y in product(range(3),repeat=2):
    total=sum(sum(s for z,s in enumerate(bits) if z//2>=x or z%2>=y)**2
              for bits in product((-1,1),repeat=4))
    check(total==16*(4-x*y))
print("all prefix variances passed")
