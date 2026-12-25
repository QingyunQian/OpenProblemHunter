def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as F
# Enumerate hidden recognition sets exactly. The bit mask D indicates
# real interventions. H is the set recognized by the downstream nodes.
K=10000
def target(i,D,x):
    return F(1+((i+sum(x)*3+D*2)%5),6)
kernel={}
def arrivals(D,x):
    a={0:F(1)}
    for i,value in enumerate(x):
        b={}
        for H,w in a.items():
            q=kernel[i,H,x[:i]]
            match=q if value else 1-q
            if (D>>i)&1:
                b[H]=w*match/K
                b[H|(1<<i)]=w*(1-match/K)
            else:b[H]=w*match
        a=b
    return a
count=0
for i in range(4):
    for D in range(1<<i):
        for x in product((0,1),repeat=i):
            a=arrivals(D,x)
            p=target(i,D,x)
            residual=p*sum(a.values())-sum(w*kernel[i,H,x] for H,w in a.items() if H!=D)
            kernel[i,D,x]=residual/a[D]
            check(0<=kernel[i,D,x]<=1)
            check(sum(w*kernel[i,H,x] for H,w in a.items())==p*sum(a.values()))
            count+=1
for D in range(16):
    for x in product((0,1),repeat=4):
        q=F(1)
        for i,v in enumerate(x):
            if not ((D>>i)&1):
                p=target(i,D%(1<<i),x[:i])
                q*=p if v else 1-p
        check(sum(arrivals(D,x).values())==q)
print(count,"exact local corrections and 256 forced-value joint entries")
# Structural-zero test with three variables. One forced site changes
# the success probability of a live bit. A zero bit cannot turn on
# when its preceding bit is zero, including after a do replacement.
def target(i,D,x):
    if i==0:return F(1,2)
    if x[-1]==0:return F(0)
    return F(1+(D%3),4)
kernel={}
for i in range(3):
    for D in range(1<<i):
        for x in product((0,1),repeat=i):
            a=arrivals(D,x)
            s=sum(a.values())
            if not s:kernel[i,D,x]=F(0);continue
            residual=target(i,D,x)*s-sum(w*kernel[i,H,x] for H,w in a.items() if H!=D)
            kernel[i,D,x]=residual/a[D]
            check(0<=kernel[i,D,x]<=1)
for D in range(8):
    for x in product((0,1),repeat=3):
        q=F(1)
        for i,v in enumerate(x):
            if not ((D>>i)&1):
                p=target(i,D%(1<<i),x[:i])
                q*=p if v else 1-p
        check(sum(arrivals(D,x).values())==q)
print("64 entries with support zeros")
