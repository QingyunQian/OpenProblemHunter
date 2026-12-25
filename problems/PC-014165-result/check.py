def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product, combinations
from fractions import Fraction as Q
from functools import lru_cache
from math import log
# Three parallel time steps. Each is an invertible CNOT followed by identical
# reset-mixture noise on the two bits. Test a nonuniform reset and all prefixes.
q=Q(1,3)
p=Q(1,2000)
m=6
def table(s,x):
    prob={(0,0):Q(1)}
    for j in range(3):
        after={}
        for (a,b),mass in prob.items():
            v=(a,a^b) if j%2 else (a^b,b)
            for y in product(range(2),repeat=2):
                w=mass
                for i in range(2):
                    r=q if y[i] else 1-q
                    w*=int(y[i]==v[i])-r if (2*j+i) in s else r
                after[y]=after.get(y,0)+w
        prob=after
    z=Q(1)
    for b in x:z*=q if b else 1-q
    return sum(a for y,a in prob.items() if y[:len(x)]==x)/z
def subsets(s):
    return (frozenset(t) for j in range(len(s)+1) for t in combinations(s,j))
def connected(s):
    return bool(s) and len({v//2 for v in s})==max(s)//2-min(s)//2+1
for x in [(0,),(1,),*product(range(2),repeat=2)]:
    @lru_cache(None)
    def w(s):return table(s,x)
    @lru_cache(None)
    def lg(s):
        a=[Q(0)]*(m+1)
        for t in subsets(s):a[len(t)]+=w(t)
        check(a[0]==1)
        h=[Q(0)]
        for i in range(1,m+1):
            h.append(a[i]-sum((j*h[j]*a[i-j] for j in range(1,i)),Q(0))/i)
        return h
    S=frozenset(range(6))
    recovered=[Q(0)]*(m+1)
    for s in subsets(S):
        v=[sum((-1)**(len(s)-len(t))*lg(t)[i] for t in subsets(s)) for i in range(m+1)]
        check(not any(v[:len(s)]))
        if not connected(s) or not s.intersection(range(4,4+len(x))):
            check(not any(v))
        else:
            for i in range(m+1):recovered[i]+=v[i]
    check(recovered==lg(S))
    exact=sum(w(t)*p**len(t) for t in subsets(S))
    check(abs(log(float(exact))-float(sum(a*p**i for i,a in enumerate(recovered))))<1e-12)
    print('prefix',x,'all 64 supports OK')
