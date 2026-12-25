def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from collections import Counter
from math import isqrt

def chains(r):
    # Internal Bell bras labelled by (bit flip, phase).
    for out in product(range(4),repeat=r-1):
        u=v=0
        for j in out:
            u^=j&1
            v^=j>>1
        for h,k in product(range(2),repeat=2):
            phases=set()
            for c,t in product(range(2),repeat=2):
                amps=Counter()
                for bits in product(range(2),repeat=r):
                    if bits[0]^c!=h: continue
                    if any((bits[i]^bits[i+1])!=(j&1) for i,j in enumerate(out)): continue
                    phase=k*bits[-1]+sum(bits[i]*(j>>1) for i,j in enumerate(out))
                    target=t^bits[-1]
                    amps[c,target]+=(-1)**phase
                seen=(c,t^c^h^u)
                check(len(amps)==1 and abs(amps[seen])==1)
                phases.add(amps[seen]*(-1)**((k^v)*c))
            check(len(phases)==1)
    print('links',r,'joint outcomes',4**r)

for r in range(1,6):
    chains(r)

for n in (19,127,512):
    for g in (1,2,3,5,13,n):
        wires=[(i%g,(i//g+i)%g) for i in range(2*n)]
        load=(2*n+g-1)//g
        for j in (0,1): check(max(Counter(p[j] for p in wires).values())<=load)
        delta=3
        ports=Counter(wires)
        for i,(a,b) in enumerate(wires):
            for k in range(delta):
                c,d=wires[(i+1+k*n//4)%(2*n)]
                while b!=d:
                    nxt=b+(1 if d>b else -1)
                    ports[a,b]+=1
                    ports[a,nxt]+=1
                    b=nxt
                while a!=c:
                    nxt=a+(1 if c>a else -1)
                    ports[a,b]+=1
                    ports[nxt,b]+=1
                    a=nxt
                a,b=wires[i]
        check(max(ports.values())<=(4*delta+1)*load)
    print('wire and port loads checked at n',n)
# For rational marginal biases the squared affinity to a fair correlated bit
# is at most 1/2 iff 4*pq*(1-p)*(1-q) <= (p+q-2*p*q)^2.
for a,b in product(range(101),repeat=2):
    check((100*(a+b)-2*a*b)**2-4*a*b*(100-a)*(100-b)==10000*(a-b)**2)
print('affinity certificate OK')
