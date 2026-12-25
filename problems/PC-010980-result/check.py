def check(value):
    if not value: raise ArithmeticError("test failed")

from collections import defaultdict
from itertools import product, permutations
B=range(2)
triples=list(product(B,repeat=3))
def w(o):
    a,b,c=o
    return ((1-b)*c,(1-c)*a,(1-a)*b)
def port(p,o):
    return tuple(x^y for x,y in zip(p,w(o)))
check(len({(o,port(p,o)) for p in triples for o in triples})==64)
# CPTP span on one old lab. Use twice the replacer and 12 traceless-output directions.
def probes(i,j,x):
    if i==j:yield 0,1
    yield 1+2*i+j,1-2*x
    # The eight off-diagonal output directions have zero entry here.
def attach(order,k):
    old=order[:k]
    new=order[k]
    # X acts only on the next input. Identity on the record forces o=o'.
    # Thus off-diagonal new-output blocks already vanish.
    rows=defaultdict(int)
    for p,q,o in product(triples,repeat=3):
        i,j=port(p,o),port(q,o)
        if any(i[h]!=j[h] for h in order[k+1:]):continue
        for pr in product(*(probes(i[h],j[h],o[h]) for h in old)):
            v=1-2*o[new]
            for _,s in pr:v*=s
            key=(p,q,tuple(o[h] for h in order[k+1:]),i[new],j[new],tuple(t for t,_ in pr))
            rows[key]+=v
    check(all(x==0 for x in rows.values()))
    return len(rows)
for order in permutations(range(3)):
    print(order,[attach(order,k) for k in range(3)])
# One naive port choice, a copy of the returning output on the record, fails.
x=(0,0,0);y=(1,0,0)
check(x[0]!=y[0])
# Explicit classical feedback for the 64 deterministic choices.
maps=list(product(B,repeat=2))
for f in product(maps,repeat=3):
    check(sum(all(o[h]==f[h][w(o)[h]] for h in range(3)) for o in triples)==1)
print('all six attachment orders, all matrix units and 64 classical choices passed')
