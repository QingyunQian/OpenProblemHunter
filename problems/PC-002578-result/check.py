def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as F
for n in range(1,11):
    p,e,d,l=([F(0) for _ in range(n)] for _ in range(4))
    for bits in product((0,1),repeat=n):
        mass=F(2**sum(bits),3**n)
        last=max((i for i,a in enumerate(bits) if a),default=-1)
        if last>=0:l[last]+=mass
        for i,x in enumerate(bits):
            p[i]+=mass*x
            e[i]+=mass*(x and any(bits[i+1:]))
            d[i]+=mass*(not x and not any(bits[i+1:]))
    for i in range(n):
        check(e[i]==p[i]-l[i] and d[i]==1-sum(l[i:]) and e[i]<=sum(l[i+1:]))
print("exact last-one identities and capacities for all binary words through length 10")
for n in range(3,13):
    for i in range(n-2):
        tail=[[s]+[1-s]*(n-i-1) for s in (0,1)]
        check(all(sum(x)==1 for x in zip(*tail)))
        check(all(row[1]==row[2] and row[1]!=row[0] for row in tail))
print("rooted marginal consistency and incompatible overlapping pairs through length 12")
