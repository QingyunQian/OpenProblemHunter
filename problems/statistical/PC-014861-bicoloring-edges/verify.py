"""Exact killed chains for 1+1/k weighting."""
from fractions import Fraction as F
for k in range(4,13):
    c=1+F(1,k)
    def w(i):return c if i in [1,k-1] else F(1)
    A=[]
    for i in range(1,k):
        row=[F(0)]*(k-1)+[F(1)]
        shared=min(F(1), w(k-1-i)/w(i)) if i<k-1 else F(0)
        row[i-1]=k-1+shared
        for j,b in [(i-1,i),(i+1,k-1-i)]:
            if 0<j<k:
                t=b*min(1,w(j)/w(i))
                row[i-1]+=t
                row[j-1]-=t
        A.append(row)
    for i in range(k-1):
        A[i]=[v/A[i][i] for v in A[i]]
        for j in range(k-1):
            if j!=i:A[j]=[a-A[j][i]*b for a,b in zip(A[j],A[i])]
    g=[r[-1] for r in A]
    assert min(g)>F(1,k)
    print(k,'first-hit private minority enhancement above matched target',g[0]-F(1,k))

    if k==4: assert g[0]-F(1,k)==F(31,2484)
    # Rebuild all forbidden states from bits, leaving v fixed at 0.
    from itertools import product
    for bits in product((0,1),repeat=k-1):
        j=sum(bits)
        if not j:continue
        def wt(old):
            minority=min(sum(old),len(old)-sum(old))
            return c if minority==1 else F(bool(minority))
        old=(0,)+bits
        balance=(k-1)*g[j-1]
        for h in range(k):
            new=list(old)
            new[h]^=1
            prob=min(F(1),wt(new)/wt(old))
            if prob:
                balance+=prob*(g[j-1]-(g[sum(new)-1] if h else 0))
        assert balance==1
    from math import exp,comb
    r=(1-exp(-1))/2
    def flux(j):return (r**j*(1-r)**(k-j)+r**(k-j)*(1-r)**j)/(1-r**k-(1-r)**k)
    assert abs(sum(comb(k,j)*flux(j) for j in range(1,k))-2)<1e-12
    if k>=6:assert flux(2)>flux(3)
    print('random-scan sweep weights j=1,2,3',*[1+flux(i) for i in range(1,4)])
