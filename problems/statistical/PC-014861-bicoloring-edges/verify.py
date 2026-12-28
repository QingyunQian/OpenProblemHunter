"""Exact killed chains for 1+1/k weighting."""
from fractions import Fraction as F
for k in range(4,13):
    c=1+F(1,k)
    def w(i):return c if i in [1,k-1] else F(1)
    A=[]
    for i in range(1,k):
        row=[F(0)]*(k-1)+[F(1)]
        row[i-1]=F(k-int(i==k-1))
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
