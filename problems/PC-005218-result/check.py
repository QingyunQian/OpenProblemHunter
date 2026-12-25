def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from math import comb
def solve(a,b):
    rows=[list(map(F,x+y)) for x,y in zip(a,b)]
    for i in range(len(a)):
        t=next(j for j in range(i,len(a)) if rows[j][i])
        rows[i],rows[t]=rows[t],rows[i]
        v=[x/rows[i][i] for x in rows[i]]
        rows=[v if j==i else [x-y*r[i] for x,y in zip(r,v)] for j,r in enumerate(rows)]
    return [r[len(a):] for r in rows]
def delta(i,j): return int(i==j)
for lam in [F(1,2),F(1),F(2)]:
  for n in range(1,11):
      # Absorbing avalanche kernel given total mass m and current bit count i.
      I=[[delta(i,j) for j in range(n+1)] for i in range(n+1)]
      P=[I[0]]
      driven=[]
      for m in range(1,n+2):
          k=min(m,n+1)
          A=[[(n+lam)*delta(i,j)-i*delta(i-1,j)-(n-i)*delta(i+1,j) for j in range(k)] for i in range(k)]
          B=[[lam*P[i][j]+(n-i)*delta(i+1,m)*delta(j,m) for j in range(n+1)] for i in range(k)]
          P=solve(A,B)+I[m:m+1]
          i=m-1
          driven.append([F(i,n)*P[i-1][j]+F(n-i,n)*delta(i+1,j) for j in range(n+1)])
      cdf=[F(0)]
      G=[F(1)]*(n+1)
      for b in range(n-1,-1,-1):
          A=[[(n+lam)*delta(i,j)-i*delta(i-1,j)-(n-i)*delta(i+1,j) for j in range(b+1)] for i in range(b+1)]
          G=[r[0] for r in solve(A,[[lam*x] for x in G[:b+1]])]
          cdf.append(sum(x*comb(n,i) for i,x in enumerate(G))/2**n)
      dist=[x-y for x,y in zip([1]+cdf[1:],cdf[1:]+[0])][::-1]
      check(sum(dist)==1 and min(dist)>0)
      check(all(sum(dist[i]*r[j] for i,r in enumerate(driven))==dist[j] for j in range(n+1)))
      print(lam,n,"mean",round(float(sum(i*x for i,x in enumerate(dist))),8))

from fractions import Fraction as F
for rate in [F(1,2),F(1),F(2)]:
    q=rate/(1+rate)
    p0=q*q/(1-(1-q)**2)
    driven_mean=1/(1+p0)
    maximum_mean=F(1,2)+F(1,2)/(1+rate)
    check(driven_mean==maximum_mean and driven_mean>F(1,2))
    print("one bulk site, sink rate",rate,"ordinary bit",F(1,2),"at drive",driven_mean)
