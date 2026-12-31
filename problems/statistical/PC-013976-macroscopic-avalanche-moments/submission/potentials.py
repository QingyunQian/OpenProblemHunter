"""Check the boundary layer weights and the Poisson solution on path graphs."""
from fractions import Fraction as F
for n in range(8,72):
 m=(n+1)//2
 G=[F(2)*(min(m,i))*(n+1-max(m,i))/(n+1) for i in range(n+2)]
 assert sum(G)==m*(n+1-m)
 for i in range(1,n+1):
  assert G[i]-(G[i-1]+G[i+1])/2==int(i==m)
  assert ((i+1)*(n-i)+(i-1)*(n+2-i))//2-i*(n+1-i)==-1
 for r in range(1,n//2):
  H=[max(r-min(i,n+1-i),0)**2 for i in range(n+2)]
  assert H[0]==H[-1]==r*r and H[m]==0
  for j in range(1,n+1):
   assert 0<=H[j+1]+H[j-1]-2*H[j]<=2
   assert abs(H[j+1]-H[j])<=2*r
print('Path Green function, parabola drift and boundary layer inequalities passed.')
