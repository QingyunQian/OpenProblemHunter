def check(value):
    if not value: raise ArithmeticError("test failed")

from math import cos, pi
from fractions import Fraction as F
for L in (4,6,8,12,24):
 for t in [F(i,8) for i in range(-12,13)]:
  H=[]; G=[]
  for j in range(1+L//2):
   a=[cos(2*pi*j*l/L) for l in range(L)]
   H.append(sum(float(t**(l-1))*a[l] for l in range(1,L)))
   G.append(float((t**L-1)/2)+sum(float(t**l)*a[l] for l in range(L)))
  eps=1.e-9*max(1.,abs(float(t))**L)
  check(all(x+eps>=y for x,y in zip(H,H[1:])))
  check(max(G[:L//4+1])<=2*G[0]+eps)
  for j in range(1,L//4+1):
   for k in range(j,L//4+1):
    check(H[0]-H[k]<=4*(k/j)**2*(H[0]-H[j])+eps)
print("Finite Fourier kernel comparisons including both singular roots passed")
