from fractions import Fraction as Q
from itertools import product
for S in (Q(1,8),Q(1,2),Q(1),Q(5,4)):
 A=1-S
 u=(A*A,-2*A*A,A*A)
 w=(S*S,2*A*S,A*A)
 for x in product(range(-2,3),repeat=3):
  a=[((r-b)/m,abs(m)) for r,b,m in zip(x,u,w) if m]
  p=next(t for t,m in sorted(a) if 2*sum(h for s,h in a if s<=t)>=sum(h for s,h in a))
  def L(k):return sum(abs(r-b-k*m) for r,b,m in zip(x,u,w))
  assert L(p)==min(L(t) for t,m in a)
  assert L(max(0,p))==min([L(0)]+[L(t) for t,m in a if t>=0])
  assert L(p)>=abs(sum(x)-p)
print("500 exact cases, including zero and negative coefficients")
