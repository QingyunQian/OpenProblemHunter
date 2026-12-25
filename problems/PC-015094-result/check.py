def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import product
from fractions import Fraction as Q
from math import log
# tetrahedral sphere. Two paths have common support on three vertices.
E=[(0,1),(1,2),(2,0),(0,3),(1,3),(2,3)]
allE=set(range(6))
R={0,1,2}
def c(S):
 g=list(range(4))
 for i in S:
  x,y=E[i]
  a,b=g[x],g[y]
  g=[a if t==b else t for t in g]
 return len(set(g))
for n,q in [(3,3),(4,2)]:
 states=[tuple((x[b]-x[a])%n for a,b in E) for t in product(range(n),repeat=3) for x in [(0,)+t]]
 avg=Q()
 for bits in product((0,1),repeat=6):
  D={i for i,b in enumerate(bits) if b}
  def size(U):
   direct=sum(all(y[e]==0 for e in U) and all(y[e]%q==0 for e in D) for y in states)
   check(direct==q**(c(D|U)-1)*(n//q)**(c(U)-1))
   return direct
  norm=Q(size(set()),size(R)*size(allE-R))
  r=c(D)-c(D|R)-c(D|(allE-R))+1
  check(norm==(n//q)**2*q**r)
  # planar dual edges can be indexed by complementary vertex pairs
  def beta(F):return len(F)-4+c({E.index((a,b)) if (a,b) in E else E.index((b,a)) for i in F for a,b in [sorted(set(range(4))-set(E[i]))]})
  F=allE-D
  check(r==beta(F)-beta(F&R)-beta(F-R))
  avg+=norm/64
 print(n,q,"p=1/2, mean norm",avg,"log",round(log(float(avg)),8))
# graph identity on a four-sector ring and all wirings
for bits in product((0,1),repeat=6):
 X={i for i,b in enumerate(bits) if b}
 A={0}
 C={5}
 def touch(i,j):
  return i==j or c(X|{next(k for k,e in enumerate(E) if set(e)=={i,j})})==c(X)
 M=len({min(j for j in range(4) if touch(i,j)) for i in E[0] if any(touch(i,j) for j in E[5])})
 check(c(X)+c(X|A|C)-c(X|A)-c(X|C)==max(M-1,0))
print("all component and subgroup checks passed")
