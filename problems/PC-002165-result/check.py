def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as F
from collections import defaultdict
from itertools import permutations
def cycle(i,p):
 c=[i]
 while p[c[-1]]!=i:c.append(p[c[-1]])
 return c
def test(n,z,degree):
 I=tuple(range(n))
 O=list(permutations(I))
 T={x:{x:1} for x in O}
 # For each start ordering aggregate the cycle trace by a fixed permutation.
 for k in range(degree+1):
  agg=defaultdict(F)
  for x in O:
   for y,v in T[x].items():
    t=tuple(x.index(b) for b in y)
    agg[t]+=v*sum(F(z[x[0]],z[x[j]]) for j in cycle(0,t))
  check(all(a==0 for t,a in agg.items() if t!=I))
  check(agg[I]==len(O)*sum((F(n-1,2)-r)**k for r in range(n))/n)
  if k==degree: break
  U={}
  for x in O:
   row=defaultdict(F)
   for y,v in T[x].items():
    row[y]-=v*F(n-1,2)
    for j in range(1,n):
     w=v*F(z[y[j]],z[y[0]]-z[y[j]])
     a=list(y)
     a[0],a[j]=a[j],a[0]
     row[tuple(a)]+=w
     row[y]-=w
   U[x]=row
  T=U
 print(n,'exact orbit through degree',degree,'passed')
for n in range(2,6):test(n,[1,-3,7,11,5][:n],6)
import cmath,math
# Direct spin commutators, block by block. H divided by 2 J (pi/n)^2.
for n in range(2,9):
 z=[cmath.exp(-2j*math.pi*x/n) for x in range(n)]
 moment=[0j]*7
 for w in range(n+1):
  states=[b for b in range(1<<n) if bin(b).count("1")==w]
  H=defaultdict(float)
  S={b:sum(z[i]*(((b>>i)&1)-.5) for i in range(n)) for b in states}
  for b in states:
   for i in range(n):
    for j in range(i):
     if (b>>i^b>>j)&1:
      h=.25/math.sin(math.pi*(i-j)/n)**2
      H[b,b^1<<i^1<<j]+=h
      H[b,b]-=h
  A=defaultdict(complex,{(b,b):S[b] for b in states})
  for k in range(len(moment)):
   moment[k]+=sum(A[b,b]*S[b].conjugate() for b in states)/(n*2**n)
   if k==len(moment)-1:break
   C=defaultdict(complex)
   for (i,j),h in H.items():
    for b in states:
     C[i,b]+=h*A[j,b]
     C[b,j]-=A[b,i]*h
   A=C
 error=max(abs(v-sum((j-(n-1)/2)**k for j in range(n))/(4*n)) for k,v in enumerate(moment))
 check(error<1e-8)
 print('spin',n,'through 6 passed')
from math import sin,pi,prod
from cmath import exp
from collections import defaultdict
for n in range(2,8):
 z=[exp(-2j*pi*x/n) for x in range(n)]
 states=range(1<<n)
 H=defaultdict(float)
 X=defaultdict(complex)
 for b in states:
  for i in range(n):
   if b>>i&1:X[b,b^1<<i]=z[i]
   for j in range(i):
    if (b>>i^b>>j)&1:
     h=.25/sin(pi*(i-j)/n)**2
     H[b,b^1<<i^1<<j]+=h
     H[b,b]-=h
 for p in (0.14,.5,.83,1.0):
  d=2*p-1
  W=[p/n*prod(1+d/(j-k) for k in range(n) if j!=k) for j in range(n)]
  A=X.copy()
  for m in range(6):
   c=sum(A[i,j]*x.conjugate()*p**bin(i).count("1")*(1-p)**(n-bin(i).count("1")) for (i,j),x in X.items())/n
   check(abs(c-sum(w*(j-(n-1)/2)**m for j,w in enumerate(W)))<1e-8)
   C=defaultdict(complex)
   for (i,j),h in H.items():
    for b in states:
     if (j,b) in A:C[i,b]+=h*A[j,b]
     if (b,i) in A:C[b,j]-=A[b,i]*h
   A=C
 print('transverse',n,'passed')
