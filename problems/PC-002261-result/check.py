def check(value):
    if not value: raise ArithmeticError("test failed")

from collections import defaultdict
def perm(n,j):
 return tuple(j+1 if i==j else j if i==j+1 else i for i in range(n))
def mult(a,b):return tuple(a[i] for i in b)
def bracket(P,Q):
 v=defaultdict(int)
 for a,x in P.items():
  for b,y in Q.items():
   v[mult(a,b)]+=x*y
   v[mult(b,a)]-=x*y
 return {a:x for a,x in v.items() if x}
def word(n,sites):
 def swap(i,j):
  a=list(range(n))
  a[i],a[j]=j,i
  return {tuple(a):1}
 v=swap(*sites[:2])
 for i,j in zip(sites[1:],sites[2:]):
  v=bracket(v,swap(i,j))
 return v
# partial trace times D, retaining an identity on the omitted leg
def tr(P,j,D):
 v=defaultdict(int)
 for a,x in P.items():
  b=list(a)
  i=a.index(j)
  b[i]=a[j]
  b[j]=j
  v[tuple(b)]+=x*(D if j==i else 1)
 return {a:x for a,x in v.items() if x}
for n in range(3,9):
 v=word(n,list(range(n)))
 for j in range(n-1):
  q=bracket({perm(n,j):1},v)
  z=tr(q,j,256)
  for site,sign in [(j,1),(j+1,-1)]:
   v0=tr(q,site,256)
   target=word(n,[i for i in range(n) if i!=site])
   w=2 if j in (0,n-2) else 1
   if n==3: v0.pop(tuple(range(n)),None)
   check(v0=={a:sign*256*w*x for a,x in target.items()})
 print(n,'partial trace identities passed')
from math import sin,cos,pi,log
p=[sin(pi*(j+.5)/10000)**2 for j in range(10000)]
avg=sum(-x*log(x)-(1-x)*log(1-x) for x in p)/len(p)
check(abs(avg-(2*log(2)-1))<1e-9)
print("time difference",round(-avg,10))
