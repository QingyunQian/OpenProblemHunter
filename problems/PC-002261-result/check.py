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

# Independent singular probabilities from half-string Gram matrices.
from math import log, sin, cos, pi, sqrt
def reduced(strings,amp):
    G=defaultdict(complex)
    for u,s in zip(strings,amp):
        for v,r in zip(strings,amp):
            if u[2:]==v[2:]:G[u[:2],v[:2]]+=s*r.conjugate()
    tr=sum(G[x,x].real for x in {u[:2] for u in strings})
    check(abs(tr-1)<1e-12)
    return G
def entropy(probs):
    return -sum(p*log(p) for p in probs if p>0)
def block_entropy(strings,amp):
    g=reduced(strings,amp)
    x,y=strings[0][:2],strings[1][:2]
    a,b=g[x,x].real,g[y,y].real
    disc=sqrt((a-b)**2+4*abs(g[x,y])**2)
    return entropy([(a+b+disc)/2,(a+b-disc)/2]+[g[z[:2],z[:2]].real for z in strings[2:]])
for u in ['0123','3120','0213','1023']:check(sorted(u)==list('0123'))
steps=2048
for w in (0,(2*log(2)-1)/(3*log(2)-1),.7):
    result=flipped=0
    for j in range(steps):
        t=(j+.5)*pi/steps
        p=[cos(t),-1j*sin(t)]
        q=[s*sqrt(1-w) for s in p]
        result+=block_entropy(['0000','1000','0101','1110'],q+[sqrt(w/2)]*2)-block_entropy(['0123','3120','0213'],q+[sqrt(w)])
        flipped+=block_entropy(['0000','1001'],p)-block_entropy(['0123','1023'],p)
    check(abs(result/steps-(w*log(2)-(1-w)*(2*log(2)-1)))<1e-8)
    check(abs(flipped/steps-(2*log(2)-1))<1e-8)
    print('weight %.7f fixed-field mean %.7f altered-field mean %.7f'%(w,result/steps,flipped/steps))
