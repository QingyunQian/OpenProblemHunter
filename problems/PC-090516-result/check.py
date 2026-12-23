def check(value):
    if not value: raise ArithmeticError("test failed")

from math import factorial, gcd, lcm, comb
def parts(n,t):
 if n==0: yield ()
 for a in range(1,min(t,n)+1):
  for b in parts(n-a,a): yield (a,)+b
def D(n,k): return n//gcd(n,lcm(*range(1,k+1)))
cnt=0
for n in range(4,25):
 for r in parts(n,n):
  if len(r)<2 or r[1]==1: continue
  hooks=[v-j+sum(w>j for w in r[i+1:]) for i,v in enumerate(r) for j in range(v)]
  d=factorial(n)
  for h in hooks:
   check(d%h==0)
   d//=h
  check(d%D(n,n-r[0])==0)
  cnt+=1
 for k in range(1,7):
  for j in range(1,7):
   for a in range(n):
    check((comb(a+D(n,k),j)-comb(a,j))%D(n,k*j)==0)
print("Nonhook dimensions checked:",cnt)
print("Binomial transport passed through n=24")
