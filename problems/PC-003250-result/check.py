def check(value):
    if not value: raise ArithmeticError("test failed")

from math import log,exp
def df(t):
 return .35-t*log((2+4*exp(-1/t))/(1+3*exp(-1/t)))
l=.1;r=3.
for _ in range(60):
 t=(l+r)/2
 if df(t)>0:l=t
 else:r=t
print(t,df(t))
for T in (.2,.35,.5,.55):
 def H(e):
  a,b=(2,4) if e==1 else (1,3)
  return log(a+b*exp(-1/T))+(b/a)/(exp(1/T)+b/a)/T
 print(T,df(T),log(2),H(2),H(1))
 check(df(T)>0 and H(2)<H(1))
 if T==.5:check(log(2)<H(2))
 if T==.2:check(H(2)<log(2))
check(abs(t-.6268481993652)<1.e-10)
from itertools import product
for N in range(1,9):
 S={tuple([0]*N)}
 for _ in range(2*N):
  for v in list(S):
   for j in range(N):
    if not j or v[j-1]:S.add(v[:j]+(1-v[j],)+v[j+1:])
 check(len(S)==2**N)
print('reachability through 8 passed')
