def check(value):
    if not value: raise ArithmeticError("test failed")

import cmath,math
def kernel(t,N):
 z={};w={}
 def L(q):
  return (cmath.exp(q*t)-1)/q if q else t
 for a in (-1,1):
  for h in (-1,1):
   A=B=0j
   for j in range(N+1):
    nu=2*math.pi*j if j else 1
    c=2*math.pi*nu/(nu**2-1) if j else math.pi/2*(1/math.tan(.5)+1j)
    r=c/(nu-1j*h)
    A+=r*(L(1j*(a-h))-L(-nu+1j*a))
    B+=r*L(-nu+1j*a)
   z[a,h]=A
   w[a,h]=B
 return z,w
def val(zw,x,phi):
 b={1:x/2,-1:(1-x)*cmath.exp(1j*phi)/2}
 A,B=[2*sum(b[i]*b[j].conjugate()*q[i,j] for i,j in q).real for q in zw]
 return B*B/(2*A)
for t in (.05,.1,.2,.5,1,1.5,2,3,5,10):
 zw=kernel(t,3000)
 print(t,max((round(val(zw,x/32,k*math.pi/32),6),x,k) for x in range(33) for k in range(64)))
p=49*math.pi/32
for j in (3000,10000):
 v=val(kernel(.2,j),9/32,p)
 check(.56<v<.58)
 print(j,round(v,9))
