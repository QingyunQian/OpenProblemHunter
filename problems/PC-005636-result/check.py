def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,pi
for r in (1.,.5,.1,.01):
 m=10000
 d=r/m
 v=0.
 for j in range(m):
  x=d*(j+.5)
  v+=d*(1-x/r)*x*x*exp(-x)/(1+exp(-x))**2
 print(r,v*6/pi**2,r**3/(8*pi*pi))
 check(v*6/pi**2<=r**3/(8*pi*pi))
check(v>0)
def K(x):return x*x*exp(-x)/(1+exp(-x))**2
def row(E):return [1,K(E/.25),K(E/.9)]
def det(a,b,c):
 return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
a,b,c=map(row,(.25,.8,2.2))
d=det(a,b,c)
y=row(.002)
w=[det(y,b,c)/d,det(a,y,c)/d,det(a,b,y)/d]
check(all(abs(y[j]-sum(q*z[j] for q,z in zip(w,[a,b,c])))<1e-12 for j in range(3)))
print('sample determinant',round(d,7))
