def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,pi,gamma
def kernel(y,n):
 U=50+max(0,y)
 h=U/n
 def g(x):
  e=exp(-abs(x-y))
  return x**2.5*e/(1+e)**2
 return h*sum(g((j+.5)*h) for j in range(n))
for r in (-10,-5,0,3,10,100):
 a=kernel(r,6000)
 print(r,round(a,7),round(a/(r**2.5 if r>0 else gamma(3.5)*exp(r)),8))
print("counts",[(q,round((q/.08)**(5/3),6)) for q in (.08,.04,.02,.01)])
for y in (-10,-5,0,3,10,100):
 a=kernel(y,6000)
 check(abs(a-kernel(y,12000))<1e-7*max(a,1))
check(abs(kernel(0,12000)-2.8820096)<1e-6)
check(abs(kernel(-10,12000)/gamma(3.5)*exp(10)-1)<1e-4)
check(abs(kernel(100,12000)/1e5-1)<1e-3)
