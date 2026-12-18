import math,cmath
a=1e-12
for j in (1,3,5):
    b=.30+.04*(j+1)
    def f(z):
        h=-math.log(a)/30000
        return sum(h*math.exp(-b*h*(i+.5))/(1+1j*z*math.exp(-h*(i+.5))) for i in range(30000))
    z=j*1e5
    u=f(z)
    v=f(z*10)
    target=math.pi*cmath.exp(-1j*math.pi*b/2)/math.sin(math.pi*b)
    err=abs(z**b*u-target)
    bound=(a*z)**b/b+z**(b-1)/(1-b)
    if err>bound: raise ArithmeticError((j,err,bound))
    print(j,"target",round(b,4),"slope",round(math.log10(abs(u/v)),7),"error",round(err,7),"bound",round(bound,7))
for p in ([2],[1,2,3]):
    a2,a4,a6=[sum(t**j for t in p)/(j+1) for j in (2,4,6)]
    if a2*a6/a4**2<25/21-1e-12: raise ArithmeticError(p)
    print("moments",p,"ratio",a2*a6/a4**2)
