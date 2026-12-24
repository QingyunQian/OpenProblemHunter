def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,sinh,tanh
gap=731.0
M=10
def phi(x):
    return (x/(2*sinh(x/2)))**2
def slope(x):
    return phi(x)*(x/tanh(x/2)-1)
def factors(T):
    x=gap/T
    a=phi(x)
    b=sum((x/(2**m))**2*exp(-x/(2**m))/(1+exp(-x/(2**m)))**2 for m in range(1,M+1))
    check(abs(a+b-phi(x/2**M))<1e-12)
    return a,b,slope(x/2**M)
for t in (7,50,100,150,200,250,300,500,700):
    a,b,c=factors(t)
    print(t,format(a/(a+b),'.7f'),format(b/(a+b),'.7f'),format(c-1,'+.9f'))
lo,hi=7.,700.
for _ in range(50):
    t=(lo+hi)/2
    a,b,c=factors(t)
    if a<b:lo=t
    else:hi=t
print("crossover kelvin",round(t,5))
for i in range(1,701):
    t=7+693*i/700
    a,b,c=factors(t)
    dt=t*1e-5
    numerical=((t+dt)*sum(factors(t+dt)[:2])-(t-dt)*sum(factors(t-dt)[:2]))/(2*dt)
    check(abs(numerical-c)<1e-8)
