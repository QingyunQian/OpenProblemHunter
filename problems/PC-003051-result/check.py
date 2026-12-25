def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,sqrt,tanh
b=1.6
V=.65
K=12.
def force(x,T,exact):
    t=1+x
    if not exact:return (tanh(t/T) if T else 1)-K*x
    levels=[]
    for u in (t+b,t-b):
        r=sqrt(u*u+V*V)
        for a in (1,-1):levels.append((a*r,a*u/r))
    R=levels[0][0]
    w=[(exp((y-R)/T) if T else int(y==R)) for y,_ in levels]
    return sum(p*v for p,(_,v) in zip(w,levels))/sum(w)-K*x
def solve(T,e):
    l,h=-.2,.2
    for _ in range(60):
        m=(l+h)/2
        if force(m,T,e)>0:l=m
        else:h=m
    check(abs(force(m,T,e))<1e-11)
    return m
for T in (0,.25,.5,1.,2.):
    m=solve(T,False)
    a=solve(T,True)
    print(T,'product %.8f exact %.8f difference %.8f'%(m,a,m-a))
    check(a<m)
for x in [-.2,0,.2]:
    t=1+x
    u,v=sqrt((t+b)**2+V*V),sqrt((t-b)**2+V*V)
    check(u-v>1.3)
    for z in [u,-u,v,-v]:
        check(abs((z*z-t*t-b*b-V*V)**2-4*t*t*b*b)<1e-11)

from math import log,cosh,e
def free(x,T,exact):
    t=1+x
    if not T:return 6*x*x-(sqrt((t+b)**2+V*V) if exact else t+b)
    if exact:z=2*sum(cosh(sqrt(u*u+V*V)/T) for u in [t-b,t+b])
    else:z=4*cosh(t/T)*cosh(b/T)
    return 6*x*x-T*log(z)
lower=12-1/.65-12/(1.3*e)
check(lower>7)
for T in (0,.25,.5,1.,2.):
    prod=solve(T,False)
    joint=solve(T,True)
    def corr(x):return free(x,T,True)-free(x,T,False)
    h=1.e-5
    slope=(corr(prod+h)-corr(prod-h))/(2*h)
    check(abs(slope-(force(prod,T,False)-force(prod,T,True)))<1e-8)
    check(abs(prod-joint)<=abs(slope)/lower+1e-9)
    print('T',T,'correlation slope at product minimum %.8f, strain error bound %.8f'%(slope,abs(slope)/lower))
