def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,log,sqrt
# Reversible three-state example, labels A,B(last A),B(last C),C
for t in (.01,.2,1,4):
    g=exp(-t)
    D=exp(-t)*(sqrt(1+t*t)+t)
    check(0<D<1)
    check(abs(D*D+exp(-4*t)/(D*D)-exp(-2*t)*(2+4*t*t))<1e-12)
    # Solve extended backward equation by uniformization
    z=[1.,1.,0.,0.]
    u=[0.]*4
    w=exp(-2*t)
    for m in range(110):
        u=[a+w*b for a,b in zip(u,z)]
        a,b,c,d=z
        z=[(a+b)/2,(a+d)/2,(a+d)/2,(c+d)/2]
        w*=2*t/(m+1)
    check(abs((u[0]+u[1]+u[3])/3-.5-exp(-2*t)/6)<1e-12)
    a=[u[0]-1,(u[1]+u[2]-1)/2,u[3]]
    check(abs(sum(a))<1e-13)
    for i in range(1,10):
        for j in range(1,10-i):
            p=[i/10,j/10,1-(i+j)/10]
            q=[1/3+g*(p[0]-p[2])/2+g**3*(1/3-p[1])/2,1/3+g**3*(p[1]-1/3),1/3-g*(p[0]-p[2])/2+g**3*(1/3-p[1])/2]
            KL=lambda r:sum(x*log(3*x) for x in r)
            check(sum(x*y for x,y in zip(p,a))**2*(1-g*g)<=(max(a)-min(a))**2*(KL(p)-KL(q))+1e-14)
    print(t,"unprepared shift",round((1-exp(-2*t))/6,7),"Kramers gap",round(1-D*D,10))
