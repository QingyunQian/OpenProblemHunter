def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt
for eta in (.2,.6,.94):
    r=sqrt(eta)
    s=sqrt(1-eta)
    m=12000
    b=db=out=der=surv=0.
    for i in range(m):
        a=1/sqrt(m)
        y=r*a-s*b
        out+=y*a
        der-=s*db*a
        surv+=y*y
        b=r*(s*a+r*b)
        db=b+eta*db
    surv+=b*b
    check(abs(der/(-r/(1-eta))-1)<.005 and surv<.005)
    uniform=max((k*k*eta**(k-1)*(1-eta)**2/(1-eta**k),k) for k in range(1,2001))
    check(uniform[0]<1)
    print(eta, "loop survival", round(surv,7),"uniform fraction",round(uniform[0],7),"passes",uniform[1])
