def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sin,cos,pi,atan2
for delta in [.05,.1,.2]:
    c,s=cos(delta),sin(delta)
    def update(r,t):
        a,b=c*cos(t),s*sin(t)
        for y in (1,-1):
            q=1+y*(a+r*b)
            yield q/2,(r+y*(a*r+b))/q
    states=[(1,0)]
    for m in range(1,13):
        states=[(p*q,h) for p,r in states for q,h in update(r,atan2(s,r*c))]
        check(abs(sum(p*(1-r*r) for p,r in states)-c**(2*m))<1e-11)
    n=4096
    avg=sum(p*(1-r*r) for j in range(n) for p,r in update(0,2*pi*j/n))/n
    check(abs(avg-1+s*s/(1+s))<1e-12)
    print('phase %.2f, dose 100, ratio bound %.7f'%(delta,avg/c**2*(1+s**4/(2*c*c))**99))
