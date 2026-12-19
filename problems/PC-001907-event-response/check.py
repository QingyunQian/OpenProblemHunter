from math import sin,cos,exp
for theta in (.1,.64,1.33):
    x,y=cos(theta),sin(theta)
    Qxy=(x*x-y*y)*((-y)*y+x*x)/2
    if abs(2*Qxy-cos(2*theta)**2)>1e-12:raise ArithmeticError
for r in (0,.02,.2):
    t=2.
    lam=.01+r/.1
    dk=.0001
    y=sum(k*exp(-k*k/2)*(1+exp(-k*k*t))/2 for k in ((i+.5)*dk for i in range(100000)))*dk*exp(-lam*t)
    if abs(y-exp(-lam*t)*(1+1/(1+2*t))/2)>1e-8:raise ArithmeticError
    print(r,y)

from math import log,exp
for rate in (0.,.4,1.):
    for k in (.7,1.1,2.):
        t=.8
        lam=.2+rate/.6
        D=.45
        for e in (-.01,.01):
            for f in (-.01,.01):
                q=exp(-lam*t)*(1+e)
                a=exp(-(lam+D*k*k)*t)*(1+f)
                if abs(-log(q)/t-lam)>-log(.99)/t+1e-12:raise ArithmeticError
                if abs(log(q/a)/(t*k*k)-D)>log(1.01/.99)/(t*k*k)+1e-12:raise ArithmeticError
print("36 angular inversion error checks")
