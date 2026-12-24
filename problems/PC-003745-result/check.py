def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp,log
for eta in (.125,.25):
    for lam in (0,.003):
        def logc(x):return -eta*log(x)-2*lam*x
        for r in [2,32,512,8192]:
            m=(logc(r)-logc(2*r))/r
            check(abs(m-2*lam-eta*log(2)/r)<1e-13)
for t in (.01,.5,2,5):
    a=exp(-t)
    y=a
    for k in range(1,100):
        a*=-t/k
        y+=a
    check(abs(y-exp(-2*t))<1e-13)
print("anisotropic slopes and Poisson cutoff checked")
