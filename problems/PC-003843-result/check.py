def check(value):
    if not value: raise ArithmeticError("test failed")

from math import sqrt
for n in [2,3,5,9]:
    for i in range(1001):
        p=i/1000
        check(p*(1-p)*(n-1-n*n*p)<=.25)
for a in [.01,.1,.5,1]:
    h=min(.01,(a/10)**2)
    check(a*(1-2*h)-sqrt(h)>=a/2 and 4*sqrt(h)/a<.5)
    for k in [2,3,6]:
        for j in range(101):
            w=j/100
            # unconstrained stationary point of the flat cutoff bound
            optimum=(4*(k-1)*a)**k
            f=lambda t:-a*t/2+2*k*a*a*t**(1-1/k)
            check(f(w)<=f(optimum)+1e-12)
print("moment drift, stopping cap and curvature maximization checks passed")
