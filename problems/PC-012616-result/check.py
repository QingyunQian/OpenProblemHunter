def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp
for z in [1,2,3,4]:
    f=1/(1+1j*z);g=.4+.3j
    avg=sum(abs(f+s*g)**2 for s in [-1,1])/2
    check(abs(avg-abs(g)**2-abs(f)**2)<1e-14)
    for e in [.001,.01]:
        diff=exp(-e*abs(g)**2)-sum(exp(-e*abs(f+s*g)**2) for s in [-1,1])/2
        check(diff>0 and abs(diff/e-abs(f)**2)<2*e)
print("inclusive linear coefficient and eight coherent no-hit differences checked")
