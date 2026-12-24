def check(value):
    if not value: raise ArithmeticError("test failed")

from math import erf, exp, sqrt, pi, fsum,log
from random import Random

def theory(a,n):
    def h(x):
        b=sqrt(pi)*exp(-x*x)+pi*x*erf(x)
        return exp(-2*x*x)*b/(b*b+(a*x)**2)
    return 1-2*(6/n)*fsum(h((i+.5)*6/n) for i in range(n))

for a in (0,1,2,4,10):
    y=theory(a,5000)
    check(0<y<1 and abs(theory(a,10000)-y)<1e-10)
    print("alpha",a,"limiting mean",format(y,'.8f'))

# Independent finite-N diagonalization via interlacing, uniform [-1/2,1/2].
rng=Random(11735)
n=224
for g in (.12,1):
    count=0
    total=expected=0
    for repeat in range(8):
        w=sorted(rng.random()-.5 for _ in range(n))
        for left,right in zip(w,w[1:]):
            if left<-.35 or right>.35:
                continue
            for _ in range(42):
                x=(left+right)/2
                if x-g*g/n*fsum(1/(x-z) for z in w)>0:
                    right=x
                else:
                    left=x
            weights=[1]+[g*g/n/(x-z)**2 for z in w]
            total+=fsum(t*t for t in weights)/fsum(weights)**2
            expected+=theory(x/g**2-log((.5+x)/(.5-x)),400)
            count+=1
    print("finite size diagnostic",g,count,format(total/count,'.4f'),format(expected/count,'.4f'))
