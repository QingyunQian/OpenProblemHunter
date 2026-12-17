"""Small-instance diagnostics for the sine formula. No large-instance numerics enter the proof."""
from itertools import product
from math import sin,cos,exp,sqrt,factorial

def brute(q,n,g,b):
    # Gaussian integration by parts on the raw three-spin-configuration sum.
    # Do not gauge-fix the final configuration here.
    words=list(product((-1,1),repeat=n))
    def c(x,y):return (sum(a*b for a,b in zip(x,y))/n)**q
    def m(x,y):
        out=1
        for a,t in zip(x,y):out*=cos(b) if a==t else -1j*sin(b)
        return out
    v=0j
    for z,x,y in product(words,repeat=3):
        v+=m(z,x)*m(z,y).conjugate()*(c(z,y)-c(z,x))*exp(-g*g*n/q*(1-c(x,y)))
    return v*1j*g/(q*2**n)

def step(n,dist,steps):
    for _ in range(steps):
        dist=[sum(dist[i^(1<<j)] for j in range(n))/n for i in range(1<<n)]
    return dist

def random_signs(q,n,g,b):
    # Condition on the parity sets, truncate M at 48 only for this diagnostic.
    zero=[1.]+[0.]*(2**n-1)
    marked=step(n,zero,q)
    pois=zero
    mean=g*g*n/q
    out=0
    for m in range(49):
        weight=exp(-mean)*mean**m/factorial(m)
        for x,a in enumerate(marked):
            for y,t in enumerate(pois):
                h=bin(x).count('1')-2*bin(x&y).count('1')
                out+=a*t*weight*sin(2*b*h)
        pois=step(n,pois,q)
    return 2*g*out/q

def run():
    err=0
    tests=0
    for q,n in product([2,3,4,7,12],range(1,5)):
        for g,b in [(0.5,0.29),(0.9,0.74),(-0.21,0.56)]:
            err=max(err,abs(brute(q,n,g,b)-random_signs(q,n,g,b)))
            tests+=1
    if err>1e-12: raise ValueError(err)
    print(tests,'small cases of the raw sum and sine identity agree. Max numerical difference:',err)
    # Sign control: at q=n=2 and the optimal gamma=1/2, v_n/v_inf = exp(1/4)/2.
    g,b=0.5,3.141592653589793/8
    ratio=brute(2,2,g,b)/(g*exp(-2*g*g))
    if abs(ratio-exp(0.25)/2)>1e-12:raise ValueError(ratio)
    print('Small-order control q=n=2: ratio',ratio.real,'< 1')
if __name__=='__main__':run()
