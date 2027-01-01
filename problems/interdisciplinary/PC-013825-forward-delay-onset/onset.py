"""Forward-diffusion model for PC-13825. Python 3, no dependencies."""
from math import exp, pi, sqrt, log, fsum

def F(x):
    # x = beta/u. Return CDF and x d(CDF)/dx.
    if x == 0: return 1., 0.
    if x <= 4:
        y = [pi*pi*n*n/x for n in range(1,13)]
        a = [2*(-1)**(n+1)*exp(-t) for n,t in enumerate(y)]
        return 1+fsum(a), fsum(ai*t for ai,t in zip(a,y))
    y = [(2*n+1)**2*x/4 for n in range(12)]
    a = [2*sqrt(x/pi)*exp(-t) for t in y]
    return fsum(a), fsum(ai*(.5-t) for ai,t in zip(a,y))

def screen(T,eps,fq=.01,N=10,lag=0.,V=6.,a=3.):
    q = 2*sqrt(pi)*eps**2/a
    beta = q*V*T*T
    val = deriv = 0.
    for i in range(1,N):
        u = i*.01+lag
        if u <= 0: continue
        v,d = F(beta/u)
        val += i*sqrt(v)
        if v: deriv += i*d/sqrt(v)
    return (exp(-pi*fq*T)*val/T,1+pi*fq*T-deriv/val)

for T in [5,10,15,20,25]:
    row = []
    for e in [.01,.02,.03]:
        v,p = screen(T,e)
        h=1e-5
        num = (log(screen(T*exp(-h),e)[0])-log(screen(T*exp(h),e)[0]))/(2*h)
        assert abs(num-p) < 1e-6
        row.append(round(p,3))
    print("T",T,"exponents at 1,2,3 percent",row)
for N,lag in [(10,0),(10,.02),(40,0)]:
    print("N",N,"lag",lag,"exponent at 10s, 3%",screen(10,.03,N=N,lag=lag)[1])
for T in [5,10,15,20,25]:
    row = []
    for fq in [.01,.05]:
        for goal in [2,3,4]:
            if 1+pi*fq*T >= goal:
                row.append("-")
                continue
            lo,hi = 0,.1
            assert screen(T,hi,fq)[1] > goal
            for _ in range(50):
                mid = (lo+hi)/2
                if screen(T,mid,fq)[1] >= goal: hi=mid
                else: lo=mid
            assert abs(screen(T,hi,fq)[1]-goal)<1e-8
            row.append(round(hi*100,3))
    print("T",T,"matching rms (%) at f/Q .01 and .05 for 2,3,4",row)
for fq in [.01,.05]:
    for e in [0,.01,.02,.03]:
        x=screen(5,e,fq)[0]
        y=screen(20,e,fq)[0]
        print("5-20 s secant",fq,e,log(x/y)/log(4))
