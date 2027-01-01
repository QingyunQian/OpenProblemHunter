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

# Independent checks at the series switch.
for x in (1.,2.,4.,5.,10.,20.):
    u=fsum(2*sqrt(x/pi)*exp(-(2*j+1)**2*x/4) for j in range(25))
    assert abs(F(x)[0]-u)<1e-13

def solve(f,lo,hi):
    assert f(lo)*f(hi)<=0
    v=f(lo)
    for _ in range(60):
        m=.5*(lo+hi)
        if f(m)*v>0: lo=m
        else: hi=m
    return .5*(lo+hi)

def screen(T,e,z,fq=.01,N=10,lag=0.):
    beta=2*sqrt(pi)*e**2*2*T*T
    ell=beta/z
    acc=der=0.
    for i in range(1,N):
        u=.01*i+ell+lag
        v,d=F(beta/u)
        acc+=i*sqrt(v)
        der+=i*d/sqrt(v)*(1-ell/u)
    return T+ell,exp(-pi*fq*T)*acc/T,(1+pi*fq*T-der/acc)*(T+ell)/(T+2*ell)

for level in [.01,.03,.1]:
    z=solve(lambda x:F(x)[0]-level**2,1.,100.)
    print("level, z",level,z)
    for e in [0,.01,.02,.03]:
        a,b=screen(5,e,z),screen(20,e,z)
        print("rms, pick20, secant on picked axis, direct axis",e,*(round(x,5) for x in [b[0]-20,log(a[1]/b[1])/log(b[0]/a[0]),log(a[1]/b[1])/log(4)]))
    for t in [5,10,15,20]:
        a=screen(t,.03,z)
        row=[]
        for N,lag in [(10,0),(10,.02),(40,0)]:
            p=screen(t,.03,z,N=N,lag=lag)[2]
            l,b=[screen(t*exp(h),.03,z,N=N,lag=lag) for h in [-1e-5,1e-5]]
            assert abs(log(l[1]/b[1])/log(b[0]/l[0])-p)<1e-7
            row.append(round(p,5))
        print("T, p10, lag20ms, p40",t,*row)
        for fq in [.01,.05]:
            roots=[]
            fun=lambda e: screen(t,e,z,fq=fq)[2]-3
            grid=[i*.0001 for i in range(501)]
            for x,y in zip(grid,grid[1:]):
                if fun(x)*fun(y)<0: roots.append(round(100*solve(fun,x,y),5))
            print("f/Q, roots (%) for p=3 in scan 0-5%",fq,roots)
