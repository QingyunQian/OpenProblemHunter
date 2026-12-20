"""Small exact orbit tests and numerical diagnostics for PC-3546. Python 3."""
from math import comb, cos, pi, sin, sqrt, fsum
from itertools import product
import random

def occupations(N,M):
    if M==1:
        yield (N,)
        return
    for h in range(N+1):
        for tail in occupations(N-h,M-1):
            yield (h,)+tail

def check(N,M):
    D=comb(M+N-1,N)
    m=M//2
    R=[(-j)%M for j in range(M)]
    z=[complex(cos(2*pi*j/M),sin(2*pi*j/M)) for j in range(M)]
    def flip(n):
        return tuple(n[j]for j in R)
    def pair(n):
        return tuple(x*(y-(i==j))for i,x in enumerate(n)for j,y in enumerate(n))
    vals={}
    fixed=0
    total=0
    worst=0
    for n in occupations(N,M):
        other=flip(n)
        a=pair(n)
        b=pair(other)
        key=tuple(x+y for x,y in zip(a,b))
        assert vals.setdefault(key,min(n,other))==min(n,other)
        fixed+=int(other==n)
        f=sum(t*w for t,w in zip(n,z))
        f2=sum(t*w*w for t,w in zip(n,z))
        ordered=fsum(x*sin(2*pi*(i+j)/M) for x,(i,j) in zip(a,product(range(M),repeat=2)))
        worst=max(worst,abs((f*f-f2).imag-ordered))
        total+=abs(f)**2
    assert worst<1e-9
    assert 2*len(vals)-fixed==D
    assert fixed==comb(N//2+m,m) and fixed**2<=D
    assert abs(total/D-N*(N+M)/(M+1))<1e-9
    print("M N D orbits fixed max_phase_error",M,N,D,len(vals),fixed,"%.2g"%worst)

def finite_crossover(M,N,u):
    z=[complex(cos(2*pi*j/M),sin(2*pi*j/M)) for j in range(M)]
    def summand(n):
        f=sum(t*w for t,w in zip(n,z))
        f2=sum(t*w*w for t,w in zip(n,z))
        return cos(2*u*(f*f-f2).imag/(N-1))
    t=fsum(summand(n) for n in occupations(N,M))
    return (t-comb(M//2+N//2,M//2))/comb(M+N-1,N)

def sample(M,N,u,reps,rng):
    # Draw an exact uniform composition by choosing separator positions.
    z=[complex(cos(2*pi*j/M),sin(2*pi*j/M)) for j in range(M)]
    first=second=0.0
    for rep in range(reps):
        stars=sorted(rng.sample(range(M+N-1),N))
        phases=[z[p-j] for j,p in enumerate(stars)]
        f=sum(phases)
        f2=sum(x*x for x in phases)
        g=cos(2*u*(f*f-f2).imag/(N-1))
        first+=g
        second+=g*g
    mean=first/reps
    return mean,sqrt((second/reps-mean*mean)/(reps-1))

if __name__=='__main__':
    assert __debug__
    for M,N in [(5,3),(5,10),(7,8),(9,6),(11,5)]:
        check(N,M)
    u=0.5
    for N in [5,10,20,35]:
        print("M=5 fixed, N, exact-sum excess with floating phases",N,"%.7f"%finite_crossover(5,N,u))
    rng=random.Random(3546)
    for rho in (0.25,1.,2.):
        M=121
        N=round(M*rho)
        mean,se=sample(M,N,u,12000,rng)
        target=1/sqrt(1+4*u*u*(1+rho)**2)
        print("M,N, characteristic function estimate, MC standard error, scaling limit",M,N,"%.6f %.6f %.6f"%(mean,se,target))
