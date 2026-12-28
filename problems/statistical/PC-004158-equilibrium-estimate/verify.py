"""Three-block canonical sampler for an anisotropic stealthy box.

This is a floating-point implementation. The proof's TV estimate concerns
the ideal continuous sampler. All output coordinates are in physical units.
"""
from math import tau, acos, cos, sin, sqrt
from random import Random
from time import perf_counter

def unit(theta):
    return complex(cos(theta),sin(theta))

def transverse(N,epsilon,rng):
    n=N//3
    assert N%30==6 and n>=100 and 0<epsilon<=.5
    cut=epsilon*n/20
    attempts=0
    while True:
        attempts+=1
        blocks=[[unit(tau*rng.random()) for _ in range(n)] for _ in range(3)]
        A,B,C=map(sum,blocks)
        a,b,c=map(abs,(A,B,C))
        if not abs(a-b)<c<a+b:
            continue
        x=(c*c-a*a-b*b)/(2*a*b)
        det=a*b*sqrt(max(0,1-x*x))
        if det<cut or rng.random()*det>cut:
            continue
        angle=acos(max(-1,min(1,x)))
        if rng.random()<.5:
            angle=-angle
        r=unit(tau*rng.random())
        s=r*unit(angle)
        factors=[a*r/A,b*s/B,-(a*r+b*s)/C]
        return [v*f for block,f in zip(blocks,factors) for v in block],attempts

def sample(N,epsilon,rng):
    from cmath import phase
    transverse_unit,attempts=transverse(N,epsilon,rng)
    M=3*(N-1)//5
    L=M-.5
    Lz=N/(3*L)
    indices=list(range(N))
    rng.shuffle(indices)
    shift=rng.random()
    points=[(L*((j+shift)/N), (phase(y)/tau)%1, Lz*rng.random())
            for j,y in zip(indices,transverse_unit)]
    return points,attempts

if __name__=='__main__':
    rng=Random(4158)
    epsilon=.10
    for N,count in [(306,300),(100026,1)]:
        t=perf_counter()
        M=3*(N-1)//5
        attempts=0
        stat=0
        worst=0
        for _ in range(count):
            points,trials=sample(N,epsilon,rng)
            attempts+=trials
            z=[unit(tau*p[1]) for p in points]
            worst=max(worst,abs(sum(z))**2/N)
            stat+=abs(sum(z[:N//3]))**2/(N//3)
            assert all(0<=x<M-.5 and 0<=y<1 and 0<=w<N/(3*(M-.5)) for x,y,w in points)
        modes=range(1,M) if N<1000 else (1,2,10,M//2,M-1)
        vals=[abs(sum(unit(tau*j*p[0]/(M-.5)) for p in points))**2/N for j in modes]
        print("N",N,"draws",count,"proposals",attempts,"seconds",round(perf_counter()-t,3))
        print("max transverse S",worst,"max tested longitudinal S",max(vals))
        print("block statistic",stat/count,"ideal untruncated mean",(N-N//3)/(N-1))
        assert worst<1e-15 and max(vals)<1e-12
