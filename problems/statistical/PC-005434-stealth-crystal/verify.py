"""Certified integral bounds by vertical sections. Only integer arithmetic is used
in the enclosure, with float conversions reserved for display."""
from itertools import product
from math import isqrt
from fractions import Fraction as F

def scaled_square(num,den,scale):
    # floor(scale^2 * (num/den)^(2/3)).
    lo=0
    hi=10*scale**2
    target=num**2*scale**6
    while lo+1<hi:
        x=(lo+hi)//2
        if x**3*den**2<=target: lo=x
        else: hi=x
    assert lo**3*den**2<=target<(lo+1)**3*den**2
    return lo

def integral(crystal,chi,n=96):
    # Coordinates doubled for BCC reciprocal lattice. In that case we
    # integrate over [0,1]^3 after doubling and reflecting.
    if crystal=='FCC':
        sites=[p for p in product(range(-1,3),repeat=3)
               if (p[0]-p[1])%2==(p[1]-p[2])%2==0]
        mult=4
    elif crystal=='BCC':
        sites=[p for p in product(range(-1,3),repeat=3) if sum(p)%2==0]
        mult=2
    else:
        sites=list(product((0,1),repeat=3))
        mult=1
    step=10**6
    side=n*step
    lower=scaled_square(9*chi*mult*10**7,200*31415927,side)
    upper=1+scaled_square(9*chi*mult*10**7,200*31415926,side)
    assert upper<(1 if crystal=='SC' else 4)*side**2
    vals=[0,0]
    dist={}
    for i in range(n):
        for y in range(-1,3):
            dist[i,y]=sorted(((i-y*n)**2*step**2,(i+1-y*n)**2*step**2))
    for i in range(n):
        for j in range(i+1):
            events=[[(0,0),(side,0)],[(0,0),(side,0)]]
            for x,y,z in sites:
                a,b=dist[i,y]
                c,d=dist[j,z]
                for idx,r2 in ((0,upper-a-c),(1,lower-b-d)):
                    if r2<0: continue
                    rad=isqrt(r2)+(idx==0)
                    left=max(0,x*side-rad)
                    right=min(side,x*side+rad)
                    if right>left:
                        events[idx].extend(((left,1),(right,-1)))
            for idx,e in enumerate(events):
                active=last=value=0
                for x,sign in sorted(e):
                    value+=(x-last)*max(3-active,0)
                    last=x
                    active+=sign
                vals[idx]+=value*(1 if i==j else 2)
    result=[F(v,n*n*side) for v in vals]
    print(crystal,chi,n,vals,n*n*side,[float(v) for v in result],flush=True)
    return result

if __name__=='__main__':
    for chi in (58,):
        x=integral("FCC",chi)
        y=integral("BCC",chi)
        z=integral("SC",chi)
    # Upper-density analytic comparison.
    e=F(1,100)
    fc=32*(e/(1-12*e))**3
    bc=F(42,1000)**3
    assert F(15875,10000)**3>4
    assert F(867,1000)**2>F(3,4)
    assert F(1414,1000)**2<2
    assert F(15875,10000)*F(867,1000)+F(1733,1000)*F(21,1000)<F(1414,1000)
    assert F(1733,1000)**2>3
    assert fc<bc
    print("endpoint deficit comparison",float(fc),float(bc))

    assert x[0]>y[1] and x[0]>z[1]
    assert F(15875,10000)**3>4
    assert F(8661,10000)**2>F(3,4)
    assert F(15875,10000)*F(8661,10000)+F(38,1000)<F(1414,1000)
    ball=4*F(31415926,10**7)*F(38,1000)**3/3
    print('BCC ball bound and lower fixed-box FCC-minus-BCC gap', float(ball),float(ball/4-fc/2-F(1,100000)))
    assert ball>F(229,10**6) and fc<F(47,10**6)
    assert ball/4-fc/2-F(1,100000)>F(23,10**6)
