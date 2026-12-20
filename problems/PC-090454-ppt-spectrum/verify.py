"""Exact intervals, Fourier moments and a rational PPT dominance test."""
from fractions import Fraction as Q
from math import comb
from itertools import product
from decimal import Decimal, localcontext

if not __debug__:
    raise SystemExit("Run with assertions enabled")

# Return lower and upper bounds for log(x), x >= 1.
def logs(x):
    assert x >= 1
    u=(x-1)/(x+1)
    assert 0<=u<1
    m=320
    lo=2*sum(u**(2*i+1)/(2*i+1) for i in range(m))
    return lo,lo+2*u**(2*m+1)/((2*m+1)*(1-u*u))

def fixed(x):
    with localcontext() as ctx:
        ctx.prec=26
        return format(Decimal(x.numerator)/Decimal(x.denominator),".15f")

q=Q(3,100)
l2,h2=logs(Q(2))
l3,h3=logs(Q(3))
lx,hx=logs(1/q)
ly,hy=logs(1/(1-q))
a=Q(1,4)
A=a*a/2
slope=A*(1-2*a*a/4)
assert slope==Q(31,1024)>q
# D and I denote the two analytical bounds, not exact costs.
Dlo=1-A*(3*h2+Q(1,2))/l2
Dhi=1-A*(3*l2+Q(1,2))/h2
Ilo=1-(q*(hx+h3)+(1-q)*hy)/(2*l2)
Ihi=1-(q*(lx+l3)+(1-q)*ly)/(2*h2)
assert Q(88370788,10**8)<Dlo<=Dhi<Q(88370790,10**8)
assert Dlo>Q(53,60)
assert (1+Q(1,12))**2<Q(4,3)
assert Q(2,5)-Q(1,16)-Q(7,24)==Q(11,240)
assert Q(87902962,10**8)<Ilo<=Ihi<Q(87902964,10**8)
assert Dlo-Ihi>Q(467825,10**8)
assert max(Ihi-Ilo,Dhi-Dlo)<Q(1,10**17)
print('slope threshold',slope,'>',q)
print('dephased lower expression',fixed(Dlo))
print('isotropic upper expression',fixed(Ihi))
print('strict gap > 0.00467825')

# For the four DFT nodes 1,i,-1,-i and radius 3/7, round each
# complex modulus upward to a multiple of 10^-10 and check
# both conjugated-channel blocks exactly for the rounded witness.
# n=2,3 use all four Fourier samples, no aliasing.
def times(w,z):
    return (w[0]*z[0]-w[1]*z[1],w[1]*z[0]+w[0]*z[1])

roots=[(1,0),(0,1),(-1,0),(0,-1)]
def eig(sym,z):
    return ((1+z[0]/3)/2,z[1]/6) if sym else ((-1+z[0])/2,z[1]/2)
def ceilabs(z):
    from math import isqrt
    d=10**10
    u=(z[0]**2+z[1]**2)*d*d
    k=isqrt(u.numerator//u.denominator)
    if k*k<u:k+=1
    return Q(k,d)

for n in (2,3):
    r=Q(3,7)
    for k in range(n+1):
        scale=4*r**k*comb(n,k)
        tr=0
        panels=[]
        for cells in product([False,True],repeat=n):
            exact=Q(0)
            for flags in product([0,1],repeat=n):
                if sum(flags)!=k:continue
                v=Q(1)
                for s,j in zip(cells,flags):
                    v*= (Q(1,6) if s else Q(1,2)) if j else Q(1 if s else -1,2)
                exact+=v/comb(n,k)
            real=imag=bound=Q(0)
            for j,root in enumerate(roots):
                z=(r*root[0],r*root[1])
                u=roots[(-j*k)%4]
                mag=Q(1)
                for s in cells:
                    t=eig(s,z)
                    u=times(u,t)
                    mag*=ceilabs(t)
                assert 3*ceilabs(eig(True,z))>=ceilabs(eig(False,z))
                real+=u[0]/scale
                imag+=u[1]/scale
                bound+=mag/scale
            assert real==exact and imag==0 and bound>=abs(real)
            tr+=bound*3**sum(cells)
            panels.append((real,bound))
        M=1+(tr.numerator+tr.denominator-1)//tr.denominator
        for val,bound in panels:
            assert (M-1)*bound/tr+val>=0 and (M+1)*bound/tr-val>=0
    print('isotropic DFT and both partially transposed Choi blocks verified for n =',n)

# A single integer inequality also checks the gap without a log routine.
# 1/2 (q ln(3/q) - (1-q) ln(1-q)) > (ln 8 + 1/2)/32
# after multiplying by 800 and exponentiating.
assert Q(100)**12 * Q(100,97)**388 > 8**25 * Q(11,4)**13
print('coarse strict separation also checked with exp(12.5) < (11/4)^13')
