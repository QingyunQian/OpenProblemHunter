"""Sanity checks on endpoint count, primitive frequencies and the index convention.
These finite checks do not substitute for the analytic argument.
"""
from fractions import Fraction as Q
from math import floor, sqrt
import cmath

for n in range(3, 41):
    for j in range(1, 81):
        mu = n-1+2*j
        assert mu-(n-1) == 2*j and mu+(n-1) == 2*(j+n-1)
        for k in range(1, 20):
            assert k*mu-(k-1)*(n-1) >= n+1
            assert k <= 2*((k+1)//2)
print('Index and good-iterate count conventions checked')

# Odd-only progressions with 2-adically distinct steps.
# The Fourier coefficient at the lowest positive frequency of the
# longest progression is blind to all shorter progressions.
for m in range(1,13):
    B=[(2*j+3)*2**j for j in range(m)]
    f=Q(1,2*max(B))
    modes=[int(f*2*b) for b in B if (2*b*f).denominator==1]
    assert modes==[1]
    assert sum((Q((-1)**int(2*b*f),2*b) for b in B
                if (2*b*f).denominator==1),Q(0)) == -f
    # Distinct primes tie as actual iterates at a common action.
    from math import lcm
    T=lcm(*B)
    assert all(T%b==0 for b in B)
    assert sum((T//b)%2 for b in B)==1
print('Odd-only classes, signed Fourier coefficients and multiple actions checked')

# Direct integration by parts test for a periodic toy comb.
for b in [1,3,7,11]:
    w=2j*cmath.pi/(2*b)
    # D=N(t)-t/(2b), T=2b. Integral of D*exp(-wt) by two pieces.
    def primitive(t,c):
        return cmath.exp(-w*t)*((t/(2*b)-c)/w+1/(2*b*w*w))
    c=(primitive(b,0)-primitive(0,0)+primitive(2*b,1)-primitive(b,1))/(2*b)
    assert abs(2j*cmath.pi*c+1)<1e-12
print('Continuous Fourier normalization checked')

# Irrational ellipsoid sample using distinct square roots of primes.
a=[sqrt(p) for p in (2,3,5,7,11,13,17,19,23)]
for n in range(3,10):
    slopes=[v*sum(1/x for x in a[:n]) for v in a[:n]]
    acts=sorted(r*k for r in slopes for k in range(1,301))
    assert all(j-1e-9<=x<=j+n-1+1e-9 for j,x in enumerate(acts[:300],1))
print('Half mean index convention on ellipsoids checked')

# Window grades in ordinary rational SH. At index mu the target of
# the lower connecting map can have no source in any later window.
for n in range(3,41):
    old=n
    for j in range(80):
        mu=n+1+2*j
        assert old+1==mu
        assert all(old+1 not in (m,m+1) for m in range(mu+2,mu+42,2))
        assert mu+1 not in (old, old+1)
        old=mu+1
print("Ordinary rational window degrees and survival test checked")
