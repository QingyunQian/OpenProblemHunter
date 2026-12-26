"""Algebraic cross-checks of the beam-limit formula. Pure standard library."""
from fractions import Fraction as F
from math import comb
from itertools import product

def check(ok):
    if not ok:
        raise ValueError("identity failed")

# Fourier coefficients from the Legendre recurrence, including odd ranks.
last,now = {}, {0:F(1)}
for l in range(17):
    check(sum(now.values())==1 and min(now.values())>=0)
    expected = F(comb(l,l//2)**2,4**l) if l%2==0 else F(0)
    check(now.get(0,0)==expected)
    if l<=4:
        print("l",l,"zero harmonic",expected)
    last, now = now, {k: (F(2*l+1,2)*(now.get(k-1,0)+now.get(k+1,0))
                       -l*last.get(k,0))/(l+1) for k in range(-l-1,l+2,2)}
# Conditional on the original axis z, the squared z component of a
# uniform perpendicular normal has mean (1-z*z)/2.
for n in range(32):
    z = F(n,31)
    check((1-(1-z*z)/2)/2-F(1,3)==(z*z-F(1,3))/4)

# Check each path before averaging. Ring units are hbar/I.
def E(j):
    return j*(j+1)//2
count=0
for j,k in product(range(20,24),(-2,0,2)):
    for shifts in product(range(-3,4),repeat=4):
        times = [F(0),F(1,7),F(2,5),F(1,2),F(4,5),F(1)]
        p=j
        phase=0
        for r in range(5):
            phase+=(times[r+1]-times[r])*(E(p+k)-E(p))
            if r<4:
                p+=shifts[r]
        check(phase==E(j+k)-E(j)+k*sum(h*(1-t) for h,t in zip(shifts,times[1:])))
        count+=1
print("phase paths",count)
print("zero harmonic and geometric split passed")
