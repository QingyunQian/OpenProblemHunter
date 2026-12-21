"""Diagnostics for the fixed-point Hermite asymptotic, not proof inputs."""
from math import sin, cos, pi, sqrt, exp, asin
c = 2**.25/sqrt(pi)
prev, here = 0., pi**(-.25)*exp(-pi*pi/2)
mx = 0
minima = [100]*2
counts = [0]*3
levels = [.025,.1,.3]
for n in range(500000):
    j = n+1
    q = 2*n+1
    theta = pi*sqrt(q)-(n%4)*pi/2
    scaled = j**.25*here/c
    if j>20000:
        pred = cos(theta)+pi**3/(6*sqrt(q))*sin(theta)
        mx = max(mx,sqrt(q)*abs(scaled-pred))
        minima[n%2] = min(minima[n%2],sqrt(q)*abs(scaled))
    for a,lev in enumerate(levels):
        counts[a] += abs(scaled)>=lev
    prev, here = here, sqrt(2/j)*pi*here - sqrt(n/j)*prev
print('Corrected phase residual times sqrt(q), maximum',mx)
for a,v in enumerate(minima):
    origin = .25 if a==0 else 0
    dist = min(abs(i+origin-pi*pi/3) for i in range(-6,7))
    print('Parity',a,'observed minimum',v,'relaxed arithmetic floor',pi*dist/2)
    assert v>pi*dist/2-.01
for count,lev in zip(counts,levels):
    print(lev,'observed density',count/j,'asymptotic',1-2/pi*asin(lev))
    assert abs(count/j-1+2/pi*asin(lev))<.01

# Audit exact integer-frequency integrations for the mixed second variation.
from fractions import Fraction as F
def mixed(a,b):
    assert a+b
    if b==0:
        return F(1,a)
    return -F(1,b) if a==0 else F()
for j in range(3,70):
    for k in range(3*j+1):
        for v in (j-1,1-j):
            got = mixed(j-k,k+v)+mixed(j-k+v,k)
            expected = F(int(k==-v and v<0)-int(k==j)+int(k==0)-int(k==j+v),j+v)
            assert got == expected
print('Mixed second-variation resonance table passed.')
