def check(value):
    if not value: raise ArithmeticError("test failed")

from fractions import Fraction as Q
from math import pi,exp,sqrt
g=Q(1,100)
G=float(g)**2/(4*pi)
T=105*pi/(4*G)
r=[abs(x-y) for x in (0,4) for y in (10,14)]
check(min(r)>2 and T>max(r)+2)
c=sum(Q(s,d) for s,d in zip((1,-1,-1,1),r))
check(c==-Q(4,105) and abs(G*T*float(c)+pi)<1e-13)
# Use 3 < pi < 4 and exp(-312.5) < 2^-312 for rational bounds.
check(Q(13,18)<1 and Q(37,72)<1 and Q(176,18)<10)
loss=8*2*g*(105*16/g**2)*Q(1,2**312)
check(loss<Q(1,10**6))
check(1-10*g*g-loss>Q(998,1000))
print('signed phase coefficient',c,'strict absolute-lapse fidelity bound passed')
