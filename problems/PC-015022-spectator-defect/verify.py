if not __debug__:
    raise SystemExit("Enable assertions")
from cmath import exp
from math import pi, sin,sqrt
from itertools import product
# Commuting Pauli algebra check by conjugation signs.
I,X,Y,Z='IXYZ'
sign=lambda a,b:1 if I in (a,b) or a==b else -1
for a,b in product('IXYZ',repeat=2):
    assert sum(sign(u,b) for u in 'IXYZ')==4*(b==I)
# A joint parity measurement is non-signalling before flags.
for j in range(2):
    v=[(int((a^b)==j))/sqrt(2)for a,b in product(range(2),repeat=2)]
    assert abs(2*abs(v[0]*v[3]-v[1]*v[2])-1)<1e-12
# A cross-cut phase gate with a small spectator disturbance.
# Difference of conjugated X and X is a direct sum of two 2x2 blocks.
for f in [0.,.01,.4,pi/2,pi]:
    a,b,c,d=[z*.5 for z in (1.,1.,1.,exp(1j*f))]
    witness=abs(a*d-b*c)
    disturbance=abs(exp(1j*f)-1)
    assert abs(witness-.5*abs(sin(f/2)))<1e-12
    assert witness <= 2*sqrt(2*disturbance)+2*disturbance
    print('phase, optimal projector excess, X defect',*(round(u,6)for u in [f,witness,disturbance]))
