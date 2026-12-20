"""Seeded finite-size diagnostic of the discarded small-success formulation."""
from itertools import product,combinations
from random import Random
from cmath import exp,pi
rng=Random(1432)
omega=[exp(1j*pi*j/8) for j in range(16)]
for n in (4,6,8):
    spins=list(product((-1,1),repeat=n))
    rows=[z+tuple(a*b for a,b in combinations(z,2)) for z in spins]
    hits=0
    for _ in range(500):
        w=[rng.randrange(8) for _ in rows[0]]
        z=sum(omega[sum(a*b for a,b in zip(w,row))%16] for row in rows)
        r=abs(z)**2
        hits+=4*abs(2**n-r)<=r+1e-10
    print(n,hits,"out of 500, numerical constant-estimator calibration only")
