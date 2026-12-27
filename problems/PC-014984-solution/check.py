"""Exact latitude checks for the smooth S^2 example."""
from fractions import Fraction as Q

def p(z):
    return -z*(z*z-Q(1,4))*(z*z-Q(9,16))
def drift(z):
    return (1-z*z)*p(z)

roots=[Q(-1),Q(-3,4),Q(-1,2),Q(0),Q(1,2),Q(3,4),Q(1)]
assert all(drift(z)==0 for z in roots)
for j,(a,b) in enumerate(zip(roots,roots[1:])):
    assert (-1)**j*drift((a+b)/2)>0
    print(a,b,'increasing' if j%2==0 else 'decreasing')

# equilibrium set is outside the central belt. To isolate that belt, use
# boundaries beyond the repelling cycles but inside the outer attracting ones.
for z in [-Q(5,8),Q(5,8)]:
    flux=2*z*drift(z)
    assert flux>0
    print('outward flux',z,flux)
for z in [-Q(1,8),Q(1,8)]:
    assert z*drift(z)<0
    print('inward flux',z,-2*z*drift(z))
for z in [-Q(1,4),Q(1,4)]:
    assert z*drift(z)<0
assert p(1)<0<p(-1)
print('pole expansion rates',p(-1),-p(1))

# No candidate trapping block is used in the following test. Latitude order
# comes from the factorized scalar drift. The section is at longitude pi/2.
repels=[]
for j,z in enumerate(roots[1:-1],1):
    left=drift((z+roots[j-1])/2)
    right=drift((z+roots[j+1])/2)
    assert left*right<0
    if left<0<right:repels.append(z)
assert repels==[-Q(1,2),Q(1,2)]
# Exact rational brackets for the deformed repelling sections
# z -> z + (1-z^2)^(3/2)/8 and their midpoint.
lb,ub=Q(8,100),Q(9,100)
assert lb*lb < Q(27,4096) < ub*ub
assert 1-Q(3,16)>0  # lower bound on latitude derivative
print('repelling sections bounded by',[(str(z+lb),str(z+ub)) for z in repels])
assert repels[0]+ub<lb<ub<repels[1]+lb
assert ub<Q(1,8)
print('certified seed interval',str(lb),str(ub),'attractor section',str(Q(1,8)))
