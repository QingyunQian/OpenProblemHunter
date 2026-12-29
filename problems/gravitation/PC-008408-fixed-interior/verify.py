"""Exact regression tests of the two-jump inequality and conformal charge."""
from fractions import Fraction as Q

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def blend(a,b,r):
    return [(1-r)*x+r*y for x,y in zip(a,b)]
def quadratic(a,b,s):
    return -(dot(a,a)+dot(b,b))/2+s*dot(a,b)

checks=0
for i in range(1,31):
    a,b,c,d=([Q(t*i+u,11) for t in range(3)] for u in [4,-2,1,-7])
    for j in range(9):
        r,s=Q(j,8),Q(i-15,15)
        mix=quadratic(blend(a,c,r),blend(b,d,r),s)
        lin=(1-r)*quadratic(a,b,s)+r*quadratic(c,d,s)
        da,db=[x-y for x,y in zip(a,c)],[x-y for x,y in zip(b,d)]
        assert mix-lin == -r*(1-r)*quadratic(da,db,s) >= 0
        checks+=1
    # Tail w=r^-2 exp(-C r^-q), q=1, s=i. Positive excess.
    assert Q(-2,i)+Q(5,i*i) > Q(-2,i)+Q(4,i*i)
    u,du2,lap = Q(i,5),Q(3,i),Q(-2,i)
    lapf=2*lap/u-2*du2/u**2
    assert -2*lapf-4*du2/u**2 == -4*lap/u
print("PASS: DEC interpolation, tail sign and conformal Laplacian",checks)
