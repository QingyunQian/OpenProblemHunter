"""Independent compact-region check using Jensen bounds, integers and fractions."""
from fractions import Fraction as F
from functools import lru_cache

# Approximate the logarithm on [1,2] using a dyadic scale.
P = 1 << 60


def small_log(t):
    r = (t-1)/(t+1)
    if not 0 <= r <= F(1,3):
        raise ArithmeticError("range reduction")
    y = F(0)
    for j in range(19,-1,-1):
        y = F(1,2*j+1)+y*r*r
    k = (2*r*y*P)//1
    # The discarded series tail times P is < 1.
    return k,k+2


@lru_cache(None)
def logs(t):
    if t < 1:
        a,b = logs(1/t)
        return -b,-a
    n = (t.numerator//t.denominator).bit_length()-1
    a,b = small_log(t/(1<<n))
    c,d = small_log(F(2))
    return F(a+c*n,P),F(b+d*n,P)


# Integrate the weight 1-t on eight subintervals and find their centroids.
cells = []
for j in range(8):
    lo,hi = F(j,8),F(j+1,8)
    mass = hi-lo-(hi**2-lo**2)/2
    center = ((hi**2-lo**2)/2-(hi**3-lo**3)/3)/mass
    cells.append((mass,center))


def test(p,q,r,s):
    # x in [p,q], z in [r,s]
    u = s*(s+2*q)/(1+2*p*p)
    v = (1-p)**2/2+(3+q*q)*s/4
    ratio = (r+2*p)**2/(1+2*q*q)
    result = (1+p*p)*logs(1+p*p)[0]-2*p*p*logs(q)[1]-2
    for mass,t in cells:
        result += mass*(ratio/(1+u*t)-4*logs(q+v*t)[1])
    return result


def check(p,q,r,s,level):
    if r*(1+p)>2*(1-p):
        return 0
    if test(p,q,r,s)>0:
        return 1
    if level>=30:
        raise ArithmeticError((p,q,r,s))
    if q-p >= s-r or p==0 and level%2:
        m = (p+q)/2
        return check(p,m,r,s,level+1)+check(m,q,r,s,level+1)
    m = (r+s)/2
    return check(p,q,r,m,level+1)+check(p,q,m,s,level+1)


if __name__ == "__main__":
    print("Jensen check passed on",check(F(0),F(1),F(0),F(2),0),"rectangles")
