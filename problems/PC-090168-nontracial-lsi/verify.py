"""Rational certificate for the compact two-parameter inequality in proof.md."""
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(None)
def unit_log(q):
    """Outward bounds on log(q) for 1 <= q <= 2."""
    if not 1 <= q <= 2:
        raise ValueError(q)
    w = (q-1)/(q+1)
    if w == 0:
        return Q(0),Q(0)
    z = w*w
    p = w
    v = Q(0)
    for i in range(14):
        v += p/(2*i+1)
        p *= z
    return 2*v, 2*(v+p/(29*(1-z)))


@lru_cache(None)
def log_bounds(q):
    if q <= 0:
        raise ValueError(q)
    n = 0
    while q < 1:
        q *= 2
        n -= 1
    while q > 2:
        q /= 2
        n += 1
    lo, hi = unit_log(q)
    a,b = unit_log(Q(2))
    return lo+min(n*a,n*b),hi+max(n*a,n*b)


def g_lower(u):
    if u < Q(1,1000):
        return Q(1,2)-u/6
    return ((1+u)*log_bounds(1+u)[0]-u)/(u*u)


def integral_upper(x,v):
    if v == 0:
        return 2*log_bounds(x)[1]
    return (2*(x+v)**2*log_bounds(x+v)[1]
            -2*x*(x+2*v)*log_bounds(x)[0]-2*x*v-3*v*v)/(v*v)


def margin(l,h,a,b):
    # l <= x <= h, a <= z <= b
    u = b*(b+2*h)/(1+2*l*l)
    v = (1-l)**2/2+(3+h*h)*b/4
    return ((1+l*l)*log_bounds(1+l*l)[0] - 2*l*l*log_bounds(h)[1] - 2
            + (a+2*l)**2/(1+2*h*h)*g_lower(u) - integral_upper(h,v))


def verify():
    stack = [(Q(0),Q(1),Q(0),Q(2),0)]
    checked = skipped = depth = 0
    least = Q(1)
    while stack:
        l,h,a,b,k = stack.pop()
        if a*(1+l) > 2*(1-l):
            skipped += 1
            continue
        val = margin(l,h,a,b)
        if val > 0:
            checked += 1
            depth = max(depth,k)
            least = min(least,val)
            continue
        if k >= 16:
            raise ArithmeticError((l,h,a,b,val))
        x,y = (l+h)/2,(a+b)/2
        for p,q in [(l,x),(x,h)]:
            for r,s in [(a,y),(y,b)]:
                stack.append((p,q,r,s,k+1))
    print("verified rectangles", checked)
    print("outside domain", skipped)
    print("maximum depth", depth)
    print("minimum certified margin rounded down to 1e-9 units", (least*10**9)//1)


if __name__ == "__main__":
    verify()
