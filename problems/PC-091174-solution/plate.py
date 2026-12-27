"""Gram entries and fixed-plate tests for the quadratic-spline drag formula.

Python 3.10+ with python-flint. This computes finite test matrices, not a
global enumeration at a specified mesh. See proof.md, especially Appendix A.
"""
from functools import lru_cache
from math import comb
from flint import arb, arb_mat, ctx

ctx.prec = 160  # Fix before caching entries.

def require(ok, message):
    if not ok:
        raise ArithmeticError(message)

@lru_cache(None)
def coeff(i, a):
    """120 * B6(x-i), on a < x < a+1. Increasing polynomial order."""
    return tuple(comb(5, p) * sum((-1)**k * comb(6, k) * (3-i-k)**(5-p)
                                  for k in range(a-i+4)) for p in range(6))

@lru_cache(None)
def primitive(c, u):
    """Integrals of t^q / r and t^q / r^3 for r^2=c^2+t^2."""
    u = arb(u)
    r = (u*u+c*c).sqrt()
    I = [(u / abs(c)).asinh(), r]
    for j in range(2, 6):
        I.append((u**(j-1)*r-(j-1)*c*c*I[j-2])/j)
    J = [u/(c*c*r), -1/r]
    for j in range(2, 8):
        J.append((j-1)*I[j-2]-u**(j-1)/r)
    return I, J

@lru_cache(None)
def edge(c, a):
    """Vertical edge x=c, y from a to a+1. Return 11,12,22 moments."""
    I0, J0 = primitive(c, a)
    I1, J1 = primitive(c, a+1)
    I = [b-a0 for b,a0 in zip(I1, I0)]
    J = [b-a0 for b,a0 in zip(J1, J0)]
    return [(I[q]+c*c*J[q], c*J[q+1], I[q]+J[q+2]) for q in range(6)]

@lru_cache(None)
def vertical(i, j):
    """All vertical edge terms for displacement (i,j), before /120^2."""
    out = [arb(0) for _ in range(3)]
    for a in range(i-3, i+3):
        for c, sign in ((a, -1), (a+1, 1)):
            if c == 0:
                continue
            weights = [sum(arb(sign*coef*c**(p+1))/(p+q+1)
                           for p,coef in enumerate(coeff(i,a))) for q in range(6)]
            for b in range(j-3, j+3):
                for q,(coef, row) in enumerate(zip(coeff(j,b),edge(c,b))):
                    factor = coef*weights[q]
                    for k in range(3):
                        out[k] += factor*row[k]
    return out

@lru_cache(None)
def block(i, j):
    """Unit-mesh block, omitting the common 1/(8 pi) Stokes factor."""
    X, Y = vertical(i,j), vertical(j,i)
    return tuple((X[k]+Y[2-k])/14400 for k in range(3))

def score(centers, mesh):
    """Centers in integer units. The requested score scales by mesh."""
    n = len(centers)
    require(n > 0 and len(set(centers)) == n, "empty/duplicate grid")
    G = arb_mat(2*n, 2*n)
    b = arb_mat(2*n, 1)
    for i,(x,y) in enumerate(centers):
        b[2*i,0] = 1
        for j,(u,v) in enumerate(centers):
            g = block(x-u, y-v)
            for k in range(2):
                for l in range(2):
                    G[2*i+k,2*j+l] = g[k+l]
    v = G.solve(b)
    ans = 8*arb.pi()*mesh*sum(v[2*i,0] for i in range(n))
    require(ans > 0, "insufficient precision")
    return ans

def scalar_self_check():
    """Trace integral on the unit square with a corner at the origin."""
    v = edge(1,0)
    # Trace of (I+rr^T/|r|^2)/|r| is 3/|r|.
    require(((v[0][0]+v[0][2])*2).overlaps(6*arb(1).asinh()), "origin square")

def main():
    scalar_self_check()
    for i,j in [(0,0),(1,0),(1,2),(4,3)]:
        a,b,c = block(i,j)
        x,y,z = block(-i,j)
        require(a.overlaps(x) and c.overlaps(z) and b.overlaps(-y), "reflection")
        require(a > 0 and c > 0 and a*c-b*b > 0, "block positivity")
        print("block", i,j,a.str(18),b.str(18),c.str(18))
    require(block(0,0)[1].contains(0), "self cross term")
    require(block(1,2)[1] > 0, "cross sign")
    # Known drag for a unit disk, a scale and component check only.
    target = arb(32)/3
    for m in [2,3,4,5,6]:
        centers = [(i,j) for i in range(-m,m+1) for j in range(-m,m+1)
                   if i*i+j*j <= m*m]
        d = score(centers, arb(1)/m)
        t = 3*arb(2).sqrt()/(2*m)
        require(d < (1+t)*target and d > (1-t)*target, "disk enclosure")
        print("disk",m,len(centers),d.str(16))
    pts = [(0,0),(1,0),(0,2),(1,3)]
    require(score(pts,arb(1)).overlaps(3*score([(i+4,j-2) for i,j in pts],
                                               arb(1)/3)), "translation/scale")
    require(score(pts,arb(1)) > score(pts[:-1],arb(1)), "strict increase example")
    print("PASS: geometry, signs, disk bounds, translation, scaling and inclusion")

if __name__ == "__main__":
    main()
