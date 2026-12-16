"""Exact conversion of an eight-node interpolation stencil to Bernstein form."""
from fractions import Fraction as F
from math import factorial as fact, comb, lcm

FREQ, LONG, SHORT = 48, 64, 8
SCALE = 10**9
TARGET = F(5484789,10**6)
N = 220


def stencil():
    """A[k][j+3] / D is Bernstein coefficient k of cardinal polynomial j."""
    rows = [[F(0) for _ in range(8)] for _ in range(8)]
    for j in range(-3,5):
        co=[F(1)]
        for t in range(-3,5):
            if t==j:continue
            co=[(a-t*b)/(j-t) for a,b in zip([F(0)]+co,co+[F(0)])]
        for k in range(8):
            rows[k][j+3]=sum(co[t]*comb(k,t)/comb(7,t) for t in range(k+1))
    D=lcm(*(c.denominator for r in rows for c in r))
    A=[[int(c*D) for c in r] for r in rows]
    if not all(sum(r)==D for r in A):
        raise ArithmeticError("the stencil must preserve constants")
    L=max(F(sum(map(abs,r)),D) for r in A)
    return A,D,L


def errors():
    """Upper bounds in power units, including the L-infinity amplifications."""
    _,_,L=stencil()
    factor=F(105**2,2**8*fact(8))
    maxdiff=F(3,2)
    # z^2, z and constant contributions from the Leibniz rule
    eZ=factor*F(10,FREQ)**8*(3600*maxdiff**8+16*60*maxdiff**7+56*maxdiff**6)/9
    eX=factor*400*F(18,LONG)**8
    eY=factor*400*F(2,SHORT)**8
    eRound=L**3*F(2,SCALE)
    eInterp=eZ+L*eX+L**2*eY
    d6=sum(F(fact(6)*140**(6-2*k)*60**k,fact(6-2*k)*fact(k)) for k in range(4))
    eQuad=2*F(fact(3)**4,N**6*7*fact(6)**3)*d6
    return eInterp,eRound,800*eQuad
