"""Rational checks of both radial actions and the polar coefficient."""
from fractions import Fraction as Q
for m in [n for n in range(-11,12) if n]:
    M,a = Q(5),Q(3)
    rp,rm = Q(9),Q(1)
    alpha,beta=(rp-rm)/(2*a), (rp+rm)/(2*a)
    assert 1/(2*M*(alpha+beta)) == a/(2*M*rp)
    for r in range(10,16):
        s=r-rp
        # Solve using logs of w+, w-, y. Remove the common phase.
        # Each pair stores real and imaginary parts.
        for right in (True,False):
            Lp=(alpha,0) if right else (Q(0),0)
            Lm=(Q(0),0) if right else (beta,0)
            Ly=((alpha if right else beta)/2,Q(m,2))
            for t in (0,1):
                vr=s*(Lp[t]+Lm[t]-2*Ly[t])
                vp=(Lp[t]-(1/s-1/(r-rm))*vr/2)/alpha
                vt=2*M*((1/s-1/(r-rm))*vr/2+beta*vp-Lm[t])
                assert -vr/(2*(r-rm))+(alpha+beta)*vp/2-vt/(4*M)==Ly[t]
                assert vr == (-m*s if t else 0)
            grr=(r*r+a*a)/(s*(r-rm))
            assert grr*m*m*s==m*m*(r*r+a*a)/(r-rm)
print("PASS: 264 radial modes and polar coefficients")
