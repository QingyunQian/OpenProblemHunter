"""Numerical checks of the first two noise stages in PC-7429."""
from math import log, log10, exp, expm1
import numpy as np

v = w = gamma = 1.0
N = V = v+w
A = 1/v + 1/(2*w)
c = (1 - (A*A/(A*A+gamma**2))**2)/8
a2 = 1/4
t = 1/20
r = log(2)
P0 = N*expm1(r)
lhs = log(1+a2/v) - t*log(t) - (1-t)*log(1-t) + t*log(1+2*P0/(t*v))
assert lhs < r
B = min(2*P0, P0+exp(r)*V*expm1(c*t*(1-exp(-a2/V))))
assert B > P0
print(f"condition lhs={lhs:.8f} r={r:.8f}; P0={P0:.8f} B={B:.8f}")
print(f"upper bound decreases by {10*log10(B/P0):.8f} dB")

def overlap(b, twist):
    # Ratio of collision integral after Kerr to the untwisted Gaussian's.
    x, weight = np.polynomial.hermite.hermgauss(42)
    z = b+np.sqrt(v)*(x[:, None]+1j*x[None, :]).ravel()
    mass = np.outer(weight, weight).ravel()/np.pi
    f = z*np.exp(1j*twist*abs(z)**2)
    ans = 0.
    for j in range(0,len(f),60):
        sl = slice(j,j+60)
        kernel = np.exp(-abs(f[sl,None]-f[None,:])**2/(2*w))
        ans += mass[sl] @ kernel @ mass
    return ans*V/w

for b in [0, .5, 1., 2.]:
    assert abs(overlap(b,0.)-1) < 1e-9
    ratio = overlap(b,gamma)
    bound = 1-4*c*(1-exp(-b*b/V))
    assert ratio <= bound + .002
    print(f"b={b:.2f} overlap={ratio:.6f} upper={bound:.6f}")
