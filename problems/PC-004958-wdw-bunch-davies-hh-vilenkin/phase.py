from cmath import exp,tan,pi
for n in (2,3,6,11):
    N=n*(n*n-1)
    def calc(t,A,B):
        y=exp(1j*n*t)*(n+1j/tan(t))
        r=exp(-1j*n*t)*(n-1j/tan(t))/y
        G=A/y**4
        O=(B-1.5*A*(r-(-1)**n)/N)/y**2
        u=N/abs(y)**2
        d=-O.real/u-1.5*G.real/u**2
        if not t.imag:
            assert abs(d+((B+1.5*A*(-1)**n/N)*r).real/N)<1e-13
        return G,O,d
    for t in (-.5,.5,-2.,2.):
        g,o,_=calc(-pi/2+1j*t,1j,2j)
        assert max(abs(x.real)/abs(x) for x in [g,o])<2e-13
    changes=[]
    for j in range(1,50):
        t=-pi*j/100
        changes.append(calc(t,0,1j)[2])
        g,o,d=calc(t,1+1j,-1.5*(1+1j)*(-1)**n/N)
        assert abs(d)<1e-13
    assert max(map(abs,changes))>1e-5
    print('n, sampled variance coefficient range for B=i',n,min(changes),max(changes))

# Direct numerical quadrature verification of the O(kappa) fourth-cumulant formula:
# For weight exp(-u v^2 - kappa Re(O1) v^2 - (kappa/2) Re(G) v^4),
# <v^4>_c = <v^4> - 3 <v^2>^2 = -(3 kappa / (4 u^4)) Re(G) + O(kappa^2).
import numpy as np
from numpy.polynomial.hermite import hermgauss

xh, wh = hermgauss(60)
max_rel_err = 0.0
for n in (2, 3, 6, 11):
    N = n * (n * n - 1)
    t = -pi * 0.31
    y = exp(1j * n * t) * (n + 1j / tan(t))
    u = N / abs(y) ** 2
    v = xh / np.sqrt(u)
    for A_val, O1_val in [(1.0 + 0.7j, 0.0), (1.0 + 0.7j, 2.5), (-0.4 + 1.3j, -1.7)]:
        dG = (A_val / y ** 4).real
        # Scale kappa so BOTH dimensionless perturbations kappa*|O1|/u and kappa*|dG|/u^2 are <= 1e-5
        kappa_test = 1e-5 * min(u / max(abs(O1_val), 1e-12), (u ** 2) / max(abs(dG), 1e-12))
        mod = np.exp(-kappa_test * O1_val * v ** 2 - 0.5 * kappa_test * dG * v ** 4)
        Z = np.sum(wh * mod)
        m2 = np.sum(wh * mod * v ** 2) / Z
        m4 = np.sum(wh * mod * v ** 4) / Z
        cum4_num = m4 - 3.0 * m2 ** 2
        cum4_th = -(3.0 * kappa_test / (4.0 * u ** 4)) * dG
        rel_err = abs(cum4_num - cum4_th) / abs(cum4_th)
        max_rel_err = max(max_rel_err, rel_err)
        assert rel_err < 1e-3, f"4th cumulant mismatch: {cum4_num} vs {cum4_th}"
        # Also verify exact first-order derivative coefficient by Gauss-Hermite moments (machine precision)
        Z0 = np.sum(wh)
        v2 = np.sum(wh * v ** 2) / Z0
        v4 = np.sum(wh * v ** 4) / Z0
        v6 = np.sum(wh * v ** 6) / Z0
        v8 = np.sum(wh * v ** 8) / Z0
        dcum4_dkappa_gh = -0.5 * dG * ((v8 - v4 ** 2) - 6.0 * v2 * (v6 - v2 * v4))
        dcum4_dkappa_th = -(3.0 / (4.0 * u ** 4)) * dG
        assert abs(dcum4_dkappa_gh - dcum4_dkappa_th) / abs(dcum4_dkappa_th) < 1e-13
print(f"4th-cumulant O(kappa) check PASS: max finite-kappa rel err = {max_rel_err:.3e}, exact moment derivative rel err < 1e-13 against -(3*kappa/(4*u^4))*Re(A/y^4)")
