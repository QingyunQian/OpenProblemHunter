# SPDX-License-Identifier: Apache-2.0
"""PC-2606. Evaluate the composite laws and the independent two-cost construction."""
import numpy as np
from scipy.optimize import minimize_scalar

# Ozawa et al. 1905.08179v2, Table I. No input from the reported AG fits.
parameters = {
    "HS3D":  (3.208, -37.33, .0251, .063, 22.72),
    "SSV3D": (1.495,  -1.92, .0386, .266,  3.15),
    "SSP3D": (2.082,  -1.74, .2902, .961, 16.77),
}
log10 = np.log(10.0)


def make(p, lo=3, hi=12, n=501):
    A, B, K, T0, C = p
    y = np.linspace(lo, hi, n)
    x = 1 + np.sqrt(y*log10/C)
    t = T0/x
    s = (A*(t-K) + B*(t-K)**2)/t
    assert np.all(s > 0) and np.all(np.diff(s) < 0)
    return x, s, y


def curvature(p):
    A, B, K, T0, C = p
    x, s, y = make(p)
    u = (B*T0/x**2 - (B*K*K-A*K)/T0)/s
    v = u**2 - 2*B*T0/(x**3*s)
    r = 1/(x-1)
    z = 2*u + x*v - r*x*u
    root = 2*r/(z + np.sqrt(z*z + 4*r*x*u*u))
    # Independent difference check, holding alpha fixed during differentiation.
    def X(h):
        T = T0/(x+h)
        return (x+h)/(((A+B*(T-K))*(T-K)/T)**root)
    h = 1.e-4
    diff = 2*(X(h)+X(-h)-2*X(0))/(h*(X(h)-X(-h)))
    np.testing.assert_allclose(diff, r, rtol=2.e-6)
    return root[::250]


def fit(x, s, y):
    z = y-y.mean()

    def res(alpha):
        X = x/s**alpha
        X -= X.mean()
        return np.linalg.norm(z - X*((X @ z)/(X @ X)))/len(x)**.5

    grid = np.linspace(0, 2.5, 251)
    j = np.argmin([res(a) for a in grid])
    assert 0 < j < len(grid)-1
    m = minimize_scalar(res, bounds=(grid[j-1], grid[j+1]),
                        method="bounded", options={"xatol":1e-10})
    assert m.success
    return m.x, m.fun, res(1.)


def gate(p):
    x, s, y = make(p)
    D = np.column_stack((x, x/s, np.ones_like(x)))
    a, d, b = np.linalg.lstsq(D, y, rcond=None)[0]
    assert min(a, d) > 0
    curve = D @ np.array([a, d, b])
    projected = fit(x, s, curve)[0]
    keep = y <= 10.
    pred = D @ np.linalg.lstsq(D[keep], y[keep], rcond=None)[0]
    cold_err = np.max(abs((pred-y)[~keep]))
    return (a, d, b, np.max(abs(curve-y)), cold_err, projected)


def fmt(arr):
    return " ".join("%.6f" % v for v in arr)


vals = []
for name, p in parameters.items():
    print(name)
    loc = curvature(p)
    print("  curvature at 3,7.5,12", fmt(loc))
    alpha, rms, standard = fit(*make(p))
    print("  fit, RMS, RMS(alpha=1)", fmt([alpha, rms, standard]))
    ad = fit(*make(p, n=4001))[0]
    print("  fit on 4001 points", fmt([ad]))
    assert abs(alpha-ad) < .001
    print("  fit 3-5, 8-12", fmt([fit(*make(p, lo, hi))[0]
                                    for lo, hi in ((3, 5), (8, 12))]))
    cost = gate(p)
    print("  a, d, b, max error, withheld max error, implied alpha", fmt(cost))
    vals.append([loc[1], alpha, cost[-1]])
means = np.mean(vals, axis=0)
print("mean alpha (curvature, fit, two costs)", fmt(means))
print("mean inferred psi if theta=1.5", fmt(1.5*means))

from scipy.optimize import nnls
for name,p in parameters.items():
    x,s,y=make(p)
    a,d,b,*_=gate(p)
    X=np.c_[x,x/s]
    k=np.sqrt(d*x*log10)
    print(name,'relative attempt time, kappa thresholds',10**b,min(k),max(k))
    for kappa in (k.min()/2,2*k.max()):
        assert np.allclose((d/kappa)*(kappa*x/s),d*x/s)
        assert np.all((k/kappa)**2>1) or np.all((k/kappa)**2<1)
    for floor in (-10.,-6.,-3.,0.):
        B=np.c_[X,np.ones_like(x)]
        coef,loss=nnls(B,y-floor)
        print('floor on intercept, optimum, rms',floor,floor+coef[-1],loss/np.sqrt(len(x)))
