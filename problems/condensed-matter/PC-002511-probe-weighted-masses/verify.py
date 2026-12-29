"""Single-mass fits to a common neutral two-sheet LK free energy.
SPDX-License-Identifier: Apache-2.0
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

a = 14.694  # tesla / kelvin
def R(x):
    return x / np.sinh(x)

def K(x):
    """minus the second derivative of R"""
    return (2 / np.tanh(x) - x - 2*x/np.sinh(x)**2) / np.sinh(x)

def heavy(B, plateau=4.95):
    t = np.clip((B-12)/12, 0, 1)
    return 6.1 + (plateau-6.1)*t**2*(3-2*t)

def fit(f, y, lo, hi):
    # Eliminate one positive scale. Grid, then refine each local minimum.
    def err(m):
        w = f(m)
        return np.linalg.norm(y - w*max(0., (w@y)/(w@w)))/np.linalg.norm(y)
    g = np.linspace(lo, hi, 601)
    v = np.array([err(m) for m in g])
    choices = [(v[0], lo), (v[-1], hi)]
    for j in np.where((v[1:-1] <= v[:-2]) & (v[1:-1] < v[2:]))[0]+1:
        z = minimize_scalar(err, bounds=(g[j-1],g[j+1]), method='bounded',
                            options={'xatol':1e-11})
        choices.append((z.fun,z.x))
    e,m = min(choices)
    return m,e

x0 = brentq(K,1,2)
print(f'LK node x={x0:.7f}, single mass for exactly 26 T at 0.58 K={26*x0/(a*.58):.5f}')
print('low-field fits (mass, relative L2 error), node B, apparent node mass')
for light, weight, h in [(.2,1,4.95),(.2,.8,4.95),(.2,1.2,4.95),
                         (.2,1,5.11),(.11,1,4.95),(.9,4.5,4.95)]:
    B = np.linspace(10,12,501)
    f = lambda m: m*K(a*m*.518/B)
    y = f(light)+weight*f(heavy(B,h))
    fit1 = fit(f,y,.05,14)
    osc = B**.5*np.exp(-10.9/B)*np.cos(2*np.pi*325/B-np.pi/4)
    fit2 = fit(lambda m: f(m)*osc, y*osc,.05,14)
    F = lambda b,m: m*K(a*m*.58/b)
    b0 = brentq(lambda b: F(b,light)+weight*F(b,heavy(b,h)),22.,31.)
    print(f'L={light:.2f} H={h:.2f} w={weight:.1f}  '
          f'{fit1[0]:.5f} {fit1[1]:.6f}  {fit2[0]:.5f} {fit2[1]:.6f}   '
          f'{b0:.4f} {b0*x0/(a*.58):.5f}')
    if (light,weight,h)==(.2,1,4.95):
        assert abs(fit1[0]-6.6)<.03 and abs(fit2[0]-6.6)<.04
        assert abs(b0*x0/(a*.58)-4.7)<.06 and fit2[1]<.004

print('torque fits, T=1 to 10 K, and fractional excess at 0.05 K over fit')
for light,weight in [(.2,1),(.11,1),(.9,4.5)]:
    for b in [11., 25., 30.]:
        T = np.linspace(1.,10.,91)
        g = lambda t,m: R(a*m*t/b)/m
        y = g(T,light)+weight*g(T,heavy(b))
        m,e = fit(lambda q:g(T,q),y,.01,4.)
        z = g(T,m)
        excess = (g(.05,light)+weight*g(.05,heavy(b)))/(g(.05,m)*(z@y)/(z@z))-1
        print(f'L={light:.2f} w={weight:.1f} B={b:.0f}  {m:.5f} {e:.6f} {excess:.6f}')
        assert .1<=m<=1.
        if light==.2:
            assert e<.006
        # Finite differences of the free-energy harmonic.
        t,dt=.58,1e-4
        G=lambda s:g(s,light)+weight*g(s,heavy(b))
        d2=-(G(t+dt)-2*G(t)+G(t-dt))/dt**2
        exact=(a/b)**2*(light*K(a*light*t/b)+weight*heavy(b)*K(a*heavy(b)*t/b))
        assert abs(d2-exact)<4.e-6
print('checks passed')
