# SPDX-License-Identifier: Apache-2.0
"""Prescribed incident Maxwell modes in a dilute thin circular oscillator ring.
c=omega=R=1. Report the coefficient per oscillator in c^2 times momentum.
"""
import numpy as np
from scipy.special import jv

theta=np.arange(128)*2*np.pi/128
time=theta[:,None]
modes=np.array([-1,0,1])
nu=2.31
alpha=.47
A=jv(0,1.)
B=.76*jv(1,1.)
field=np.array([B/2,A,B/2])
slope=alpha**2*A*B/(2*(nu**2-1)**2)
print("predicted linear coefficient %.10f"%slope)
def solve(Omega):
    d=1-Omega*modes
    # z-component of comoving force, amplitudes in laboratory angle
    force=alpha*d*field
    osc=force/(nu**2-d*d)
    def wave(values):
        return sum(c*np.exp(1j*(m*theta-time)) for m,c in zip(modes,values)).real
    X=wave(osc)
    Xt=wave(-1j*osc)
    DX=wave(-1j*d*osc)
    DY=wave(-d*d*osc)
    Yt=wave(-d*osc)
    # d_t (Xt DX - (DX^2 - nu^2 X^2)/2) + Omega d_theta(Xt DX)
    et=wave(-osc)*DX+Xt*Yt-DX*Yt+nu**2*X*Xt
    jt=wave(modes*osc)*DX+Xt*wave(modes*d*osc)
    assert abs(DY+nu**2*X-wave(force)).max()<1.e-12
    assert abs(et+Omega*jt-Xt*wave(force)).max()<1.e-12
    assert np.max(abs(np.mean(Xt*wave(force),axis=0)-Omega*jt.mean(axis=0)))<1.e-12
    dot=Xt*DX
    assert abs((dot*np.sin(theta)).mean())<1.e-12
    return (dot*np.cos(theta)).mean()
for Om in (.08,.04,.02,.01,.005,.0025):
    g=solve(Om)
    assert abs(g-solve(-Om))<1.e-12
    print("Omega=%g   integrated / Omega=%.10f"%(Om,g))
assert abs(g/slope-1.)<.00005
print("pointwise oscillator and integrated balance checks passed")
