# SPDX-License-Identifier: Apache-2.0
from itertools import product
from collections import Counter
import numpy as np
from numpy.polynomial import Polynomial

def transitions(mode,e,h0,h1,h2,T=300):
    t=.08617333262*T
    z=Polynomial([0,1])
    a,b,c=np.exp((np.array([h0,h1,h2])-e)/t)
    hard=(1+c*z)**2
    if mode=='exclusive':
        hard*=1+(a+3*b)*z
    else:
        hard*=1+a*z
        if mode=='independent':hard*=(1+b*z)**3
    g=hard-np.exp(40/t)*(1+z)**3
    roots=sorted(w.real for w in g.roots() if abs(w.imag)<1.e-8 and w.real>0)
    signs=np.sign(g.coef)
    changes=np.count_nonzero(signs[:-1]!=signs[1:])
    # Resolve possible missing positive roots using stationary points as well.
    if len(roots)!=changes:
        from scipy.optimize import brentq
        v=[0.]+sorted(w.real for w in g.deriv().roots() if abs(w.imag)<1.e-8 and w.real>0)
        v.append(2+max(abs(g.coef[:-1]/g.coef[-1])))
        r=[brentq(g,l,u) for l,u in zip(v,v[1:]) if g(l)*g(u)<0]
        assert np.allclose(r,roots)
    for w in roots:
        assert g(w*.999999)*g(w*1.000001)<0
    return np.round(t*np.log(roots)-e,4)
nominal=np.array([256,390,322,189])
errors=np.array([32,32,32,57])
for mode in ['omitted','exclusive','independent']:
    for T in [200,300,400,500]:
        print(mode,T,transitions(mode,*nominal,T))
    for j in range(4):
        for s in [-1,1]:
            u=nominal.copy()
            u[j]+=errors[j]*s
            print(mode,u,transitions(mode,*u))
    print('corner counts',Counter(len(transitions(mode,*(nominal+errors*s))) for s in product([-1,1],repeat=4)))
