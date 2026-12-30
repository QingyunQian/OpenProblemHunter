"""SPDX-License-Identifier: Apache-2.0
Spectral checks for elastic modulation of high barriers.
"""
from itertools import product
from math import comb, exp, sqrt, atan
import numpy as np

gap = 16.
Aweak = .25
Astrong = 15.
cut = .1
# Integral-test bound for the infinite cubic-shell sum.
sum_bound = 24*(1+1/3) + 2*(1+1/5)
kbar = exp(-6+Aweak*Aweak*sum_bound/2)
weight = 1-kbar/cut
h = exp(3)
nu = (gap+h-sqrt((gap+h)**2-gap*h))/2
print("All sizes. Weak: mean rate <=",round(kbar,6),"slow weight >=",round(weight,6),
      "low loss integral >=",round(weight*np.pi/4,6))
print("All sizes. Strong: gap >=",round(nu,6),"low loss integral <=",round(atan(cut/nu),6))
for radius in (1,2,5,10,20):
    coeff = []
    for a,b,c in product(range(-radius,radius+1), repeat=3):
        r2 = a*a+b*b+c*c
        if r2:
            coeff.append((3*c*c-r2)/(2*r2**2.5))
    print("radius",radius,"squared coefficient sum %.6f" % sum(w*w for w in coeff))
    assert sum(w*w for w in coeff) < sum_bound

# Cubic shell of radius 1. Zero-weight corner spins factor out.
counts = [2,4,8,4]
coefs = np.array([1.,-.5,1/(2*2**2.5),-2/(2*2**2.5)])
states = list(product(*(range(n+1) for n in counts)))
idx = {s:i for i,s in enumerate(states)}
root = np.array([sqrt(np.prod([comb(n,k)/2**n for n,k in zip(counts,s)])) for s in states])
op = np.zeros((len(states),)*2)
for i,s in enumerate(states):
    for j,(n,k) in enumerate(zip(counts,s)):
        op[i,i] += gap*n/2
        if k<n:
            t = list(s)
            t[j] += 1
            r = idx[tuple(t)]
            op[i,r] = op[r,i] = -gap/2*sqrt((n-k)*(k+1))
assert np.linalg.norm(op@root) < 1e-10
field = (2*np.array(states)-counts)@coefs
print("shell states", len(states))
print("amplitude barrier extra_reset slow_weight integrated_low_loss")
for amplitude in (0.,Aweak,Astrong):
    for barrier in (18.,21.,24.):
        rate = np.exp(12-np.maximum(barrier-amplitude*field,0))
        vals,U = np.linalg.eigh(op+np.diag(rate))
        w = (root@U)**2
        assert min(vals)>0 and abs(sum(w)-1)<1e-10
        for reset in (0.,4.):
            slow = w[vals+reset<=cut].sum()
            area = w@np.arctan(cut/(vals+reset))
            print("%.2f %.0f %.0f %.6f %.6f" % (amplitude,barrier,reset,slow,area))
            if amplitude==Astrong:
                assert min(vals)>=nu-1e-7
            if amplitude<=Aweak and reset==0:
                assert slow>=weight-1e-7
            if reset>0:
                assert area <= atan(cut/reset)+1e-10
print("All spectral checks passed.")
# Slow sources at the same A, B. The generator is linear in lambda.
rate = np.exp(12-np.maximum(21.-Astrong*field,0))
for lam in (16.,1.,.1,.01,0.):
    K = op*(lam/gap)+np.diag(rate)
    vals,U = np.linalg.eigh(K)
    weight = (root@U)**2
    assert abs(sum(weight)-1)<1.e-10
    low = weight[vals<=cut].sum()
    print('lambda, no-reset slow fraction, nearest threshold distance',lam,low,min(abs(vals-cut)))
    if lam<=.1:
        assert low>.5
