# SPDX-License-Identifier: Apache-2.0
"""Exact Laurent checks and a finite-level sweep of the crossing residues."""
import sympy as s
import mpmath as m

x, y, z, p = s.symbols("x y z p", nonzero=True)  # exp(i angle)
def si(x):
    return (x-1/x)/(2*s.I)
def co(x):
    return (x+1/x)/2
def zero(v):
    assert s.cancel(v) == 0
rs, ra = -si(z/x), si(z*x)
zero((si(y*x)*rs + si(y/x)*ra)/si(x*x) - si(y/z))
zero((rs-ra)/(2*co(x)) - si(1/z))
C = 2*s.I*p*si(x)*(x**2+1)/(2*(x**2-1))
zero(C-p*co(x))
zero(C+s.I*p*si(x)-p*x)
zero(C-s.I*p*si(x)-p/x)
print("exact pole and completion identities passed")
m.mp.dps = 48
count = zero_identity = transparent = 0
for N in range(2,11):
    for k in range(1,13):
        K = N+k
        a = m.pi/K
        suF = m.mpf(N*N-1)/(2*N*K)
        suS = m.mpf((N-1)*(N+2))/(N*K)
        suA = m.mpf((N+1)*(N-2))/(N*K)
        for h1 in [0, m.mpf(1)/(2*N*K), m.mpf(1)/(2*N*k)]:
            hF = suF+h1
            r1 = -m.sin(m.pi*(2*hF-suS-4*h1))
            r2 = m.sin(m.pi*(2*hF-suA-4*h1))
            pair = [(2*m.pi*hF,(m.sin((N+1)*a)*r1+m.sin((N-1)*a)*r2)/m.sin(2*a))]
            if k>1:
                pair += [(2*m.pi*hF-N*a,(r1-r2)/(2*m.cos(a)))]
            for phi, pole in pair:
                count += 1
                assert abs(pole-m.sin(phi))<m.mpf("1e-44")
                zero_identity += abs(m.cos(phi)) < m.mpf("1e-44")
                transparent += abs(pole)<m.mpf("1e-44")
                for n in range(-2,4):
                    phase = m.exp(1j*(2*n-1)*phi)
                    above, below = m.exp(2j*n*phi),m.exp(2j*(n-1)*phi)
                    assert abs((above+below)/2-phase*m.cos(phi))<m.mpf("1e-44")
                    assert abs((above-below)/(2j)-phase*pole)<m.mpf("1e-44")
print("channels",count,"zero identity",zero_identity,"trivial monodromy",transparent)
