"""PC-4435: check sphere, distance exponent and lattice factors at d=8, s=4.
Qingyun Qian with OpenAI Codex. SPDX-License-Identifier: Apache-2.0
Uses SymPy. Does not establish an asymptotic energy theorem.
"""
from sympy import Rational as Q, pi, gamma, sqrt, zeta, simplify
d,s=8,4
A=simplify(2*pi**Q(d+1,2)/gamma(Q(d+1,2)))
V=simplify(2**(d-1-s)*gamma(Q(d+1,2))*gamma(Q(d-s,2))/(sqrt(pi)*gamma(d-Q(s,2))))
u=Q(s,2)
Z=240*2**(-u)*zeta(u)*zeta(u-3)
correction=simplify(A**(-Q(s,d))*Z)
assert V==Q(7,16) and Z==-5*pi**2/6 and correction==-5*sqrt(210)/48
print("area",A,"background",V,"Z_E8(4)",Z,"N^(3/2) coefficient",correction)
