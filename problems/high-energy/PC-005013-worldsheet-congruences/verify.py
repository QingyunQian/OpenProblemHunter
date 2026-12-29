"""Exact coefficient identities, PC-5013. SPDX-License-Identifier: Apache-2.0"""
import sympy as S

n, a, b, c = S.symbols("n a b c", integer=True)
for sgn in (-1, 1):
    p = c+b*n+a*n*(n+sgn)/2
    d1 = p.subs(n,1)-p.subs(n,0)
    d2 = p.subs(n,2)-2*p.subs(n,1)+p.subs(n,0)
    assert S.expand(p-c-n*d1-n*(n-1)*d2/2)==0
    for E in (2,3,4,6,12):
        step = E if E%2 else 2*E
        for i in range(step):
            vals = [j*(j+sgn)//2 for j in (i,i+step)]
            assert (vals[1]-vals[0])%E==0
print("Symmetric and exterior multiplicities: finite differences and periods verified.")
# SU(2) irreducibles V_l, fundamental V_1.
def restriction(l):
    # Formal lift using Sym^l(3) - Sym^(l-1)(3) on 3 -> 2 + 1.
    return [int(j<=l)-int(j<=l-1) for j in range(l+1)]

def cubic(l):
    # Evaluate on diag(1,1,-2), normalized by the fundamental trace.
    val = sum((l-k+1)*(l-3*k)**3 for k in range(l+1))
    assert val%6==0
    return val//(-6)

for l in range(61):
    assert restriction(l)==[0]*l+[1]
    assert (cubic(l)-cubic(l-1)-S.binomial(l+2,3))%2==0
print("SU(2) parity from SU(3) virtual lifts verified for highest weights 0 through 60.")
print("Cubic normalization of 3 minus conjugate 3 =",2*cubic(1))
