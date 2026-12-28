#!/usr/bin/env python3
"""PC-005322. Cut (c) on the algebraic cut locus, before integration or LSZ.

The left current is the bare continuation of the scalar three-point
double copy. The off-shell projected product is a reference diagnostic.
"""
import sympy as sp


def verify_cut_c():
    M, d, t, a, b = sp.symbols("M Delta t a b")
    s, u = M + d, -t - d
    # Gram matrix of p1,p2,ell,n, with ell.n=1 and n^2=0.
    G = sp.Matrix([[0, s/2, t/2, a],
                   [s/2, 0, u/2, b],
                   [t/2, u/2, 0, 1],
                   [a, b, 1, 0]])

    def dot(v, w):
        return sp.expand((v.T*G*w)[0])

    p1, p2, ell, n = [sp.eye(4).col(i) for i in range(4)]
    q = -p1-p2
    r, e1, e2 = 2*q-ell, 2*p1+ell, 2*p2+ell
    assert dot(ell-q, ell-q) == M
    assert [dot(ell, v) for v in (r, e1, e2)] == [d, t, u]
    assert r + e1 + e2 == ell  # Ward contraction of the right tensor
    chi = dot(r, n)
    projected = sp.eye(4) - (ell*n.T + n*ell.T)*G
    assert projected*ell == projected*n == sp.zeros(4, 1)
    assert (projected**2-projected).applyfunc(sp.expand) == sp.zeros(4)

    currents = (e1, e2, r)
    denom = (t, u, d)
    # A separate transverse vector sum in each factor of the double copy.
    phys = tuple(dot(r, projected*v) for v in currents)
    # Evaluate the canonical CK polynomials from the graph numerators.
    def N3(x, y):
        return dot(ell, ell)/2 + 3*dot(ell, x)+dot(ell, y)+4*dot(x, y)

    ck = (N3(p1, p2), N3(p2, p1), dot(ell-2*q, ell-2*q))

    def finite(expr):
        return sp.cancel(expr - 16*M**2/d).subs(d, 0).cancel()

    for label, values, target in [
            ("projected", phys, 24*M-8*M*chi),
            ("canonical", ck, 24*M)]:
        num = [sp.expand(v**2) for v in values]
        assert sp.expand(num[2].subs(d, 0) - 16*M**2) == 0
        # Extract the two scalar residues separately before d -> 0.
        for expr, location in zip(num[:2], (0, -d)):
            assert sp.expand(expr.subs(t, location).subs(d, 0) - 4*M**2) == 0
        cut = sum(x/y for x, y in zip(num, denom))
        assert sp.expand(finite(cut)-target) == 0
        print(label, "Delta residue 16 M^2, routed t and u residues 4 M^2")
    tri = sum(x**2/y for x, y in zip(phys[:2], denom[:2]))
    assert sp.cancel(tri.subs(d, 0)-8*M*(1+chi)) == 0
    assert sp.expand(finite(phys[2]**2/d)-16*M*(1-chi)) == 0
    print("M=m^2. Finite parts: projected 24 M - 8 M chi, canonical 24 M.")
    print("Residues agree. The bare off-shell finite diagnostic depends on n.")


if __name__ == "__main__":
    verify_cut_c()
