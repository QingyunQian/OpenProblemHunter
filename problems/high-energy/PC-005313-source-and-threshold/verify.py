"""Exact finite-dimensional checks. SPDX-License-Identifier: Apache-2.0"""
from sympy import I, Matrix, symbols, simplify, diag, eye

m, z, t = symbols("m z t", nonzero=True)
pair = Matrix([[m*z, I*t], [I*t, m/z]])
assert simplify(pair.det()-(m*m+t*t)) == 0
for p in range(5):
    for n in range(5):
        D = diag(pair, pair.subs(t,2*t), *([m*z]*p), *([m/z]*n))
        assert simplify(D.det()/D.subs(z,1).det()-z**(p-n)) == 0
print("Paired-mode and 25 signed-index determinant checks passed.")
# A nonzero weak rephasing invariant with an independent determinant phase.
from sympy import sqrt
omega = (-1 + I*sqrt(3))/2
V = Matrix([[omega**(i*j) for j in range(3)] for i in range(3)])/sqrt(3)
assert (V.H*V-eye(3)).applyfunc(simplify)==Matrix.zeros(3)
J = (V[0,0]*V[1,1]*V[0,1].conjugate()*V[1,0].conjugate()).expand().as_real_imag()[1]
assert J==sqrt(3)/18
Y = V*diag(1,2,3)
Yp = Y*diag(z,1,1)
assert simplify(Yp.det()/Y.det()-z)==0
assert (Yp*Yp.H.subs(z.conjugate(),1/z)-Y*Y.H).applyfunc(simplify)==Matrix.zeros(3)
print("Weak invariant J =", J, "with left mass squares unchanged.")
# Three nonempty sectors. Fourier coefficient ratio removes normalization.
a,b,c = symbols("a b c", nonzero=True)
P = a/z+b+c*z
assert simplify((c*z/P)/(b/P)*b/c-z)==0
print("Normalized sector ratio recovers the unit phase.")
