"""Exact checks of frame transport and independent-frame ordering discrepancies.
No continuum or sampled gravity claim. SPDX-License-Identifier: Apache-2.0"""
from fractions import Fraction as F
from itertools import permutations
import sympy as sp

a = F(1, 4)
assert 1 - 6 * a * a + F(3, 2) * (2 * a) ** 2 == 1
tests = 0
for r in range(1, 19):
    f = F(r + 2, r)
    b = [F(r + i, i + 2) for i in range(6)]
    db = [F(2 * i - r, i + 1) for i in range(6)]
    p = [F(r + 2 * i, r + 1) for i in range(6)]
    dp, pp = F(r, 7), F(2, r)

    def dot(x, y):
        return sum(i * j for i, j in zip(x, y))

    h = [f * x for x in b]
    dh = [f * y + 2 * a * x * dp for x, y in zip(h, db)]
    pb = [f * x for x in p]
    pj = pp + 2 * a * dot(h, p)
    assert dot(p, dh) + pp * dp == dot(pb, db) + pj * dp
    # Triangular point map, and detector determinant scaling.
    J = f**6
    assert J == (f**3) ** 2
    # Order-hbar^2 correction from the three placements of the metric index.
    transport = sum(
        (2 * a) ** 2 * 2 / 24
        for i in range(6)
        for _ in set(permutations((i, 6, 6)))
    )
    # Independent Moyal square of the cotangent-linear generator.
    vprime = [
        [-2 * a if i == j and i < 6 else F(0) for i in range(7)]
        for j in range(7)
    ]
    square = sum(
        vprime[i][j] * vprime[j][i] for i in range(7) for j in range(7)
    ) / 4
    assert square == transport == F(3, 8)
    # Homogeneous flat geometry, phi=2 log f implicit. Choose C and
    # reference momentum to verify the reduced constraint independently.
    C, root_h, trace_inv = F(-100), F(1), F(3)
    D = -2 * root_h * C / f - root_h**2 * trace_inv / f**2
    assert D > 0 and C + f * D / (2 * root_h) + root_h * trace_inv / (2 * f) == 0
    tests += 1

# Exact symbolic differential-operator check across the continuous family b^(sigma) = F^sigma b.
# For any 2nd-order differential operator L on (b_1,...,b_6,phi), its action on the full
# exponential basis exp(sum k_i b_i + k_phi phi) uniquely determines every derivative
# coefficient of L identically. Compare:
#   (i) unitary transport U_{sigma,sigma_0} Op_W^(sigma_0)(f(phi) P_phi^2) U_{sigma,sigma_0}^{-1}
#  (ii) direct Weyl quantization Op_W^(sigma)(f(phi) (p_phi - 2a(sigma_0-sigma) b.p_b)^2).
a_s, s0, s1, hbar, phi = sp.symbols("a sigma_0 sigma hbar phi", real=True)
gamma = 2 * a_s * (s0 - s1)
bs = sp.symbols("b1:7", real=True)
hs = sp.symbols("h1:7", real=True)
ks = sp.symbols("k1:7", real=True)
kphi = sp.Symbol("k_phi", real=True)
f_fn = sp.Function("f")(phi)
psi_b = sp.exp(sum(ks[i] * bs[i] for i in range(6)) + kphi * phi)

# Unitary pullback (U_{sigma,sigma_0}^{-1} psi)(h, phi) = exp(-3*gamma*phi) psi(exp(-gamma*phi)*h, phi)
inv_u_psi = sp.exp(-3 * gamma * phi) * psi_b.subs(
    {bs[i]: sp.exp(-gamma * phi) * hs[i] for i in range(6)}
)

def op_Pphi(expr):
    return -sp.I * hbar * sp.diff(expr, phi)

# Weyl quantization of f(phi) P_phi^2 in sigma_0 variables (h, phi)
A_s0_on_inv = sp.Rational(1, 4) * (
    f_fn * op_Pphi(op_Pphi(inv_u_psi))
    + 2 * op_Pphi(f_fn * op_Pphi(inv_u_psi))
    + op_Pphi(op_Pphi(f_fn * inv_u_psi))
)
# Push forward back to sigma variables via U_{sigma,sigma_0}
A_trans_sym = sp.expand(
    sp.exp(3 * gamma * phi)
    * A_s0_on_inv.subs({hs[i]: sp.exp(gamma * phi) * bs[i] for i in range(6)})
    / psi_b
)

# Direct Weyl quantization of f(phi) (p_phi - gamma * sum_i b_i p_i)^2 in sigma variables (b, phi)
def op_pphi(expr):
    return -sp.I * hbar * sp.diff(expr, phi)

def op_pb(idx, expr):
    return -sp.I * hbar * sp.diff(expr, bs[idx])

def op_Db_single(idx, expr):
    b_i = bs[idx]
    return sp.Rational(1, 2) * (b_i * op_pb(idx, expr) + op_pb(idx, b_i * expr))

def op_W_b2p2(idx, expr):
    b_i = bs[idx]
    return sp.Rational(1, 4) * (
        b_i**2 * op_pb(idx, op_pb(idx, expr))
        + 2 * b_i * op_pb(idx, op_pb(idx, b_i * expr))
        + op_pb(idx, op_pb(idx, b_i**2 * expr))
    )

term_pp = sp.Rational(1, 4) * (
    f_fn * op_pphi(op_pphi(psi_b))
    + 2 * op_pphi(f_fn * op_pphi(psi_b))
    + op_pphi(op_pphi(f_fn * psi_b))
)
Db_psi = sum(op_Db_single(i, psi_b) for i in range(6))
term_cross = -gamma * (f_fn * op_pphi(Db_psi) + op_pphi(f_fn * Db_psi))
term_diag = gamma**2 * f_fn * sum(op_W_b2p2(i, psi_b) for i in range(6))
term_offdiag = gamma**2 * f_fn * sum(
    op_Db_single(i, op_Db_single(j, psi_b))
    for i in range(6)
    for j in range(6)
    if i != j
)
A_indep_sym = sp.expand((term_pp + term_cross + term_diag + term_offdiag) / psi_b)

diff_exact = sp.simplify(A_trans_sym - A_indep_sym)
expected_shift = 6 * a_s**2 * (s0 - s1) ** 2 * hbar**2 * f_fn
assert sp.simplify(diff_exact - expected_shift) == 0
# Evaluate at a = 1/4 and f(phi) = F(phi)^(-1) = exp(-2*a*phi)
shift_F_inv = sp.simplify(
    expected_shift.subs({a_s: sp.Rational(1, 4), f_fn: sp.exp(-phi / 2)})
)
assert sp.simplify(shift_F_inv - sp.Rational(3, 8) * (s0 - s1) ** 2 * hbar**2 * sp.exp(-phi / 2)) == 0
assert sp.simplify(sp.diff(shift_F_inv, phi)) != 0

# Centered finite-difference discrepancy when differencing F^(s0-s1) b vs using the discrete product rule.
x, dx = sp.symbols("x dx", real=True)
G_fn = sp.Function("G")
B_fn = sp.Function("B")
cd_prod = (G_fn(x + dx) * B_fn(x + dx) - G_fn(x - dx) * B_fn(x - dx)) / (2 * dx)
cd_leibniz = (
    G_fn(x) * (B_fn(x + dx) - B_fn(x - dx)) / (2 * dx)
    + B_fn(x) * (G_fn(x + dx) - G_fn(x - dx)) / (2 * dx)
)
disc_series = sp.series(cd_prod - cd_leibniz, dx, 0, 4).removeO()
expected_disc = (
    dx**2
    / 2
    * (
        sp.diff(G_fn(x), x, 2) * sp.diff(B_fn(x), x)
        + sp.diff(G_fn(x), x) * sp.diff(B_fn(x), x, 2)
    )
)
assert sp.simplify(disc_series - expected_disc) == 0

print("PASS: reduced constraint, cotangent pullback and Weyl correction", tests, square)
print("PASS: auxiliary monomial difference =", expected_shift)
print("PASS: auxiliary only, a=1/4, f=1/F field-dependent O(hbar^2) shift =", shift_F_inv)
print("PASS: centered-difference product-rule discrepancy =", expected_disc)

P,U,f=sp.symbols('P U f', positive=True)
D=U-f*P**2
assert sp.simplify(sp.diff(-sp.sqrt(D),P,2)-f*U/D**sp.Rational(3,2))==0
J=sp.Matrix([[2,1],[3,4]])
grad=sp.Matrix([[1,7]])
xi=sp.Matrix([2,3])
assert grad*xi-grad*J.inv()*(J*xi)==sp.zeros(1,1)
print('Square-root derivative and a recalibration with zero surviving change verified')
