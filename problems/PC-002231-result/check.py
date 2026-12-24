def check(value):
    if not value:
        raise ArithmeticError("test failed")

from math import pi, tan, sqrt, sin, cos
from cmath import exp


def mode(j):
    lo = j * pi
    hi = lo + pi / 2
    for _ in range(65):
        k = (lo + hi) / 2
        if k * tan(k) < 1:
            lo = k
        else:
            hi = k
    c = 1 / sqrt(1 + sin(2 * k) / (2 * k))
    return [sqrt(2) * c * k * sin(k) / (k * k - (pi * m) ** 2) for m in range(201)]


a, b = mode(0), mode(1)
for p in [0, 0.1, 0.5, 0.9, 1]:
    for theta in [0, 0.3, 1.2, pi]:
        z = complex(cos(theta), sin(theta)) * sqrt(1 - p)
        exact = [abs(sqrt(p) * x + z * y) ** 2 for x, y in zip(a, b)]
        D = [p * x * x + (1 - p) * y * y for x, y in zip(a, b)]
        pred = [d + (exact[0] - D[0]) * x * y / (a[0] * b[0]) for x, y, d in zip(a, b, D)]
        check(max(abs(x - y) for x, y in zip(exact, pred)) < 1e-14)
        check(abs(1 - exact[0] - 2 * sum(exact[1:])) < 16 / (3 * 200 ** 3))

# Direct Fock-space verification of I(x) = (1/8)[sum_m w_m exp(-2i*pi*m*x) + (1 - w_0)]
# on a finite cross-arm ensemble (m = 0..M_fock) comparing exact symmetric pair vs incoherent mixture.
w_pos = [0.25, 0.18, 0.12, 0.05, 0.025]  # w_0 = 0.25, w_m (m=1..4); total w_0 + 2*sum(w_pos[1:]) = 1.0
check(abs(w_pos[0] + 2 * sum(w_pos[1:]) - 1.0) < 1e-15)
for x in [0.0, 0.17, 0.35, 0.5, 0.83]:
    # Direct matrix elements of a^dag(x) b^dag(0) b(x) a(0) on ring length L=2:
    # b(x)a(0)|m_a,-m_b> = (1/2) exp(-i*pi*m*x)|vac>,  b(0)a(x)|m_a,-m_b> = (1/2) exp(+i*pi*m*x)|vac>
    # On |0_a,0_b> (full weight w_0/2): <b(0)a(x)|b(x)a(0)> = 1/4 -> contrib w_0/8
    I_fock_sym = (w_pos[0] / 2) * 0.25
    I_fock_inc = (w_pos[0] / 2) * 0.25
    for m in range(1, len(w_pos)):
        wm = w_pos[m]
        # Symmetric state |psi_m^+> = (|m,-m> + |-m,m>)/sqrt(2), full weight wm
        ket_ba = (exp(-1j * pi * m * x) + exp(1j * pi * m * x)) / (2 * sqrt(2))
        bra_ba = (exp(1j * pi * m * x) + exp(-1j * pi * m * x)) / (2 * sqrt(2))
        I_fock_sym += wm * (bra_ba.conjugate() * ket_ba)
        # Incoherent mixture: wm/2 on |m,-m> and wm/2 on |-m,m>
        diag_p = (0.5 * exp(1j * pi * m * x)).conjugate() * (0.5 * exp(-1j * pi * m * x))
        diag_m = (0.5 * exp(-1j * pi * m * x)).conjugate() * (0.5 * exp(1j * pi * m * x))
        I_fock_inc += (wm / 2) * (diag_p + diag_m)
    harm = w_pos[0] + sum(w_pos[m] * (exp(-2j * pi * m * x) + exp(2j * pi * m * x)) for m in range(1, len(w_pos)))
    I_formula = (harm + (1.0 - w_pos[0])) / 8.0
    I_inc_formula = harm / 8.0
    check(abs(I_fock_sym - I_formula) < 1e-14)
    check(abs(I_fock_inc - I_inc_formula) < 1e-14)
    check(abs((I_fock_sym - I_fock_inc) - (1.0 - w_pos[0]) / 8.0) < 1e-14)

print("20 amplitude/tail checks and exact Fock-space I(x) symmetric vs incoherent checks passed")
