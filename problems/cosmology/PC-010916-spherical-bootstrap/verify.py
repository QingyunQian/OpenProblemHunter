"""Exact symbolic checks for the Casimir sum rule, elementary bounds, and hand 2-mode identity."""
from sympy import Matrix, Rational as Q, symbols, eye, ones, factor


def test(d, Delta, U):
    n = d + 1
    a = d - Delta
    lam = Delta * a  # external scalar Casimir eigenvalue delta(d - delta)
    r = Delta / (3 * a)  # ratio <x^2 Y>/<x^4> from boost Ward identity (1)
    b_mean = 4 * a * Delta / 3
    # Match with Bonifacio-Hinterbichler arXiv:1910.04767 Eq. (2.48) form:
    # sum_{a >= 0} (4*lam - 3*lam_a) w_a = 0  <=>  mean Casimir = 4*lam/3
    assert b_mean == Q(4, 3) * lam
    g = Q(d * d, 4)
    assert g > b_mean

    # Hand-constructed 2-mode (monopole + dipole) algebraic dual identity:
    # m = <x^4>, z = sum <x^2 y_i^2>, t = sum <y_i^2 y_j^2>
    m, z, t = symbols("m z t")
    ward = 3 * a * z - Delta * m
    objective = m + 2 * z + t
    v = Matrix([-r, 1])
    S = Matrix([[m, z], [z, t]])
    assert factor(
        objective - (1 + r) ** 2 * m - (v.T * S * v)[0] - 2 * (1 + r) / (3 * a) * ward
    ) == 0

    # Independently check a rotation-invariant truncated crossing matrix
    # saturating the 2-mode bound: x^2 = 1, y uniform on a sphere of radius sqrt(r)
    q = r**2 / (n * (n + 2))
    B = Matrix(
        [[1] + [r / n] * n]
        + [[r / n] + [q * (1 + 2 * (i == j)) for j in range(n)] for i in range(n)]
    )
    assert B[1:, 1:] - B[1:, :1] * B[:1, 1:] == 2 * q * (eye(n) - ones(n) / n)
    assert (v.T * S * v)[0].subs({m: 1, z: r, t: r * r}) == 0
    assert 2 * a * Delta - 2 * a * a * r == b_mean
    assert factor(b_mean * m - g * (m - 1) - (g - b_mean) * (g / (g - b_mean) - m)) == 0
    print(
        "d",
        d,
        "weight",
        Delta,
        "K-singlet mean",
        b_mean,
        "tail",
        b_mean / (g + U**2),
    )
    print(
        "no light exchange ceiling",
        g / (g - b_mean),
        "monopole fraction",
        1 / (1 + r) ** 2,
        "light lower bound at kurtosis 3",
        Q(2, 3) - b_mean / g,
    )


test(3, Q(1, 4), 3)
test(2, Q(1, 5), 2)
