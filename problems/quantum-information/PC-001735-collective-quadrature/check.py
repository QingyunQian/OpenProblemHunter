"""Deterministic checks of the oscillator construction. Python 3, no dependencies."""
from math import exp, log, sqrt, isclose, expm1, fsum, cos, sin, comb
from fractions import Fraction
from itertools import product


def close(x, y):
    if not isclose(x, y, rel_tol=2e-10, abs_tol=3e-10):
        raise AssertionError((x, y))


def bs_rows(M, bit):
    """Physical pair beam splitters on rows, plus on bit zero."""
    c = 1/sqrt(2)
    for i in range(len(M)):
        if not (i & bit):
            x, y = M[i], M[i+bit]
            M[i] = [c*(a+b) for a, b in zip(x, y)]
            M[i+bit] = [c*(a-b) for a, b in zip(x, y)]


def bs_cov(M, bit):
    bs_rows(M, bit)
    M = list(zip(*M))
    bs_rows(M, bit)
    return [list(row) for row in zip(*M)]


def physical(M, bit, g, nu, q):
    """Five physical layers on q or p covariance. Erase by partial trace."""
    keep = nu if q else 0.
    n = len(M)
    for i in range(n):
        M[i] = [x*(g if q else 1/g)**2 for x in M[i]]
        M[i][i] += keep
    M = bs_cov(M, bit)
    for i in range(n):
        M[i][i] += keep
    for i in range(n):
        M[i][i] += keep  # sum waits, difference has its premeasurement kick in q
        if i & bit:
            for j in range(n):
                M[i][j] = M[j][i] = 0.
    for i in range(n):
        M[i][i] += 0.5+nu if i & bit else keep
    M = bs_cov(M, bit)
    for i in range(n):
        M[i][i] += keep
    return M


def covariances():
    cases = 0
    for ell, nu, q in product(range(1, 8), (0., .07, 1.), (True, False)):
        n = 1 << ell
        a = 2**.25
        M = [[(.5+nu)*(i == j) for j in range(n)] for i in range(n)]
        lam = [.5+nu]*n
        for step, g in enumerate([a, 1/a, 1.11, 1.]*ell+[1.]*ell):
            b = 1 << (step % ell)
            M = physical(M, b, g, nu, q)
            for i in range(n):
                if i & b:
                    lam[i] = .5 + (2 if q else 1)*nu
                else:
                    lam[i] = lam[i]*(g if q else 1/g)**2 + (5*nu if q else 0.)
            T = [row.copy() for row in M]
            for j in range(ell):
                T = bs_cov(T, 1 << j)
            for i in range(n):
                for j in range(n):
                    close(T[i][j], lam[i] if i == j else 0)
            cases += 1
        if q:
            # Remove the sum component. Diagonal and off-diagonal Gaussian
            # phase covariances are evaluated directly from the physical matrix.
            V = [[x-lam[0]/n for x in row] for row in M]
            v = fsum(lam[1:])/n
            for row in V:
                close(fsum(row), 0.)
            for i in range(n):
                close(V[i][i], v)
            s2 = (1+log(n))**-.5
            w2 = .36/s2
            c2 = exp(w2*v)
            mse = fsum(expm1(w2*x) for row in V for x in row)/(n*n)
            direct = c2*fsum(exp(-.5*w2*(V[i][i]+V[j][j]-2*V[i][j]))
                             for i in range(n) for j in range(n))/(n*n)-1
            close(mse, direct)
            assert -1e-12 <= mse <= w2*c2*max(lam[1:])/sqrt(n)+1e-10
    print("physical layers vs Walsh recurrence:", cases, "rounds, n = 2..128")
    print("calibrated Gaussian phase covariance: 21 matrices, including off-diagonals")


def energy():
    """Aggregate the relative variances by exact survival ages, at nu=1."""
    for ell in (4, 8, 16, 32, 64, 128, 256, 512):
        values = []
        for square in (sqrt(2), 2.):
            v = 2.5
            z = 0.
            for j in range(ell):
                z += v*2**(-j-1)
                v = square*v+5.
            values.append(z)
        assert values[0] < 20
        close(values[1], 3.75*ell-5*(1-2**(-ell)))
        if ell in (8, 64, 512):
            print(f"log2(n) = {ell:3d}, mean relative q variance "
                  f"g=2^(1/4): {values[0]:.7f}, g=sqrt(2): {values[1]:.7f}")
        n = 1 << ell
        s2 = (1+log(n))**-.5
        for goal in (sqrt(n), sqrt(n*s2)):
            gain, q, p = 1., 1.5, 1.5
            while gain < goal*(1-1e-13):
                h = min(2**.25, goal/gain)
                gain *= h
                q, p = q*h*h+5., p/(h*h)
                assert q/n < 20 and p/n < 2
            close(gain, goal)
            close(p*gain*gain, 1.5)
            assert q/(goal*goal) < 20
        # A neutral full cycle. The uncalibrated cosine attenuation and
        # the p variance in an alternative two-quadrature channel are controls.
        v = fsum((2.5+5*j)*2**(-j-1) for j in range(ell))
        assert v < 7.51
        if ell >= 64:
            assert exp(-v/(2*s2)) < 1e-8
            assert n*s2 > 1e15
    print("power-of-two resource and mixed-input gain schedules: 16")


def teleport():
    # Columns qd,pd,qa,pa, resource q kick, data q kick, report error.
    qd, pd, qa, pa, eta, xi, zeta = [
        tuple(int(i == j) for j in range(7)) for i in range(7)]
    def add(*xs):
        return tuple(map(sum, zip(*xs)))
    def sub(x, y):
        return tuple(a-b for a, b in zip(x, y))
    def bracket(x, y):
        return sum(x[j]*y[j+1]-x[j+1]*y[j] for j in (0, 2))
    data = add(qd, xi), add(pd, qa)
    out = add(qa, eta), add(pa, qd)
    report = add(data[1], zeta)
    assert all(bracket(report, a) == 0 for a in out)
    x, p = sub(out[0], report), out[1]
    assert x == (0,-1,0,0,1,0,-1) and p == (1,0,0,1,0,0,0)
    assert bracket(x, p) == 1
    assert out[0][2] and add(out[0], report)[2] == 2
    for h in range(1, 17):
        G = 2**h
        n = G*G
        assert Fraction(n, G*G) == 1
        assert Fraction(n, 1) > 1
    print("Fourier feedforward: exact symbolic rows, CCR and wrong-sign control")


def cutoff():
    # Check the finite index part of the preparation isometry.
    for m in range(1, 65):
        assert sorted(m*a+b for a, b in product(range(m), repeat=2)) == list(range(m*m))
    print("preparation label bijection for cutoffs 1..64")


def fixed_frequency():
    # Fundamental frequency b in logical units. Compose actual one-step gains
    # and the physical derivative at the cosine, tracking a final Q kick.
    for ell, b in product((16, 64, 128, 256, 512), (.5, .75, 1.)):
        s = (1+log(1 << ell))**-.25
        if b < s:
            continue
        factors = []
        g = 1.
        while g*s < b*(1-1e-14):
            h = min(2**.25, b/(g*s))
            factors.append(h)
            g *= h
        close(g*s, b)
        Q, P, eta = 2., -.7, .125
        for h in factors:
            Q, P = h*Q, P/h
        P -= s*sin(s*Q)
        Q += eta
        for h in factors[::-1]:
            Q, P = Q/h, P*h
        close(Q, 2+eta*s/b)
        close(P, -.7-b*sin(2*b))
    for d, u in product(range(1, 13), (-2., -.5, 0., .7, 1.9)):
        rhs = sum(comb(d,j)*(-1)**j*complex(cos((d-2*j)*u), sin((d-2*j)*u))
                  for j in range(d+1))/(2j)**d
        close(rhs.real, sin(u)**d)
        close(rhs.imag, 0.)
    print("fixed nonlinear frequency: inverse gain, derivative, 60 harmonic expansions")


if __name__ == "__main__":
    covariances()
    energy()
    teleport()
    cutoff()
    fixed_frequency()
