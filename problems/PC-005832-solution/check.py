# SPDX-License-Identifier: Apache-2.0
"""Direct numerical checks of a two-time incidence obstruction, PC-5832."""
from math import exp, sqrt, tanh, cosh, log
from fractions import Fraction as F


def jet_rank():
    # Dirac representation, mass 1. Split real and imaginary parts.
    # Positive spinors proportional to (e, sigma.p e/(1+E)).
    columns = []
    momenta = [(-1, 0, F(0), F(1))]
    for j in range(3):
        for sign in (-1, 1):
            for p, E in [(F(3, 4), F(5, 4)), (F(4, 3), F(5, 3))]:
                momenta.append((j, sign, p, E))
    for j, sign, p, E in momenta:
        assert E*E == 1+p*p
        for h in (0, 1):
            a, b = [F(0)]*4, [F(0)]*4
            a[h] = F(1)
            d = sign*p/(1+E)
            if j == 0:
                a[3-h] = d
            elif j == 1:
                b[3-h] = (1-2*h)*d
            elif j == 2:
                a[2+h] = (1-2*h)*d
            x, y = a[:], b[:]
            for i in range(3):
                k = sign*p if j == i else F(0)
                x += [-k*q for q in b]
                y += [k*q for q in a]
            columns += [x+y, [-q for q in y]+x]
    r = 0
    for i in range(32):
        for k in range(r, len(columns)):
            if columns[k][i]:
                columns[r], columns[k] = columns[k], columns[r]
                pivot = columns[r]
                for l in range(r+1, len(columns)):
                    f = columns[l][i]/pivot[i]
                    columns[l] = [a-f*b for a, b in zip(columns[l], pivot)]
                r += 1
                break
    return r


T, K = 1.0, 0.7


def pulse(t):
    if not 0 < t < T:
        return 0., 0.
    u = t/T
    # normalize the maximum to 1
    d = u*(1-u)
    f = exp(4-1/d)
    return f, f*(1-2*u)/(d*d*T)


def step(f, x, y, h):
    def shift(k, scale):
        return tuple(yi+scale*ki for yi, ki in zip(y, k))
    a = f(x, y)
    b = f(x+h/2, shift(a, h/2))
    c = f(x+h/2, shift(b, h/2))
    d = f(x+h, shift(c, h))
    return tuple(yi+h*(i+2*j+2*k+l)/6
                 for yi, i, j, k, l in zip(y, a, b, c, d))


def link(t, delta, eps, n):
    # x coordinate runs from 0 to 1. Solve for the integration
    # constant lam that yields the given y displacement delta.
    lam = delta
    for _ in range(5):
        def ray(x, q):
            s, y, st, yt, sl, yl = q
            g, gp = pulse(s)
            v, dv = eps*x*g, eps*x*gp
            h = 1/sqrt(1-v*v)
            ds = dv*h**3
            return (lam*v*h, lam*h, lam*ds*st, lam*v*ds*st,
                    v*h+lam*ds*sl, h+lam*v*ds*sl)
        z = (t, 0., 1., 0., 0., 0.)
        for j in range(n):
            z = step(ray, j/n, z, 1/n)
        s, y, st, yt, sl, yl = z
        if abs(y-delta) < 1e-14:
            return s, st-sl*yt/yl, sl/yl
        lam -= (y-delta)/yl
    raise ArithmeticError("shooting")


def endpoint(delta, eps, nt, nx):
    def rhs(t, xy):
        x, y = xy
        s, Ft, Fd = link(t, y-x, eps, nx)
        u = -tanh(2*K*t)
        beta = eps*pulse(s)[0]
        A = (u-beta)/(1-u*beta)
        ds = (Ft-Fd*A)/(1-Fd*u)
        assert ds > 0
        return A, u*ds
    xy = (0., delta)
    for j in range(nt):
        xy = step(rhs, T*j/nt, xy, T/nt)
    return xy


def log_ratio(eps, nt, nx):
    # Translation of both initial y positions translates both outputs.
    # With fixed first and third coordinates the full determinant is the
    # derivative of the final difference with respect to its initial value.
    h = .0002
    a, b = endpoint(h, eps, nt, nx)
    c, d = endpoint(-h, eps, nt, nx)
    x = endpoint(0., eps, nt, nx)[0]
    jac = (b-a-d+c)/(2*h)
    return -2*K*x-log(cosh(2*K*T))-log(jac)


if __name__ == "__main__":
    rank = jet_rank()
    assert rank == 32
    print("positive-energy 1-jet real rank", rank, "/ 32")
    n = 4096
    exact1 = sum(K*T/n*pulse((j+.5)*T/n)[0]/cosh(2*K*T*(j+.5)/n)**2
                 for j in range(n))
    print("predicted derivative %.8f" % exact1)
    print("Nt Nx eps logratio+ logratio- derivative")
    for nt, nx, eps in [(48, 12, .04), (96, 24, .02), (192, 48, .01)]:
        p, m = [log_ratio(sign*eps, nt, nx) for sign in (1, -1)]
        d = (p-m)/(2*eps)
        print("%d %d %.2f %.8f %.8f %.8f" % (nt, nx, eps, p, m, d))
        assert p > 0 and m < 0 and abs(d-exact1) < .001
    assert abs(d-exact1) < 3e-5
