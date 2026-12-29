"""Exact illustrations for PC-91357. Python 3, SymPy. No input files."""
import sympy as s


def check_zero(expr):
    assert s.cancel(expr) == 0, expr


def primitive(p, t):
    q = s.integrate(p, t)
    return q.subs(t, 1) - q


def main():
    t = s.Symbol("t")
    for l in range(25):
        p = s.legendre(l, t)
        lam = l * (l + 1)
        k = primitive(p, t)
        j = primitive(t*p, t) - t*k
        check_zero((1-t*t)*s.diff(k, t, 2) + lam*k)
        check_zero((1-t*t)*s.diff(k, t) + 2*t*k - (lam-2)*j)
        check_zero(s.diff(k, t).subs(t, 1) + 1)
    print("Legendre antiderivatives, wave ODE and paired kernels, degrees 0..24: exact")
    print("Degree 1 exceptional kernel K =", primitive(t, t))

    # For a graph u=0, grad_x u = -u_t grad c. Wronskian with any v.
    a, p, q, ut, v = s.symbols("alpha p q u_t v")
    cx = s.Matrix([p, q])
    ux = -ut*cx
    omega = ut*v + a*v*ux.dot(cx)
    check_zero(omega - ut*v*(1-a*cx.dot(cx)))
    print("Graph Wronskian density =", s.factor(omega))

    # Check conservation laws at a point in geodesic normal coordinates.
    x, y = s.symbols("x y")
    u, v = [s.Function(w)(t, x, y) for w in ("u", "v")]
    a = 1/(1-t*t)
    def grad(w):
        return s.Matrix([s.diff(w, z) for z in (x, y)])
    def div(h):
        return s.diff(h[0], x) + s.diff(h[1], y)
    def wave(w):
        return s.diff(w, t, 2) - a*div(grad(w))
    ut, vt = s.diff(u, t), s.diff(v, t)
    check_zero(s.diff(ut*v-u*vt, t) - div(a*(v*grad(u)-u*grad(v)))
               - v*wave(u) + u*wave(v))
    e = (ut**2 + a*grad(u).dot(grad(u)) + u**2)/2
    check_zero(s.diff(e, t) - div(a*ut*grad(u)) - ut*wave(u)
               - u*ut - s.diff(a, t)*grad(u).dot(grad(u))/2)
    print("Wave and energy flux divergence identities: exact")

    r = s.symbols("R", positive=True)
    area = s.pi*(r*r-t*t)
    M = s.integrate(area, (t, 1, r))
    I = s.integrate(t*area, (t, 1, r))
    check_zero(M - s.pi*(r-1)**2*(2*r+1)/3)
    check_zero(I - s.pi*(r**2-1)**2/4)
    print("Ball cap volume and axial moment =", s.factor(M), s.factor(I))


if __name__ == "__main__":
    main()
