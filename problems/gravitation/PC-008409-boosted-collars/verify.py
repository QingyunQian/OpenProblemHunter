"""Exact consistency checks for PC-8409. Python 3 and SymPy."""
import sympy as s


def zero(expr):
    assert s.factor(expr) == 0, s.factor(expr)


def einstein():
    # A local surface metric dx^2 + a(x)^2 dy^2 with arbitrary a.
    t, r, x, y = coord = s.symbols("t r x y")
    h, k = s.symbols("h k")
    a = s.Function("a")(x)
    f = k*(1-h/r)
    g = s.diag(-f, 1/f, r**2, r**2*a**2)
    gi = g.inv()
    I = range(4)
    def d(z, i):
        return s.diff(z, coord[i])
    G = {(i,j,b): s.factor(sum(gi[i,l] * (d(g[l,b],j)+d(g[l,j],b)-d(g[j,b],l))
                               for l in I)/2) for i in I for j in I for b in I}
    def Ric(i, j):
        return s.factor(sum(d(G[l,i,j], l) - d(G[l,i,l], j) +
                            sum(G[l,l,m]*G[m,i,j] - G[l,j,m]*G[m,i,l] for m in I)
                            for l in I))
    ric = s.Matrix(4, 4, Ric)
    mixed = gi*ric - s.eye(4)*s.trace(gi*ric)/2
    K = -s.diff(a, x, 2)/a
    for z in mixed - s.diag(k-K, k-K, 0, 0)/r**2:
        zero(z)
    print("All 16 mixed Einstein entries agree for dx²+a(x)²dy², arbitrary a.")


def jumps():
    H, P, q, S, C, v = s.symbols("H P q S C v")
    poly = (q*C-H)**2-(q*S-P)**2-v**2
    gap = (q-H*C+P*S)**2-(H*S-P*C)**2-v**2
    zero((poly-gap).subs(C**2, 1+S**2).expand().subs(C**2, 1+S**2))
    print("Strict DEC jump threshold verified with C²−S²=1.")
    k, h, R, Q = s.symbols("k h R Q", positive=True)
    zero((4*k*(1-h/R)/R**2-Q**2).subs(h, R*(1-R**2*Q**2/(4*k))))
    print("Threshold saturation gives h = R(1−R²Q²/(4k)).")
    # Large sign-changing boost example, q=1/R and u=log(3) at one pole.
    C, S, R, q = s.Rational(5,3), s.Rational(4,3), s.Integer(2), s.Rational(1,2)
    assert C**2-S**2 == 1
    H, P = C*q, S*q
    assert H*C-P*S == q and H*S-P*C == 0
    assert R*(1-R**2*(H**2-P**2)/4)/2 == s.Rational(3,4)
    print("Round example R=2, q=1/2, u=log(3) cosθ, Hawking mass = 3/4.")


if __name__ == "__main__":
    einstein()
    jumps()
