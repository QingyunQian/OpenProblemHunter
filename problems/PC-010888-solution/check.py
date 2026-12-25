# SPDX-License-Identifier: Apache-2.0
"""Finite identities from proof.md and jack.md, all in exact arithmetic."""
from fractions import Fraction as F
from functools import cache
from collections import Counter
from math import comb, factorial, prod


def mul(z, w):
    x, y = z
    a, b = w
    return (x*a-y*b, x*b+y*a)


def conj(z):
    return (z[0], -z[1])


def sub(z, w):
    return (z[0]-w[0], z[1]-w[1])


def sq(z):
    return mul(z, conj(z))[0]


def div(z, w):
    x, y = mul(z, conj(w))
    d = sq(w)
    return (F(x, d), F(y, d))


one = (F(1), F(0))


def circle(j):
    u = (F(1), F(j, 13))
    return div(u, conj(u))


def c(g):
    return div(sub(one, g), sub(one, conj(g)))


def step(g, z):
    return mul(c(g), div(sub(z, conj(g)), sub(one, mul(g, z))))


def inv(g, t):
    return div(sub(t, mul((-1, 0), mul(c(g), conj(g)))),
               sub(c(g), mul((-1, 0), mul(g, t))))


def reversal():
    trials = 0
    for j in range(1, 18):
        w = circle(j-8)
        t = circle(2*j+3)
        gs = [(F(i-6, 13), F(10-j, 17)) for i in range(1, 10)]
        x, u, v = t, t, one
        for g in reversed(gs):
            assert 0 <= sq(g) < 1
            # Pull back the whole marked angle. Independently pull back
            # its reference at w=1 and advance the new relative phase.
            x = inv(g, div(x, w))
            h = div(mul((-1, 0), mul(g, u)), c(g))
            v = step(h, div(v, w))
            prev = inv(g, u)
            assert x == mul(prev, v)
            assert step(g, prev) == u and sq(prev) == 1
            assert sq(h) == sq(g)
            assert sq(sub(one, u))*sq(sub(one, g)) == (
                sq(sub(one, prev))*sq(sub(one, h)))
            assert sq(sub(one, h))*sq(sub(one, mul(g, prev))) == (1-sq(g))**2
            u = prev
            trials += 1
        assert div(x, w) == mul(u, div(v, w))
    print("Exact reversal and weights:", trials, "steps")


def cue():
    # b=1. Angular averaging of T_g gives (2+j*z)/(j+2).
    # A(x)=x-sin(x). Accumulate A(X_n)-n*t in the sine basis.
    moment = [F(0), F(1)]
    primitive = [F(0), F(-1)]
    for n in range(1, 65):
        for k in range(1, n+1):
            assert k*primitive[k] == -F(2*(n+1-k), n+1)
        pre = [F(2, n+2)] + [x*n/(n+2) for x in moment[1:]]
        moment = [F(0)] + pre
        primitive.append(F(0))
        for k in range(1, n+2):
            primitive[k] += (pre[k] if k <= n else 0)-moment[k]
    print("b=1 finite primitive versus Fejer kernel: sizes 1 through 64")


@cache
def parts(n, top=None):
    if not n:
        return ((),)
    top = n if top is None else min(n, top)
    return tuple((k,)+p for k in range(1, top+1) for p in parts(n-k, k))


def transpose(p):
    return tuple(sum(a >= j for a in p) for j in range(1, max(p, default=0)+1))


def cells(p):
    return ((i, j) for i, a in enumerate(p) for j in range(a))


def pad(p, n):
    return p+(0,)*(n-len(p))


def inside(u, v):
    return len(u) <= len(v) and all(i <= j for i, j in zip(u, v))


def hook(p, r, a):
    return len(p) <= r or p[r] <= a


def hooks(p, d):
    pt = transpose(p)
    terms = [p[i]-j-1+d*(pt[j]-i-1) for i, j in cells(p)]
    return prod((z+1 for z in terms), start=F(1)), prod((z+d for z in terms), start=F(1))


def special(p, d):
    vals = [2+j-d*i for i, j in cells(p)]
    return vals.count(0), prod((v for v in vals if v), start=F(1))


@cache
def zp(p):
    return prod(j**m*factorial(m) for j, m in Counter(p).items())


@cache
def to_monomial(p):
    """Expand p_rho in the monomials by successive multiplication."""
    if not p:
        return {(): 1}
    k = p[0]
    out = Counter()
    for v, c0 in to_monomial(p[1:]).items():
        for a in set(v+(0,)):
            u = list(v)
            if a:
                u.remove(a)
            u.append(a+k)
            u = tuple(sorted(u, reverse=True))
            out[u] += c0*u.count(a+k)
    return dict(out)


@cache
def monomial(p):
    terms = to_monomial(p)
    out = Counter({p: F(1)})
    for v, c0 in terms.items():
        if v != p:
            assert v > p
            for r, c1 in monomial(v).items():
                out[r] -= c0*c1
    return {r: c0/terms[p] for r, c0 in out.items() if c0}


def inner(x, y, d):
    return sum((c*y[r]*zp(r)/d**len(r) for r, c in x.items() if r in y), F(0))


@cache
def basis(n, d):
    """Construct Jacks by Gram-Schmidt from scratch in the power sums."""
    pol = {}
    for v in parts(n):
        f = Counter(monomial(v))
        for u, g in pol.items():
            t = inner(f, g, d)/inner(g, g, d)
            for r, value in g.items():
                f[r] -= t*value
        p = {r: value for r, value in f.items() if value}
        h, hp = hooks(v, d)
        assert inner(p, p, d) == h/hp
        pol[v] = p
    return pol


def evalp(pol, z, b):
    return sum(c*prod(b*sum(x**j for x in z) for j in r) for r, c in pol.items())


def downweights(v, d):
    # Reverse transition from the p1 Pieri product, independently of shifted Jacks.
    m = sum(v)
    hv = hooks(v, d)[0]
    pv = basis(m, d)[v]
    probs = {}
    for u, pu in basis(m-1, d).items():
        if not inside(u, v):
            continue
        c1 = inner({p+(1,): c0 for p, c0 in pu.items()}, pv, d)/inner(pv, pv, d)
        probs[u] = c1*hv/(m*hooks(u, d)[0])
        assert probs[u] > 0
    assert sum(probs.values()) == 1
    return probs

def rising(x, n):
    return prod((x+i for i in range(n)), start=F(1))


def gamma_rows(v, d):
    # Gamma ratios relative to v=0. The omitted constant is S_d(0;u)=1.
    t = F(1)
    u = len(v)
    for i, m in enumerate(v):
        t *= rising((u-i)*d, m)/rising(1+(u-i-1)*d, m)
        for j in range(i+1, u):
            e, delta = j-i, m-v[j]
            t *= (rising(1+e*d, delta)*rising((e+1)*d, delta) /
                  (rising(1+(e-1)*d, delta)*rising(e*d, delta)))
    return t


def factor(v, r, a, d):
    assert hook(v, r, a) and r*d == a+2 and inside((a,)*r, v)
    m = [x-a for x in pad(v, r)[:r]]
    n = [x-r for x in transpose(v)[:a]]
    assert len(n) == a
    h, hp = hooks(v, d)
    t = special((a,)*r, d)[1]**2*gamma_rows(m, d)*gamma_rows(n, 1/d)
    for i, x in enumerate(m):
        for j, y in enumerate(n):
            w = x+a-j-1+d*(y+r-i-1)
            t /= (w+1)*(w+d)
    assert t == special(v, d)[1]**2/(h*hp)
    # Finite-size norm correction at and away from the endpoint.
    for N in (max(1, max(v, default=0)), max(v, default=0)+17):
        b = 1/d
        adj = prod((N*b+i-b*j)/(1+(N-1)*b+i-b*j) for i, j in cells(v))
        assert adj == prod((N-j+d*i)/(N-1-j+d*(i+1)) for i, j in cells(v))


def jacks(b, top):
    p, q, d = b.numerator, b.denominator, 1/b
    z = (F(2, 5), -F(3, 7))
    shift = tuple(t-1 for t in z)
    transitions, spec = {}, {}
    total = zero = fact = killed = 0
    for m in range(top+1):
        direct = {w: prod(-b*sum(x**j for x in z) for j in w)/F(zp(w)) for w in parts(m)}
        for v, pol in basis(m, d).items():
            total += 1
            e, Q = special(v, d)
            h, hp = hooks(v, d)
            dual = basis(m, b)[transpose(v)]
            value = evalp(pol, z, b)
            assert inner(direct, dual, b) == (-1)**m*value*inner(dual, dual, b)
            assert evalp(pol, (1, 1), b) == (0 if e else Q/hp)
            if not hook(v, 2*p, 2*q-2):
                assert value == 0
                killed += 1
                continue
            ell = 2 if q == 1 or e else 1
            r, a = ell*p, ell*q-2
            assert e <= 1 and hook(v, r, a)
            if e:
                assert value != 0
                zero += 1
            if inside((a,)*r, v):
                factor(v, r, a, d)
                fact += 1
            if m:
                transitions[v] = downweights(v, d)
            spec[v] = (e, hp*evalp(pol, shift, b)/Q)
            distribution = {v: F(1)}
            ans = F(0)
            for k in range(m, -1, -1):
                assert sum(distribution.values()) == 1
                prev = Counter()
                for mu, mass in distribution.items():
                    if spec[mu][0] == e:
                        ans += comb(m, k)*mass*spec[mu][1]
                    if k:
                        for src, t in transitions[mu].items():
                            prev[src] += mass*t
                distribution = prev
            assert ans == hp*value/Q, (b, v, ans, hp*value/Q)
    # Force full rectangles with nontrivial arms and legs even for larger p,q.
    for ell in range(1 if q > 1 else 2, 3):
        r, a = ell*p, ell*q-2
        v = tuple(a+(r-i)**2 for i in range(r))
        if a:
            v += (a,)*3 + tuple(range(a, 0, -1))
        factor(v, r, a, d)
        fact += 1
    print("b =", b, "shapes", total, "zero-box (in hook)", zero,
          "outside hook", killed, "full-rectangle checks", fact)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use normal Python with asserts enabled.")
    reversal()
    cue()
    for coupling in [F(1, 2), F(1, 3), F(2, 3), F(3, 2), F(1), F(2)]:
        jacks(coupling, 9)
    print("All exact checks passed.")
