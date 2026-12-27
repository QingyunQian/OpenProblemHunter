#!/usr/bin/env python3
"""Independent exact algebraic and 80-digit numerical verifier for PC-91141.

Disproof of PC-91141:
  For n = 5 (and also n = 6), there exists NO finite constant C_n such that
  P_mu = P_nu ==> d(mu, nu)^{2n} <= C_n * ||T_mu - T_nu||_infty
  for all centered probability measures mu, nu on the closed unit disk of R^2
  supported on at most n points.

Uses Python 3 standard library ONLY (fractions, decimal, math).
Run with assertions enabled: python3 -I verify_all.py
"""

from __future__ import annotations

from decimal import Decimal, getcontext
from fractions import Fraction as F
from math import comb, factorial

# ---------------------------------------------------------------------------
# 1. Exact arithmetic in Q[tau] / (P(tau)) for monic/non-monic cubic P(tau)
# ---------------------------------------------------------------------------


def poly_trim(p: list[F]) -> list[F]:
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_add(a: list[F], b: list[F]) -> list[F]:
    n = max(len(a), len(b))
    out = [
        (a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0))
        for i in range(n)
    ]
    return poly_trim(out)


def poly_sub(a: list[F], b: list[F]) -> list[F]:
    n = max(len(a), len(b))
    out = [
        (a[i] if i < len(a) else F(0)) - (b[i] if i < len(b) else F(0))
        for i in range(n)
    ]
    return poly_trim(out)


def poly_mul(a: list[F], b: list[F]) -> list[F]:
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return poly_trim(out)


def poly_divmod(a: list[F], b: list[F]) -> tuple[list[F], list[F]]:
    a = poly_trim(a)
    b = poly_trim(b)
    assert b[-1] != 0, "division by zero polynomial"
    db = len(b) - 1
    lb = b[-1]
    if len(a) - 1 < db:
        return [F(0)], a
    q = [F(0)] * (len(a) - db)
    r = list(a)
    while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
        shift = len(r) - 1 - db
        coef = r[-1] / lb
        q[shift] = coef
        for i in range(db + 1):
            r[shift + i] -= coef * b[i]
        r = poly_trim(r)
    return poly_trim(q), poly_trim(r)


def poly_inv_mod(a: list[F], mod_p: list[F]) -> list[F]:
    """Extended Euclidean algorithm in Q[tau] to invert a modulo mod_p."""
    r0, r1 = poly_trim(mod_p), poly_divmod(a, mod_p)[1]
    t0, t1 = [F(0)], [F(1)]
    while not (len(r1) == 1 and r1[0] == 0):
        q, r2 = poly_divmod(r0, r1)
        t2 = poly_sub(t0, poly_mul(q, t1))
        r0, r1 = r1, r2
        t0, t1 = t1, t2
    assert len(r0) == 1 and r0[0] != 0, "polynomial not invertible mod P"
    inv = [c / r0[0] for c in t0]
    inv = poly_divmod(inv, mod_p)[1]
    # Sanity check: a * inv == 1 mod mod_p
    chk = poly_divmod(poly_mul(a, inv), mod_p)[1]
    assert chk == [F(1)], f"inversion check failed: {chk}"
    return inv


def poly_eval_frac(p: list[F], x: F) -> F:
    acc = F(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_eval_dec(p: list[F], x: Decimal) -> Decimal:
    acc = Decimal(0)
    for c in reversed(p):
        acc = acc * x + Decimal(c.numerator) / Decimal(c.denominator)
    return acc


def poly_deriv(p: list[F]) -> list[F]:
    if len(p) <= 1:
        return [F(0)]
    return poly_trim([p[i] * i for i in range(1, len(p))])


def quad_interval_bounds(p: list[F], lo: F, hi: F) -> tuple[F, F]:
    """Exact rational lower and upper bounds of c0 + c1*t + c2*t^2 on [lo, hi] (0 <= lo < hi)."""
    assert 0 <= lo < hi
    assert len(p) <= 3, f"expected degree <= 2, got {len(p) - 1}"
    c0 = p[0] if len(p) > 0 else F(0)
    c1 = p[1] if len(p) > 1 else F(0)
    c2 = p[2] if len(p) > 2 else F(0)
    mn = c0 + c1 * (lo if c1 >= 0 else hi) + c2 * (lo * lo if c2 >= 0 else hi * hi)
    mx = c0 + c1 * (hi if c1 >= 0 else lo) + c2 * (hi * hi if c2 >= 0 else lo * lo)
    return mn, mx


class NF:
    """Element of Q[tau] / (P(tau))."""

    def __init__(self, coeffs: list[F], mod_p: list[F]):
        self.mod_p = mod_p
        self.c = poly_divmod(coeffs, mod_p)[1]

    @classmethod
    def const(cls, val: int | F, mod_p: list[F]) -> "NF":
        return cls([F(val)], mod_p)

    def __add__(self, other: "NF | int | F") -> "NF":
        if not isinstance(other, NF):
            other = NF.const(other, self.mod_p)
        return NF(poly_add(self.c, other.c), self.mod_p)

    def __radd__(self, other: int | F) -> "NF":
        return self + other

    def __sub__(self, other: "NF | int | F") -> "NF":
        if not isinstance(other, NF):
            other = NF.const(other, self.mod_p)
        return NF(poly_sub(self.c, other.c), self.mod_p)

    def __rsub__(self, other: int | F) -> "NF":
        return NF.const(other, self.mod_p) - self

    def __neg__(self) -> "NF":
        return NF([-x for x in self.c], self.mod_p)

    def __mul__(self, other: "NF | int | F") -> "NF":
        if not isinstance(other, NF):
            other = NF.const(other, self.mod_p)
        return NF(poly_mul(self.c, other.c), self.mod_p)

    def __rmul__(self, other: int | F) -> "NF":
        return self * other

    def __truediv__(self, other: "NF | int | F") -> "NF":
        if not isinstance(other, NF):
            other = NF.const(other, self.mod_p)
        return NF(poly_mul(self.c, poly_inv_mod(other.c, self.mod_p)), self.mod_p)

    def __pow__(self, e: int) -> "NF":
        assert e >= 0
        res = NF.const(1, self.mod_p)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def is_zero(self) -> bool:
        return self.c == [F(0)]

    def eval_dec(self, tau_dec: Decimal) -> Decimal:
        return poly_eval_dec(self.c, tau_dec)

    def interval(self, lo: F, hi: F) -> tuple[F, F]:
        return quad_interval_bounds(self.c, lo, hi)

    def fmt(self) -> str:
        terms = []
        for i in range(len(self.c) - 1, -1, -1):
            ci = self.c[i]
            if ci == 0:
                continue
            s = f"{ci}"
            if i == 0:
                terms.append(s)
            elif i == 1:
                terms.append(f"({s})*tau")
            else:
                terms.append(f"({s})*tau^{i}")
        return " + ".join(terms) if terms else "0"


# ---------------------------------------------------------------------------
# 2. High-precision (80-digit) Decimal transcendental helpers
# ---------------------------------------------------------------------------


def dec_sin_cos(x: Decimal) -> tuple[Decimal, Decimal]:
    """Compute (sin(x), cos(x)) to full Decimal precision via Taylor series (|x| <= 5)."""
    x2 = x * x
    # sin(x)
    term = x
    s = term
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k) * (2 * k + 1))
        s_new = s + term
        if s_new == s:
            break
        s = s_new
        k += 1
    # cos(x)
    term = Decimal(1)
    c = term
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        c_new = c + term
        if c_new == c:
            break
        c = c_new
        k += 1
    return s, c


def find_root_dec(mod_p: list[F], lo: F, hi: F) -> Decimal:
    """Compute the unique root of mod_p in (lo, hi) to full Decimal precision."""
    dp = poly_deriv(mod_p)
    x = (Decimal(lo.numerator) / Decimal(lo.denominator) + Decimal(hi.numerator) / Decimal(hi.denominator)) / Decimal(2)
    for _ in range(40):
        fx = poly_eval_dec(mod_p, x)
        dfx = poly_eval_dec(dp, x)
        step = fx / dfx
        x = x - step
        if abs(step) < Decimal("1e-76"):
            break
    assert abs(poly_eval_dec(mod_p, x)) < Decimal("1e-74")
    lo_d = Decimal(lo.numerator) / Decimal(lo.denominator)
    hi_d = Decimal(hi.numerator) / Decimal(hi.denominator)
    assert lo_d < x < hi_d
    return x


def eval_V_PT(
    pts: list[Decimal], wts: list[Decimal], u: Decimal
) -> tuple[Decimal, Decimal]:
    re = Decimal(0)
    im = Decimal(0)
    for x, w in zip(pts, wts):
        sn, cs = dec_sin_cos(u * x)
        re += w * cs
        im += w * sn
    return re, im


def eval_T(
    pts: list[Decimal], wts: list[Decimal], s1: Decimal, t1: Decimal
) -> Decimal:
    r1, i1 = eval_V_PT(pts, wts, s1)
    r2, i2 = eval_V_PT(pts, wts, t1)
    r3, i3 = eval_V_PT(pts, wts, -(s1 + t1))
    r12 = r1 * r2 - i1 * i2
    i12 = r1 * i2 + i1 * r2
    return r12 * r3 - i12 * i3


def w1_decimal(
    pts1: list[Decimal], w1: list[Decimal], pts2: list[Decimal], w2: list[Decimal]
) -> Decimal:
    items = [(p, w) for p, w in zip(pts1, w1)] + [(p, -w) for p, w in zip(pts2, w2)]
    items.sort(key=lambda t: t[0])
    cdf = Decimal(0)
    tot = Decimal(0)
    for i in range(len(items) - 1):
        cdf += items[i][1]
        tot += abs(cdf) * (items[i + 1][0] - items[i][0])
    return tot


# ---------------------------------------------------------------------------
# 3. General exact certification routine for (r=3, m) -> n = m + 1
# ---------------------------------------------------------------------------


def certify_cubic_counterexample(
    *,
    name: str,
    m: int,
    mod_p: list[F],
    lo: F,
    hi: F,
    scale_denom: int,
    s_num: list[F],
    s_den: list[F],
) -> None:
    n = m + 1
    p_ord = 2 * m - 1
    q_ord = 5
    pq = p_ord + q_ord
    assert pq == 2 * n + 2 > 2 * n

    print("=" * 78)
    print(f"{name}: n = {n} (r = 3, m = {m}), p = {p_ord}, q = {q_ord}, p + q = {pq} > 2n = {2 * n}")
    print("=" * 78)

    # Step 1: Root existence & uniqueness on [lo, hi] subset (0, 1/2)
    p_lo = poly_eval_frac(mod_p, lo)
    p_hi = poly_eval_frac(mod_p, hi)
    assert p_lo > 0 and p_hi < 0, f"sign change failed: {p_lo}, {p_hi}"
    dp = poly_deriv(mod_p)
    # Check P'(tau) < 0 on all of [0, 1/2]
    dp_mn, dp_mx = quad_interval_bounds(dp, F(0), F(1, 2))
    assert dp_mx < 0, f"not strictly decreasing: {dp_mx}"
    print(f"[1] Cubic P(tau) = {NF(mod_p, [F(0), F(0), F(0), F(0), F(1)]).fmt()}")
    print(f"    P({lo}) = {p_lo} ({float(p_lo):+.8e}) > 0")
    print(f"    P({hi}) = {p_hi} ({float(p_hi):+.8e}) < 0")
    print(f"    P'(tau) <= {dp_mx} < 0 on [0, 1/2] ==> UNIQUE root tau in ({lo}, {hi})")

    tau_dec = find_root_dec(mod_p, lo, hi)
    print(f"    tau = {str(tau_dec)[:45]}...")

    # Field elements tau and s
    tau = NF([F(0), F(1)], mod_p)
    s = NF(s_num, mod_p) / NF(s_den, mod_p)
    s_lo, s_hi = s.interval(lo, hi)
    assert s_lo > 1, f"s not > 1: {s_lo}"
    print(f"    s   = {s.fmt()}")
    print(f"    s in [{float(s_lo):.8f}, {float(s_hi):.8f}] > 1  (exact {str(s.eval_dec(tau_dec))[:25]}...)")

    # Step 2: Construct A (3-point signed factor) and B (m-point positive factor)
    x_A = [-(s + 1), -s, -(s - 1)]
    a_wts = [
        (s - 1) * (2 * s - 1) / 6,
        -4 * (s * s - 1) / 6,
        (s + 1) * (2 * s + 1) / 6,
    ]
    assert (a_wts[0] + a_wts[1] + a_wts[2] - 1).is_zero()
    for k in (1, 3):
        mk_A = sum((w * (x ** k) for x, w in zip(x_A, a_wts)), NF.const(0, mod_p))
        assert mk_A.is_zero(), f"m_{k}(A) != 0"
    m5_A = sum((w * (x ** 5) for x, w in zip(x_A, a_wts)), NF.const(0, mod_p))
    m5_A_expected = -F(2, 3) * s * (s * s - 1) * (4 * s * s - 1)
    assert (m5_A - m5_A_expected).is_zero()
    assert not m5_A.is_zero()

    # B on y_j = -tau - (m-1)/2 + j, Lagrange weights 1 / (y_j * prod_{l != j} (y_j^2 - y_l^2))
    y_B = [-tau - F(m - 1, 2) + j for j in range(m)]
    b_unnorm = []
    for j in range(m):
        denom = y_B[j]
        for l in range(m):
            if l != j:
                denom = denom * (y_B[j] * y_B[j] - y_B[l] * y_B[l])
        b_unnorm.append(NF.const(1, mod_p) / denom)
    b_sum = sum(b_unnorm, NF.const(0, mod_p))
    b_wts = [w / b_sum for w in b_unnorm]
    assert (sum(b_wts, NF.const(0, mod_p)) - 1).is_zero()
    for j, bw in enumerate(b_wts):
        b_mn, _ = bw.interval(lo, hi)
        assert b_mn > 0, f"B weight {j} not certified positive: {b_mn}"
    for k in range(1, p_ord, 2):
        mk_B = sum((w * (y ** k) for y, w in zip(y_B, b_wts)), NF.const(0, mod_p))
        assert mk_B.is_zero(), f"m_{k}(B) != 0"
    mp_B = sum((w * (y ** p_ord) for y, w in zip(y_B, b_wts)), NF.const(0, mod_p))
    assert not mp_B.is_zero()
    print(f"[2] Factors certified in Q[tau]/(P): m_1(A)=m_3(A)=0, m_5(A)={float(m5_A.eval_dec(tau_dec)):.8f} != 0;")
    print(f"    all {m} weights of B > 0, odd moments 1..{p_ord - 2} of B vanish, m_{p_ord}(B)={float(mp_B.eval_dec(tau_dec)):.8f} != 0")

    # Step 3: Convolutions mu_0 = A * B and nu_0 = A * B^-
    L = m + 2  # sites 0 .. m+1
    c_wts = [NF.const(0, mod_p) for _ in range(L)]
    d_wts = [NF.const(0, mod_p) for _ in range(L)]
    for i in range(3):
        for j in range(m):
            c_wts[i + j] = c_wts[i + j] + a_wts[i] * b_wts[j]
            d_wts[i + j] = d_wts[i + j] + a_wts[i] * b_wts[m - 1 - j]

    # Exact dual cancellations: c_wts[2] == 0 and d_wts[1] == 0
    assert c_wts[2].is_zero(), f"c[2] != 0: {c_wts[2].fmt()}"
    assert d_wts[1].is_zero(), f"d[1] != 0: {d_wts[1].fmt()}"
    assert (sum(c_wts, NF.const(0, mod_p)) - 1).is_zero()
    assert (sum(d_wts, NF.const(0, mod_p)) - 1).is_zero()

    print(f"[3] Exact dual cancellation & interval positivity on tau in [{lo}, {hi}]:")
    for k in range(L):
        if k == 2:
            print(f"    mu_0[{k}] = 0 (EXACT in Q[tau]/(P))")
        else:
            mn, mx = c_wts[k].interval(lo, hi)
            assert mn > 0, f"mu_0[{k}] not positive on [{lo},{hi}]: {mn}"
            print(f"    mu_0[{k}] = {c_wts[k].fmt()}  in [{float(mn):.8e}, {float(mx):.8e}] > 0")
    for k in range(L):
        if k == 1:
            print(f"    nu_0[{k}] = 0 (EXACT in Q[tau]/(P))")
        else:
            mn, mx = d_wts[k].interval(lo, hi)
            assert mn > 0, f"nu_0[{k}] not positive on [{lo},{hi}]: {mn}"
            print(f"    nu_0[{k}] = {d_wts[k].fmt()}  in [{float(mn):.8e}, {float(mx):.8e}] > 0")

    # Positions of mu_0 and nu_0 (before scaling by 1/scale_denom)
    mu_pos = [x_A[0] + y_B[0] + k for k in range(L)]
    nu_pos = [x_A[0] - y_B[m - 1] + k for k in range(L)]

    # Support bound after scaling by 1 / scale_denom
    max_abs_hi = F(0)
    for k in range(L):
        if k != 2:
            mn, mx = mu_pos[k].interval(lo, hi)
            max_abs_hi = max(max_abs_hi, abs(mn), abs(mx))
        if k != 1:
            mn, mx = nu_pos[k].interval(lo, hi)
            max_abs_hi = max(max_abs_hi, abs(mn), abs(mx))
    assert max_abs_hi < scale_denom, f"support exceeds [-1,1] after /{scale_denom}: {float(max_abs_hi)}"
    print(f"[4] Support bound: max |pos| <= {float(max_abs_hi):.6f} < {scale_denom} ==> scaled by 1/{scale_denom}, support strictly inside (-1, 1)")

    # Step 4: Exact homometry mu_0 * mu_0^- == nu_0 * nu_0^-
    for diff_k in range(-(L - 1), L):
        pm = NF.const(0, mod_p)
        pn = NF.const(0, mod_p)
        for i in range(L):
            j = i - diff_k
            if 0 <= j < L:
                if i != 2 and j != 2:
                    pm = pm + c_wts[i] * c_wts[j]
                if i != 1 and j != 1:
                    pn = pn + d_wts[i] * d_wts[j]
        assert (pm - pn).is_zero(), f"homometry failed at lag {diff_k}"
    print(f"[5] Exact homometry mu_0 * mu_0^- == nu_0 * nu_0^- certified in Q[tau]/(P) for all lags {-(L - 1)}..{L - 1}")

    # Step 5: Exact moments 0 .. p+q and exact triple moments L_2 .. L_{p+q}
    m_mu = []
    m_nu = []
    for deg in range(pq + 1):
        mm = sum((c_wts[k] * (mu_pos[k] ** deg) for k in range(L) if k != 2), NF.const(0, mod_p))
        mn_ = sum((d_wts[k] * (nu_pos[k] ** deg) for k in range(L) if k != 1), NF.const(0, mod_p))
        m_mu.append(mm)
        m_nu.append(mn_)

    assert (m_mu[0] - 1).is_zero() and (m_nu[0] - 1).is_zero()
    assert m_mu[1].is_zero() and m_nu[1].is_zero()

    for deg in range(pq):
        diff_same = m_mu[deg] - m_nu[deg]
        diff_flip = m_mu[deg] - ((-1) ** deg) * m_nu[deg]
        if deg < p_ord:
            assert diff_same.is_zero(), f"m_{deg}(mu - nu) != 0"
        if deg < q_ord:
            assert diff_flip.is_zero(), f"m_{deg}(mu - nu^-) != 0"
        if deg % 2 == 0:
            assert diff_same.is_zero(), f"even m_{deg}(mu - nu) != 0"

    assert ((m_mu[p_ord] - m_nu[p_ord]) - 2 * mp_B).is_zero()
    assert ((m_mu[q_ord] + m_nu[q_ord]) - 2 * m5_A).is_zero()
    assert not (m_mu[pq] - m_nu[pq]).is_zero()
    print(f"[6] Exact moments in Q[tau]/(P):")
    print(f"    m_j(mu_0 - nu_0)   = 0 for j = 0..{p_ord - 1}, nonzero at p = {p_ord}: {float((m_mu[p_ord] - m_nu[p_ord]).eval_dec(tau_dec)):.8f}")
    print(f"    m_j(mu_0 - nu_0^-) = 0 for j = 0..{q_ord - 1}, nonzero at q = {q_ord}: {float((m_mu[q_ord] + m_nu[q_ord]).eval_dec(tau_dec)):.8f}")
    print(f"    all even moments 0, 2, ..., {pq - 2} match; first even diff at {pq}: {float((m_mu[pq] - m_nu[pq]).eval_dec(tau_dec)):.8f}")

    # Exact triple distribution moments L_{2k} = E[(X + Y - 2Z)^{2k}]
    def L_mom(ms: list[NF], deg: int) -> NF:
        tot = NF.const(0, mod_p)
        for i in range(deg + 1):
            for j in range(deg + 1 - i):
                l = deg - i - j
                coef = factorial(deg) // (factorial(i) * factorial(j) * factorial(l))
                tot = tot + (coef * ((-2) ** l)) * ms[i] * ms[j] * ms[l]
        return tot

    for deg in range(2, pq, 2):
        assert (L_mom(m_mu, deg) - L_mom(m_nu, deg)).is_zero(), f"L_{deg} mismatch"
    L_pq_diff = L_mom(m_mu, pq) - L_mom(m_nu, pq)
    L_pq_expected = (
        F(comb(pq, p_ord), 2)
        * (2 - 2 ** p_ord)
        * (2 - 2 ** q_ord)
        * (m_mu[p_ord] - m_nu[p_ord])
        * (m_mu[q_ord] + m_nu[q_ord])
    )
    assert (L_pq_diff - L_pq_expected).is_zero(), "Sec. 12 leading triple formula mismatch"
    assert not L_pq_diff.is_zero()
    print(f"[7] Exact triple moments L_{{2k}}(mu_0) - L_{{2k}}(nu_0) = 0 for 2k = 2..{pq - 2};")
    print(f"    L_{pq}(mu_0) - L_{pq}(nu_0) = {float(L_pq_diff.eval_dec(tau_dec)):.8f} (EXACT match with Sec. 12 identity)")

    # Step 6: Rigorous rational interval lower bound on W1(mu_0, nu_0) and W1(mu_0, nu_0^-)
    # Using a single disjoint interval (mu_0[3], nu_0[3]) for W1(mu_0, nu_0)
    # and (mu_0[3], -nu_0[L-2]) for W1(mu_0, nu_0^-), checking exact ordering on [lo, hi]!
    # Verify sorting intervals for all support points
    mu_iv = [(k, mu_pos[k].interval(lo, hi)) for k in range(L) if k != 2]
    nu_iv = [(k, nu_pos[k].interval(lo, hi)) for k in range(L) if k != 1]
    nu_neg_iv = [(k, (-nu_pos[k]).interval(lo, hi)) for k in range(L) if k != 1]

    # Interval I1 = (mu_0[3], nu_0[3]): check no other atom of mu_0 or nu_0 overlaps [mu_0[3], nu_0[3]]
    a1_mn, a1_mx = mu_pos[3].interval(lo, hi)
    b1_mn, b1_mx = nu_pos[3].interval(lo, hi)
    assert a1_mx < b1_mn, "I1 endpoints not separated"
    for k, (pmn, pmx) in mu_iv:
        if k < 3:
            assert pmx < a1_mn
        elif k > 3:
            assert pmn > b1_mx
    for k, (pmn, pmx) in nu_iv:
        if k < 3:
            assert pmx < a1_mn
        elif k > 3:
            assert pmn > b1_mx
    # Width of I1 is nu_0[3] - mu_0[3] = 2*tau >= 2*lo
    w_I1 = 2 * lo
    F_diff_1 = (c_wts[0] + c_wts[1] + c_wts[3]) - (d_wts[0] + d_wts[2])
    f1_mn, _ = F_diff_1.interval(lo, hi)
    assert f1_mn > 0
    w1_same_lb = w_I1 * f1_mn

    # Interval I2 = (mu_0[3], nu_0^-[L-2]): for n=5 (L=6): nu^-[4]; for n=6 (L=7): check which point is right above mu[3]
    # Find the unique point of nu^- immediately to the right of mu_0[3]
    right_candidates = [(pmn, k, pmx) for k, (pmn, pmx) in nu_neg_iv if pmn > a1_mx]
    right_candidates.sort()
    b2_mn, k_right, b2_mx = right_candidates[0]
    for k, (pmn, pmx) in mu_iv:
        if k < 3:
            assert pmx < a1_mn
        elif k > 3:
            assert pmn > b2_mx
    left_nu_neg_ks = []
    for k, (pmn, pmx) in nu_neg_iv:
        if k == k_right:
            continue
        if pmx < a1_mn:
            left_nu_neg_ks.append(k)
        else:
            assert pmn > b2_mx
    w_I2_nf = (-nu_pos[k_right]) - mu_pos[3]
    w2_mn, _ = w_I2_nf.interval(lo, hi)
    assert w2_mn > 0
    F_diff_2 = (c_wts[0] + c_wts[1] + c_wts[3]) - sum((d_wts[k] for k in left_nu_neg_ks), NF.const(0, mod_p))
    f2_mn, f2_mx = F_diff_2.interval(lo, hi)
    assert f2_mn > 0 or f2_mx < 0
    w1_flip_lb = w2_mn * (f2_mn if f2_mn > 0 else -f2_mx)
    d1_lb = min(w1_same_lb, w1_flip_lb) / scale_denom

    # Exact 80-digit W1 distances for scaled measures mu_1, nu_1
    sc_dec = Decimal(scale_denom)
    mu1_pts = [mu_pos[k].eval_dec(tau_dec) / sc_dec for k in range(L) if k != 2]
    mu1_wts = [c_wts[k].eval_dec(tau_dec) for k in range(L) if k != 2]
    nu1_pts = [nu_pos[k].eval_dec(tau_dec) / sc_dec for k in range(L) if k != 1]
    nu1_wts = [d_wts[k].eval_dec(tau_dec) for k in range(L) if k != 1]

    w1_same_dec = w1_decimal(mu1_pts, mu1_wts, nu1_pts, nu1_wts)
    w1_flip_dec = w1_decimal(mu1_pts, mu1_wts, [-p for p in nu1_pts], nu1_wts)
    d1_dec = min(w1_same_dec, w1_flip_dec)
    assert d1_dec >= Decimal(d1_lb.numerator) / Decimal(d1_lb.denominator)
    print(f"[8] Certified transport distance bounds (scaled by 1/{scale_denom}):")
    print(f"    Single-interval rational lower bound: d(mu_1, nu_1) >= {d1_lb} ({float(d1_lb):.8f}) > 0")
    print(f"    Exact W1(mu_1, nu_1)   = {str(w1_same_dec)[:28]}")
    print(f"    Exact W1(mu_1, nu_1^-) = {str(w1_flip_dec)[:28]}")
    print(f"    Exact d(mu_1, nu_1)    = {str(d1_dec)[:28]}")

    # Step 7: Explicit elementary upper bound K such that E_h <= K * h^{p+q} for all h in (0, 1]
    # mu_1 = A_1 * B_1 where A_1, B_1 are scaled by 1/scale_denom.
    xA1_dec = [x.eval_dec(tau_dec) / sc_dec for x in x_A]
    a_dec = [w.eval_dec(tau_dec) for w in a_wts]
    yB1_dec = [y.eval_dec(tau_dec) / sc_dec for y in y_B]
    b_dec = [w.eval_dec(tau_dec) for w in b_wts]

    TV_A = sum((abs(w) for w in a_dec), Decimal(0))
    TV_B = sum((abs(w) for w in b_dec), Decimal(0))  # = 1
    assert abs(TV_B - Decimal(1)) < Decimal("1e-70")
    M_q_A = sum((abs(w) * (abs(x) ** q_ord) for x, w in zip(xA1_dec, a_dec)), Decimal(0))
    M_p_B = sum((abs(w) * (abs(y) ** p_ord) for y, w in zip(yB1_dec, b_dec)), Decimal(0))
    _, cos1 = dec_sin_cos(Decimal(1))
    # |X - Y| <= TV_A^3 * 3 * TV_B^2 * (2 / p!) * M_p(|B_1|) * h^p
    # |X - Y_bar| <= TV_B^3 * 3 * TV_A^2 * (2 / q!) * M_q(|A_1|) * h^q
    # |Re X - Re Y| = |X-Y|*|X-Y_bar| / (2|X|) <= (C1 * C2) / (2 * cos(1)^3) * h^{p+q}
    C1 = (TV_A ** 3) * Decimal(3) * (Decimal(2) / Decimal(factorial(p_ord))) * M_p_B
    C2 = (TV_A ** 2) * Decimal(3) * (Decimal(2) / Decimal(factorial(q_ord))) * M_q_A
    K_bound = (C1 * C2) / (Decimal(2) * (cos1 ** 3))
    print(f"[9] Self-contained elementary bound E_h <= K * h^{pq} for all h in (0, 1]:")
    print(f"    ||A_1||_TV = {float(TV_A):.8f}, ||B_1||_TV = {float(TV_B):.8f}")
    print(f"    M_{q_ord}(|A_1|) = {float(M_q_A):.8e}, M_{p_ord}(|B_1|) = {float(M_p_B):.8e}")
    print(f"    C1 = {float(C1):.6e}, C2 = {float(C2):.6e}, K = {float(K_bound):.6e}")
    print(f"    ==> d(mu_h, nu_h)^{2 * n} / E_h >= ({float(d1_dec ** (2 * n) / K_bound):.6e}) * h^(-2) -> +infty as h -> 0+")

    # Step 8: 80-digit direct evaluation of P_mu - P_nu and T_mu - T_nu across h = 1, 1/2, ..., 1/32
    L_pq_mu1 = L_pq_diff.eval_dec(tau_dec) / (sc_dec ** pq)
    pred_half = abs(L_pq_mu1) / (Decimal(factorial(pq)) * (Decimal(2) ** pq))

    # Test grid of admissible 1D baseline pairs (s1, t1) with |s1|, |t1|, |s1+t1| <= 1
    # (Also covers 2D pairs since projections onto x-axis have |s1|<=|s|<=1, |t1|<=|t|<=1, |s1+t1|<=|s+t|<=1)
    test_pairs = [
        (Decimal(i) / Decimal(4), Decimal(j) / Decimal(4))
        for i in range(-4, 5)
        for j in range(-4, 5)
        if abs(i + j) <= 4
    ]
    print(f"[10] Direct 80-digit evaluation of P and T on {len(test_pairs)} admissible baselines (s1, t1):")
    prev_ratio = None
    for denom_h in [1, 2, 4, 8, 16, 32]:
        h = Decimal(1) / Decimal(denom_h)
        # Check P_mu(h * u) == P_nu(h * u) on u in {1/4, 1/2, 3/4, 1}
        max_dP = Decimal(0)
        for u_num in (1, 2, 3, 4):
            u = h * Decimal(u_num) / Decimal(4)
            rm, im = eval_V_PT(mu1_pts, mu1_wts, u)
            rn, in_ = eval_V_PT(nu1_pts, nu1_wts, u)
            dP = abs((rm * rm + im * im) - (rn * rn + in_ * in_))
            if dP > max_dP:
                max_dP = dP
        assert max_dP < Decimal("1e-72"), f"P mismatch: {max_dP}"

        # Evaluate T_mu(h/2, h/2) - T_nu(h/2, h/2) and grid max
        dT_half = abs(eval_T(mu1_pts, mu1_wts, h / 2, h / 2) - eval_T(nu1_pts, nu1_wts, h / 2, h / 2))
        max_dT = Decimal(0)
        for s1, t1 in test_pairs:
            val = abs(eval_T(mu1_pts, mu1_wts, h * s1, h * t1) - eval_T(nu1_pts, nu1_wts, h * s1, h * t1))
            if val > max_dT:
                max_dT = val
        assert max_dT <= K_bound * (h ** pq), "violated elementary upper bound!"
        ratio = ((d1_dec * h) ** (2 * n)) / max_dT
        if prev_ratio is not None:
            # Should grow by ~4x each time h halves!
            assert ratio > prev_ratio * Decimal("3.5"), f"ratio did not grow ~4x: {prev_ratio} -> {ratio}"
        prev_ratio = ratio
        print(
            f"    h=1/{denom_h:2d}: max|dP|={float(max_dP):.1e}, "
            f"|dT(h/2,h/2)|/h^{pq}={float(dT_half / (h ** pq)):.8e} (pred {float(pred_half):.8e}), "
            f"max|dT|/h^{pq}={float(max_dT / (h ** pq)):.6e} <= K, "
            f"d^{2 * n}/max|dT|={float(ratio):.4e}"
        )
    print(f"    PASSED ALL CHECKS FOR {name}!\n")


def main() -> None:
    if not __debug__:
        raise RuntimeError("Run with assertions enabled (do not pass -O)")
    getcontext().prec = 80

    # Main counterexample: n = 5 (r = 3, m = 4), p = 7, q = 5, p + q = 12 > 10
    # P_5(tau) = 40*tau^3 - 92*tau^2 - 290*tau + 27 = 0
    # s = (13 + 2*tau) / (14 - 20*tau)
    certify_cubic_counterexample(
        name="Theorem 1 (Main Disproof at n = 5)",
        m=4,
        mod_p=[F(27), F(-290), F(-92), F(40)],
        lo=F(9, 100),
        hi=F(91, 1000),
        scale_denom=4,
        s_num=[F(13), F(2)],
        s_den=[F(14), F(-20)],
    )

    # Extension counterexample: n = 6 (r = 3, m = 5), p = 9, q = 5, p + q = 14 > 12
    # P_6(tau) = 54*tau^3 - 195*tau^2 - 653*tau + 254 = 0
    # s = 5 / (7 - 6*tau)
    certify_cubic_counterexample(
        name="Theorem 2 (Extension Disproof at n = 6)",
        m=5,
        mod_p=[F(254), F(-653), F(-195), F(54)],
        lo=F(35503, 100000),
        hi=F(35504, 100000),
        scale_denom=5,
        s_num=[F(5)],
        s_den=[F(7), F(-6)],
    )

    print("ALL EXACT ALGEBRAIC AND 80-DIGIT NUMERICAL VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
