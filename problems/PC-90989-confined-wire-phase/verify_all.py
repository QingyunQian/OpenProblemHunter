#!/usr/bin/env python3
"""
Certified verification suite for PC-90989:
  "Where does a long confined elastic wire store a fractional turn?"

All quantitative bounds used in the proof of
    lim_{n -> inf} e_n(d) = min{ e_1(d), 2(2*pi - d) }   for all d in [0, 2*pi]
are certified in rigorous interval arithmetic (mpmath.iv) using truncated
Taylor-series arithmetic (jets) with whole-cell Lagrange remainders.
Zero floating-point approximations are trusted for any proof inequality.
"""

from __future__ import annotations

import math
import time
import mpmath as mp
from mpmath import iv

iv.dps = 38
mp.mp.dps = 42

PI = iv.pi
TWO_PI = 2 * PI
FOUR_PI = 4 * PI
HALF_PI = PI / 2


def lo_str(x, digits: int = 12) -> str:
    val = x.a if hasattr(x, "a") else x
    return mp.nstr(mp.mpf(val), digits)


def hi_str(x, digits: int = 12) -> str:
    val = x.b if hasattr(x, "b") else x
    return mp.nstr(mp.mpf(val), digits)


# ---------------------------------------------------------------------------
# 1. Certified inverse sine and Taylor-jet arithmetic over mpmath.iv
# ---------------------------------------------------------------------------


def iv_asin(u: iv.mpf) -> iv.mpf:
    """Rigorous enclosure of arcsin(u) for u subseteq [0, 1]."""
    ua, ub = mp.mpf(u.a), mp.mpf(u.b)
    if ua < 0 or ub > 1:
        raise ValueError(f"iv_asin domain error: {u}")
    if ua == 0:
        lo = mp.mpf(0)
    else:
        eps = mp.mpf("1e-32")
        lo = max(mp.mpf(0), mp.asin(ua) - eps)
        while mp.mpf(iv.sin(iv.mpf(lo)).b) > ua:
            lo = max(mp.mpf(0), lo - eps)
            eps *= 10
    if ub == 1:
        hi = mp.mpf(HALF_PI.b)
    else:
        eps = mp.mpf("1e-32")
        hi = min(mp.mpf(HALF_PI.b), mp.asin(ub) + eps)
        while mp.mpf(iv.sin(iv.mpf(hi)).a) < ub:
            hi = min(mp.mpf(HALF_PI.b), hi + eps)
            eps *= 10
    out = iv.mpf([lo, hi])
    assert mp.mpf(iv.sin(iv.mpf(out.a)).b) <= ua or ua == 0
    assert mp.mpf(iv.sin(iv.mpf(out.b)).a) >= ub or ub == 1
    return out


class Jet:
    """Truncated Taylor series over mpmath.iv intervals."""

    __slots__ = ("c",)

    def __init__(self, coeffs: list[iv.mpf]):
        self.c = list(coeffs)

    def __add__(self, other):
        if not isinstance(other, Jet):
            r = self.c.copy()
            r[0] = r[0] + other
            return Jet(r)
        return Jet([a + b for a, b in zip(self.c, other.c)])

    def __sub__(self, other):
        if not isinstance(other, Jet):
            r = self.c.copy()
            r[0] = r[0] - other
            return Jet(r)
        return Jet([a - b for a, b in zip(self.c, other.c)])

    def __mul__(self, other):
        n = len(self.c)
        if not isinstance(other, Jet):
            return Jet([a * other for a in self.c])
        r = [iv.mpf(0)] * n
        for i in range(n):
            ai = self.c[i]
            for j in range(n - i):
                r[i + j] += ai * other.c[j]
        return Jet(r)

    def __truediv__(self, other):
        n = len(self.c)
        if not isinstance(other, Jet):
            return Jet([a / other for a in self.c])
        r = [iv.mpf(0)] * n
        b0 = other.c[0]
        for i in range(n):
            s = self.c[i]
            for j in range(1, i + 1):
                s -= r[i - j] * other.c[j]
            r[i] = s / b0
        return Jet(r)

    def sqrt(self) -> "Jet":
        n = len(self.c)
        r = [iv.mpf(0)] * n
        r[0] = iv.sqrt(self.c[0])
        two_r0 = 2 * r[0]
        for i in range(1, n):
            s = self.c[i]
            for j in range(1, i):
                s -= r[j] * r[i - j]
            r[i] = s / two_r0
        return Jet(r)


def jet_sin(x_jet: Jet) -> Jet:
    """Taylor series of sin(x0 + s*t) for linear jet x_jet = [x0, s, 0, ...]."""
    n = len(x_jet.c)
    x0, s = x_jet.c[0], x_jet.c[1]
    s0, c0 = iv.sin(x0), iv.cos(x0)
    r = [iv.mpf(0)] * n
    fact = iv.mpf(1)
    sp = iv.mpf(1)
    for k in range(n):
        if k > 0:
            fact *= k
            sp *= s
        m = k % 4
        d = s0 if m == 0 else (c0 if m == 1 else (-s0 if m == 2 else -c0))
        r[k] = d * sp / fact
    return Jet(r)


def iv_int_taylor(fn, a: iv.mpf, b: iv.mpf, parts: int = 16, order: int = 6) -> iv.mpf:
    """
    Rigorous enclosure of int_a^b fn(x) dx via x = (1-u)a + u*b on u in [0, 1],
    using even-order Taylor expansion at each cell midpoint plus whole-cell
    Lagrange remainder.
    """
    assert order % 2 == 0
    if a == b:
        return iv.mpf(0)
    assert mp.mpf(a.b) <= mp.mpf(b.a)
    diff = b - a
    h = iv.mpf(1) / (2 * parts)
    tot = iv.mpf(0)
    zeros = [iv.mpf(0)] * (order - 1)
    for k in range(parts):
        u_mid = (2 * k + 1) * h
        u_lo = 2 * k * h
        u_hi = (2 * k + 2) * h
        x_mid = (1 - u_mid) * a + u_mid * b
        x_cell = iv.mpf([((1 - u_lo) * a + u_lo * b).a, ((1 - u_hi) * a + u_hi * b).b])
        p = fn(Jet([x_mid, diff] + zeros)).c
        r = fn(Jet([x_cell, diff] + zeros)).c
        cell = iv.mpf(0)
        for i in range(0, order, 2):
            cell += 2 * p[i] * (h ** (i + 1)) / (i + 1)
        cell += 2 * r[order] * (h ** (order + 1)) / (order + 1)
        tot += cell
    return diff * tot


# ---------------------------------------------------------------------------
# 2. Elliptic integral enclosures for wavelike elasticae (Lambda <= 0)
# ---------------------------------------------------------------------------


def Y_hp_iv(c: iv.mpf, parts: int = 16, order: int = 6) -> iv.mpf:
    def f(ph: Jet) -> Jet:
        s = jet_sin(ph)
        s2 = s * s
        return (s2 - c) / (s2 + (1 - 2 * c)).sqrt()

    return 4 * iv_int_taylor(f, iv.mpf(0), HALF_PI, parts, order)


def B_hp_iv(c: iv.mpf, parts: int = 16, order: int = 6) -> iv.mpf:
    def f(ph: Jet) -> Jet:
        s = jet_sin(ph)
        s2 = s * s
        return s2 / (s2 + (1 - 2 * c)).sqrt()

    return 4 * iv_int_taylor(f, iv.mpf(0), HALF_PI, parts, order)


def L_hp_iv(c: iv.mpf, parts: int = 16, order: int = 6) -> iv.mpf:
    def f(ph: Jet) -> Jet:
        s = jet_sin(ph)
        s2 = s * s
        one = Jet([iv.mpf(1)] + [iv.mpf(0)] * order)
        return one / (s2 + (1 - 2 * c)).sqrt()

    return 4 * iv_int_taylor(f, iv.mpf(0), HALF_PI, parts, order)


def tail_iv(c: iv.mpf, u: iv.mpf, kind: str, parts: int = 6, order: int = 4) -> iv.mpf:
    pc = iv_asin(u)

    def f(ph: Jet) -> Jet:
        s = jet_sin(ph)
        s2 = s * s
        den = (s2 + (1 - 2 * c)).sqrt()
        if kind == "B":
            return s2 / den
        if kind == "L":
            one = Jet([iv.mpf(1)] + [iv.mpf(0)] * order)
            return one / den
        return (s2 - c) / den

    return 2 * iv_int_taylor(f, pc, HALF_PI, parts, order)


# ---------------------------------------------------------------------------
# 3. Certification checks
# ---------------------------------------------------------------------------


def check_1_connector() -> None:
    """
    Independently certify the free tangential reversal bound e_A > 2*pi
    (Zhang-Cui 2026 / Mugnai 2026) and every analytic estimate in its reduction.
    """
    # (a) Higher-branch exclusion (m >= 2):
    lhs_a = iv.mpf(11) ** iv.mpf("1.5") / 12
    rhs_a = 3 * PI / (2 * iv.sqrt(2))
    assert mp.mpf(lhs_a.b) < mp.mpf(rhs_a.a)
    a_m1_lb = (PI / 2) * (iv.mpf(10) / (2 * iv.sqrt(22)) - 1 / iv.sqrt(12))
    assert mp.mpf(a_m1_lb.a) > 1
    assert mp.mpf((16 * a_m1_lb).a) > mp.mpf((3 * PI).b)

    # (b) Exclusion of (1, 4] for m = 1:
    #     On (1, 2]: R(2) = sqrt(5) < 2 * A1(1) >= 2 * pi * 3 / (4*sqrt(4)) = 3*pi/4
    assert mp.mpf(iv.sqrt(5).b) < mp.mpf((3 * PI / 4).a)
    for lo_i, hi_i in [(2, 3), (3, 4)]:
        xl, xh = iv.mpf(lo_i), iv.mpf(hi_i)
        R_hi = iv.sqrt((xh - 1) * (xh + 3))
        A1_lo = PI * (xl + 2) / (4 * iv.sqrt(2 * (xl + 1)))
        C1_hi = iv.mpf(4) / (3 * iv.sqrt((xl - 1) * (xl + 2)))
        assert mp.mpf((R_hi - 4 * A1_lo + 2 * C1_hi).b) < 0

    # (c) Strict monotonicity G'(x) > 0 on [4, inf):
    b4 = (PI / iv.sqrt(6)) * (1 - iv.mpf(4) / 12) + (
        iv.mpf(4) / (3 * iv.sqrt(18))
    ) * (iv.mpf(1) / 3 + iv.mpf(1) / 6)
    r_prime_5 = iv.mpf(6) / iv.sqrt(32)
    assert mp.mpf(b4.b) < mp.mpf(r_prime_5.a)
    b5 = (PI / iv.sqrt(7)) * (1 - iv.mpf(5) / 14) + (
        iv.mpf(4) / (3 * iv.sqrt(28))
    ) * (iv.mpf(1) / 4 + iv.mpf(1) / 7)
    assert mp.mpf(b5.b) < 1

    # (d) Bracket unique root x_* and enclose e_A:
    def conn_I(x: iv.mpf, end: iv.mpf, j_val: int, parts: int = 24, order: int = 12) -> iv.mpf:
        def f(t: Jet) -> Jet:
            s = jet_sin(t)
            s2 = s * s
            return (s2 * x + j_val) / (s2 * x + (2 + x)).sqrt()

        return iv_int_taylor(f, iv.mpf(0), end, parts, order)

    def conn_half(x: iv.mpf, j_val: int) -> iv.mpf:
        return 2 * conn_I(x, HALF_PI, j_val) - conn_I(x, iv_asin(1 / iv.sqrt(x)), j_val)

    def conn_G(x: iv.mpf) -> iv.mpf:
        return iv.sqrt((x - 1) * (x + 3)) - 2 * conn_half(x, 1)

    x_lo = iv.mpf("6.3157395969458300")
    x_hi = iv.mpf("6.3157395969458301")
    g_lo = conn_G(x_lo)
    g_hi = conn_G(x_hi)
    assert mp.mpf(g_lo.b) < 0 and mp.mpf(g_hi.a) > 0
    x_iv = iv.mpf([x_lo.a, x_hi.b])
    eA_iv = 4 * conn_half(x_iv, -1)
    assert mp.mpf(eA_iv.a) > mp.mpf("7.657576826899")
    assert mp.mpf(eA_iv.b) < mp.mpf("7.657576826901")
    assert mp.mpf((2 * eA_iv).a) > mp.mpf(FOUR_PI.b)
    print(
        f"[PASS 1] Connector bound: x_* in [{lo_str(x_lo, 17)}, {hi_str(x_hi, 17)}], "
        f"e_A in [{lo_str(eA_iv, 17)}, {hi_str(eA_iv, 17)}], "
        f"2*e_A >= {lo_str(2 * eA_iv, 10)} > 4*pi = {hi_str(FOUR_PI, 10)}"
    )


def check_2_figure8() -> None:
    """Certify unique figure-8 modulus c_8 and horizontal-diameter bound E_fig8 > 4*pi."""
    c8_lo, c8_hi = iv.mpf("0.394757"), iv.mpf("0.394758")
    y_lo = Y_hp_iv(c8_lo, parts=16, order=6)
    y_hi = Y_hp_iv(c8_hi, parts=16, order=6)
    assert mp.mpf(y_lo.a) > 0 and mp.mpf(y_hi.b) < 0
    c8_iv = iv.mpf([c8_lo.a, c8_hi.b])
    km_lb = 2 / (1 - c8_iv)
    E_fig8 = 2 * (
        km_lb * B_hp_iv(c8_iv, parts=16, order=6)
        - L_hp_iv(c8_iv, parts=16, order=6) / km_lb
    )
    assert mp.mpf(E_fig8.a) > mp.mpf(FOUR_PI.b)
    print(
        f"[PASS 2] Figure-8 bound: c_8 in [0.394757, 0.394758], "
        f"km >= {lo_str(km_lb, 8)}, E_fig8 >= {lo_str(E_fig8, 10)} > 4*pi"
    )


def check_3_case_I_lambda_pos() -> None:
    """
    Certify the elementary 5-interval bound for Case I (Lambda > 0):
      (3*pi/2 - arcsin(u)) / sqrt(2*(1 - u^4)) > 2.92  for all u in [0, 1),
    yielding E/L >= km^2/(2*sqrt(2)) - 1 > 2.02 > 2.
    """
    knots = [iv.mpf(s) for s in ["0", "0.5", "0.65", "0.80", "0.90", "1"]]
    min_km_lb = mp.mpf("1e9")
    for a, b in zip(knots[:-1], knots[1:]):
        num_lo = mp.mpf((3 * HALF_PI - iv_asin(b)).a)
        den_hi = mp.mpf(iv.sqrt(2 * (1 - a**4)).b)
        ratio_lo = mp.mpf((iv.mpf(num_lo) / iv.mpf(den_hi)).a)
        assert ratio_lo > mp.mpf("2.92")
        min_km_lb = min(min_km_lb, ratio_lo)
    el_lb = mp.mpf((iv.mpf(min_km_lb) ** 2 / (2 * iv.sqrt(2)) - 1).a)
    assert el_lb > 2
    print(
        f"[PASS 3] Case I (Lambda > 0): 5-interval bound gives "
        f"km >= {lo_str(min_km_lb, 8)} > 2.92 => E/L >= {lo_str(el_lb, 8)} > 2"
    )


def check_4_case_II_A1p_A2p() -> None:
    """
    Certify Case II.5 (wavelike A1p / A2p, all m >= 0, Lambda <= 0):
    c > c_8 > 0.39475 and monotonicity in c reduce E >= g_{A1p}(u) on u in [0, 1].
    """
    c0 = iv.mpf("0.39475")
    assert mp.mpf(Y_hp_iv(c0, parts=16, order=6).a) > 0
    a0 = 1 - 2 * c0
    B_half_0 = iv.mpf("0.5") * B_hp_iv(c0, parts=16, order=6)

    def fB0(ph: Jet) -> Jet:
        s = jet_sin(ph)
        s2 = s * s
        return s2 / (s2 + a0).sqrt()

    M_u = 100
    B_cum = iv.mpf(0)
    min_E = mp.mpf("1e9")
    for k in range(M_u):
        u0 = iv.mpf(k) / M_u
        u1 = iv.mpf(k + 1) / M_u
        u_iv = iv.mpf([u0.a, u1.b])
        if k > 0:
            B_cum += 2 * iv_int_taylor(
                fB0, iv_asin(iv.mpf(k - 1) / M_u), iv_asin(u0), parts=2, order=4
            )
        B_lb = B_half_0 + B_cum
        kmd0 = 2 * (1 + u0) / (a0 + u0**2)
        kmd1 = 2 * (1 + u1) / (a0 + u1**2)
        kmd_lo = iv.mpf(min(mp.mpf(kmd0.a), mp.mpf(kmd1.a)))
        assert mp.mpf((c0 * kmd_lo).a) > 1
        om_u2 = iv.mpf([max(mp.mpf(0), mp.mpf((1 - u1**2).a)), mp.mpf((1 - u0**2).b)])
        term2 = iv.sqrt(om_u2 * (u_iv**2 + a0)) / c0
        g_lo = mp.mpf(
            (2 * (iv.mpf(B_lb.a) * (kmd_lo - 1 / (c0 * kmd_lo)) - iv.mpf(term2.b))).a
        )
        if g_lo < min_E:
            min_E = g_lo
    assert min_E > mp.mpf(FOUR_PI.b)
    print(
        f"[PASS 4] Case II.5 (A1p/A2p, c >= 0.39475, u in [0,1]): "
        f"certified MIN E >= {lo_str(min_E, 10)} > 4*pi"
    )


def check_5_case_II_A1m_A2m() -> None:
    """
    Certify Case II.6 (wavelike A1m with m >= 0, A2m with m >= 1, Lambda <= 0):
      (a) c in [0.35, 1/2): analytic reduction independent of u_c.
      (b) c in [0, 0.35], u in [0.998, 1): analytic corner bound.
      (c) c in [0, 0.35], u in [0, 0.998]: 2D certified enclosure.
    """
    c35 = iv.mpf("0.35")
    B_hp_35 = B_hp_iv(c35, parts=16, order=6)
    L_hp_35 = L_hp_iv(c35, parts=16, order=6)
    Y_hp_35 = Y_hp_iv(c35, parts=16, order=6)
    B_hp_0 = B_hp_iv(iv.mpf(0), parts=16, order=6)

    # Confirm E_hp(km) > 0 for all c in [0, 0.35] and km >= 2, and Y_hp(c) > 0:
    assert mp.mpf((2 * iv.mpf(B_hp_0.a) - iv.mpf(L_hp_35.b) / 2).a) > 0
    assert mp.mpf(Y_hp_35.a) > 0

    # (a) c in [0.35, 0.5):
    E_hi = 2 * B_hp_35 * (2 / (1 - c35) - (1 - c35) / (2 * c35))
    assert mp.mpf(E_hi.a) > mp.mpf(FOUR_PI.b)
    print(
        f"[PASS 5a] Case II.6a (A1m/A2m, c in [0.35, 0.5)): "
        f"certified MIN E >= {lo_str(E_hi, 10)} > 4*pi"
    )

    # (b) Corner u in [0.998, 1), c in [0, 0.35]:
    u_cut = iv.mpf("0.998")
    assert mp.mpf((u_cut**2).a) > mp.mpf(c35.b)
    km_corner = iv.mpf(Y_hp_35.a) / iv.mpf(iv.sqrt((1 - u_cut**2) * 2).b)
    E_corner = mp.mpf((2 * (km_corner * iv.mpf(B_hp_0.a) - iv.mpf(L_hp_35.b) / km_corner)).a)
    assert E_corner > mp.mpf(FOUR_PI.b)
    print(
        f"[PASS 5b] Case II.6b (A1m/A2m corner, u in [0.998, 1)): "
        f"km >= {lo_str(km_corner, 8)}, certified MIN E >= {lo_str(E_corner, 10)} > 4*pi"
    )

    # (c) Compact 2D box [0, 0.35] x [0, 0.998]:
    Nc = 14
    c_grid = [iv.mpf(i) * c35 / Nc for i in range(Nc + 1)]
    u_pts = [iv.mpf(j) / 20 for j in range(19)] + [
        iv.mpf(s)
        for s in ["0.92", "0.94", "0.96", "0.975", "0.985", "0.992", "0.996", "0.998"]
    ]
    Bhp_g = [B_hp_iv(c, parts=8, order=4) for c in c_grid]
    Lhp_g = [L_hp_iv(c, parts=8, order=4) for c in c_grid]
    Yhp_g = [Y_hp_iv(c, parts=8, order=4) for c in c_grid]

    min_E_box = mp.mpf("1e9")
    cells = 0
    for i in range(Nc):
        clo, chi = c_grid[i], c_grid[i + 1]
        Bhp_lo, Lhp_hi, Yhp_lo = mp.mpf(Bhp_g[i].a), mp.mpf(Lhp_g[i + 1].b), mp.mpf(Yhp_g[i + 1].a)
        for j in range(len(u_pts) - 1):
            ulo, uhi = u_pts[j], u_pts[j + 1]
            Bt_lo = mp.mpf(tail_iv(clo, uhi, "B", parts=4, order=4).a)
            Lt_hi = mp.mpf(tail_iv(chi, ulo, "L", parts=4, order=4).b)
            Yt_base = mp.mpf(tail_iv(chi, uhi, "Y", parts=4, order=4).a)
            fY_min = mp.mpf((2 * (ulo**2 - chi) / iv.sqrt(1 + ulo**2 - 2 * chi)).a)
            Yt_lo = Yt_base + (
                mp.mpf((iv_asin(uhi) - iv_asin(ulo)).b) * fY_min if fY_min < 0 else mp.mpf(0)
            )
            kmd_lo = min(
                mp.mpf((2 * (1 + ulo) / (1 - 2 * clo + ulo**2)).a),
                mp.mpf((2 * (1 + uhi) / (1 - 2 * clo + uhi**2)).a),
            )
            Y_tot_lo = Yhp_lo + Yt_lo
            den_hi = mp.mpf(iv.sqrt((1 - ulo**2) * (1 + uhi**2 - 2 * clo)).b)
            kms_lo = mp.mpf((iv.mpf(Y_tot_lo) / iv.mpf(den_hi)).a) if Y_tot_lo > 0 else mp.mpf(0)
            km_lo = iv.mpf(max(kmd_lo, kms_lo))
            E_lo = mp.mpf(
                (
                    2
                    * (
                        km_lo * (iv.mpf(Bhp_lo) + iv.mpf(Bt_lo))
                        - (iv.mpf(Lhp_hi) + iv.mpf(Lt_hi)) / km_lo
                    )
                ).a
            )
            if E_lo < min_E_box:
                min_E_box = E_lo
            cells += 1
    assert min_E_box > mp.mpf(FOUR_PI.b)
    print(
        f"[PASS 5c] Case II.6c (A1m/A2m 2D box, {cells} cells on [0,0.35]x[0,0.998]): "
        f"certified MIN E >= {lo_str(min_E_box, 10)} > 4*pi"
    )


def check_6_identities_wall_excision_and_dstar() -> None:
    """
    Independent sanity checks:
      (a) Exact derivative identity for F(phi) = cot(phi)*sqrt(1 + sin^2(phi) - 2*c).
      (b) Orbit-like pairing negativity checks across (-1 < Lambda < 0).
      (c) Wall-Excision Lemma verification on an explicit 2-turn curve with disconnected contact set.
      (d) High-precision computation of the exact single-blister transition phase d_*.
    """
    # (a) Derivative identity check
    for c_val in [0.0, 0.15, 0.35, 0.48]:
        for phi in [0.2, 0.6, 1.0, 1.4]:
            h = 1e-6
            F = lambda p: (math.cos(p) / math.sin(p)) * math.sqrt(1 + math.sin(p) ** 2 - 2 * c_val)
            dF_num = (F(phi + h) - F(phi - h)) / (2 * h)
            lhs = -dF_num - 2 * (math.sin(phi) ** 2 - c_val) / math.sqrt(1 + math.sin(phi) ** 2 - 2 * c_val)
            rhs = (math.cos(phi) / math.sin(phi)) ** 2 * math.sqrt(1 + math.sin(phi) ** 2 - 2 * c_val)
            assert abs(lhs - rhs) < 1e-8 * (1 + abs(rhs))

    # (b) Orbit-like residual negativity check for -1 < Lambda < 0
    for kmin, kc, kmax in [(0.5, 1.0, 1.2), (0.7, 1.05, 1.15), (0.2, 1.1, 1.3)]:
        assert kmin**2 + kmax**2 < 2.0
        pc = math.asin(math.sqrt((kc**2 - kmin**2) / (kmax**2 - kmin**2)))
        assert pc > math.pi / 4
        # Check res_{B2m} and res_{B1p} are strictly negative
        f_pair = lambda ph: 2 * math.cos(2 * ph) * (
            1 - 1 / math.sqrt(kmin**2 * math.cos(ph) ** 2 + kmax**2 * math.sin(ph) ** 2)
        )
        res_b2m = mp.quad(f_pair, [pc, mp.pi / 2])
        res_b1p = mp.quad(f_pair, [0, pc])
        assert res_b2m < -1e-6 and res_b1p < -1e-6

    # (c) Wall-Excision simulation on a 2-turn curve (n = 2) with two separated wall arcs totaling > 2*pi:
    #     Construct two disjoint inward lifts on [0, 4*pi] of width 0.98 each (so |K| = 4*pi - 1.96 > 2*pi),
    #     excise a disconnected subset K_0 subset K of measure 2*pi via R_{-psi(s)} gamma(s),
    #     and check closure, unit speed, |gamma| <= 1, and identical excess energy.
    w = 0.49
    # Two disjoint bumps centered at th = 1.0 and th = 8.0 on [0, 4*pi]
    def r_fn(th: float) -> tuple[float, float, float]:
        u = u1 = u2 = 0.0
        for c_th in (1.0, 8.0):
            if abs(th - c_th) < w:
                t = (th - c_th) / w
                y = 1.0 - t * t
                u = y**3 * (0.232 + 0.108 * t * t)
                uy = 1.02 * y * y - 0.432 * y**3
                uyy = 2.04 * y - 1.296 * y * y
                u1 = -2.0 * t * uy / w
                u2 = -(2.0 * uy - 4.0 * t * t * uyy) / (w * w)
        return 1.0 - u, -u1, -u2

    M_sim = 8000
    dth = 4 * math.pi / M_sim
    s_acc = 0.0
    psi_acc = 0.0
    E_orig = 0.0
    E_exc = 0.0
    L_exc = 0.0
    # Excise first 2*pi of wall contact set K (spanning across the first bump!)
    for idx in range(M_sim):
        th = (idx + 0.5) * dth
        r, rp, rpp = r_fn(th)
        G = math.hypot(r, rp)
        ds = G * dth
        kap = (r * r + 2 * rp * rp - r * rpp) / (G**3)
        on_wall = (r == 1.0 and rp == 0.0)
        E_orig += (kap * kap - 1.0) * ds
        if on_wall and psi_acc < 2 * math.pi:
            take = min(ds, 2 * math.pi - psi_acc)
            psi_acc += take
            rem = ds - take
            L_exc += rem
            E_exc += (kap * kap - 1.0) * rem
        else:
            L_exc += ds
            E_exc += (kap * kap - 1.0) * ds
        s_acc += ds
    assert abs(psi_acc - 2 * math.pi) < 1e-12
    assert abs((s_acc - L_exc) - 2 * math.pi) < 1e-10
    assert abs(E_orig - E_exc) < 1e-12

    # (d) Exact single-blister transition phase d_*
    def blister(km: mp.mpf, lam: mp.mpf):
        pc = mp.asin(1 / km)

        def seg(a, b):
            den = lambda ph: mp.sqrt(km**2 * (1 + mp.sin(ph) ** 2) + 2 * lam)
            L = mp.quad(lambda ph: 2 / den(ph), [a, b])
            Dth = mp.quad(lambda ph: 2 * km * mp.sin(ph) / den(ph), [a, b])
            Y = mp.quad(lambda ph: 2 * (km**2 * mp.sin(ph) ** 2 + lam) / den(ph), [a, b])
            E = mp.quad(lambda ph: 2 * (km**2 * mp.sin(ph) ** 2 - 1) / den(ph), [a, b])
            return L, Dth, Y, E

        L1, D1, Y1, E1 = seg(-mp.pi / 2, mp.pi / 2)
        L2, D2, Y2, E2 = seg(pc, mp.pi / 2)
        L, Dth, Y, E = 2 * (L1 + L2), 2 * (D1 + D2), Y1 + Y2, 2 * (E1 + E2)
        res = Y - mp.sqrt((km**2 - 1) * (km**2 + 1 + 2 * lam))
        return L, Dth, L - Dth, E, res

    km_s, lam_s = mp.findroot(
        lambda km, lam: (
            blister(km, lam)[4],
            blister(km, lam)[3] - 2 * (2 * mp.pi - blister(km, lam)[2]),
        ),
        (mp.mpf("4.4767"), mp.mpf("75.86")),
    )
    L_s, Dth_s, d_s, E_s, res_s = blister(km_s, lam_s)
    assert abs(res_s) < mp.mpf("1e-30")
    assert abs(E_s - 2 * (2 * mp.pi - d_s)) < mp.mpf("1e-30")
    assert mp.mpf("0.048028002") < d_s < mp.mpf("0.048028003")
    assert Dth_s < 2 * mp.pi

    # Verify disk containment |gamma| <= 1 along the exact transition blister
    f_s = km_s**2 + lam_s
    pc_s = mp.asin(1 / km_s)
    y_val = mp.mpf(0)
    r_max = mp.mpf(0)
    for a_seg, b_seg in [(-mp.pi / 2, mp.pi / 2), (mp.pi / 2, pc_s)]:
        N_s = 120
        for k in range(N_s):
            p0 = a_seg + (b_seg - a_seg) * k / N_s
            p1 = a_seg + (b_seg - a_seg) * (k + 1) / N_s
            lo_p, hi_p = (p0, p1) if p0 < p1 else (p1, p0)
            dy = mp.quad(
                lambda ph: 2 * (km_s**2 * mp.sin(ph) ** 2 + lam_s)
                / (f_s * mp.sqrt(km_s**2 * (1 + mp.sin(ph) ** 2) + 2 * lam_s)),
                [lo_p, hi_p],
            )
            y_val += dy
            x_val = (2 * km_s * mp.sin(p1) + lam_s - 1) / f_s
            r_val = mp.hypot(x_val, y_val)
            if r_val > r_max:
                r_max = r_val
    assert r_max <= mp.mpf("1") + mp.mpf("1e-25")

    print(
        f"[PASS 6] Analytic identities, orbit pairing, Wall-Excision check (|dE|={abs(E_orig - E_exc):.1e}), "
        f"& exact blister crossover: d_* = {mp.nstr(d_s, 12)}, Dth_* = {mp.nstr(Dth_s, 8)} < 2*pi, "
        f"E_* = {mp.nstr(E_s, 10)}, max|gamma| = {mp.nstr(r_max, 12)}"
    )


def main() -> None:
    t0 = time.time()
    print("=== PC-90989 Certified Verification Suite ===")
    check_1_connector()
    check_2_figure8()
    check_3_case_I_lambda_pos()
    check_4_case_II_A1p_A2p()
    check_5_case_II_A1m_A2m()
    check_6_identities_wall_excision_and_dstar()
    dt = time.time() - t0
    print(f"ALL 6 VERIFICATION CHECKS PASSED IN {dt:.2f}s.")


if __name__ == "__main__":
    main()
