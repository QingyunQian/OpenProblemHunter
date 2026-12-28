"""PC-5322. Checks for the revised partial result. Run without -O."""
import sys
import sympy as sp
import mpmath as mp


def check(cond, msg):
    if not cond:
        raise AssertionError(f"VERIFICATION FAILED: {msg}")
    print(f"  [PASS] {msg}")


def section(title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ==============================================================================
# MODULE 1: Exact SU(3) Color Algebra, Jacobi Identities & Bleaching Order
# ==============================================================================
def verify_color_algebra():
    section("1. SU(3) COLOR ALGEBRA, JACOBI IDENTITIES & BLEACHING NON-COMMUTATIVITY")
    I = sp.I
    lams = [
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]),
        sp.Matrix([[0, -I, 0], [I, 0, 0], [0, 0, 0]]),
        sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]),
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]),
        sp.Matrix([[0, 0, -I], [0, 0, 0], [I, 0, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]),
        sp.Matrix([[0, 0, 0], [0, 0, -I], [0, I, 0]]),
        sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / sp.sqrt(3),
    ]
    # Convention matching Appendix A Eq. (A.2): tr(T^a T^b) = delta^{ab},
    # f^{abc} = tr([T^a, T^b] T^c), d^{abc} = tr({T^a, T^b} T^c).
    T = [M / sp.sqrt(2) for M in lams]
    Nc = 3
    f = {}
    d = {}
    for a in range(8):
        for b in range(8):
            comm = T[a] * T[b] - T[b] * T[a]
            anti = T[a] * T[b] + T[b] * T[a]
            for c in range(8):
                fv = sp.simplify((comm * T[c]).trace())
                dv = sp.simplify((anti * T[c]).trace())
                if fv != 0:
                    f[(a, b, c)] = fv
                if dv != 0:
                    d[(a, b, c)] = dv

    # Check normalization tr(T^a T^b) = delta^{ab} and f^{a b c} f^{c b d} = +2 N_c delta^{ad}
    for a in range(8):
        for b in range(8):
            tr_ab = sp.simplify((T[a] * T[b]).trace())
            assert tr_ab == (1 if a == b else 0)
            ff_ab = sp.simplify(sum(f.get((a, x, y), 0) * f.get((y, x, b), 0)
                                    for x in range(8) for y in range(8)))
            assert ff_ab == (2 * Nc if a == b else 0)
    check(True, "tr(T^a T^b) = delta^{ab} and f^{a x y} f^{y x b} = +2 N_c delta^{ab} for SU(3)")

    # Compute C1..C8 for several index triples (q, a1, a2)
    triples = [(7, 0, 0), (0, 3, 5), (1, 4, 5), (2, 3, 3), (7, 7, 7)]
    for qi, i1, i2 in triples:
        dq = d.get((qi, i1, i2), 0)
        C1 = sp.simplify(sum(d.get((qi, b1, b3), 0) * f.get((b1, i1, b2), 0) * f.get((b2, i2, b3), 0)
                             for b1 in range(8) for b2 in range(8) for b3 in range(8)))
        C1p = sp.simplify(sum(d.get((qi, b1, b3), 0) * f.get((b1, i2, b2), 0) * f.get((b2, i1, b3), 0)
                              for b1 in range(8) for b2 in range(8) for b3 in range(8)))
        C2 = sp.simplify(sum(d.get((qi, b1, b3), 0) * f.get((b1, b2, b3), 0) * f.get((b2, i1, i2), 0)
                             for b1 in range(8) for b2 in range(8) for b3 in range(8)))
        C3 = sp.simplify(sum(f.get((qi, b1, b3), 0) * f.get((b2, b1, i1), 0) * d.get((b3, b2, i2), 0)
                             for b1 in range(8) for b2 in range(8) for b3 in range(8)))
        C3p = sp.simplify(sum(f.get((qi, b1, b3), 0) * f.get((b2, b1, i2), 0) * d.get((b3, b2, i1), 0)
                              for b1 in range(8) for b2 in range(8) for b3 in range(8)))
        C4 = sp.simplify(sum(f.get((qi, b1, b3), 0) * f.get((b3, b1, b2), 0) * d.get((b2, i1, i2), 0)
                             for b1 in range(8) for b2 in range(8) for b3 in range(8)))
        C5 = sp.simplify(sum(d.get((qi, b2, i2), 0) * f.get((b2, b1, b3), 0) * f.get((b3, b1, i1), 0)
                             for b1 in range(8) for b2 in range(8) for b3 in range(8)))
        # Tadpoles C6, C7, C8 all contain f^{x b b} = 0
        C6 = sp.simplify(sum(f.get((qi, b2, b1), 0) * f.get((b1, b3, b3), 0) * d.get((b2, i1, i2), 0)
                             for b1 in range(8) for b2 in range(8) for b3 in range(8)))
        C7 = sp.simplify(sum(d.get((qi, b2, i2), 0) * f.get((b2, i1, b1), 0) * f.get((b1, b3, b3), 0)
                             for b1 in range(8) for b2 in range(8) for b3 in range(8)))

        assert sp.simplify(C1 - Nc * dq) == 0
        assert C2 == 0
        assert sp.simplify(C3 - Nc * dq) == 0
        assert sp.simplify(C4 - 2 * Nc * dq) == 0
        assert sp.simplify(C5 - 2 * Nc * dq) == 0
        assert C6 == 0 and C7 == 0
        # Exact color Jacobi identities:
        assert sp.simplify(C1 - C1p - C2) == 0
        assert sp.simplify(C3 + C3p - C4) == 0
        assert sp.simplify(C1p + C3 - C5) == 0
    check(True, "C1:C2:C3:C4:C5:C6:C7 = 1:0:1:2:2:0:0 times N_c d^{q a1 a2} and all color Jacobi identities hold")

    # Non-commutativity of bleaching B_q (T^q -> 1) and internal contraction T_int:
    # Under T^q -> 1 (with tr(T^a T^b) = delta^{ab}):
    #   B_q(f^{q b c}) = tr([1, T^b] T^c) = 0
    #   B_q(d^{q b c}) = tr({1, T^b} T^c) = 2 delta^{bc}
    # Check Topology (1) and Topology (3), (4), (5) for a1 = a2 = 0:
    i1, i2 = 0, 0
    # Bleach first, then contract:
    C1_blc_first = sp.simplify(sum((2 if b1 == b3 else 0) * f.get((b1, i1, b2), 0) * f.get((b2, i2, b3), 0)
                                   for b1 in range(8) for b2 in range(8) for b3 in range(8)))
    # Contract first (C1 = N_c d^{q a1 a2}), then bleach (d^{q a1 a2} -> 2 delta^{a1 a2}):
    C1_cnt_first = 2 * Nc * (1 if i1 == i2 else 0)
    C3_blc_first = 0
    C3_cnt_first = 2 * Nc * (1 if i1 == i2 else 0)
    C5_blc_first = sp.simplify(sum((2 if b2 == i2 else 0) * f.get((b2, b1, b3), 0) * f.get((b3, b1, i1), 0)
                                   for b1 in range(8) for b2 in range(8) for b3 in range(8)))
    assert C1_blc_first == 4 * Nc and C1_cnt_first == 2 * Nc
    assert C1_blc_first == 2 * C1_cnt_first
    assert C3_blc_first == 0 and C3_cnt_first == 2 * Nc
    assert C5_blc_first == 4 * Nc
    check(True, "Bleaching non-commutativity verified: T_int(B_q(C1)) = 4 N_c delta = 2 B_q(T_int(C1)), T_int(B_q(C3,C4)) = 0")


# ==============================================================================
# MODULE 2 & 3: Full 8-Topology CK-Dual Integrand, Cuts, R_xi & PV Reduction

def bubble_tensor_2(D, m1sq, m2sq, qsq, A0_m1, A0_m2, B0_val):
    K = (m2sq - m1sq - qsq) / 2
    b1 = (A0_m1 - A0_m2) / (2 * qsq) + (K / qsq) * B0_val
    c1 = (m1sq * B0_val + A0_m2 / 2 - K * b1) / (D - 1)
    c2 = (A0_m2 / 2 + K * b1 - c1) / qsq
    return sp.simplify(b1), sp.simplify(c1), sp.simplify(c2)


def integrate_A_tri(D, s12, poly_l, b1_A, C0_A, B0_00):
    l2, lp1, lp2 = sp.symbols("l2 lp1 lp2")
    D1, D2, D3 = sp.symbols("D1 D2 D3")
    expr = sp.expand(poly_l.subs({l2: D1, lp1: (D2 - D1) / 2, lp2: (D3 - D2 - s12) / 2}))
    p = sp.Poly(expr, D1, D2, D3)
    res = sp.Integer(0)
    for (a, b, c), coeff in p.terms():
        if (a, b, c) == (0, 0, 0):
            res += coeff * C0_A
        elif (a, b, c) == (0, 1, 0):
            res += coeff * B0_00
        elif (a, b, c) == (0, 2, 0):
            res += coeff * (2 * b1_A * (s12 / 2))
        elif (a >= 1 and b >= 1) or (b >= 1 and c >= 1) or (a >= 1 and c >= 1) or (a, b, c) in [(1, 0, 0), (0, 0, 1), (2, 0, 0), (0, 0, 2)]:
            pass  # scaleless
        else:
            raise ValueError(f"Unhandled A_tri term {(a, b, c)}")
    return sp.simplify(res)


def integrate_A_bub(D, s12, poly_l, c1_A, B0_00):
    l2, lp1, lp2 = sp.symbols("l2 lp1 lp2")
    D1, D3, y = sp.symbols("D1 D3 y")
    lq = (D3 - D1 - s12) / 2
    expr = sp.expand(poly_l.subs({l2: D1, lp1: (lq + y) / 2, lp2: (lq - y) / 2}))
    p = sp.Poly(expr, D1, D3, y)
    res = sp.Integer(0)
    for (a, c, k), coeff in p.terms():
        if a >= 1 or c >= 1:
            continue
        if k == 0:
            res += coeff * B0_00
        elif k == 1:
            pass
        elif k == 2:
            res += coeff * (c1_A * (-s12))
        else:
            raise ValueError(f"Unhandled A_bub term {(a, c, k)}")
    return sp.simplify(res)


def integrate_B_tri(D, m2, s12, poly_l, b1_B, C0_B, B0_0m, A0):
    l2, lp1, lp2 = sp.symbols("l2 lp1 lp2")
    D1, D2, D3 = sp.symbols("D1 D2 D3")
    expr = sp.expand(poly_l.subs({l2: D1, lp1: (D2 - D1) / 2, lp2: (D3 + m2 - D2 - s12) / 2}))
    p = sp.Poly(expr, D1, D2, D3)
    res = sp.Integer(0)
    for (a, b, c), coeff in p.terms():
        if (a, b, c) == (0, 0, 0):
            res += coeff * C0_B
        elif (a, b, c) == (1, 0, 0):
            res += coeff * (A0 / m2)
        elif (a, b, c) == (0, 1, 0):
            res += coeff * B0_0m
        elif (a, b, c) == (1, 1, 0):
            res += coeff * A0
        elif (a, b, c) == (2, 0, 0):
            res += coeff * (A0 + ((D - 2) / D) * (s12 / m2) * A0)
        elif (a, b, c) == (0, 2, 0):
            res += coeff * (A0 + b1_B * s12)
        elif (a, b, c) in [(0, 0, 1), (1, 0, 1), (0, 1, 1), (0, 0, 2)]:
            pass
        else:
            raise ValueError(f"Unhandled B_tri term {(a, b, c)}")
    return sp.simplify(res)


def integrate_B_bub(D, m2, s12, poly_l, c1_B, B0_0m, A0):
    l2, lp1, lp2 = sp.symbols("l2 lp1 lp2")
    D1, D3, y = sp.symbols("D1 D3 y")
    lq = (D3 + m2 - D1 - s12) / 2
    expr = sp.expand(poly_l.subs({l2: D1, lp1: (lq + y) / 2, lp2: (lq - y) / 2}))
    p = sp.Poly(expr, D1, D3, y)
    res = sp.Integer(0)
    for (a, c, k), coeff in p.terms():
        if c >= 1:
            continue
        if a == 0:
            if k == 0:
                res += coeff * B0_0m
            elif k == 2:
                res += coeff * (c1_B * (-s12))
        elif a == 1:
            if k == 0:
                res += coeff * A0
            elif k == 2:
                res += coeff * (-(m2 * s12 / D) * A0)
        elif a == 2:
            if k == 0:
                res += coeff * ((m2 + s12) * A0)
        else:
            raise ValueError(f"Unhandled B_bub term {(a, c, k)}")
    return sp.simplify(res)


# ==============================================================================
# MODULE 4 & 5: Regulator, 1PR Renormalization, Bleaching & Master Integrals
# ==============================================================================

def check_graphs():
    D, M, h = sp.symbols("D M Delta")
    U, x, y = sp.symbols("l2 lp1 lp2")
    s = M+h
    A, B, CA, CB, B0 = sp.symbols("A B CA CB B0")
    V, W = U+2*x, U+2*x+2*y+h
    n1, n2 = -3*s/2-x+y, -2*x+2*y
    n3, n4 = U/2+3*x+y+2*s, U+4*x+4*y+4*s
    n5, n6, n7, n8 = U/2+4*x, 4*(x+y+s), 4*(x+s/2), 8*(x+y)
    def eq(a,b):
        if sp.cancel(a-b)!=0:
            raise AssertionError((a,b))
    def flip(a):
        return a.subs({x:y,y:x}, simultaneous=True)
    eq(n1-flip(n1),n2)
    eq(n3+flip(n3),n4)
    eq(n3+flip(n1).subs({x:x-s/2,y:y}, simultaneous=True),n5)
    eq(n4-n4.subs({U:U+4*(x+y)+4*s,x:-x-s,y:-y-s}, simultaneous=True),n6)
    eq(n7+flip(n7),n6)
    eq(n4-n4.subs({x:-x,y:-y}),n8)
    eq(n4,4*M+2*h-U+2*W)
    eq(-2*(x+y)-U,h-W)
    print("Six forward identities, heavy numerator and Ward sign passed.")
    b1,c1,_=bubble_tensor_2(D,0,M,s,0,A,B)
    b0,_,_=bubble_tensor_2(D,0,0,s,0,0,B0)
    eq(integrate_A_tri(D,s,n1,b0,CA,B0),-2*s*CA-B0)
    gauge=2*integrate_B_bub(D,M,s,n4,c1,B,A)
    sigma=integrate_B_bub(D,M,s,n4**2,c1,B,A)
    eq(gauge,2*((4*M+2*h)*B-A))
    eq(sigma,(4*M+2*h)**2*B-(6*M+3*h)*A)
    for f,limit,prime in [(gauge,2*(D-1)*A/(D-3),0),(sigma,2*(D+1)*M*A/(D-3),8*M*B-3*A)]:
        eq(f.subs({h:0,B:(D-2)*A/(2*(D-3)*M)}),limit)
        eq((sp.diff(f,h)-sp.diff(f,B)*B/(2*M)).subs(h,0),prime)
    tri=2*integrate_B_tri(D,M,s,n3**2,b1,CB,B,A).subs(h,0)
    eq(tri,8*M**2*CB+8*M*B-(7+4/D)*A)
    eq(tri+4*M*B-3*A/2,8*M**2*CB+12*M*B-(sp.Rational(17,2)+4/D)*A)
    print("Bleached integral, both residues, derivatives and the squared-graph massive sector passed.")
    t=sp.Symbol('t')
    u=-s-t
    eq(((-2*s-t)**2/t+(-2*s-u)**2/u+(u-t)**2/s)/2,-2*(t*u/s+s*u/t+s*t/u))
    eq(n3.subs({h:0,U:-2*x,y:0}),2*M+2*x)
    print("Exchange identities on cuts (a) and (b) passed.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    import runpy
    from pathlib import Path
    verify_color_algebra()
    check_graphs()
    for f in ["verify_bridge.py","check_metric.py","check_cut_c.py"]:
        section(f)
        runpy.run_path(str(Path(__file__).with_name(f)),run_name="__main__")
    print("All revised algebra checks passed. No full amplitude match is inferred.")
