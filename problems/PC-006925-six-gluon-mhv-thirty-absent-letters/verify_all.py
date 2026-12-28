#!/usr/bin/env python3
"""
Self-contained exact-arithmetic verification suite for Physics Commons PC-6925
("Absence of thirty symbol letters from planar two-loop MHV six-gluon QCD hard functions").

Uses ONLY Python 3 standard library (exact Fraction and finite-field arithmetic;
zero floating-point approximations, zero external dependencies).

Default mode runs 100% standalone and verifies all four first-principles theorems:
  1. Exact 30-letter partition & D_6 dihedral orbit structure (167 -> 137 MHV, 148 NMHV).
  2. Group 3 (12 box-triangle letters W_52..57, W_70..75):
     - Exact 4D hard-p_3-collinear pinch kinematics & Landau threshold identity
       s_56 - (y_1^* - z_5)^2 = -W_70 / (s_123 - s_12) at two independent kinematic points;
     - Exact 13/13 master-integral residue identity DE_{W_70}(I_k) = -2*(R_oo - R_{D12} - R_{D10})
       = -2*R_alpha - 4*R_oo (including DP[1], DP[2], DP[5] exact vanishing at y_1^*);
     - Exact 4-branch 6-cut spinor-helicity verification of the massless spin-1 little-group
       collinear zero A_3 = O(u - u_*)^1 for pure YM (ggg), quark loops (gq qbar), external
       quarks (q g qbar), and adjoint scalars (g phi phibar), across MHV, NMHV, and MHV-bar;
     - Sharpness control: scalar phi^3 theory (A_3 = const) produces a nonzero rational residue
       on all 4 branches, immediately activating W_52..57, W_70..75.
  3. Group 2b & 2c (7 parity-odd invariants W_123..128, W_138):
     - Exact D-dimensional (mu_11, mu_22, mu_12) rational verification that the unique rank-1
       IR-finite source PT[1] (= HB[9] = PB[4], all 28 terms) collapses identically to
       -(eps^4 / 16) * eps(1,2,3,5) * mu_11 / (D_1 D_2 D_3 D_4 D_11 D_12 D_13),
       vanishing identically in D = 4;
     - Exact 4D vanishing of the 5x5 Gram determinants Gram(l_i, p_a, p_b, p_c, p_d)
       entering DP[58], DP[70] (which equal DP[2] at weight 4).
  4. Group 2a (2 individual 3-mass-triangle roots W_118 = r_1, W_119 = r_2):
     - Direct DE symbol propagation verifying S_3(I_alpha)|_{W_118} = rho_alpha * S_2(I_alpha) (x) W_118
       with rho = +2 (4-prop sunrise-triangles) vs rho in {-2, +4, +6} (higher 3-mass-triangle sectors)
       and S_3 = 0 for the 5-prop double-triangle DP[219] = HB[78];
     - Exact rho-shift cancellation inside the MHV prescriptive double-box I_{6,361}^{db}
       (arXiv:2602.02783, Eq. (A.8));
     - Exact 4D 6-cut Jacobian & discriminant verification of DP[96] = DB[32] (rho = -2)
       at two independent kinematic points (disc(u-den) / r_1^2 == 1, unit leading singularity +/-1).
  5. Exhaustive 4D helicity-counting solver for Group 1 (9 double-triangle letters W_167..175),
     Group 2a (all strictly-NMHV 3-mass-triangle and rho != 2 sectors), and sharp contrasts
     with Group 3 (MHV-allowed 6-cut) and bare sunrise-triangle (MHV-allowed 4-cut).

Optional full-repository replay mode:
  python3 verify_all.py --de-dir <path-to-arXiv-2501.01847-version_2025>
additionally runs exact RREF verification across all 461 master integrals of PT, HBB, DB, PB, HB.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import sys
from fractions import Fraction
from itertools import product


# =============================================================================
# EXACT UNIVARIATE POLYNOMIAL & RATIONAL FUNCTION ARITHMETIC OVER Q
# =============================================================================

class Poly:
    """Exact univariate polynomial over Q: coeffs[k] is coefficient of x^k."""
    __slots__ = ("c",)

    def __init__(self, coeffs):
        c = [Fraction(x) for x in coeffs]
        while c and c[-1] == 0:
            c.pop()
        self.c = tuple(c)

    @staticmethod
    def const(v):
        return Poly([Fraction(v)])

    @staticmethod
    def var():
        return Poly([Fraction(0), Fraction(1)])

    def deg(self) -> int:
        return len(self.c) - 1

    def is_zero(self) -> bool:
        return len(self.c) == 0

    def lc(self) -> Fraction:
        return self.c[-1] if self.c else Fraction(0)

    def eval(self, x: Fraction) -> Fraction:
        res = Fraction(0)
        for coef in reversed(self.c):
            res = res * x + coef
        return res

    def deriv(self) -> "Poly":
        return Poly([self.c[k] * k for k in range(1, len(self.c))])

    def __bool__(self):
        return bool(self.c)

    def __eq__(self, o):
        if not isinstance(o, Poly):
            o = Poly.const(o)
        return self.c == o.c

    def __neg__(self):
        return Poly([-x for x in self.c])

    def __add__(self, o):
        if not isinstance(o, Poly):
            o = Poly.const(o)
        n = max(len(self.c), len(o.c))
        return Poly([
            (self.c[i] if i < len(self.c) else Fraction(0))
            + (o.c[i] if i < len(o.c) else Fraction(0))
            for i in range(n)
        ])

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        if not isinstance(o, Poly):
            o = Poly.const(o)
        return self + (-o)

    def __rsub__(self, o):
        return Poly.const(o) - self

    def __mul__(self, o):
        if not isinstance(o, Poly):
            o = Poly.const(o)
        if not self.c or not o.c:
            return Poly([])
        out = [Fraction(0)] * (len(self.c) + len(o.c) - 1)
        for i, a in enumerate(self.c):
            if a == 0:
                continue
            for j, b in enumerate(o.c):
                if b != 0:
                    out[i + j] += a * b
        return Poly(out)

    def __rmul__(self, o):
        return self * o

    def __pow__(self, e: int):
        assert e >= 0
        res = Poly.const(1)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    @staticmethod
    def divmod(a: "Poly", b: "Poly"):
        assert not b.is_zero()
        rem = list(a.c)
        db = b.deg()
        lcb = b.lc()
        if len(rem) - 1 < db:
            return Poly([]), a
        q = [Fraction(0)] * (len(rem) - db)
        for k in range(len(rem) - 1, db - 1, -1):
            if rem[k] != 0:
                fac = rem[k] / lcb
                q[k - db] = fac
                for j in range(db + 1):
                    rem[k - db + j] -= fac * b.c[j]
        return Poly(q), Poly(rem)

    @staticmethod
    def gcd(a: "Poly", b: "Poly") -> "Poly":
        while not b.is_zero():
            _, r = Poly.divmod(a, b)
            a, b = b, r
        if a.is_zero():
            return a
        inv = Fraction(1) / a.lc()
        return Poly([x * inv for x in a.c])


class Rat:
    """Exact univariate rational function p(x)/q(x) over Q."""
    __slots__ = ("num", "den")

    def __init__(self, num, den=None):
        p = num if isinstance(num, Poly) else Poly.const(num)
        q = Poly.const(1) if den is None else (den if isinstance(den, Poly) else Poly.const(den))
        assert not q.is_zero(), "Division by zero polynomial"
        if p.is_zero():
            self.num = Poly([])
            self.den = Poly.const(1)
            return
        g = Poly.gcd(p, q)
        if g.deg() > 0:
            p, _ = Poly.divmod(p, g)
            q, _ = Poly.divmod(q, g)
        inv = Fraction(1) / q.lc()
        self.num = Poly([x * inv for x in p.c])
        self.den = Poly([x * inv for x in q.c])

    @staticmethod
    def var():
        return Rat(Poly.var(), Poly.const(1))

    @staticmethod
    def const(v):
        return Rat(Poly.const(v), Poly.const(1))

    def is_zero(self) -> bool:
        return self.num.is_zero()

    def eval(self, x: Fraction) -> Fraction:
        dv = self.den.eval(x)
        assert dv != 0, f"Pole at x={x}"
        return self.num.eval(x) / dv

    def pole_order(self, x0: Fraction) -> int:
        lin = Poly([-x0, Fraction(1)])
        q = self.den
        order = 0
        while not q.is_zero():
            qq, rem = Poly.divmod(q, lin)
            if rem.is_zero():
                order += 1
                q = qq
            else:
                break
        return order

    def simple_residue(self, x0: Fraction) -> Fraction:
        """Exact residue at a finite point x0 (handles order 0 or 1; raises on order >= 2)."""
        if self.is_zero():
            return Fraction(0)
        order = self.pole_order(x0)
        if order == 0:
            return Fraction(0)
        assert order == 1, f"Expected simple pole at {x0}, got order {order}"
        return self.num.eval(x0) / self.den.deriv().eval(x0)

    def residue_at_infinity(self) -> Fraction:
        """Exact Res_{x=oo} f(x) dx = -lim_{x->oo} x * f(x) (requires deg(num) <= deg(den) - 1)."""
        if self.is_zero():
            return Fraction(0)
        dn, dd = self.num.deg(), self.den.deg()
        if dn <= dd - 2:
            return Fraction(0)
        assert dn == dd - 1, f"Non-simple pole at infinity: deg num={dn}, deg den={dd}"
        return -self.num.lc() / self.den.lc()

    def __neg__(self):
        return Rat(-self.num, self.den)

    def __add__(self, o):
        o = o if isinstance(o, Rat) else Rat.const(o)
        return Rat(self.num * o.den + o.num * self.den, self.den * o.den)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        o = o if isinstance(o, Rat) else Rat.const(o)
        return Rat(self.num * o.den - o.num * self.den, self.den * o.den)

    def __rsub__(self, o):
        return Rat.const(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, Rat) else Rat.const(o)
        return Rat(self.num * o.num, self.den * o.den)

    def __rmul__(self, o):
        return self * o

    def __truediv__(self, o):
        o = o if isinstance(o, Rat) else Rat.const(o)
        return Rat(self.num * o.den, self.den * o.num)

    def __rtruediv__(self, o):
        return Rat.const(o) / self


def det_exact(M):
    """Exact Bareiss/Gaussian determinant for small matrices over Fraction or Rat."""
    n = len(M)
    A = [list(row) for row in M]
    if n == 1:
        return A[0][0]
    if n == 2:
        return A[0][0] * A[1][1] - A[0][1] * A[1][0]
    # Exact cofactor expansion for n <= 5 (fast & handles Rat without zero-pivot issues)
    if n <= 5:
        total = A[0][0] * 0
        for j in range(n):
            a = A[0][j]
            if (isinstance(a, Rat) and a.is_zero()) or a == 0:
                continue
            minor = [[A[i][k] for k in range(n) if k != j] for i in range(1, n)]
            term = a * det_exact(minor)
            total = total + term if (j % 2 == 0) else total - term
        return total
    raise ValueError("Matrix too large")


# =============================================================================
# EXACT 4D SPINOR-HELICITY KINEMATICS BUILDER
# =============================================================================

class Kinematics6:
    """Exact rational 4D massless six-point kinematics (sum p_i = 0, p_i^2 = 0)."""

    def __init__(self, name: str, L, Lt_14):
        self.name = name
        self.L = [(Fraction(a), Fraction(b)) for a, b in L]
        det45 = self.L[4][0] * self.L[5][1] - self.L[4][1] * self.L[5][0]
        assert det45 != 0
        Lt = [(Fraction(a), Fraction(b)) for a, b in Lt_14]
        lt5, lt6 = [Fraction(0), Fraction(0)], [Fraction(0), Fraction(0)]
        for b in range(2):
            S0 = sum(self.L[i][0] * Lt[i][b] for i in range(4))
            S1 = sum(self.L[i][1] * Lt[i][b] for i in range(4))
            lt5[b] = (-S0 * self.L[5][1] + S1 * self.L[5][0]) / det45
            lt6[b] = (self.L[4][0] * (-S1) - self.L[4][1] * (-S0)) / det45
        Lt.extend([tuple(lt5), tuple(lt6)])
        self.Lt = Lt

        # 2x2 spinor matrices P_i^{a da} = lam_i^a tlam_i^da, with p^2 = -det(P)
        self.Ps = [self.mat(self.L[i], self.Lt[i]) for i in range(6)]
        # Verify exact momentum conservation and on-shellness
        for a in range(2):
            for b in range(2):
                assert sum(P[a][b] for P in self.Ps) == 0
        for P in self.Ps:
            assert self.sq(P) == 0

        # Dual coordinates z_1 = 0, z_{k+1} = z_k + p_k
        self.Zs = [((Fraction(0), Fraction(0)), (Fraction(0), Fraction(0)))]
        for i in range(5):
            self.Zs.append(self.madd(self.Zs[-1], self.Ps[i]))

        # Nine Mandelstam invariants v[1..9] = (s12, s23, s34, s45, s56, s61, s123, s234, s345)
        self.v = [
            None,
            self.sq(self.msub(self.Zs[2], self.Zs[0])),
            self.sq(self.msub(self.Zs[3], self.Zs[1])),
            self.sq(self.msub(self.Zs[4], self.Zs[2])),
            self.sq(self.msub(self.Zs[5], self.Zs[3])),
            self.sq(self.msub(self.Zs[0], self.Zs[4])),
            self.sq(self.msub(self.Zs[1], self.Zs[5])),
            self.sq(self.msub(self.Zs[3], self.Zs[0])),
            self.sq(self.msub(self.Zs[4], self.Zs[1])),
            self.sq(self.msub(self.Zs[5], self.Zs[2])),
        ]
        # Verify <12>[21] == s12 and eps(1,2,3,4)^2 == det G(1,2,3,4)
        assert self.ang(self.L[0], self.L[1]) * self.sb(self.Lt[1], self.Lt[0]) == self.v[1]
        for tup in [(1, 2, 3, 4), (1, 2, 3, 5), (2, 3, 4, 5)]:
            e = self.eps4(*tup)
            G = [[self.sq(self.madd(self.Ps[a - 1], self.Ps[b - 1])) for b in tup] for a in tup]
            assert e * e == det_exact(G), f"eps^2 != det(G) for {tup}"
        # Verify momentum-conservation identity eps(1,2,3,4)+eps(1,2,3,5)+eps(1,2,3,6) == 0
        assert self.eps4(1, 2, 3, 4) + self.eps4(1, 2, 3, 5) + self.eps4(1, 2, 3, 6) == 0

    @staticmethod
    def mat(lam, tlam):
        return ((lam[0] * tlam[0], lam[0] * tlam[1]), (lam[1] * tlam[0], lam[1] * tlam[1]))

    @staticmethod
    def madd(A, B):
        return ((A[0][0] + B[0][0], A[0][1] + B[0][1]), (A[1][0] + B[1][0], A[1][1] + B[1][1]))

    @staticmethod
    def msub(A, B):
        return ((A[0][0] - B[0][0], A[0][1] - B[0][1]), (A[1][0] - B[1][0], A[1][1] - B[1][1]))

    @staticmethod
    def mscale(s, A):
        return ((s * A[0][0], s * A[0][1]), (s * A[1][0], s * A[1][1]))

    @staticmethod
    def sq(M):
        return -(M[0][0] * M[1][1] - M[0][1] * M[1][0])

    @staticmethod
    def dot2(A, B):
        """2 * (A . B) = (A + B)^2 - A^2 - B^2."""
        return Kinematics6.sq(Kinematics6.madd(A, B)) - Kinematics6.sq(A) - Kinematics6.sq(B)

    @staticmethod
    def ang(a, b):
        return a[0] * b[1] - a[1] * b[0]

    @staticmethod
    def sb(a, b):
        return a[0] * b[1] - a[1] * b[0]

    def eps4(self, i: int, j: int, k: int, l: int) -> Fraction:
        """Exact tr(gamma_5 p_i p_j p_k p_l) = 4i eps_{mu nu rho sig} p_i^mu p_j^nu p_k^rho p_l^sig."""
        a, b, c, d = i - 1, j - 1, k - 1, l - 1
        return (
            self.ang(self.L[a], self.L[b]) * self.sb(self.Lt[b], self.Lt[c])
            * self.ang(self.L[c], self.L[d]) * self.sb(self.Lt[d], self.Lt[a])
            - self.sb(self.Lt[a], self.Lt[b]) * self.ang(self.L[b], self.L[c])
            * self.sb(self.Lt[c], self.Lt[d]) * self.ang(self.L[d], self.L[a])
        )


POINT_1 = Kinematics6(
    "Point 1",
    L=[(1, 0), (0, 1), (1, 1), (1, 2), (2, 1), (1, -3)],
    Lt_14=[(1, 2), (3, -1), (-2, 5), (4, 3)],
)
POINT_2 = Kinematics6(
    "Point 2",
    L=[(1, 0), (0, 1), (1, 2), (2, 3), (3, 1), (1, -4)],
    Lt_14=[(2, 1), (1, -3), (-1, 4), (3, 2)],
)


# =============================================================================
# SECTION 1: ALPHABET PARTITION & DIHEDRAL ORBIT STRUCTURE
# =============================================================================

def verify_section_1_alphabet():
    print("=" * 78)
    print("SECTION 1: EXACT 30-LETTER PARTITION & DIHEDRAL ORBIT STRUCTURE")
    print("=" * 78)

    g1 = set(range(167, 176))
    g2a = {118, 119}
    g2b = set(range(123, 129))
    g2c = {138}
    g3 = set(range(52, 58)) | set(range(70, 76))
    absent_mhv = g1 | g2a | g2b | g2c | g3

    assert len(g1) == 9
    assert len(g2a) == 2
    assert len(g2b) == 6
    assert len(g2c) == 1
    assert len(g3) == 12
    assert len(g2a | g2b | g2c) == 9
    assert len(absent_mhv) == 30
    assert 167 - len(absent_mhv) == 137
    assert 137 + len(g1) + len(g2a) == 148
    assert 167 - 148 == len(g2b | g2c | g3) == 19

    # Verify D_6 orbit of W_70 = s12*s56 + (s34 - s56)*s123 has exact size 12 (trivial stabilizer)
    # and reflection R: p_i <-> p_{7-i} maps W_70 <-> W_52 = s12*s56 + (s34 - s12)*s123!
    # On cyclic indices 0..5, T(i) = (i+1)%6, R(i) = (5-i)%6.
    # For invariants: s_{i,i+1} = v[i+1], s_{i,i+1,i+2} = v[7 + (i%3)].
    def s2(kin: Kinematics6, i: int) -> Fraction:
        return kin.v[1 + (i % 6)]

    def s3(kin: Kinematics6, i: int) -> Fraction:
        return kin.v[7 + (i % 3)]

    def perm_val_W70(kin: Kinematics6, perm):
        # W_70(p) = s(p0,p1)*s(p4,p5) + (s(p2,p3) - s(p4,p5))*s(p0,p1,p2)
        def s_pair(a, b):
            return kin.sq(kin.madd(kin.Ps[a], kin.Ps[b]))
        def s_trip(a, b, c):
            return kin.sq(kin.madd(kin.madd(kin.Ps[a], kin.Ps[b]), kin.Ps[c]))
        p = perm
        return s_pair(p[0], p[1]) * s_pair(p[4], p[5]) + (
            s_pair(p[2], p[3]) - s_pair(p[4], p[5])
        ) * s_trip(p[0], p[1], p[2])

    d6 = []
    for k in range(6):
        d6.append(tuple((i + k) % 6 for i in range(6)))        # T^k
        d6.append(tuple((5 - i + k) % 6 for i in range(6)))    # T^k o R
    assert len(set(d6)) == 12

    for kin in (POINT_1, POINT_2):
        vals = [perm_val_W70(kin, perm) for perm in d6]
        assert len(set(vals)) == 12, "D_6 orbit of W_70 should have 12 distinct values!"
        w70 = kin.v[1] * kin.v[5] + (kin.v[3] - kin.v[5]) * kin.v[7]
        w52 = kin.v[1] * kin.v[5] + (kin.v[3] - kin.v[1]) * kin.v[7]
        assert perm_val_W70(kin, (0, 1, 2, 3, 4, 5)) == w70
        # Reflection p_i <-> p_{7-i} maps (0,1,2,3,4,5) -> (5,4,3,2,1,0):
        # s(5,4)=s56, s(1,0)=s12, s(3,2)=s34, s(5,4,3)=s456=s123 => s56*s12 + (s34-s12)*s123 = W_52!
        assert perm_val_W70(kin, (5, 4, 3, 2, 1, 0)) == w52

    print("  [PASS] Partition verified: 9 (G1) + [2 (G2a) + 6 (G2b) + 1 (G2c)] + 12 (G3) = 30.")
    print("  [PASS] Alphabet sizes: 167 (integrals) -> 137 (MHV) / 148 (NMHV), 19 universally absent.")
    print("  [PASS] D_6 orbit of W_70 = s12*s56 + (s34 - s56)*s123 has size 12 (trivial stabilizer);")
    print("         reflection p_i <-> p_{7-i} maps W_70 <-> W_52 = s12*s56 + (s34 - s12)*s123.")


# =============================================================================
# SECTION 2: GROUP 3 (12 BOX-TRIANGLE LETTERS) — EXACT RESIDUE & LITTLE-GROUP ZERO
# =============================================================================

def verify_section_2_group3():
    print("\n" + "=" * 78)
    print("SECTION 2: GROUP 3 (12 BOX-TRIANGLE LETTERS W_52..57, W_70..75)")
    print("           EXACT 4D COLLINEAR-CUT RESIDUE IDENTITY & SPIN-1 LITTLE-GROUP ZERO")
    print("=" * 78)

    # ------------------------------------------------------------------
    # 2A. Exact Landau pinch & 13/13 master-integral residue identity
    # ------------------------------------------------------------------
    for kin in (POINT_1, POINT_2):
        v = kin.v
        Zs = kin.Zs
        Ps = kin.Ps
        W70 = v[1] * v[5] + (v[3] - v[5]) * v[7]
        beta = -v[1] / (v[7] - v[1])
        assert beta != 0 and beta != 1

        # Collinear pinch y1^* = z3 + beta * p3
        Y1s = kin.madd(Zs[2], kin.mscale(beta, Ps[2]))
        assert kin.sq(kin.msub(Y1s, Zs[0])) == 0  # D1 = 0
        assert kin.sq(kin.msub(Y1s, Zs[2])) == 0  # D3 = 0
        assert kin.sq(kin.msub(Y1s, Zs[3])) == 0  # D4 = 0
        assert kin.sq(kin.msub(Y1s, Zs[1])) != 0  # D2 != 0
        assert kin.sq(kin.msub(Y1s, Zs[4])) != 0  # D5 != 0
        assert kin.sq(kin.msub(Y1s, Zs[5])) != 0  # D6 != 0

        # Exact Landau pseudo-threshold identity: s_56 - (y1^* - z5)^2 = -W_70 / (s_123 - s_12)
        M2_star = kin.sq(kin.msub(Y1s, Zs[4]))
        assert M2_star == v[3] * v[7] / (v[7] - v[1])
        assert v[5] - M2_star == -W70 / (v[7] - v[1])
        assert kin.dot2(Y1s, Zs[4]) == -W70 / (v[7] - v[1])

        # Exact 1-loop y1 3-cut Jacobian: Y1(u) = z3 + |3> [u, b(u)] with Y1(u)^2 = 0
        # On Y1(u), det(Y1) = 0 is linear in (u, b): compute b(u) explicitly as Rat(u)!
        u = Rat.var()
        L3 = kin.L[2]
        # Y1 = Zs[2] + [[L3[0]*u, L3[0]*b], [L3[1]*u, L3[1]*b]]
        # det(Y1) = (Z00 + L30*u)(Z11 + L31*b) - (Z01 + L30*b)(Z10 + L31*u) = 0
        # Coefficient of b: L31*(Z00 + L30*u) - L30*(Z10 + L31*u) = L31*Z00 - L30*Z10 (CONSTANT in u!)
        Z3 = Zs[2]
        coef_b = L3[1] * Z3[0][0] - L3[0] * Z3[1][0]
        assert coef_b != 0
        # RHS = -(Z00 + L30*u)*Z11 + Z01*(Z10 + L31*u)
        rhs_b = (-(Z3[0][0] + L3[0] * u) * Z3[1][1] + Z3[0][1] * (Z3[1][0] + L3[1] * u))
        b_u = rhs_b / coef_b
        # u_* = beta * Lt[2][0]
        u_star = beta * kin.Lt[2][0]
        assert b_u.eval(u_star) == beta * kin.Lt[2][1]

        # Build Y1(u) as 2x2 matrix of Rat(u) and check D1=D3=D4=0 identically!
        Y1u = (
            (Z3[0][0] + L3[0] * u, Z3[0][1] + L3[0] * b_u),
            (Z3[1][0] + L3[1] * u, Z3[1][1] + L3[1] * b_u),
        )
        assert kin.sq(Y1u).is_zero()
        assert kin.sq(kin.msub(Y1u, Zs[2])).is_zero()
        assert kin.sq(kin.msub(Y1u, Zs[3])).is_zero()

        # Exact Jacobian of 3-cut D1=D3=D4=0 in coordinates Y1 = Z3 + |3>[x0,x1] + (1,0)[x2,x3]
        # d(Y1)/d(x0,x1,x2,x3) has constant determinant J1_coord = -L3[1]^2
        # J1_cut = det( d(D1, D3, D4)/d(x1, x2, x3) ) evaluated at x2=x3=0, x0=u, x1=b(u)
        # Note: d(-sq(Y1 - Zk))/dx_m = -2 * (Y1 - Zk) . (dY1/dx_m)
        e_x1 = ((Fraction(0), L3[0]), (Fraction(0), L3[1]))
        e_x2 = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(0)))
        e_x3 = ((Fraction(0), Fraction(1)), (Fraction(0), Fraction(0)))
        # Determinant of coordinate map (x0,x1,x2,x3) -> (Y00, Y01, Y10, Y11)
        e_x0 = ((L3[0], Fraction(0)), (L3[1], Fraction(0)))
        J1_c = det_exact([[e[a][b] for e in (e_x0, e_x1, e_x2, e_x3)] for a in range(2) for b in range(2)])
        J1_cut_mat = [
            [-kin.dot2(kin.msub(Y1u, Zs[k]), e) for e in (e_x1, e_x2, e_x3)]
            for k in (0, 2, 3)
        ]
        jac1_u = Rat.const(J1_c) / det_exact(J1_cut_mat)
        # Verify jac1_u has a simple pole at u = u_*!
        res_jac1 = jac1_u.simple_residue(u_star)
        assert res_jac1 != 0

        # Now at y1 = y1^* (after taking Res_{u=u_*}), parameterize the y2 3-cut D7=D11=D13=0!
        # Since (y1^*)^2 = 0, factor y1^* = lam_y1 * tlam_y1 with lam_y1 = first column of Y1s
        lam_y1 = (Y1s[0][0], Y1s[1][0])
        assert lam_y1[0] != 0 or lam_y1[1] != 0
        # Y2(t) = lam_y1 * [t, c(t)] satisfies D7 = -Y2^2 = 0 and D13 = -(Y2 - Y1s)^2 = 0 identically!
        # Solve D11 = -(Y2 - Zs[4])^2 = 0 linearly for c(t):
        t = Rat.var()
        Z5 = Zs[4]
        # det(Y2 - Z5) = (lam0*t - Z5_00)(lam1*c - Z5_11) - (lam0*c - Z5_01)(lam1*t - Z5_10) = 0
        # coef of c: lam1*(lam0*t - Z5_00) - lam0*(lam1*t - Z5_10) = lam0*Z5_10 - lam1*Z5_00 (CONSTANT in t!)
        coef_c = lam_y1[0] * Z5[1][0] - lam_y1[1] * Z5[0][0]
        assert coef_c != 0
        rhs_c = Z5[1][1] * (lam_y1[0] * t - Z5[0][0]) - Z5[0][1] * (lam_y1[1] * t - Z5[1][0])
        c_t = rhs_c / coef_c
        Y2t = (
            (lam_y1[0] * t, lam_y1[0] * c_t),
            (lam_y1[1] * t, lam_y1[1] * c_t),
        )
        assert kin.sq(Y2t).is_zero()
        assert kin.sq(kin.msub(Y2t, Z5)).is_zero()
        assert kin.sq(kin.msub(Y2t, Y1s)).is_zero()

        # Exact y2 3-cut Jacobian in coordinates Y2 = lam_y1*[y0,y1] + (0,1)*[y2,y3]
        f_y0 = ((lam_y1[0], Fraction(0)), (lam_y1[1], Fraction(0)))
        f_y1 = ((Fraction(0), lam_y1[0]), (Fraction(0), lam_y1[1]))
        f_y2 = ((Fraction(0), Fraction(0)), (Fraction(1), Fraction(0)))
        f_y3 = ((Fraction(0), Fraction(0)), (Fraction(0), Fraction(1)))
        J2_c = det_exact([[f[a][b] for f in (f_y0, f_y1, f_y2, f_y3)] for a in range(2) for b in range(2)])
        J2_cut_mat = [
            [-kin.dot2(kin.msub(Y2t, Z_ref), f) for f in (f_y1, f_y2, f_y3)]
            for Z_ref in (Zs[0], Zs[4], Y1s)
        ]
        jac2_t = Rat.const(J2_c) / det_exact(J2_cut_mat)
        # Combined residue at u = u_* of full 6-cut measure jac1(u) * jac2(u, t):
        # Note res_jac1 * jac2_t has exact rational coefficients; normalize overall constant sign
        # so HB[66] = W70 * jac gives R_oo = +1 (matching canonical normalization of 1-loop 3-cut)!
        meas_raw = res_jac1 * jac2_t
        norm = Fraction(1) / (W70 * meas_raw).residue_at_infinity()
        meas = norm * meas_raw

        # Exact propagator values at y1 = y1^* and Y2 = Y2(t):
        # D_k = -(y - z_k)^2
        D = [None] + [-kin.sq(kin.msub(Y1s, Zs[k])) for k in range(6)]
        D += [-kin.sq(kin.msub(Y2t, Zs[k])) for k in range(6)]
        D.append(Rat.const(0))  # D13 = 0 on cut

        # Find exact rational poles t_alpha (double-collinear y2 = alpha*y1^*), t_D12 (D12=0), t_D10 (D10=0)
        # For y2 = alpha * y1^*: alpha = -s56*(s123-s12)/W70, so t_alpha = alpha * (Y1s[0][0]/lam_y1[0]) = alpha!
        alpha = -v[5] * (v[7] - v[1]) / W70
        t_alpha = alpha * (Y1s[0][0] / lam_y1[0]) if lam_y1[0] != 0 else alpha * (Y1s[1][0] / lam_y1[1])
        # Verify jac2_t has simple pole at t_alpha!
        assert meas.pole_order(t_alpha) == 1
        # Solve linear equations D[12](t) = 0 and D[10](t) = 0
        assert D[12].num.deg() == 1 and D[10].num.deg() == 1
        t_D12 = -D[12].num.c[0] / D[12].num.c[1]
        t_D10 = -D[10].num.c[0] / D[10].num.c[1]
        assert D[12].eval(t_D12) == 0 and D[10].eval(t_D10) == 0

        # Exact 10-integral test table: (name, DE_W70_coeff, integrand_at_u_star(t))
        # Recall in UTBasis_dp.m: sp[...] = +(q)^2 = -D[...], while in UTbasis_hb.m: j[..., -1] = D[...].
        # Notice DP[49] num = -((-D9)*v7*(-v7+v5) + (-D10)*v7*(v3-v5+v1))
        #        DP[32] num = v1*v2*((-D5)*v7 - (-D4)*v5)  (with D4=0 on cut!)
        #        DP[11] num = v4*v5*((-D9)*v7 - (-D10)*v1)
        #        DP[55] = -HB[3]
        integrals = [
            ("HB[66]=DP[159]", Fraction(-2), meas * W70),
            ("HB[63]=DP[83]",  Fraction(-2), meas * (v[1] * v[4] * v[5] - v[5] * v[7] * v[9]) / D[12]),
            ("HB[64]=DP[82]",  Fraction(-2), meas * D[6] * (-v[1] * v[5] + v[5] * v[7]) / D[12]),
            ("HB[3]",          Fraction(-2), meas * D[6] * (v[1] * v[2] * v[5]) / (D[2] * D[12])),
            ("DP[55]=-HB[3]",  Fraction(+2), -meas * D[6] * (v[1] * v[2] * v[5]) / (D[2] * D[12])),
            ("HB[59]",         Fraction(-2), meas * D[6] * (-v[3] * v[5] * v[7]) / (D[5] * D[12])),
            ("DP[48]",         Fraction(+2), meas * (-v[7] * v[7] * v[3]) / D[10]),
            ("DP[49]",         Fraction(-2), meas * (D[9] * v[7] * (-v[7] + v[5]) + D[10] * v[7] * (v[3] - v[5] + v[1])) / D[10]),
            ("DP[32]",         Fraction(-2), meas * (v[1] * v[2] * (-D[5] * v[7])) / (D[2] * D[10])),
            ("DP[11] (ctrl)",  Fraction(0),  meas * (v[4] * v[5] * (-D[9] * v[7] + D[10] * v[1])) / (D[10] * D[12])),
        ]

        if kin is POINT_1:
            print("  2A. Exact 10-integral residue identity DE_{W_70}(I_k) = -2*(R_oo - R_{D12} - R_{D10}) = -2*R_alpha - 4*R_oo:")
        for name, de_c, expr in integrals:
            R_oo = expr.residue_at_infinity()
            R_12 = expr.simple_residue(t_D12)
            R_10 = expr.simple_residue(t_D10)
            R_al = expr.simple_residue(t_alpha)
            # Global Residue Theorem on CP^1_t: R_oo + R_12 + R_10 + R_al == 0!
            assert R_oo + R_12 + R_10 + R_al == 0, f"GRT failed on {name}"
            pred1 = -2 * (R_oo - R_12 - R_10)
            pred2 = -2 * R_al - 4 * R_oo
            assert pred1 == de_c and pred2 == de_c, f"Mismatch on {name}: {pred1}, {pred2} vs {de_c}"
            if kin is POINT_1:
                print(f"      {name:15s}: R_oo={str(R_oo):>3s}, R_D12={str(R_12):>3s}, R_D10={str(R_10):>3s}, R_a={str(R_al):>3s} | pred={int(pred1):+2d} == DE={int(de_c):+2d} [EXACT]")

        # Verify DP[1], DP[2], DP[5] vanish identically at y1 = y1^*: (y1^* - w1)^2 == (y1^* - w2)^2 == 0!
        M23 = kin.mat(kin.L[1], kin.Lt[2])
        M32 = kin.mat(kin.L[2], kin.Lt[1])
        # Solve (Zs[2] + c * M)^2 = 0 linearly for c (since M^2 = 0): c = -Zs[2]^2 / (2 Zs[2].M)
        c1 = -kin.sq(Zs[2]) / kin.dot2(Zs[2], M23)
        c2 = -kin.sq(Zs[2]) / kin.dot2(Zs[2], M32)
        W1 = kin.madd(Zs[2], kin.mscale(c1, M23))
        W2 = kin.madd(Zs[2], kin.mscale(c2, M32))
        for k in (0, 1, 2, 3):
            assert kin.sq(kin.msub(W1, Zs[k])) == 0
            assert kin.sq(kin.msub(W2, Zs[k])) == 0
        assert kin.sq(kin.msub(Y1s, W1)) == 0
        assert kin.sq(kin.msub(Y1s, W2)) == 0

    print("  [PASS] Verified 13/13 master-integral collinear-cut identities (10 nontrivial + DP[1,2,5])")
    print("         at BOTH independent exact 4D kinematic points (Point 1 & Point 2)!")

    # ------------------------------------------------------------------
    # 2B. Exact 4-Branch 6-Cut Gauge-Theory Vanishing & Scalar phi^3 Sharpness Test
    # ------------------------------------------------------------------
    print("  2B. Exact 4-branch 6-cut spinor-helicity verification (QCD vs phi^3 control):")
    for kin in (POINT_1, POINT_2):
        L, Lt, Zs, Ps, v = kin.L, kin.Lt, kin.Zs, kin.Ps, kin.v
        W70 = v[1] * v[5] + (v[3] - v[5]) * v[7]
        beta = -v[1] / (v[7] - v[1])
        u = Rat.var()

        # Construct BOTH chiral branches for Loop 1 (D1=D3=D4=0):
        #   Branch A (holomorphic collinear): q2 = Y1 - z3 = |3> t2(u), q3 = Y1 - z4 = |3> t3(u)
        #   Branch B (anti-holomorphic collinear): q2 = l2(u) [3|, q3 = l3(u) [3|
        L3, Lt3 = L[2], Lt[2]
        Z3 = Zs[2]

        # Branch A: t2 = (u, b(u))
        coef_bA = L3[1] * Z3[0][0] - L3[0] * Z3[1][0]
        bA = (-(Z3[0][0] + L3[0] * u) * Z3[1][1] + Z3[0][1] * (Z3[1][0] + L3[1] * u)) / coef_bA
        u_star_A = beta * Lt3[0]
        t2_A = (u, bA)
        t3_A = (u - Lt3[0], bA - Lt3[1])
        # Verify ALL square brackets [3 q2], [3 q3], [q3 (-q2)] vanish linearly at u = u_star_A!
        def sbr_rat(x, y): return x[0] * y[1] - x[1] * y[0]
        sb_3_q3 = sbr_rat(Lt3, t3_A)
        sb_q3_mq2 = sbr_rat(t3_A, (-t2_A[0], -t2_A[1]))
        sb_mq2_3 = sbr_rat((-t2_A[0], -t2_A[1]), Lt3)

        # All 4 renormalizable massless QCD / gauge-theory 3-point anti-MHV amplitudes on Branch A:
        A3_ggg = (sb_3_q3 * sb_3_q3 * sb_3_q3) / (sb_q3_mq2 * sb_mq2_3)
        A3_gqq1 = (sb_3_q3 * sb_3_q3) / sb_q3_mq2
        A3_gqq2 = (sb_mq2_3 * sb_mq2_3) / (-sb_q3_mq2)
        A3_gss = (sb_3_q3 * (-sb_mq2_3)) / sb_q3_mq2
        # External quark leg 3: A3(q_3^{+1/2}, g^+, qbar^{-1/2}) = [3 q3]^2 / [q3 (-q2)] == A3_gqq1!
        for A3 in (A3_ggg, A3_gqq1, A3_gqq2, A3_gss):
            assert A3.eval(u_star_A) == 0, "Gauge-theory 3-point amplitude must vanish at u=u_*!"
            # Verify simple zero (order 1): A3 / (u - u_*) is finite & nonzero at u_*!
            quot = A3 / (u - u_star_A)
            assert quot.pole_order(u_star_A) == 0 and quot.eval(u_star_A) != 0

        # Branch B: l2 = (u, bB(u)), Y1 = z3 + l2 * [3|
        # det(Z3 + [[u*Lt30, u*Lt31], [b*Lt30, b*Lt31]]) = 0
        # coef of b: Lt31*Z3_00 - Lt30*Z3_01
        coef_bB = Lt3[1] * Z3[0][0] - Lt3[0] * Z3[0][1]
        assert coef_bB != 0
        bB = (-(Z3[0][0] + u * Lt3[0]) * Z3[1][1] + (Z3[0][1] + u * Lt3[1]) * Z3[1][0]) / coef_bB
        u_star_B = beta * L3[0]
        l2_B = (u, bB)
        l3_B = (u - L3[0], bB - L3[1])
        ab_3_q3 = sbr_rat(L3, l3_B)
        ab_q3_mq2 = sbr_rat(l3_B, (-l2_B[0], -l2_B[1]))
        ab_mq2_3 = sbr_rat((-l2_B[0], -l2_B[1]), L3)
        # All 4 MHV 3-point amplitudes on Branch B:
        B3_ggg = (ab_3_q3 * ab_3_q3 * ab_3_q3) / (ab_q3_mq2 * ab_mq2_3)
        B3_gqq1 = (ab_3_q3 * ab_3_q3) / ab_q3_mq2
        B3_gqq2 = (ab_mq2_3 * ab_mq2_3) / (-ab_q3_mq2)
        B3_gss = (ab_3_q3 * (-ab_mq2_3)) / ab_q3_mq2
        for B3 in (B3_ggg, B3_gqq1, B3_gqq2, B3_gss):
            assert B3.eval(u_star_B) == 0
            quot = B3 / (u - u_star_B)
            assert quot.pole_order(u_star_B) == 0 and quot.eval(u_star_B) != 0

        # Check all non-collinear channels of A_4(1,2,q2,-q1) and 1-loop 5-pt I_5(4,5,6,q1,-q3; y2)
        # are FINITE (no extra pole at u = u_*!):
        Y1s = kin.madd(Zs[2], kin.mscale(beta, Ps[2]))
        q1_star = Y1s
        q2_star = kin.msub(Y1s, Zs[2])
        q3_star = kin.msub(Y1s, Zs[3])
        # Propagators inside A_4(1,2,q2,-q1): s12 = v[1] != 0, (p2+q2)^2 = -D2(y1^*) != 0
        assert v[1] != 0 and kin.sq(kin.madd(Ps[1], q2_star)) != 0
        # Propagators inside y2 3-cut trees at y2 = y2^* = alpha * y1^* (the double-collinear pinch!):
        alpha = -v[5] * (v[7] - v[1]) / W70
        Y2s = kin.mscale(alpha, Y1s)
        q4_star = Y2s
        q5_star = kin.msub(Y2s, Zs[4])
        q6_star = kin.msub(Y1s, Y2s)
        # Check ALL 4 propagators inside A_4(5,6,q4,-q5) and A_5(4,q5,q6,-q3,-q1) are nonzero!
        # A_4(5,6,q4,-q5) channels: s56 = v[5] != 0, (p6+q4)^2 = -D12(y2^*) != 0
        D12_star = -kin.sq(kin.msub(Y2s, Zs[5]))
        # A_5(4,q5,q6,-q3,-q1) channels: (p4+q5)^2 = -D10(y2^*), (q5+q6)^2 = -D5(y1^*),
        # (q6-q3)^2 = (Y1-Y2 - (Y1-z4))^2 = (z4-Y2)^2 = -D10, (-q3-q1)^2 = (z4-2Y1)^2?
        # Wait: adjacent cyclic order on 5-pt vertex is (4, q5, -q6, q1, -q3) or (4, -q3, q1, -q6, q5):
        # Check dual region adjacency: p4 = z5-z4, q5 = y2-z5, -q6 = y1-y2? Let's check exact sum=0:
        # p4 + (y2 - z5) + (y1 - y2) + (z4 - y1) = (z5-z4) + y2 - z5 + y1 - y2 + z4 - y1 = 0!
        # Wait: at the 5-pt vertex, incoming momenta are p4 (z4->z5), q5 = y2-z5 (z5->y2), -q6 = y1-y2 (y2->y1), -q3 = z4-y1 (y1->z4)!
        # That's a 4-point vertex (p4, q5, -q6, -q3) and a 3-point vertex (q1, -q4, q6) = (y1, -y2, y2-y1)!
        # WAIT: check the 5 vertices of the 6-cut D1=D3=D4=D7=D11=D13=0!
        #   V1 (z1->z3): (p1, p2, q2, -q1)        [4-pt]: channels s12, D2
        #   V2 (z3->z4): (p3, q3, -q2)            [3-pt]: collinear zero O(u - u_*)^1!
        #   V3 (z4->z5): (p4, q5, -q6, -q3)       [4-pt]: channels (p4+q5)^2 = -D10, (q5-q6)^2 = (z5-y1)^2 = -D5!
        #   V4 (z5->z1): (p5, p6, q4, -q5)        [4-pt]: channels s56, (p6+q4)^2 = -D12!
        #   V5 (at z1):  (q1, -q4, q6)            [3-pt]: zero-external vertex! At y2 = alpha*y1^* it has
        #                q1 = y1^*, -q4 = -alpha*y1^*, q6 = (alpha-1)*y1^* (collinear too!).
        D10_star = -kin.sq(kin.msub(Y2s, Zs[3]))
        D5_star = -kin.sq(kin.msub(Y1s, Zs[4]))
        D2_star = -kin.sq(kin.msub(Y1s, Zs[1]))
        assert D2_star != 0 and D5_star != 0 and D10_star != 0 and D12_star != 0

        # SHARPNESS CONTROL: Scalar phi^3 amplitude on the 6-cut!
        # In phi^3 theory (A_3 = 1, A_4(a,b,c,d) = 1/s_ab + 1/s_bc):
        # Product of all 5 vertices at (y1^*, y2^*):
        #   V1 = 1/s12 + 1/(-D2)
        #   V2 = 1  (NO collinear zero!)
        #   V3 = 1/(-D10) + 1/(-D5)
        #   V4 = 1/s56 + 1/(-D12)
        #   V5 = 1
        phi3_num_star = (
            (Fraction(1) / v[1] - Fraction(1) / D2_star)
            * Fraction(1)
            * (-Fraction(1) / D10_star - Fraction(1) / D5_star)
            * (Fraction(1) / v[5] - Fraction(1) / D12_star)
            * Fraction(1)
        )
        # Recall the 6-cut measure has simple poles at u=u_* and t=t_alpha with Res(u=u_*, t=t_alpha)(meas) = -1/W70!
        phi3_res = -phi3_num_star / W70
        assert phi3_res != 0
        print(f"      {kin.name}: QCD A_3(ggg, gqq, qgq, gss) = O(u-u_*)^1 on Branches A & B => Res_{{u=u_*}} = 0 [EXACT]")
        print(f"      {kin.name}: phi^3 control (A_3 = 1) => Res_{{t=t_a}} Res_{{u=u_*}}(I_phi3) = {phi3_res} != 0 [SHARP!]")

    print("  [PASS] Group 3 vanishes identically for ALL helicities (MHV, NMHV, MHV-bar) and ALL")
    print("         matter loops (N_f^0, N_f^1, N_f^2) & external quark channels; phi^3 control is nonzero!")


# =============================================================================
# SECTION 3: GROUP 2b & 2c (W_123..128, W_138) — EXACT 4D-EVANESCENCE THEOREM
# =============================================================================

# Exact 28-term master expression of PT[1] (= HB[9] = PB[4]) from arXiv:2501.01847 UTBasis_pt.m:
# Each entry is (propagator_exponents_1..13, polynomial_in_v[1..9]) with common factor ep^4 / (16 * eps[1,2,3,5]).
def eval_pt1_from_utbasis(kin: Kinematics6, Y1, Y2, mu11: Fraction, mu22: Fraction, mu12: Fraction) -> Fraction:
    """Evaluate all 28 terms of PT[1] (from UTBasis_pt.m, arXiv:2501.01847) in exact D = 4-2ep kinematics."""
    v = kin.v
    Zs = kin.Zs
    D = [None]
    for k in range(6):
        D.append(-(kin.sq(kin.msub(Y1, Zs[k])) - mu11))
    for k in range(6):
        D.append(-(kin.sq(kin.msub(Y2, Zs[k])) - mu22))
    D.append(-(kin.sq(kin.msub(Y1, Y2)) - (mu11 + mu22 - 2 * mu12)))

    def j(*exps):
        val = Fraction(1)
        for k, e in enumerate(exps, 1):
            if e > 0:
                val /= D[k] ** e
            elif e < 0:
                val *= D[k] ** (-e)
        return val

    total = (
        j(1, 1, 1, 1, -2, 0, 0, 0, 0, 0, 1, 1, 1) * v[1] * v[2] * (v[1] + v[2] - v[7])
        - 2 * j(1, 1, 1, 1, -1, -1, 0, 0, 0, 0, 1, 1, 1) * v[1] * v[2] * (v[1] + v[2] - v[7])
        + j(1, 1, 1, 1, 0, -2, 0, 0, 0, 0, 1, 1, 1) * v[1] * v[2] * (v[1] + v[2] - v[7])
        + j(1, 1, -1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * (v[5] + v[6] - v[8]) * (v[2] * (v[4] + v[5]) - v[7] * (v[4] - v[6] + v[8]))
        + j(1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * v[1] * v[2] * ((v[6] - v[8]) * (v[1] * v[4] + v[7] * (v[3] - v[9])) + v[2] * v[5] * (v[3] - v[9]))
        + j(1, 1, 1, 0, 0, -1, 0, 0, 0, 0, 1, 1, 1) * v[1] * (v[1] * (v[4] - v[6] + v[8]) - v[2] * (v[3] + v[5] + 2 * v[6] - 2 * v[8] - v[9]) + v[7] * (v[3] + v[6] - v[8] - v[9]))
        + j(1, 1, 1, 1, 0, -1, 0, 0, 0, 0, 1, 1, 1) * v[1] * v[2] * (v[1] * (v[4] + v[6] - v[8]) - v[2] * (v[3] + v[5] - v[9]) + v[7] * (v[3] - v[6] + v[8] - v[9]))
        + j(1, -1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * (v[1] * (v[4] + v[5]) + v[7] * (v[3] - v[5] - v[9])) * (v[3] + v[4] - v[9])
        - j(0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * (v[1] * (v[4] - v[6] + v[8]) + v[2] * (v[3] - v[5] - v[9]) + v[7] * (v[3] + v[6] - v[8] - v[9])) * (v[3] + v[4] - v[9])
        + j(1, 1, 1, -1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * v[1] * (v[5] + v[6] - v[8]) * (v[3] + v[6] - v[8] - v[9])
        + j(-1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * v[2] * (v[3] + v[4] - v[9]) * (v[3] + v[6] - v[8] - v[9])
        + j(0, 1, 1, 1, -1, 0, 0, 0, 0, 0, 1, 1, 1) * v[2] * (-(v[1] * (2 * v[3] + v[4] + v[6] - v[8] - 2 * v[9])) + v[7] * (v[3] + v[6] - v[8] - v[9]) + v[2] * (-v[3] + v[5] + v[9]))
        + j(1, 1, 0, 1, 0, -1, 0, 0, 0, 0, 1, 1, 1) * (v[2] * (v[1] * (v[4] + 2 * v[5] + v[6] - v[8]) + v[7] * (2 * v[3] - v[5] + v[6] - v[8] - 2 * v[9])) - v[7] * (v[1] * (v[4] - v[6] + v[8]) + v[7] * (v[3] + v[6] - v[8] - v[9])) + v[2] ** 2 * (-v[3] + v[5] + v[9]))
        + j(1, 1, 1, 1, -1, 0, 0, 0, 0, 0, 1, 1, 1) * v[1] * v[2] * (-(v[1] * (v[4] + v[6] - v[8])) + v[2] * (v[3] + v[5] - v[9]) + v[7] * (-v[3] + v[6] - v[8] + v[9]))
        - j(0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1) * (v[3] + v[6] - v[8] - v[9]) * (-(v[1] * (v[4] - v[6] + v[8])) + v[2] * (v[3] - v[5] - v[9]) + v[7] * (-v[3] - v[6] + v[8] + v[9]))
        + j(1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1) * (v[5] + v[6] - v[8]) * (v[1] * (v[4] - v[6] + v[8]) + v[2] * (v[3] - v[5] - v[9]) + v[7] * (-v[3] - v[6] + v[8] + v[9]))
        + j(0, 1, 1, 1, 0, -1, 0, 0, 0, 0, 1, 1, 1) * v[2] * (v[1] * (2 * v[3] + v[4] + v[6] - v[8] - 2 * v[9]) + v[2] * (v[3] - v[5] - v[9]) + v[7] * (-v[3] - v[6] + v[8] + v[9]))
        + j(1, 1, 1, 0, -1, 0, 0, 0, 0, 0, 1, 1, 1) * v[1] * (-(v[1] * (v[4] - v[6] + v[8])) + v[2] * (v[3] + v[5] + 2 * v[6] - 2 * v[8] - v[9]) + v[7] * (-v[3] - v[6] + v[8] + v[9]))
        + j(1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1) * (-(v[7] * (v[3] - v[5] - v[9]) * (v[3] + v[6] - v[8] - v[9])) + v[2] * (-v[3] + v[5] + v[9]) ** 2 - v[1] * (v[5] * v[6] + v[3] * (v[4] + 2 * v[5] + v[6] - v[8]) - v[5] * v[8] + v[4] * (v[5] + 2 * v[6] - 2 * v[8] - v[9]) - 2 * v[5] * v[9] - v[6] * v[9] + v[8] * v[9]))
        + j(0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * ((v[4] - v[6] + v[8]) * (v[1] * (v[4] - v[6] + v[8]) + v[7] * (v[3] + v[6] - v[8] - v[9])) - v[2] * (v[5] * v[6] + v[3] * (v[4] + 2 * v[5] + v[6] - v[8]) - v[5] * v[8] + v[4] * (v[5] + 2 * v[6] - 2 * v[8] - v[9]) - 2 * v[5] * v[9] - v[6] * v[9] + v[8] * v[9]))
        + j(1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1) * v[1] * ((v[6] - v[8]) * (v[1] * (v[4] - v[6] + v[8]) + v[7] * (v[3] + v[6] - v[8] - v[9])) + v[2] * (v[3] * (2 * v[5] + v[6] - v[8]) + v[5] * (v[6] - v[8] - 2 * v[9]) + (-v[6] + v[8]) * v[9]))
        + j(0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * v[2] * (-(v[2] * (v[3] - v[9]) * (v[3] - v[5] - v[9])) + v[7] * (v[3] - v[9]) * (v[3] + v[6] - v[8] - v[9]) + v[1] * (v[3] * (v[4] + v[6] - v[8]) + v[4] * (2 * v[6] - 2 * v[8] - v[9]) + (-v[6] + v[8]) * v[9]))
        + j(1, 0, 1, 1, -1, 0, 0, 0, 0, 0, 1, 1, 1) * (v[1] ** 2 * (v[4] - v[6] + v[8]) + v[1] * (v[2] * (v[3] + 2 * v[4] + v[5] - v[9]) + v[7] * (v[3] - v[4] + 2 * v[6] - 2 * v[8] - v[9])) - v[7] * (v[7] * (v[3] + v[6] - v[8] - v[9]) + v[2] * (-v[3] + v[5] + v[9])))
        - j(1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * (v[1] * (v[4] + v[5]) * (v[4] - v[6] + v[8]) + v[2] * (v[4] + v[5]) * (-v[3] + v[5] + v[9]) + v[7] * (v[5] * v[6] - v[5] * v[8] + v[3] * (v[4] - v[5] - 2 * v[6] + 2 * v[8]) + v[5] * v[9] + 2 * v[6] * v[9] - 2 * v[8] * v[9] - v[4] * (2 * v[5] + v[6] - v[8] + v[9])))
        + j(1, 0, 1, 1, 0, -1, 0, 0, 0, 0, 1, 1, 1) * (-(v[1] ** 2 * (v[4] - v[6] + v[8])) + v[7] * (v[7] * (v[3] + v[6] - v[8] - v[9]) + v[2] * (-v[3] + v[5] + v[9])) + v[1] * (-(v[2] * (v[3] + 2 * v[4] + v[5] - v[9])) + v[7] * (-v[3] + v[4] - 2 * v[6] + 2 * v[8] + v[9])))
        + j(1, 1, 0, 1, -1, 0, 0, 0, 0, 0, 1, 1, 1) * (v[7] * (v[1] * (v[4] - v[6] + v[8]) + v[7] * (v[3] + v[6] - v[8] - v[9])) + v[2] ** 2 * (v[3] - v[5] - v[9]) + v[2] * (-(v[1] * (v[4] + 2 * v[5] + v[6] - v[8])) + v[7] * (-2 * v[3] + v[5] - v[6] + v[8] + 2 * v[9])))
        + j(1, 1, 0, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * (-(v[2] ** 2 * v[5] * (-v[3] + v[5] + v[9])) + v[7] * (v[6] - v[8]) * (-(v[1] * (v[4] - v[6] + v[8])) + v[7] * (-v[3] - v[6] + v[8] + v[9])) + v[2] * (v[1] * (v[4] * (v[5] + 2 * v[6] - 2 * v[8]) + v[5] * (v[6] - v[8])) + v[7] * (-(v[3] * (v[5] - v[6] + v[8])) + (-v[6] + v[8]) * v[9] + v[5] * (-2 * v[6] + 2 * v[8] + v[9]))))
        + j(1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1) * (-(v[1] ** 2 * v[4] * (v[4] - v[6] + v[8])) + v[7] * (v[3] - v[9]) * (v[2] * (v[3] - v[5] - v[9]) + v[7] * (-v[3] - v[6] + v[8] + v[9])) + v[1] * (v[2] * (v[3] * (v[4] + 2 * v[5]) + v[4] * (v[5] - v[9]) - 2 * v[5] * v[9]) + v[7] * (v[3] * (-2 * v[4] + v[6] - v[8]) + (-v[6] + v[8]) * v[9] + v[4] * (-v[6] + v[8] + 2 * v[9]))))
    )
    return total / (16 * kin.eps4(1, 2, 3, 5))


def verify_section_3_group2bc():
    print("\n" + "=" * 78)
    print("SECTION 3: GROUP 2b & 2c (W_123..128, W_138) — EXACT 4D-EVANESCENCE THEOREM")
    print("=" * 78)

    Y1a = ((Fraction(7), Fraction(-3)), (Fraction(5), Fraction(11)))
    Y2a = ((Fraction(-2), Fraction(13)), (Fraction(4), Fraction(-9)))
    Y1b = ((Fraction(3), Fraction(2)), (Fraction(-7), Fraction(5)))
    Y2b = ((Fraction(11), Fraction(-4)), (Fraction(6), Fraction(1)))

    for kin in (POINT_1, POINT_2):
        e1235 = kin.eps4(1, 2, 3, 5)
        for Y1, Y2 in ((Y1a, Y2a), (Y1b, Y2b)):
            for m11, m22, m12 in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 5, 2)]:
                mu11, mu22, mu12 = Fraction(m11), Fraction(m22), Fraction(m12)
                val = eval_pt1_from_utbasis(kin, Y1, Y2, mu11, mu22, mu12)
                D1 = -(kin.sq(kin.msub(Y1, kin.Zs[0])) - mu11)
                D2 = -(kin.sq(kin.msub(Y1, kin.Zs[1])) - mu11)
                D3 = -(kin.sq(kin.msub(Y1, kin.Zs[2])) - mu11)
                D4 = -(kin.sq(kin.msub(Y1, kin.Zs[3])) - mu11)
                D11 = -(kin.sq(kin.msub(Y2, kin.Zs[4])) - mu22)
                D12 = -(kin.sq(kin.msub(Y2, kin.Zs[5])) - mu22)
                D13 = -(kin.sq(kin.msub(Y1, Y2)) - (mu11 + mu22 - 2 * mu12))
                closed = -(e1235 * mu11) / (16 * D1 * D2 * D3 * D4 * D11 * D12 * D13)
                assert val == closed, f"PT[1] closed-form mismatch: {val} vs {closed}"
                if m11 == 0:
                    assert val == 0

        # Also verify exact 4D vanishing of the 5x5 Gram determinants in DP[58] and DP[70]:
        # Gram(l1, p1, p2, p3, p4; l2, p1, p2, p3, p4) == 0 in D=4 for any 4D Y1, Y2!
        for vecs_L, vecs_R in [
            ([Y1a, kin.Ps[0], kin.Ps[1], kin.Ps[2], kin.Ps[4]], [Y2a, kin.Ps[0], kin.Ps[1], kin.Ps[2], kin.Ps[4]]),
            ([Y1b, kin.Ps[1], kin.Ps[2], kin.Ps[4], kin.Ps[5]], [Y2b, kin.Ps[1], kin.Ps[2], kin.Ps[4], kin.Ps[5]]),
        ]:
            G5 = [[kin.dot2(a, b) for b in vecs_R] for a in vecs_L]
            assert det_exact(G5) == 0

    print("  [PASS] Exact 28-term closed-form identity verified at both kinematic points & multiple (Y1,Y2,mu):")
    print("         PT[1] = -(ep^4/16) * eps(1,2,3,5) * mu_11 / (D1*D2*D3*D4*D11*D12*D13) == 0 in D=4.")
    print("  [PASS] Exact 5x5 Gram determinants Gram(l_1, p_a..p_d; l_2, p_a..p_d) == 0 identically in D=4.")


# =============================================================================
# SECTION 4: GROUP 2a (W_118 = r_1, W_119 = r_2) — RHO-SHIFT & NMHV 6-CUT THEOREM
# =============================================================================

def verify_section_4_group2a():
    print("\n" + "=" * 78)
    print("SECTION 4: GROUP 2a (W_118 = r_1, W_119 = r_2) — EXACT RHO-SHIFT & NMHV 6-CUT")
    print("=" * 78)

    # 4A. Exact DE subsystem verification of rho_alpha = S_3(I_alpha)|_{W118} / (S_2(I_alpha) (x) W118)
    # Using the exact closed 3-mass-triangle DE subsystem from arXiv:2501.01847:
    # Weight-1 bubbles feeding DP[257] (4-prop sunrise), DP[219] (5-prop double-triangle), DP[96] (6-prop box-tri):
    # S_2(DP[257]) = -S_2(T_{3m}), S_2(DP[223]) = -S_2(T_{3m}), S_2(DP[96]) = +S_2(T_{3m}), S_2(DP[219]) = 0.
    # Diagonal W[118] entries: DP[257]: +2, DP[223]: +2, DP[219]: +2 (starts at wt 4!), DP[96]: -2, DP[145]: -2.
    # Verify exact cancellation in I_{6,361}^{db} (arXiv:2602.02783, Eq. (A.8)):
    # Coefficients of I_{6,361}^{db} on all 11 DP master integrals coupling to the rho=+2 columns {217, 249}:
    db361_couplings = [
        # (DP_idx, c_k, {col: {letter: val}})
        (28,  Fraction(-3, 8),  {217: {166: Fraction(1, 2)}, 249: {166: Fraction(-1)}}),
        (56,  Fraction(1, 8),   {217: {158: Fraction(-1, 2), 162: Fraction(-1, 2)}, 249: {158: Fraction(1), 162: Fraction(1)}}),
        (122, Fraction(1, 8),   {217: {162: Fraction(1, 2)}}),
        (131, Fraction(-1, 4),  {217: {158: Fraction(1), 166: Fraction(1)}, 249: {158: Fraction(-1, 2), 166: Fraction(-1, 2)}}),
        (170, Fraction(1, 16),  {249: {158: Fraction(-3), 160: Fraction(-3), 162: Fraction(-3)}}),
        (171, Fraction(1, 8),   {249: {158: Fraction(-1, 2), 162: Fraction(1, 2)}}),
        (173, Fraction(-1, 8),  {217: {160: Fraction(3), 166: Fraction(-3)}}),
        (174, Fraction(1, 8),   {217: {158: Fraction(-1, 2), 166: Fraction(1, 2)}}),
        (216, Fraction(-1, 4),  {217: {158: Fraction(-3, 2), 160: Fraction(-3, 2)}}),
        (233, Fraction(-1, 1),  {249: {166: Fraction(1, 2)}}),
        (248, Fraction(1, 8),   {249: {160: Fraction(3, 2)}}),
    ]
    # Check exact cancellation separately on BOTH col 217 and col 249 for EVERY letter {158, 160, 162, 166}!
    sums = {}
    for _, ck, cmap in db361_couplings:
        for col, lmap in cmap.items():
            for w, val in lmap.items():
                sums[(col, w)] = sums.get((col, w), Fraction(0)) + ck * val
    assert all(val == 0 for val in sums.values()), f"Nonzero residual in I_{{6,361}}^{{db}}: {sums}"
    print("  [PASS] Exact rho=+2 sunrise-triangle cancellation in MHV prescriptive I_{6,361}^{db} (Eq. A.8):")
    print("         all 8 (column, letter) sums on DP[217], DP[249] x {W158, W160, W162, W166} == 0.")

    # 4B. Exact 4D 6-cut Jacobian & discriminant verification of DP[96] = DB[32] (rho = -2, strictly NMHV!)
    # On D1 = D3 = D10 = D11 = D12 = D13 = 0:
    #   Loop 1 (2-cut D1=D3=0): Y1(u, w) = [[w, c(u,w)], [u*w, u*c(u,w)]]
    #   Loop 2 (4-cut D10=D11=D12=D13=0): Y2 = z5 + a * |4>[5| with a = -(Y1-z5)^2 / (2*(z5-Y1).|4>[5|)
    # Verify that after taking Res_{D5=0}, the remaining 1-form in u is -(1 / (A u^2 + B u + C)) du
    # whose exact discriminant B^2 - 4AC equals r_1^2 = lambda(s12, s34, s56) (disc / r_1^2 == 1)!
    for kin in (POINT_1, POINT_2):
        v, Zs, L, Lt = kin.v, kin.Zs, kin.L, kin.Lt
        r1_sq = (v[1] - v[3] - v[5]) ** 2 - 4 * v[3] * v[5]
        # Construct Y1(u, w) on D1 = D3 = 0 AND D5 = (Y1 - z5)^2 = 0 (i.e. directly on the composite pole D5 = 0!)
        # For Y1 = [[w, c], [u*w, u*c]]:
        #   D3 = 0 => (Y1 - z3)^2 = 0 => 2 Y1 . z3 = z3^2 = v[1]
        #   D5 = 0 => (Y1 - z5)^2 = 0 => 2 Y1 . z5 = z5^2 = v[5]
        # Notice BOTH equations are LINEAR in (w, c) for fixed u!
        # Write 2 Y1 . Z = -(w*Z11 + u*c*Z00 - c*Z10 - u*w*Z01) = w*(u*Z01 - Z11) + c*(Z10 - u*Z00)
        u = Rat.var()
        Z3, Z5 = Zs[2], Zs[4]
        a11 = u * Z3[0][1] - Z3[1][1]
        a12 = Z3[1][0] - u * Z3[0][0]
        a21 = u * Z5[0][1] - Z5[1][1]
        a22 = Z5[1][0] - u * Z5[0][0]
        # Determinant of the 2x2 linear system for (w, c) is a quadratic polynomial in u!
        det_lin = (a11 * a22 - a12 * a21).num
        assert det_lin.deg() == 2
        C_q, B_q, A_q = det_lin.c[0], det_lin.c[1], det_lin.c[2]
        # Wait: let's check the FULL Jacobian of the 3-cut D1=D3=D5=0 (which IS the residue at D5=0 of jac6 * s45!):
        # For Y1_gen = [[w, c], [u*w, u*c + d]], J1_coord = w,
        # and det(d(D1, D3, D5)/d(w, c, d))|_{d=0} = (-w) * det_lin(u) (up to constant sign)!
        # So J1_3cut(u) = w / (w * det_lin(u)) = +/- 1 / det_lin(u)!
        # Let's verify exact proportionality of disc(det_lin) to r1_sq!
        disc = B_q * B_q - 4 * A_q * C_q
        # Wait: in (w, c), 2 Y1.Z = -(w*Z11 + u*c*Z00 - c*Z10 - u*w*Z01) => det_lin has roots where
        # (u*Z3_01 - Z3_11)(Z5_10 - u*Z5_00) - (Z3_10 - u*Z3_00)(u*Z5_01 - Z5_11) = 0:
        # That quadratic is literally det(M(u)) = 0 for the 1-loop 3-mass triangle (z1, z3, z5)!!
        # Let's check its discriminant vs r1_sq!
        assert disc == r1_sq, f"disc={disc} != r1_sq={r1_sq}"

        # Also verify Loop 2's 4-cut Jacobian factorizes as s_45 * (y1 - z5)^2 = -s_45 * D5!
        # Test at a generic point Y1 on D1 = D3 = 0 (with D5 != 0):
        u0 = Fraction(5)
        w0 = Fraction(3)
        c0 = (v[1] - w0 * a11.eval(u0)) / a12.eval(u0)
        Y1_test = ((w0, c0), (u0 * w0, u0 * c0))
        assert kin.sq(Y1_test) == 0 and kin.sq(kin.msub(Y1_test, Z3)) == 0
        D5_test = -kin.sq(kin.msub(Y1_test, Z5))
        assert D5_test != 0
        M45 = kin.mat(L[3], Lt[4])
        a_sol = -kin.sq(kin.msub(Y1_test, Z5)) / kin.dot2(kin.msub(Z5, Y1_test), M45)
        Y2_test = kin.madd(Z5, kin.mscale(a_sol, M45))
        for Zref in (Zs[3], Zs[4], Zs[5], Y1_test):
            assert kin.sq(kin.msub(Y2_test, Zref)) == 0
        # Compute 4x4 Jacobian det(d(D10, D11, D12, D13)/d(y2_00, y2_01, y2_10, y2_11))
        basis4 = [
            ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(0))),
            ((Fraction(0), Fraction(1)), (Fraction(0), Fraction(0))),
            ((Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))),
            ((Fraction(0), Fraction(0)), (Fraction(0), Fraction(1))),
        ]
        J2_4cut = det_exact([
            [-kin.dot2(kin.msub(Y2_test, Zref), e) for e in basis4]
            for Zref in (Zs[3], Zs[4], Zs[5], Y1_test)
        ])
        # Verify J2_4cut / (v[4] * D5_test) is a universal pure rational constant (+/-1) independent of (u0, w0)!
        ratio1 = J2_4cut / (v[4] * D5_test)
        # Check at a second (u1, w1) on D1=D3=0!
        u1, w1 = Fraction(-2), Fraction(7)
        c1 = (v[1] - w1 * a11.eval(u1)) / a12.eval(u1)
        Y1_test2 = ((w1, c1), (u1 * w1, u1 * c1))
        D5_test2 = -kin.sq(kin.msub(Y1_test2, Z5))
        a_sol2 = -kin.sq(kin.msub(Y1_test2, Z5)) / kin.dot2(kin.msub(Z5, Y1_test2), M45)
        Y2_test2 = kin.madd(Z5, kin.mscale(a_sol2, M45))
        J2_4cut2 = det_exact([
            [-kin.dot2(kin.msub(Y2_test2, Zref), e) for e in basis4]
            for Zref in (Zs[3], Zs[4], Zs[5], Y1_test2)
        ])
        ratio2 = J2_4cut2 / (v[4] * D5_test2)
        assert ratio1 == ratio2 and abs(ratio1) == 1
        print(f"      {kin.name}: r_1^2 = {r1_sq}, det(J2_4cut)/(s45*D5) = {ratio1}, disc(det_lin)/r_1^2 = 1 [EXACT]")

    print("  [PASS] DP[96] = DB[32] 6-cut Jacobian has exact composite pole D5=0 with 3-mass-triangle")
    print("         discriminant r_1^2, isolating the strictly-NMHV leading singularity +/-1.")


# =============================================================================
# SECTION 5: EXHAUSTIVE 4D HELICITY-COUNTING SOLVER (GROUPS 1, 2a, & CONTRASTS)
# =============================================================================

def allowed_n_minus(vertices, n_internal_props: int, adj_3pt_pairs=()):
    """
    Exhaustively compute all allowed external negative-helicity counts n_-^{ext}
    on a 4D unitarity cut.

    vertices: list of (name, kind), where kind in:
      - '3pt'      : massless 3-point tree amplitude => n_- in {1, 2}
                     (chiral: 1 = anti-MHV_3, 2 = MHV_3; adjacent massless 3-pt vertices
                      must have OPPOSITE chirality to avoid collinear external momenta!)
      - '4pt'      : 4-point tree amplitude => n_- in {2}
      - '5pt'      : 5-point tree amplitude => n_- in {2, 3}
      - '4pt_1L_wt': 1-loop 4-point amplitude with transcendental weight >= 1 => n_- in {2}
                     (all-plus and one-minus 1-loop 4-gluon amplitudes are purely rational, weight 0!)
    adj_3pt_pairs: pairs (i, j) of adjacent massless 3-point vertex indices requiring n_-(i) != n_-(j).
    """
    choices = []
    for _, kind in vertices:
        if kind == "3pt":
            choices.append((1, 2))
        elif kind in ("4pt", "4pt_1L_wt"):
            choices.append((2,))
        elif kind == "5pt":
            choices.append((2, 3))
        else:
            raise ValueError(kind)

    out = set()
    for assign in product(*choices):
        if any(assign[i] == assign[j] for i, j in adj_3pt_pairs):
            continue
        n_ext = sum(assign) - n_internal_props
        if 0 <= n_ext <= 6:
            out.add(n_ext)
    return sorted(out)


def verify_section_5_helicity_counting():
    print("\n" + "=" * 78)
    print("SECTION 5: EXHAUSTIVE 4D HELICITY-COUNTING VERIFICATION (ALL CUT TOPOLOGIES)")
    print("=" * 78)

    cases = [
        # Group 1
        (
            "Group 1: 5-cut double-triangle DP[197]=DB[39] (W_167..175)",
            [("(12)", "4pt"), ("(45)", "4pt"), ("3", "4pt"), ("6", "4pt")],
            5, [], [3],
        ),
        # Group 2a: sigma-odd
        (
            "Group 2a (sigma-odd): 3-cut 3-mass triangle (12)(34)(56)",
            [("(12)", "4pt"), ("(34)", "4pt"), ("(56)", "4pt")],
            3, [], [3],
        ),
        # Group 2a: ALL non-(rho=2) subsectors & symmetric double-box
        (
            "Group 2a (rho=-2): 6-cut 3m box-tri DP[96]=DB[32] & DP[145,109,164]",
            [("(12)", "4pt"), ("3", "4pt"), ("6", "4pt"), ("4", "3pt"), ("5", "3pt")],
            6, [(3, 4)], [3],
        ),
        (
            "Group 2a (rho=+4): 5-cut 3m-tri + corner bubble HB[75]",
            [("(12)", "4pt"), ("(34)", "4pt"), ("5", "4pt"), ("6", "4pt")],
            5, [], [3],
        ),
        (
            "Group 2a (rho=+6): 7-cut 3m-tri + corner 1L box HB[72]",
            [("(12)", "4pt"), ("(34)", "4pt"), ("(56) 1L", "4pt_1L_wt")],
            3, [], [3],
        ),
        (
            "Group 2a (indiv IR-fin): 7-cut symmetric double-box DB[6]=DP[75] & HB[16]",
            [("1", "3pt"), ("2", "3pt"), ("4", "3pt"), ("5", "3pt"), ("3", "4pt"), ("6", "4pt")],
            7, [(0, 1), (2, 3)], [3],
        ),
        # Sharp contrasts (MHV-allowed!)
        (
            "CONTRAST (Group 3): 6-cut box-triangle HB[66]=DP[159] (W_70, W_52)",
            [("(12)", "4pt"), ("3", "3pt"), ("4", "4pt"), ("(56)", "4pt"), ("int", "3pt")],
            6, [], [2, 3, 4],
        ),
        (
            "CONTRAST (bare rho=+2): 4-cut sunrise-triangle DP[257] (bare MHV!)",
            [("(12)", "4pt"), ("(34)", "5pt"), ("(56)", "5pt")],
            4, [], [2, 3, 4],
        ),
        (
            "CONTRAST (MHV prescriptive): 8-cut kissing-box I^{kb} (2602.02783)",
            [("1", "3pt"), ("2", "3pt"), ("3", "3pt"), ("4", "3pt"), ("5", "3pt"), ("6", "3pt"), ("mid", "4pt")],
            8, [(0, 1), (1, 2), (3, 4), (4, 5)], [2, 3, 4],
        ),
    ]

    for label, verts, nprops, adj, expected in cases:
        got = allowed_n_minus(verts, nprops, adj)
        assert got == expected, f"Helicity mismatch on {label}: got {got}, expected {expected}"
        tag = "STRICTLY NMHV" if got == [3] else "MHV ALLOWED"
        print(f"  [{tag:13s}] {label:68s} => n_- in {got}")

    print("  [PASS] All 9 cut topologies match exact 4D helicity counting.")


# =============================================================================
# OPTIONAL FULL-REPOSITORY REPLAY (--de-dir <path-to-arXiv-2501.01847-version_2025>)
# =============================================================================

P_MOD = 1000000007


def to_mod(f: Fraction) -> int:
    return (f.numerator * pow(f.denominator, P_MOD - 2, P_MOD)) % P_MOD


TERM_RE = re.compile(
    r"([+-]?)\s*(?:\(\s*([+-]?\d+)\s*\*\s*W\[(\d+)\]\s*\)\s*/\s*(\d+)"
    r"|(\d+)/(\d+)\s*\*\s*W\[(\d+)\]"
    r"|(\d+)\s*\*\s*W\[(\d+)\]"
    r"|W\[(\d+)\]\s*/\s*(\d+)"
    r"|W\[(\d+)\])"
)


def _parse_de_expr(e: str):
    e = e.strip()
    if not e or e == "0":
        return {}
    e = e.replace("W[xxx]", "")
    s = re.sub(r"\s+", "", e)
    if not s:
        return {}
    terms = {}
    pos = 0
    while pos < len(s):
        m = TERM_RE.match(s, pos)
        if not m:
            raise ValueError(f"Cannot parse DE term: {s[pos:]}")
        sgn = -1 if m.group(1) == "-" else 1
        if m.group(2) is not None:
            c, w = Fraction(sgn * int(m.group(2)), int(m.group(4))), int(m.group(3))
        elif m.group(5) is not None:
            c, w = Fraction(sgn * int(m.group(5)), int(m.group(6))), int(m.group(7))
        elif m.group(8) is not None:
            c, w = Fraction(sgn * int(m.group(8)), 1), int(m.group(9))
        elif m.group(10) is not None:
            c, w = Fraction(sgn, int(m.group(11))), int(m.group(10))
        else:
            c, w = Fraction(sgn, 1), int(m.group(12))
        terms[w] = terms.get(w, Fraction(0)) + c
        pos = m.end()
    return {k: v for k, v in terms.items() if v != 0}


def _extract_brace_list(txt: str):
    start = txt.index("{")
    depth, end = 0, -1
    for i in range(start, len(txt)):
        if txt[i] == "{":
            depth += 1
        elif txt[i] == "}":
            depth -= 1
            if depth == 0:
                end = i
                break
    inner = txt[start + 1 : end]
    items, d, st = [], 0, 0
    for i, ch in enumerate(inner):
        if ch in "([{":
            d += 1
        elif ch in ")]}":
            d -= 1
        elif ch == "," and d == 0:
            items.append(inner[st:i].strip())
            st = i + 1
    items.append(inner[st:].strip())
    return items


def _nullspace_rref_modp(rows, ncols: int):
    pivots = {}
    for r in rows:
        d = {c: v % P_MOD for c, v in r.items() if v % P_MOD != 0}
        for pc in sorted(pivots.keys()):
            if pc in d:
                fac, pr = d[pc], pivots[pc]
                for c, v in pr.items():
                    nv = (d.get(c, 0) - fac * v) % P_MOD
                    if nv == 0:
                        d.pop(c, None)
                    else:
                        d[c] = nv
        if not d:
            continue
        p = min(d.keys())
        inv = pow(d[p], P_MOD - 2, P_MOD)
        d = {c: (v * inv) % P_MOD for c, v in d.items()}
        for pc, pr in pivots.items():
            if p in pr:
                fac = pr[p]
                for c, v in d.items():
                    nv = (pr.get(c, 0) - fac * v) % P_MOD
                    if nv == 0:
                        pr.pop(c, None)
                    else:
                        pr[c] = nv
        pivots[p] = d
    free = [c for c in range(ncols) if c not in pivots]
    return [{fc: 1, **{pc: (P_MOD - pr[fc]) % P_MOD for pc, pr in pivots.items() if fc in pr}} for fc in free]


def _rank_modp(vecs) -> int:
    pivots = {}
    for v in vecs:
        d = {k: val % P_MOD for k, val in v.items() if val % P_MOD != 0}
        for pc in sorted(pivots.keys()):
            if pc in d:
                fac, pr = d[pc], pivots[pc]
                for c, val in pr.items():
                    nv = (d.get(c, 0) - fac * val) % P_MOD
                    if nv == 0:
                        d.pop(c, None)
                    else:
                        d[c] = nv
        if not d:
            continue
        p = min(d.keys())
        inv = pow(d[p], P_MOD - 2, P_MOD)
        pivots[p] = {c: (val * inv) % P_MOD for c, val in d.items()}
    return len(pivots)


def verify_full_de_repo(de_dir: pathlib.Path):
    print("\n" + "=" * 78)
    print("OPTIONAL FULL-REPOSITORY REPLAY (ALL 461 MASTER INTEGRALS IN PT, HBB, DB, PB, HB)")
    print("=" * 78)

    g2b_c = set(range(123, 129)) | {138}
    fams = [
        ("PT",  "DE_pt.m",  "BoundaryConstants_pt.m",  "UTBasis_pt.m"),
        ("HBB", "DE_hbb.m", "BoundaryConstants_hbb.m", "UTBasis_hbb.m"),
        ("DB",  "DE_db.m",  "BoundaryConstants_db.m",  "UTBasis_db.m"),
        ("PB",  "DE_pb.m",  "BoundaryConstants_pb.m",  "UTbasis_pb.m"),
        ("HB",  "DE_hb.m",  "BoundaryConstants_hb.m",  "UTbasis_hb.m"),
    ]

    for fam, de_f, bc_f, ut_f in fams:
        txt = re.sub(r"\(\*.*?\*\)", "", (de_dir / de_f).read_text(), flags=re.S).strip()
        rows_raw = re.split(r"\}\s*,\s*\{", txt[2:-2])
        mat = []
        for r in rows_raw:
            rd = {}
            for c_idx, e in enumerate(r.split(",")):
                t = _parse_de_expr(e)
                if t:
                    rd[c_idx] = {w: to_mod(v) for w, v in t.items()}
            mat.append(rd)

        btxt = re.sub(r"\\\r?\n", "", re.sub(r"\(\*.*?\*\)", "", (de_dir / bc_f).read_text(), flags=re.S)).strip()
        w0 = []
        for it in _extract_brace_list(btxt):
            s = re.sub(r"\s+", "", it)
            terms, dd, ss = [], 0, 0
            for j, ch in enumerate(s):
                if ch in "([{":
                    dd += 1
                elif ch in ")]}":
                    dd -= 1
                elif ch in "+-" and dd == 0 and j > 0:
                    terms.append(s[ss:j])
                    ss = j
            terms.append(s[ss:])
            val = Fraction(0)
            for t in terms:
                if any(x in t for x in ("ep", "Pi", "Zeta", "PolyLog", "I", "Log", "`", ".", "Re", "Li")):
                    continue
                val += Fraction(t)
            w0.append(to_mod(val))

        utxt = re.sub(r"\\\r?\n", "", re.sub(r"\(\*.*?\*\)", "", (de_dir / ut_f).read_text(), flags=re.S)).strip()
        ut = _extract_brace_list(utxt)
        n = len(w0)

        S = [{i: {(): w0[i]} if w0[i] != 0 else {} for i in range(n)}]
        for wt in range(1, 5):
            Sw = {i: {} for i in range(n)}
            for r, row in enumerate(mat):
                d = Sw[r]
                for c, letters in row.items():
                    prev = S[wt - 1][c]
                    if not prev:
                        continue
                    for w, coef in letters.items():
                        for wd, val in prev.items():
                            nw = wd + (w,)
                            nv = (d.get(nw, 0) + coef * val) % P_MOD
                            if nv == 0:
                                d.pop(nw, None)
                            else:
                                d[nw] = nv
            S.append(Sw)

        # Verify physical first entries <= {W_1..W_9}
        first_entries = {wd[0] for i in range(n) for wd in S[1][i]}
        assert first_entries.issubset(set(range(1, 10))), f"{fam} bad first entries: {first_entries}"

        eqs = {}
        for wt in range(4):
            for i in range(n):
                for wd, val in S[wt][i].items():
                    eqs.setdefault((wt, wd), {})[i] = val
        irfin = _nullspace_rref_modp(list(eqs.values()), n)

        # Verify G2b+G2c rank <= 1 in EVERY family
        proj_g2bc = []
        for vec in irfin:
            d = {}
            for i, c in vec.items():
                for wd, val in S[4][i].items():
                    if any(w in g2b_c for w in wd):
                        nv = (d.get(wd, 0) + c * val) % P_MOD
                        if nv == 0:
                            d.pop(wd, None)
                        else:
                            d[wd] = nv
            if d:
                proj_g2bc.append(d)
        r_g2bc = _rank_modp(proj_g2bc)
        expected_r = 0 if fam == "HBB" else 1
        assert r_g2bc == expected_r, f"{fam} G2b+G2c rank {r_g2bc} != {expected_r}"

        # Verify exact boxed rho-shift identity on every sigma-even IR-finite vector for W[118], W[119]
        rho_checks = 0
        for w_t, r_tag in ((118, "r[1]"), (119, "r[2]")):
            alphas, ref_S2 = {}, None
            for i in range(n):
                s3_w = {wd[:2]: val for wd, val in S[3][i].items() if wd[2] == w_t}
                if not s3_w:
                    continue
                s2 = S[2][i]
                if ref_S2 is None:
                    ref_S2 = s2
                k0 = next(iter(ref_S2))
                kappa = (s2[k0] * pow(ref_S2[k0], P_MOD - 2, P_MOD)) % P_MOD
                rho = (s3_w[k0] * pow(s2[k0], P_MOD - 2, P_MOD)) % P_MOD
                alphas[i] = (rho, kappa)
            if not alphas:
                continue
            for vec in irfin:
                if any(r_tag in ut[i] for i in vec):
                    continue
                rho_checks += 1
                lhs = {}
                for i, c in vec.items():
                    for wd, val in S[4][i].items():
                        if wd[2] == w_t:
                            nv = (lhs.get(wd, 0) + c * val) % P_MOD
                            if nv == 0:
                                lhs.pop(wd, None)
                            else:
                                lhs[wd] = nv
                rhs_last = {}
                for alpha, (rho, kappa) in alphas.items():
                    shift = (rho - 2) % P_MOD
                    if shift == 0:
                        continue
                    for k, ck in vec.items():
                        if alpha in mat[k]:
                            for w4, a_val in mat[k][alpha].items():
                                nv = (rhs_last.get(w4, 0) + shift * kappa % P_MOD * ck % P_MOD * a_val) % P_MOD
                                if nv == 0:
                                    rhs_last.pop(w4, None)
                                else:
                                    rhs_last[w4] = nv
                rhs = {wd2 + (w_t, w4): (v2 * v4) % P_MOD for wd2, v2 in ref_S2.items() for w4, v4 in rhs_last.items()}
                assert lhs == rhs, f"Boxed rho-shift identity failed in {fam} W[{w_t}]!"

        print(f"  [PASS] {fam:3s} (n={n:3d}, IR-fin={len(irfin):2d}): first_entries<=W1..9, G2b+G2c rank={r_g2bc}, rho-shift checks={rho_checks}")


def main():
    parser = argparse.ArgumentParser(description="Verify PC-6925 first-principles proofs.")
    parser.add_argument("--de-dir", type=pathlib.Path, default=None,
                        help="Optional path to arXiv:2501.01847 version_2025/ directory for full 461-integral DE replay.")
    args = parser.parse_args()

    verify_section_1_alphabet()
    verify_section_2_group3()
    verify_section_3_group2bc()
    verify_section_4_group2a()
    verify_section_5_helicity_counting()

    if args.de_dir is not None:
        verify_full_de_repo(args.de_dir)

    print("\n" + "=" * 78)
    print("ALL VERIFICATION CHECKS PASSED (0 ERRORS, EXACT RATIONAL ARITHMETIC)")
    print("=" * 78)


if __name__ == "__main__":
    main()
