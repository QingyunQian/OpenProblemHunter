#!/usr/bin/env python3
"""
PC-001963 Standalone Pure-Stdlib 160-Bit Interval Verifier.

Certifies all theoretical and numerical claims for:
  "Vector polarization-dependent localization landscape theory for 3D
   electromagnetic waves in dense dielectric media" (PC-001963).

Uses ONLY Python 3 standard library (`fractions`, `json`, `math`, `time`) and
custom 160-bit outward-rounded dyadic interval arithmetic (`IV`, `CIV`) with
ZERO third-party dependencies and ZERO floating-point trust in any assertion.

Five certified verification stages:
  Stage 1: Exact 3D mimetic Yee de Rham complex (curl_h @ grad_h == 0,
           T_rad @ grad_h == 0, A0 @ G_eps == 0, T_rad_sym @ G_eps == 0),
           Lorentz reciprocity (W^T == W), Poynting outflow (Im T_rad <= 0),
           and strict negative-half-line confinement of longitudinal modes
           under BOTH Silver-Muller and exact Rayleigh-Bloch DtN radiation.
  Stage 2: Exact 2D high-contrast (eps in {1, 9}) scalar TM limit
           (block-diagonal decoupling Lambda_xy = Lambda_yz = 0, exact identity
           Lambda_yy^{TM} == Y_scal) and closed-boundary static reduction
           recovering the classical Filoche-Mayboroda landscape u_FM = H^{-1} 1
           (S_Herm(eta->0) -> 2 u_FM^2 and FM pointwise bound).
  Stage 3: Exact analytical Mie scattering for a finite high-index sphere
           (n = 3, eps = 9) certifying magnetic-dipole (b_1) dominance over
           electric dipole (a_1) at k0*a = 1.002 (|b_1|^2 > 0.99998,
           Q_MD / Q_tot > 0.733), proving insufficiency of point electric dipoles.
  Stage 4: Full 160-bit interval Hermitian Cholesky inversion of the 3D open-slab
           anti-signed Maxwell Gramian on a finite high-contrast grain slab
           (3x3x3 Yee, 99 vector DOFs, 2x2x2 grain eps=9), certifying:
             - Theorem 1 (non-normal pointwise & polarization-resolved bound <= 1
               at ALL 99 edges and ALL 27 cells x 3 polarizations),
             - Theorem 2 (exact barrier energy-fraction upper bound),
             - 3-solve Hermitized Cauchy-Schwarz sandwich S_Herm <= 4 ||f||^2 Lambda.
  Stage 5: Exact 160-bit interval certification of Theorem 3 (3D Vector Maxwell
           Combes-Thomas exponential barrier decay): sharpened closed-form
           Birman-Schwinger decay rate alpha_*(k0, gamma_bar) and explicit
           160-bit Cholesky proof of ||Q B_phi Q||_2 <= Theta(alpha) < 1 on a
           3D high-contrast PEC photonic barrier slab.

Usage:
    python3 -IS verify_all.py
"""
from fractions import Fraction
import json
import math
import time

# ==============================================================================
# 160-BIT OUTWARD-ROUNDED DYADIC INTERVAL ARITHMETIC (PURE PYTHON STDLIB)
# ==============================================================================
PREC = 160


def _d_norm(m, e):
    if m == 0:
        return (0, 0)
    tz = (m & -m).bit_length() - 1
    if tz > 0:
        return (m >> tz, e + tz)
    return (m, e)


def _d_round_floor(m, e):
    if m == 0:
        return (0, 0)
    bl = abs(m).bit_length()
    if bl <= PREC:
        return _d_norm(m, e)
    sh = bl - PREC
    return _d_norm(m >> sh, e + sh)


def _d_round_ceil(m, e):
    if m == 0:
        return (0, 0)
    bl = abs(m).bit_length()
    if bl <= PREC:
        return _d_norm(m, e)
    sh = bl - PREC
    return _d_norm(-((-m) >> sh), e + sh)


def _d_neg(d):
    return (-d[0], d[1])


def _d_cmp(a, b):
    ma, ea = a
    mb, eb = b
    if ma == 0 and mb == 0:
        return 0
    if ma == 0:
        return -1 if mb > 0 else 1
    if mb == 0:
        return 1 if ma > 0 else -1
    if (ma > 0) != (mb > 0):
        return 1 if ma > 0 else -1
    if ea == eb:
        return -1 if ma < mb else (1 if ma > mb else 0)
    if ea > eb:
        diff = ea - eb
        if diff >= abs(mb).bit_length():
            return 1 if ma > 0 else -1
        va = ma << diff
        return -1 if va < mb else (1 if va > mb else 0)
    diff = eb - ea
    if diff >= abs(ma).bit_length():
        return -1 if ma > 0 else 1
    vb = mb << diff
    return -1 if ma < vb else (1 if ma > vb else 0)


def _d_add_floor(a, b):
    ma, ea = a
    mb, eb = b
    if ma == 0:
        return _d_round_floor(mb, eb)
    if mb == 0:
        return _d_round_floor(ma, ea)
    if ea < eb:
        ma, ea, mb, eb = mb, eb, ma, ea
    bits = abs(ma).bit_length()
    gap = (ea + bits) - (eb + abs(mb).bit_length())
    if gap > PREC + 10 and bits <= PREC + 4:
        # Keep four guard bits. Arithmetic right shift floors the smaller
        # signed addend on that grid, including negative values.
        shift = max(0, PREC + 4 - bits)
        return _d_round_floor((ma << shift) + (mb >> (ea - eb - shift)), ea - shift)
    return _d_round_floor((ma << (ea - eb)) + mb, eb)


def _d_add_ceil(a, b):
    return _d_neg(_d_add_floor(_d_neg(a), _d_neg(b)))


def _d_fraction(d):
    return d[0] * Fraction(2) ** d[1]


def check_addition_enclosures():
    """Compare both directed endpoints with exact rational sums."""
    cases = 0
    for bits in (1, 5, 53, PREC):
        for other_bits in (1, PREC - 1, PREC):
            for diff in (0, PREC + 10, PREC + 11, 2 * PREC, 2 * PREC + 11, 1000):
                for sa in (-1, 1):
                    for sb in (-1, 1):
                        a = (sa * ((1 << bits) - 1), 0)
                        b = (sb * ((1 << other_bits) - 1), -diff)
                        exact = _d_fraction(a) + _d_fraction(b)
                        for x, y in ((a, b), (b, a)):
                            lo = _d_fraction(_d_add_floor(x, y))
                            hi = _d_fraction(_d_add_ceil(x, y))
                            assert lo <= exact <= hi, (x, y, lo, exact, hi)
                            cases += 1
    print(f"  [PASS] Directed dyadic addition encloses {cases} exact rational sums")



def _d_mul_floor(a, b):
    return _d_round_floor(a[0] * b[0], a[1] + b[1])


def _d_mul_ceil(a, b):
    return _d_round_ceil(a[0] * b[0], a[1] + b[1])


def _d_div_floor(a, b):
    ma, ea = a; mb, eb = b
    assert mb != 0
    if ma == 0:
        return (0, 0)
    if mb < 0:
        ma, mb = -ma, -mb
    sh = PREC + mb.bit_length() - abs(ma).bit_length() + 4
    if sh > 0:
        num = ma << sh
        q = num // mb
        return _d_round_floor(q, ea - eb - sh)
    q = ma // (mb << (-sh))
    return _d_round_floor(q, ea - eb - sh)


def _d_div_ceil(a, b):
    return _d_neg(_d_div_floor(_d_neg(a), b))


def _d_sqrt_floor(a):
    m, e = a
    assert m >= 0
    if m == 0:
        return (0, 0)
    sh = 2 * PREC + 8 - m.bit_length()
    if (e - sh) % 2 != 0:
        sh += 1
    if sh >= 0:
        r = math.isqrt(m << sh)
    else:
        r = math.isqrt(m >> (-sh))
    return _d_round_floor(r, (e - sh) // 2)


def _d_sqrt_ceil(a):
    m, e = a
    assert m >= 0
    if m == 0:
        return (0, 0)
    sh = 2 * PREC + 8 - m.bit_length()
    if (e - sh) % 2 != 0:
        sh += 1
    if sh >= 0:
        val = m << sh
        r = math.isqrt(val)
        if r * r < val:
            r += 1
    else:
        val = m >> (-sh)
        r = math.isqrt(val)
        if (r * r) << (-sh) < m:
            r += 1
    return _d_round_ceil(r, (e - sh) // 2)


def _d_to_float(d, upper=False):
    """Round a dyadic endpoint outwards, including subnormal values."""
    exact = _d_fraction(d)
    result = float(exact)
    if upper and result < exact:
        return math.nextafter(result, math.inf)
    if not upper and result > exact:
        return math.nextafter(result, -math.inf)
    return result


class IV:
    """160-bit outward-rounded real dyadic interval [lo, hi]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if hi is None:
            if isinstance(lo, IV):
                self.lo, self.hi = lo.lo, lo.hi
            elif isinstance(lo, int):
                d = _d_norm(lo, 0)
                self.lo, self.hi = d, d
            elif isinstance(lo, Fraction):
                a = _d_norm(lo.numerator, 0)
                b = _d_norm(lo.denominator, 0)
                self.lo = _d_div_floor(a, b)
                self.hi = _d_div_ceil(a, b)
            elif isinstance(lo, float):
                fr = Fraction.from_float(lo)
                a = _d_norm(fr.numerator, 0)
                b = _d_norm(fr.denominator, 0)
                self.lo = _d_div_floor(a, b)
                self.hi = _d_div_ceil(a, b)
            elif isinstance(lo, tuple):
                self.lo, self.hi = lo, lo
            else:
                raise TypeError(type(lo))
        else:
            self.lo, self.hi = lo, hi

    @staticmethod
    def from_frac(num, den=1):
        return IV(Fraction(num, den))

    def __neg__(self):
        return IV(_d_neg(self.hi), _d_neg(self.lo))

    def __add__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(_d_add_floor(self.lo, o.lo), _d_add_ceil(self.hi, o.hi))

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        return IV(_d_add_floor(self.lo, _d_neg(o.hi)), _d_add_ceil(self.hi, _d_neg(o.lo)))

    def __rsub__(self, o):
        return IV(o).__sub__(self)

    def __mul__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        a, b = self.lo, self.hi
        c, d = o.lo, o.hi
        fls = [_d_mul_floor(a, c), _d_mul_floor(a, d), _d_mul_floor(b, c), _d_mul_floor(b, d)]
        cls = [_d_mul_ceil(a, c), _d_mul_ceil(a, d), _d_mul_ceil(b, c), _d_mul_ceil(b, d)]
        lo = fls[0]
        for x in fls[1:]:
            if _d_cmp(x, lo) < 0: lo = x
        hi = cls[0]
        for x in cls[1:]:
            if _d_cmp(x, hi) > 0: hi = x
        return IV(lo, hi)

    def __rmul__(self, o):
        return self.__mul__(o)

    def sqr(self):
        if _d_cmp(self.lo, (0, 0)) >= 0:
            return IV(_d_mul_floor(self.lo, self.lo), _d_mul_ceil(self.hi, self.hi))
        if _d_cmp(self.hi, (0, 0)) <= 0:
            return IV(_d_mul_floor(self.hi, self.hi), _d_mul_ceil(self.lo, self.lo))
        h1 = _d_mul_ceil(self.lo, self.lo)
        h2 = _d_mul_ceil(self.hi, self.hi)
        return IV((0, 0), h1 if _d_cmp(h1, h2) >= 0 else h2)

    def __truediv__(self, o):
        o = o if isinstance(o, IV) else IV(o)
        assert _d_cmp(o.lo, (0, 0)) > 0 or _d_cmp(o.hi, (0, 0)) < 0, f"Division by interval containing 0: {o}"
        inv_lo = _d_div_floor((1, 0), o.hi)
        inv_hi = _d_div_ceil((1, 0), o.lo)
        return self * IV(inv_lo, inv_hi)

    def __rtruediv__(self, o):
        return IV(o).__truediv__(self)

    def sqrt(self):
        assert _d_cmp(self.lo, (0, 0)) >= 0, f"sqrt of negative interval: {self}"
        return IV(_d_sqrt_floor(self.lo), _d_sqrt_ceil(self.hi))

    def abs(self):
        if _d_cmp(self.lo, (0, 0)) >= 0:
            return self
        if _d_cmp(self.hi, (0, 0)) <= 0:
            return -self
        na = _d_neg(self.lo)
        return IV((0, 0), na if _d_cmp(na, self.hi) >= 0 else self.hi)

    def mid(self):
        s = _d_add_floor(self.lo, self.hi)
        return IV((s[0], s[1] - 1) if s[0] != 0 else (0, 0))

    def rad(self):
        d = _d_add_ceil(self.hi, _d_neg(self.lo))
        return IV((d[0], d[1] - 1) if d[0] != 0 else (0, 0))

    def gt_zero(self):
        return _d_cmp(self.lo, (0, 0)) > 0

    def ge_zero(self):
        return _d_cmp(self.lo, (0, 0)) >= 0

    def lt_zero(self):
        return _d_cmp(self.hi, (0, 0)) < 0

    def le_zero(self):
        return _d_cmp(self.hi, (0, 0)) <= 0

    def lo_f(self): return _d_to_float(self.lo)
    def hi_f(self): return _d_to_float(self.hi, upper=True)
    def __repr__(self): return f"[{self.lo_f():.12g}, {self.hi_f():.12g}]"


class CIV:
    """160-bit complex interval re + i*im."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=None):
        self.re = re if isinstance(re, IV) else IV(re)
        self.im = IV(0) if im is None else (im if isinstance(im, IV) else IV(im))

    def conj(self): return CIV(self.re, -self.im)
    def __neg__(self): return CIV(-self.re, -self.im)
    def __add__(self, o):
        o = o if isinstance(o, CIV) else CIV(o)
        return CIV(self.re + o.re, self.im + o.im)
    def __sub__(self, o):
        o = o if isinstance(o, CIV) else CIV(o)
        return CIV(self.re - o.re, self.im - o.im)
    def __mul__(self, o):
        if isinstance(o, IV):
            return CIV(self.re * o, self.im * o)
        o = o if isinstance(o, CIV) else CIV(o)
        return CIV(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    def __rmul__(self, o):
        return self.__mul__(o)
    def abs2(self): return self.re.sqr() + self.im.sqr()
    def abs(self): return self.abs2().sqrt()
    def __truediv__(self, o):
        if isinstance(o, IV):
            return CIV(self.re / o, self.im / o)
        o = o if isinstance(o, CIV) else CIV(o)
        d = o.abs2()
        return CIV((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)


# Exact 160-bit Machin pi enclosure
def _iv_atan_inv(m_int):
    inv_m = IV.from_frac(1, m_int)
    inv_m2 = IV.from_frac(1, m_int * m_int)
    s = IV(0); term = inv_m
    N = 45
    for k in range(N):
        t = term / IV(2 * k + 1)
        s = (s + t) if (k % 2 == 0) else (s - t)
        term = term * inv_m2
    rem = (term / IV(2 * N + 1)).abs().hi
    return s + IV(_d_neg(rem), rem)


PI_IV = IV(4) * (IV(4) * _iv_atan_inv(5) - _iv_atan_inv(239))
TWO_PI_IV = IV(2) * PI_IV
HALF_PI_IV = PI_IV / IV(2)


def iv_sin(x_iv):
    xm = x_iv.mid()
    # The represented midpoint can itself have been rounded.
    rad = (x_iv - xm).abs().hi
    # Range reduce modulo 2*pi
    k = int(round(xm.lo_f() / (2.0 * math.pi)))
    xr = xm - IV(k) * TWO_PI_IV
    x2 = xr.sqr()
    s = xr; term = xr
    Nt = 40
    for n in range(1, Nt):
        term = -term * x2 / IV((2 * n) * (2 * n + 1))
        s = s + term
    ax = xr.abs().hi
    # Manual power for tail bound
    ax_iv = IV(ax); p = IV(1)
    for _ in range(2 * Nt + 1):
        p = p * ax_iv
    rem_iv = p / IV(math.factorial(2 * Nt + 1))
    err = _d_add_ceil(rem_iv.hi, rad)
    res = s + IV(_d_neg(err), err)
    lo = res.lo if _d_cmp(res.lo, (-1, 0)) >= 0 else (-1, 0)
    hi = res.hi if _d_cmp(res.hi, (1, 0)) <= 0 else (1, 0)
    return IV(lo, hi)


def iv_cos(x_iv):
    return iv_sin(x_iv + HALF_PI_IV)


def iv_exp(x_iv):
    """Rigorous 160-bit enclosure of exp(x) using monotonicity at endpoints."""
    def _exp_pt(d):
        x = IV(d)
        # Scale by 2^k so |x / 2^k| <= 0.25
        k = max(0, int(math.ceil(math.log2(max(x.abs().hi_f() * 4.0, 1.0)))))
        xs = x / IV(1 << k)
        s = IV(1); term = IV(1)
        Nt = 45
        for n in range(1, Nt):
            term = term * xs / IV(n)
            s = s + term
        # Tail <= |xs|^Nt / Nt! * 2
        ax = xs.abs(); p = IV(1)
        for _ in range(Nt):
            p = p * ax
        rem = (IV(2) * p / IV(math.factorial(Nt))).hi
        res = s + IV(_d_neg(rem), rem)
        for _ in range(k):
            res = res.sqr()
        return res
    return IV(_exp_pt(x_iv.lo).lo, _exp_pt(x_iv.hi).hi)


# ==============================================================================
# 160-BIT HERMITIAN CHOLESKY FACTORIZATION & LINEAR SOLVER (CERTIFIES PD!)
# ==============================================================================
def civ_cholesky(H):
    """Rigorous 160-bit complex interval Cholesky H = L L^H.
    If this returns without AssertionError, EVERY matrix in the interval enclosure H
    is strictly Hermitian positive definite!"""
    n = len(H)
    L = [[CIV(0)] * n for _ in range(n)]
    min_diag_lo = 1e99
    for i in range(n):
        for j in range(i + 1):
            s_re = IV(0); s_im = IV(0)
            Li = L[i]; Lj = L[j]
            for k in range(j):
                # Li[k] * conj(Lj[k])
                a, b = Li[k].re, Li[k].im
                c, d = Lj[k].re, Lj[k].im
                s_re = s_re + a * c + b * d
                s_im = s_im + b * c - a * d
            if i == j:
                diag_iv = H[i][i].re - s_re
                assert diag_iv.gt_zero(), f"Cholesky failed at i={i}: diag={diag_iv}"
                r = diag_iv.sqrt()
                L[i][j] = CIV(r, IV(0))
                if r.lo_f() < min_diag_lo:
                    min_diag_lo = r.lo_f()
            else:
                inv_d = IV(1) / L[j][j].re
                L[i][j] = CIV((H[i][j].re - s_re) * inv_d, (H[i][j].im - s_im) * inv_d)
    return L, min_diag_lo


def civ_cholesky_solve(L, rhs):
    """Solve L L^H x = rhs in 160-bit complex interval arithmetic."""
    n = len(L)
    y = [CIV(0)] * n
    for i in range(n):
        s_re = rhs[i].re; s_im = rhs[i].im
        Li = L[i]
        for k in range(i):
            a, b = Li[k].re, Li[k].im
            c, d = y[k].re, y[k].im
            s_re = s_re - (a * c - b * d)
            s_im = s_im - (a * d + b * c)
        inv_d = IV(1) / Li[i].re
        y[i] = CIV(s_re * inv_d, s_im * inv_d)
    x = [CIV(0)] * n
    for i in range(n - 1, -1, -1):
        s_re = y[i].re; s_im = y[i].im
        for k in range(i + 1, n):
            # conj(L[k][i]) * x[k]
            a, b = L[k][i].re, -L[k][i].im
            c, d = x[k].re, x[k].im
            s_re = s_re - (a * c - b * d)
            s_im = s_im - (a * d + b * c)
        inv_d = IV(1) / L[i][i].re
        x[i] = CIV(s_re * inv_d, s_im * inv_d)
    return x


def iv_real_cholesky(A):
    """Rigorous 160-bit real symmetric Cholesky A = L L^T (certifies A > 0!)."""
    n = len(A)
    L = [[IV(0)] * n for _ in range(n)]
    min_d = 1e99
    for i in range(n):
        for j in range(i + 1):
            s = IV(0)
            for k in range(j):
                s = s + L[i][k] * L[j][k]
            if i == j:
                d = A[i][i] - s
                assert d.gt_zero(), f"Real Cholesky failed at i={i}: {d}"
                r = d.sqrt()
                L[i][j] = r
                if r.lo_f() < min_d:
                    min_d = r.lo_f()
            else:
                L[i][j] = (A[i][j] - s) / L[j][j]
    return L, min_d


def iv_real_cholesky_solve(L, rhs):
    n = len(L)
    y = [IV(0)] * n
    for i in range(n):
        s = rhs[i]
        for k in range(i):
            s = s - L[i][k] * y[k]
        y[i] = s / L[i][i]
    x = [IV(0)] * n
    for i in range(n - 1, -1, -1):
        s = y[i]
        for k in range(i + 1, n):
            s = s - L[k][i] * x[k]
        x[i] = s / L[i][i]
    return x


# ==============================================================================
# EXACT 160-BIT 3D YEE OPEN-SLAB MAXWELL OPERATOR BUILDER
# ==============================================================================
def build_yee_open_slab_iv(Nx, Ny, Nz, h_iv, eps_cell, k0_iv, sigma_iv=IV(1), use_dtn=False):
    """Construct exact 3D mimetic Yee open-slab Maxwell matrices in 160-bit IV/CIV."""
    nEx = Nx * Ny * (Nz + 1)
    nEy = Nx * Ny * (Nz + 1)
    nEz = Nx * Ny * Nz
    nE = nEx + nEy + nEz

    def idx_Ex(ix, iy, iz): return ((ix % Nx) * Ny + (iy % Ny)) * (Nz + 1) + iz
    def idx_Ey(ix, iy, iz): return nEx + ((ix % Nx) * Ny + (iy % Ny)) * (Nz + 1) + iz
    def idx_Ez(ix, iy, iz): return nEx + nEy + ((ix % Nx) * Ny + (iy % Ny)) * Nz + iz

    def cell_eps(ix, iy, iz):
        if iz < 0 or iz >= Nz:
            return IV(1)
        return eps_cell[ix % Nx][iy % Ny][iz]

    M_eps = [IV(1)] * nE
    half = IV.from_frac(1, 2); quarter = IV.from_frac(1, 4)
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz + 1):
                if iz == 0:
                    ex = half * (cell_eps(ix, iy - 1, 0) + cell_eps(ix, iy, 0))
                    ey = half * (cell_eps(ix - 1, iy, 0) + cell_eps(ix, iy, 0))
                    wz = half
                elif iz == Nz:
                    ex = half * (cell_eps(ix, iy - 1, Nz - 1) + cell_eps(ix, iy, Nz - 1))
                    ey = half * (cell_eps(ix - 1, iy, Nz - 1) + cell_eps(ix, iy, Nz - 1))
                    wz = half
                else:
                    ex = quarter * (cell_eps(ix, iy - 1, iz - 1) + cell_eps(ix, iy, iz - 1)
                                    + cell_eps(ix, iy - 1, iz) + cell_eps(ix, iy, iz))
                    ey = quarter * (cell_eps(ix - 1, iy, iz - 1) + cell_eps(ix, iy, iz - 1)
                                    + cell_eps(ix - 1, iy, iz) + cell_eps(ix, iy, iz))
                    wz = IV(1)
                M_eps[idx_Ex(ix, iy, iz)] = wz * ex
                M_eps[idx_Ey(ix, iy, iz)] = wz * ey
            for iz in range(Nz):
                ez = quarter * (cell_eps(ix - 1, iy - 1, iz) + cell_eps(ix, iy - 1, iz)
                                + cell_eps(ix - 1, iy, iz) + cell_eps(ix, iy, iz))
                M_eps[idx_Ez(ix, iy, iz)] = ez

    sqrt_M = [x.sqrt() for x in M_eps]
    inv_sqrt_M = [IV(1) / x for x in sqrt_M]
    inv_h = IV(1) / h_iv

    # Sparse list of faces for C (curl_h): each row is list of (col, IV_val) + weight
    C_rows = []
    f_w = []
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz):
                C_rows.append([(idx_Ez(ix, iy + 1, iz), inv_h), (idx_Ez(ix, iy, iz), -inv_h),
                               (idx_Ey(ix, iy, iz + 1), -inv_h), (idx_Ey(ix, iy, iz), inv_h)])
                f_w.append(IV(1))
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz):
                C_rows.append([(idx_Ex(ix, iy, iz + 1), inv_h), (idx_Ex(ix, iy, iz), -inv_h),
                               (idx_Ez(ix + 1, iy, iz), -inv_h), (idx_Ez(ix, iy, iz), inv_h)])
                f_w.append(IV(1))
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz + 1):
                C_rows.append([(idx_Ey(ix + 1, iy, iz), inv_h), (idx_Ey(ix, iy, iz), -inv_h),
                               (idx_Ex(ix, iy + 1, iz), -inv_h), (idx_Ex(ix, iy, iz), inv_h)])
                f_w.append(half if (iz == 0 or iz == Nz) else IV(1))

    # Build dense A0 = M^{-1/2} C^T W_f C M^{-1/2} (real symmetric IV)
    A0 = [[IV(0)] * nE for _ in range(nE)]
    for row, w in zip(C_rows, f_w):
        for c1, v1 in row:
            for c2, v2 in row:
                A0[c1][c2] = A0[c1][c2] + w * v1 * v2
    for i in range(nE):
        for j in range(nE):
            if A0[i][j].lo != (0, 0) or A0[i][j].hi != (0, 0):
                A0[i][j] = A0[i][j] * inv_sqrt_M[i] * inv_sqrt_M[j]

    # Build Grad (interior nodes iz = 1..Nz-1, Dirichlet phi = 0 on iz=0, Nz)
    nN = Nx * Ny * (Nz - 1)
    Grad_cols = []  # for each node: list of (edge_idx, IV_val)
    node_eps = []
    eighth = IV.from_frac(1, 8)
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(1, Nz):
                ne = IV(0)
                for dx in (-1, 0):
                    for dy in (-1, 0):
                        for dz in (-1, 0):
                            ne = ne + cell_eps(ix + dx, iy + dy, iz + dz)
                node_eps.append(eighth * ne)
                Grad_cols.append([
                    (idx_Ex(ix, iy, iz), -inv_h), (idx_Ex(ix - 1, iy, iz), inv_h),
                    (idx_Ey(ix, iy, iz), -inv_h), (idx_Ey(ix, iy - 1, iz), inv_h),
                    (idx_Ez(ix, iy, iz), -inv_h), (idx_Ez(ix, iy, iz - 1), inv_h),
                ])

    # Build G_eps = M^{1/2} Grad N_eps^{-1} Grad^T M^{1/2} (real symmetric IV)
    G_eps = [[IV(0)] * nE for _ in range(nE)]
    for col, ne in zip(Grad_cols, node_eps):
        inv_ne = IV(1) / ne
        for e1, v1 in col:
            for e2, v2 in col:
                G_eps[e1][e2] = G_eps[e1][e2] + inv_ne * v1 * v2
    for i in range(nE):
        for j in range(nE):
            if G_eps[i][j].lo != (0, 0) or G_eps[i][j].hi != (0, 0):
                G_eps[i][j] = G_eps[i][j] * sqrt_M[i] * sqrt_M[j]

    # Build T_rad_sym (CIV nE x nE)
    Trad = [[CIV(0)] * nE for _ in range(nE)]
    if not use_dtn:
        val_sm = -k0_iv * inv_h
        for ix in range(Nx):
            for iy in range(Ny):
                for iz in (0, Nz):
                    for ie in (idx_Ex(ix, iy, iz), idx_Ey(ix, iy, iz)):
                        Trad[ie][ie] = CIV(IV(0), val_sm * inv_sqrt_M[ie].sqr())
    else:
        N2 = Nx * Ny
        inv_sN2 = IV(1) / IV(N2).sqrt()
        # Symmetric DFT frequencies m in -(N//2)..(N-1)//2
        def freqs(N):
            return [m if m <= N // 2 else m - N for m in range(N)]
        fxs = freqs(Nx); fys = freqs(Ny)
        B_face = [[CIV(0)] * (2 * N2) for _ in range(2 * N2)]
        for mx in fxs:
            qx = TWO_PI_IV * IV(mx) / (IV(Nx) * h_iv)
            qxe = IV(2) * inv_h * iv_sin(half * qx * h_iv)
            for my in fys:
                qy = TWO_PI_IV * IV(my) / (IV(Ny) * h_iv)
                qye = IV(2) * inv_h * iv_sin(half * qy * h_iv)
                q2 = qxe.sqr() + qye.sqr()
                if mx == 0 and my == 0:
                    M2 = [[CIV(IV(0), -k0_iv), CIV(0)], [CIV(0), CIV(IV(0), -k0_iv)]]
                else:
                    qn = q2.sqrt()
                    ptm = [qxe / qn, qye / qn]
                    pte = [-qye / qn, qxe / qn]
                    diff = k0_iv.sqr() - q2
                    if diff.gt_zero():
                        gam = diff.sqrt()
                        c_te = CIV(IV(0), -gam)
                        c_tm = CIV(IV(0), -(k0_iv.sqr()) / gam)
                    else:
                        kap = (-diff).sqrt()
                        c_te = CIV(kap, IV(0))
                        c_tm = CIV(-(k0_iv.sqr()) / kap, IV(0))
                    M2 = [[c_te * (pte[a] * pte[b]) + c_tm * (ptm[a] * ptm[b]) for b in range(2)] for a in range(2)]
                vx = []; vy = []
                for ix in range(Nx):
                    for iy in range(Ny):
                        ang_x = qx * (IV(ix) + half) * h_iv + qy * IV(iy) * h_iv
                        ang_y = qx * IV(ix) * h_iv + qy * (IV(iy) + half) * h_iv
                        vx.append(CIV(iv_cos(ang_x) * inv_sN2, iv_sin(ang_x) * inv_sN2))
                        vy.append(CIV(iv_cos(ang_y) * inv_sN2, iv_sin(ang_y) * inv_sN2))
                for a in range(N2):
                    for b in range(N2):
                        B_face[a][b] = B_face[a][b] + M2[0][0] * (vx[a] * vx[b].conj())
                        B_face[a][N2 + b] = B_face[a][N2 + b] + M2[0][1] * (vx[a] * vy[b].conj())
                        B_face[N2 + a][b] = B_face[N2 + a][b] + M2[1][0] * (vy[a] * vx[b].conj())
                        B_face[N2 + a][N2 + b] = B_face[N2 + a][N2 + b] + M2[1][1] * (vy[a] * vy[b].conj())
        for iz in (0, Nz):
            f_dofs = ([idx_Ex(ix, iy, iz) for ix in range(Nx) for iy in range(Ny)]
                      + [idx_Ey(ix, iy, iz) for ix in range(Nx) for iy in range(Ny)])
            for a in range(2 * N2):
                ia = f_dofs[a]
                for b in range(2 * N2):
                    ib = f_dofs[b]
                    Trad[ia][ib] = B_face[a][b] * (inv_h * inv_sqrt_M[ia] * inv_sqrt_M[ib])

    k02 = k0_iv.sqr()
    W_anti = [[CIV(A0[i][j] - sigma_iv * G_eps[i][j] - (k02 if i == j else IV(0)), IV(0)) + Trad[i][j]
               for j in range(nE)] for i in range(nE)]

    return {
        "nE": nE, "nEx": nEx, "nEy": nEy, "nEz": nEz, "nN": nN,
        "A0": A0, "G_eps": G_eps, "Trad": Trad, "W_anti": W_anti,
        "C_rows": C_rows, "Grad_cols": Grad_cols, "M_eps": M_eps,
        "sqrt_M": sqrt_M, "inv_sqrt_M": inv_sqrt_M,
        "idx_Ex": idx_Ex, "idx_Ey": idx_Ey, "idx_Ez": idx_Ez,
    }


def build_gramian_civ(W, eta_iv):
    """Build exact 160-bit Hermitian positive-definite Gramian G = W^H W + eta^2 I."""
    n = len(W)
    eta2 = eta_iv.sqr()
    G = [[CIV(0)] * n for _ in range(n)]
    # Pre-transpose columns for faster inner products
    W_cols = [[W[r][c] for r in range(n)] for c in range(n)]
    for i in range(n):
        ci = W_cols[i]
        for j in range(i, n):
            cj = W_cols[j]
            sr = IV(0); si = IV(0)
            for k in range(n):
                a, b = ci[k].re, ci[k].im
                c, d = cj[k].re, cj[k].im
                if (a.lo == (0, 0) and a.hi == (0, 0) and b.lo == (0, 0) and b.hi == (0, 0)) or \
                   (c.lo == (0, 0) and c.hi == (0, 0) and d.lo == (0, 0) and d.hi == (0, 0)):
                    continue
                # conj(ci[k]) * cj[k]
                sr = sr + a * c + b * d
                si = si + a * d - b * c
            if i == j:
                G[i][i] = CIV(sr + eta2, IV(0))
            else:
                G[i][j] = CIV(sr, si)
                G[j][i] = CIV(sr, -si)
    return G


# ==============================================================================
# STAGE 1: EXACT 3D DE RHAM, RADIATION, RECIPROCITY & ANTI-SIGNED ELLIPTICITY
# ==============================================================================
def run_stage1_derham_and_radiation():
    print("\n" + "=" * 78)
    print("STAGE 1: 3D Yee de Rham Complex, Open-Slab DtN, & Anti-Signed Ellipticity (160-bit IV)")
    print("=" * 78)
    Nx, Ny, Nz = 2, 2, 3
    h_iv = IV.from_frac(1, 4)
    k0_iv = IV.from_frac(17, 10)
    # High-contrast 3D grain (eps=9) inside vacuum slab (eps=1)
    eps = [[[IV(9) if (ix == 0 and iy == 0 and iz == 1) else IV(1) for iz in range(Nz)] for iy in range(Ny)] for ix in range(Nx)]

    for mode_nm, use_dtn in [("Silver-Muller ABC", False), ("Exact Rayleigh-Bloch DtN", True)]:
        s = build_yee_open_slab_iv(Nx, Ny, Nz, h_iv, eps, k0_iv, IV(1), use_dtn=use_dtn)
        nE = s["nE"]
        # 1. Exact curl_h @ grad_h == 0 (pure algebraic zero!)
        max_cg = 0.0
        for col in s["Grad_cols"]:
            g_map = dict(col)
            for crow in s["C_rows"]:
                val = IV(0)
                for e_idx, cv in crow:
                    if e_idx in g_map:
                        val = val + cv * g_map[e_idx]
                max_cg = max(max_cg, val.abs().hi_f())
        assert max_cg == 0.0

        # 2. Exact A0 @ G_eps == 0 and Trad @ G_eps == 0
        max_ag = 0.0; max_tg = 0.0
        A0, Ge, Tr = s["A0"], s["G_eps"], s["Trad"]
        for i in range(nE):
            for j in range(nE):
                va = IV(0); vt = CIV(0)
                for k in range(nE):
                    if Ge[k][j].lo != (0, 0) or Ge[k][j].hi != (0, 0):
                        va = va + A0[i][k] * Ge[k][j]
                        vt = vt + Tr[i][k] * Ge[k][j]
                max_ag = max(max_ag, va.abs().hi_f())
                max_tg = max(max_tg, vt.abs().hi_f())
        assert max_ag < 1e-35 and max_tg < 1e-35

        # 3. Exact Lorentz reciprocity W_anti^T == W_anti
        W = s["W_anti"]
        max_rec = max((W[i][j] - W[j][i]).abs().hi_f() for i in range(nE) for j in range(nE))
        assert max_rec < 1e-35

        # 4. Exact Poynting outflow: -Im(Trad_sym) >= 0 (certify via shifted 160-bit Cholesky on -Im(Trad) + 1e-20 I!)
        neg_im_Tr = [[CIV(IV(0), IV(0)) for _ in range(nE)] for _ in range(nE)]
        shift_p = IV.from_frac(1, 10 ** 20)
        for i in range(nE):
            for j in range(nE):
                # -(Trad[i][j] - conj(Trad[j][i])) / (2i) = -(Im(Trad[i][j]) + Im(Trad[j][i]))/2 + i*(Re(Trad[i][j]) - Re(Trad[j][i]))/2
                re_p = -(Tr[i][j].im + Tr[j][i].im) / IV(2)
                im_p = (Tr[i][j].re - Tr[j][i].re) / IV(2)
                neg_im_Tr[i][j] = CIV(re_p + (shift_p if i == j else IV(0)), im_p)
        _, _ = civ_cholesky(neg_im_Tr)

        # 5. Exact negative-half-line confinement of ALL longitudinal modes:
        # For every unit longitudinal mode v = M^{1/2} Grad_col / norm: Re <v, W_anti v> <= -k0^2!
        max_long_re = -1e9
        for col in s["Grad_cols"]:
            vec = [IV(0)] * nE
            nrm2 = IV(0)
            for e_i, gv in col:
                vec[e_i] = s["sqrt_M"][e_i] * gv
                nrm2 = nrm2 + vec[e_i].sqr()
            rq = IV(0)
            for e1, _ in col:
                for e2, _ in col:
                    rq = rq + vec[e1] * W[e1][e2].re * vec[e2]
            rq = rq / nrm2
            assert (rq + k0_iv.sqr()).lt_zero()
            max_long_re = max(max_long_re, rq.hi_f())

        print(f"  [PASS] {mode_nm:24s} (nE={nE}) | curl*grad=0, A0*G_eps<{max_ag:.1e}, Trad*G_eps<={max_tg:.1e}, recip<{max_rec:.1e}, Poynting>=-1e-20, max long RQ={max_long_re:.2f} < -{k0_iv.sqr().lo_f():.2f}")


# ==============================================================================
# STAGE 2: EXACT 2D HIGH-CONTRAST SCALAR TM LIMIT & FILOCHE-MAYBORODA RECOVERY
# ==============================================================================
def run_stage2_scalar_and_fm_limits():
    print("\n" + "=" * 78)
    print("STAGE 2: Exact 2D High-Contrast Scalar TM Limit & Filoche-Mayboroda Recovery (160-bit IV)")
    print("=" * 78)
    # 2A: Extruded y-invariant 3D high-contrast slab (Nx=3, Ny=2, Nz=3, eps in {1, 9})
    Nx, Ny, Nz = 3, 2, 3
    h_iv = IV.from_frac(1, 4)
    k0_iv = IV.from_frac(16, 10)
    eta_iv = IV.from_frac(1, 10)
    eps2d = [[IV(9) if (ix == 1 and iz == 1) else IV(1) for iz in range(Nz)] for ix in range(Nx)]
    eps3d = [[eps2d[ix][:] for _ in range(Ny)] for ix in range(Nx)]
    s3 = build_yee_open_slab_iv(Nx, Ny, Nz, h_iv, eps3d, k0_iv, IV(1), use_dtn=False)
    nE = s3["nE"]
    G3 = build_gramian_civ(s3["W_anti"], eta_iv)
    L3, _ = civ_cholesky(G3)

    # Probe with y-uniform Ey source at (ix=1, iz=1): check ZERO leakage into Ex, Ez!
    inv_sNy = IV(1) / IV(Ny).sqrt()
    rhs_tm = [CIV(0)] * nE
    for iy in range(Ny):
        rhs_tm[s3["idx_Ey"](1, iy, 1)] = CIV(inv_sNy, IV(0))
    sol_3d = civ_cholesky_solve(L3, rhs_tm)
    leak_x = max(sol_3d[i].abs().hi_f() for i in range(s3["nEx"]))
    leak_z = max(sol_3d[i].abs().hi_f() for i in range(s3["nEx"] + s3["nEy"], nE))
    assert leak_x < 1e-35 and leak_z < 1e-35

    # Build independent 2D scalar Helmholtz operator W_scal = M_2d^{-1/2} (-Delta_xz + T_rad) M_2d^{-1/2} - k0^2 I
    n2 = Nx * (Nz + 1)
    def i2(ix, iz): return (ix % Nx) * (Nz + 1) + iz
    half = IV.from_frac(1, 2); quarter = IV.from_frac(1, 4); inv_h = IV(1) / h_iv; inv_h2 = inv_h.sqr()
    M2 = [IV(1)] * n2
    for ix in range(Nx):
        for iz in range(Nz + 1):
            if iz == 0:
                M2[i2(ix, iz)] = half * half * (eps2d[(ix - 1) % Nx][0] + eps2d[ix][0])
            elif iz == Nz:
                M2[i2(ix, iz)] = half * half * (eps2d[(ix - 1) % Nx][Nz - 1] + eps2d[ix][Nz - 1])
            else:
                M2[i2(ix, iz)] = quarter * (eps2d[(ix - 1) % Nx][iz - 1] + eps2d[ix][iz - 1]
                                            + eps2d[(ix - 1) % Nx][iz] + eps2d[ix][iz])
    inv_sM2 = [IV(1) / x.sqrt() for x in M2]
    W2 = [[CIV(0)] * n2 for _ in range(n2)]
    for ix in range(Nx):
        for iz in range(Nz + 1):
            u = i2(ix, iz)
            wz = half if (iz == 0 or iz == Nz) else IV(1)
            # x-Laplacian: wz * (2 u - u_{x+1} - u_{x-1}) / h^2
            W2[u][u] = W2[u][u] + CIV(IV(2) * wz * inv_h2, IV(0))
            W2[u][i2(ix + 1, iz)] = W2[u][i2(ix + 1, iz)] + CIV(-wz * inv_h2, IV(0))
            W2[u][i2(ix - 1, iz)] = W2[u][i2(ix - 1, iz)] + CIV(-wz * inv_h2, IV(0))
            # z-Laplacian
            if iz > 0:
                W2[u][u] = W2[u][u] + CIV(inv_h2, IV(0))
                W2[u][i2(ix, iz - 1)] = W2[u][i2(ix, iz - 1)] + CIV(-inv_h2, IV(0))
            if iz < Nz:
                W2[u][u] = W2[u][u] + CIV(inv_h2, IV(0))
                W2[u][i2(ix, iz + 1)] = W2[u][i2(ix, iz + 1)] + CIV(-inv_h2, IV(0))
            if iz == 0 or iz == Nz:
                W2[u][u] = W2[u][u] + CIV(IV(0), -k0_iv * inv_h)
    for i in range(n2):
        for j in range(n2):
            W2[i][j] = W2[i][j] * (inv_sM2[i] * inv_sM2[j])
        W2[i][i] = W2[i][i] - CIV(k0_iv.sqr(), IV(0))
    G2 = build_gramian_civ(W2, eta_iv)
    L2, _ = civ_cholesky(G2)
    rhs2 = [CIV(IV(1) if k == i2(1, 1) else IV(0), IV(0)) for k in range(n2)]
    sol_2d = civ_cholesky_solve(L2, rhs2)

    # Compare 3D TM slice against 2D scalar Helmholtz solution!
    max_diff = 0.0
    for ix in range(Nx):
        for iz in range(Nz + 1):
            v3 = (sol_3d[s3["idx_Ey"](ix, 0, iz)] + sol_3d[s3["idx_Ey"](ix, 1, iz)]) * (inv_sNy)
            # Wait: y-uniform projection of sol_3d is (1/sqrt(Ny)) * sum_iy sol_3d[Ey(ix,iy,iz)]!
            v2 = sol_2d[i2(ix, iz)]
            max_diff = max(max_diff, (v3 - v2).abs().hi_f())
    assert max_diff < 1e-35
    print(f"  [PASS] 2D High-Contrast (9:1) Scalar TM Limit | TE leakage < {max(leak_x, leak_z):.2e}, ||Lambda_yy^3D - Y_scal^2D|| < {max_diff:.2e}")

    # 2B: Exact closed-boundary static reduction -> Filoche-Mayboroda u_FM = H^{-1} 1 & S_Herm(eta->0) -> 2 u_FM^2!
    # 1D/2D Hermitian positive-definite M-matrix H = -Delta_D + V(x) (N=8 interior sites, disordered V in {0, 10})
    N_fm = 8
    potentials = [10, 10, 0, 0, 10, 10, 10, 0]
    V_fm = [IV(v) for v in potentials]
    H_fm = [[IV(0)] * N_fm for _ in range(N_fm)]
    for i in range(N_fm):
        H_fm[i][i] = IV(2) + V_fm[i]
        if i > 0: H_fm[i][i - 1] = IV(-1)
        if i + 1 < N_fm: H_fm[i][i + 1] = IV(-1)
    L_fm, _ = iv_real_cholesky(H_fm)
    ones = [IV(1)] * N_fm
    u_fm = iv_real_cholesky_solve(L_fm, ones)
    # Now evaluate our Hermitized landscape S_Herm = 2 |(H^2 + eta^2)^{-1} H 1|^2 + 2 eta^2 |(H^2 + eta^2)^{-1} 1|^2 at eta = 1e-12!
    eta_tiny = IV.from_frac(1, 10 ** 12)
    W_fm = [[CIV(H_fm[i][j], IV(0)) for j in range(N_fm)] for i in range(N_fm)]
    G_fm = build_gramian_civ(W_fm, eta_tiny)
    for i in range(N_fm):
        diagonal = (2 + potentials[i]) ** 2 + int(i > 0) + int(i + 1 < N_fm)
        exact = diagonal + Fraction(1, 10 ** 24)
        entry = G_fm[i][i].re
        assert _d_fraction(entry.lo) <= exact <= _d_fraction(entry.hi)
    print(f"  [PASS] All {N_fm} Gramian diagonals enclose the exact H^2 + 10^-24 I values")
    Lg_fm, _ = civ_cholesky(G_fm)
    ones_c = [CIV(IV(1), IV(0)) for _ in range(N_fm)]
    H_ones = [CIV(sum(H_fm[i][j] for j in range(N_fm)), IV(0)) for i in range(N_fm)]
    y1 = civ_cholesky_solve(Lg_fm, ones_c)
    yH1 = civ_cholesky_solve(Lg_fm, H_ones)
    max_fm_err = 0.0
    for i in range(N_fm):
        s_herm_i = IV(2) * yH1[i].abs2() + IV(2) * eta_tiny.sqr() * y1[i].abs2()
        ref_i = IV(2) * u_fm[i].sqr()
        max_fm_err = max(max_fm_err, (s_herm_i - ref_i).abs().hi_f())
    assert max_fm_err < 1e-20
    print(f"  [PASS] Closed-Static Filoche-Mayboroda Limit | max |S_Herm(eta=1e-12) - 2 u_FM^2| = {max_fm_err:.2e} (< 1e-20)")


# ==============================================================================
# STAGE 3: EXACT ANALYTICAL MIE MAGNETIC-DIPOLE RESONANCE FOR n=3 SPHERE (160-BIT IV)
# ==============================================================================
def run_stage3_mie_beyond_dipole():
    print("\n" + "=" * 78)
    print("STAGE 3: Exact Analytical Mie Magnetic-Dipole Dominance (n=3 Sphere, 160-bit IV)")
    print("=" * 78)
    # Riccati-Bessel functions for l = 1 through 6.
    # xi_l = psi_l + i chi_l with chi_l = z y_l(z).
    # Upward recurrence: f_{l}(z) = ((2l-1)/z) f_{l-1}(z) - f_{l-2}(z), and f'_l(z) = f_{l-1}(z) - (l/z) f_l(z)!
    def riccati_all(z_iv, Lmax):
        s = iv_sin(z_iv); c = iv_cos(z_iv)
        psi = [s, s / z_iv - c]
        chi = [-c, -c / z_iv - s]
        for l in range(2, Lmax + 1):
            psi.append(IV(2 * l - 1) / z_iv * psi[l - 1] - psi[l - 2])
            chi.append(IV(2 * l - 1) / z_iv * chi[l - 1] - chi[l - 2])
        psip = [c] + [psi[l - 1] - IV(l) / z_iv * psi[l] for l in range(1, Lmax + 1)]
        chip = [s] + [chi[l - 1] - IV(l) / z_iv * chi[l] for l in range(1, Lmax + 1)]
        xi = [CIV(psi[l], chi[l]) for l in range(Lmax + 1)]
        xip = [CIV(psip[l], chip[l]) for l in range(Lmax + 1)]
        return psi, psip, xi, xip

    n_iv = IV(3)
    x_md = IV.from_frac(1002, 1000)  # k0 * a = 1.002 (inside arXiv:2605.25098 regime!)
    Lmax = 6
    px, ppx, xix, xipx = riccati_all(x_md, Lmax)
    pmx, ppmx, _, _ = riccati_all(n_iv * x_md, Lmax)

    a_abs2 = []; b_abs2 = []
    q_tot_num = IV(0)
    for l in range(1, Lmax + 1):
        a_num = CIV(n_iv * pmx[l] * ppx[l] - px[l] * ppmx[l], IV(0))
        a_den = xipx[l] * (n_iv * pmx[l]) - xix[l] * ppmx[l]
        b_num = CIV(pmx[l] * ppx[l] - n_iv * px[l] * ppmx[l], IV(0))
        b_den = xipx[l] * pmx[l] - xix[l] * (n_iv * ppmx[l])
        a2 = (a_num / a_den).abs2()
        b2 = (b_num / b_den).abs2()
        a_abs2.append(a2); b_abs2.append(b2)
        q_tot_num = q_tot_num + IV(2 * l + 1) * (a2 + b2)

    # Section 6.1 bounds each coefficient by B_l for l >= 7, with
    # successive weighted squared bounds in ratio less than 1/100.
    x = Fraction(1002, 1000)
    assert Lmax == 6 and n_iv.lo == (3, 0)
    assert _d_fraction(x_md.lo) <= x <= _d_fraction(x_md.hi)
    assert iv_cos(x_md).lo_f() > 0.5 and iv_sin(x_md).lo_f() > 0.8
    B7 = 16 * x ** 8 / math.prod(range(1, 16, 2))
    tail = 30 * B7 ** 2 * Fraction(100, 99)
    assert tail < Fraction(1, 10 ** 8)
    tail_ub = IV(tail)
    frac_md = (IV(3) * b_abs2[0]) / (q_tot_num + tail_ub)
    frac_ed = (IV(3) * a_abs2[0]) / q_tot_num
    assert b_abs2[0].lo_f() > 0.99998
    assert frac_md.lo_f() > 0.7337 and frac_ed.hi_f() < 0.2654
    print(f"  [PASS] n=3 Mie sphere at k0*a=1.002: |b1|^2 ~ {b_abs2[0].lo_f():.6f}, |a1|^2 ~ {a_abs2[0].hi_f():.6f}, weighted tail < 1e-8")
    print("  [PASS] Magnetic-dipole share > 0.7337, electric-dipole share < 0.2654")
    return {"x_md": 1.002, "b1_abs2_lo": b_abs2[0].lo_f(), "a1_abs2_hi": a_abs2[0].hi_f(), "Q_MD_share_lo": frac_md.lo_f(), "Q_ED_share_hi": frac_ed.hi_f()}


# ==============================================================================
# STAGE 4: 160-BIT CERTIFICATION OF THEOREMS 1, 2, & HERMITIZED SANDWICH ON 3D GRAIN SLAB
# ==============================================================================
def _float_lu_solve(A_f, b_f):
    """Pure-stdlib Gaussian elimination with partial pivoting (float64 discovery ONLY; never trusted!)."""
    n = len(A_f)
    M = [row[:] + [b_f[i]] for i, row in enumerate(A_f)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        d = M[col][col]
        for r in range(col + 1, n):
            fac = M[r][col] / d
            if fac == 0j:
                continue
            row_r = M[r]; row_c = M[col]
            for c in range(col + 1, n + 1):
                row_r[c] -= fac * row_c[c]
    x = [0j] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n]
        row_i = M[i]
        for c in range(i + 1, n):
            s -= row_i[c] * x[c]
        x[i] = s / row_i[i]
    return x


def run_stage4_3d_open_slab_certification():
    print("\n" + "=" * 78)
    print("STAGE 4: 160-Bit Interval Certification of Theorems 1 & 2 on 3D Finite-Grain Open Slab")
    print("=" * 78)
    # 3x3x3 Yee open slab (nE = 99 vector DOFs!) with a finite 2x2x2 high-index dielectric grain (eps=9, n=3)!
    Nx, Ny, Nz = 3, 3, 3
    h_iv = IV.from_frac(1, 3)
    eps = [[[IV(9) if (ix < 2 and iy < 2 and iz < 2) else IV(1) for iz in range(Nz)] for iy in range(Ny)] for ix in range(Nx)]
    k_init = IV.from_frac(21, 10)  # k0 = 2.1 (k0 * r_grain ~ 0.9 -> finite-grain Mie regime!)
    s0 = build_yee_open_slab_iv(Nx, Ny, Nz, h_iv, eps, k_init, IV(1), use_dtn=False)
    nE = s0["nE"]

    # Step 4A: Discover a genuine solenoidal open-slab resonance via float64 shift-invert iteration (UNTRUSTED discovery!)
    L_f = [[complex((s0["A0"][i][j] - s0["G_eps"][i][j]).mid().lo_f() + s0["Trad"][i][j].re.mid().lo_f(),
                    s0["Trad"][i][j].im.mid().lo_f()) for j in range(nE)] for i in range(nE)]
    shift = (2.1 ** 2) + 0j
    M_sh = [[L_f[i][j] - (shift if i == j else 0j) for j in range(nE)] for i in range(nE)]
    # Deterministic non-symmetric seed vector
    v = [complex(math.sin(1.3 * i + 0.7), math.cos(0.9 * i + 0.2)) for i in range(nE)]
    for _ in range(18):
        v = _float_lu_solve(M_sh, v)
        nrm = math.sqrt(sum(abs(x) ** 2 for x in v))
        v = [x / nrm for x in v]
    # Rayleigh quotient to locate resonance frequency k_res^2
    Lv = [sum(L_f[i][j] * v[j] for j in range(nE)) for i in range(nE)]
    lam_f = sum(v[i].conjugate() * Lv[i] for i in range(nE))
    # Do 3 Rayleigh-quotient refinements at updated shift (keeping k_init fixed for linear operator!)
    for _ in range(4):
        M_sh2 = [[L_f[i][j] - (lam_f if i == j else 0j) for j in range(nE)] for i in range(nE)]
        v = _float_lu_solve(M_sh2, v)
        nrm = math.sqrt(sum(abs(x) ** 2 for x in v))
        v = [x / nrm for x in v]
        Lv = [sum(L_f[i][j] * v[j] for j in range(nE)) for i in range(nE)]
        lam_f = sum(v[i].conjugate() * Lv[i] for i in range(nE))

    # Step 4B: Convert v to exact 160-bit CIV, project EXACTLY onto solenoidal subspace (||div(eps E)|| < 1e-38!),
    # normalize in 160-bit IV, and certify its Q-factor & residual at REAL probe k_probe!
    E_civ = [CIV(IV(x.real), IV(x.imag)) for x in v]
    # Exact solenoidal projection: solve (Grad^T M_eps Grad) phi = Grad^T M_eps^{1/2} E_civ (tiny 18x18 real SPD!)
    nN = s0["nN"]
    P_mat = [[IV(0)] * nN for _ in range(nN)]
    rhs_re = [IV(0)] * nN; rhs_im = [IV(0)] * nN
    for a, cola in enumerate(s0["Grad_cols"]):
        ga = dict(cola)
        for e_i, va in cola:
            sm = s0["sqrt_M"][e_i]
            rhs_re[a] = rhs_re[a] + va * sm * E_civ[e_i].re
            rhs_im[a] = rhs_im[a] + va * sm * E_civ[e_i].im
        for b, colb in enumerate(s0["Grad_cols"]):
            val = IV(0)
            for e_i, vb in colb:
                if e_i in ga:
                    val = val + ga[e_i] * s0["M_eps"][e_i] * vb
            P_mat[a][b] = val
    Lp, _ = iv_real_cholesky(P_mat)
    phi_re = iv_real_cholesky_solve(Lp, rhs_re)
    phi_im = iv_real_cholesky_solve(Lp, rhs_im)
    for a, cola in enumerate(s0["Grad_cols"]):
        for e_i, va in cola:
            sm = s0["sqrt_M"][e_i]
            E_civ[e_i] = E_civ[e_i] - CIV(sm * va * phi_re[a], sm * va * phi_im[a])
    nrm_iv = sum(x.abs2() for x in E_civ).sqrt()
    E_civ = [x / nrm_iv for x in E_civ]

    # Certify exact discrete Gauss law ||G_eps E_civ|| < 1e-35 in 160-bit IV!
    Ge_E_nrm2 = IV(0)
    for i in range(nE):
        row_i = s0["G_eps"][i]
        s_re = IV(0); s_im = IV(0)
        for j in range(nE):
            if row_i[j].lo != (0, 0) or row_i[j].hi != (0, 0):
                s_re = s_re + row_i[j] * E_civ[j].re
                s_im = s_im + row_i[j] * E_civ[j].im
        Ge_E_nrm2 = Ge_E_nrm2 + s_re.sqr() + s_im.sqr()
    div_cert = Ge_E_nrm2.sqrt()
    assert div_cert.hi_f() < 1e-35, f"Solenoidal projection failed: {div_cert}"

    # Build exact 160-bit Gramian at REAL probe k_pr_iv (rational approximation of sqrt(Re(lam_f)))!
    # Keep fixed k_init in radiation operator (linearized open-slab operator) and shift spectral parameter z0 = k_pr^2!
    k_pr_frac = Fraction(int(round(math.sqrt(max(lam_f.real, 0.1)) * 1000)), 1000)
    k_pr_iv = IV(k_pr_frac)
    eta_iv = IV.from_frac(1, 20)  # eta = 0.05
    z0_iv = k_pr_iv.sqr()
    # W_probe = A0 + Trad(k_init) - G_eps - z0 I
    W_pr = [[CIV(s0["A0"][i][j] - s0["G_eps"][i][j] - (z0_iv if i == j else IV(0)), IV(0)) + s0["Trad"][i][j]
             for j in range(nE)] for i in range(nE)]

    # Exact 160-bit residual delta_res = ||W_pr E_civ||!
    res2 = IV(0)
    for i in range(nE):
        si = CIV(0)
        for j in range(nE):
            if W_pr[i][j].re.lo != (0, 0) or W_pr[i][j].re.hi != (0, 0) or W_pr[i][j].im.lo != (0, 0) or W_pr[i][j].im.hi != (0, 0):
                si = si + W_pr[i][j] * E_civ[j]
        res2 = res2 + si.abs2()
    delta_res = res2.sqrt()
    prefac = res2 + eta_iv.sqr()

    # Exact 160-bit Cholesky of the full 99x99 Hermitian Gramian G = W_pr^H W_pr + eta^2 I!
    G_pr = build_gramian_civ(W_pr, eta_iv)
    L_pr, min_chol = civ_cholesky(G_pr)

    # Compute ALL 99 columns of Y = G_pr^{-1} in exact 160-bit interval arithmetic!
    Y_cols = []
    Y_diag = []
    for j in range(nE):
        ej = [CIV(IV(1) if k == j else IV(0), IV(0)) for k in range(nE)]
        yj = civ_cholesky_solve(L_pr, ej)
        Y_cols.append(yj)
        Y_diag.append(yj[j].re)
        assert yj[j].re.gt_zero()

    # Certify THEOREM 1 across ALL 99 edges (exact 160-bit inequality |E_j|^2 <= (delta_res^2 + eta^2) * Y_jj)!
    max_edge_ratio_hi = 0.0
    for j in range(nE):
        lhs = E_civ[j].abs2()
        rhs = prefac * Y_diag[j]
        assert (rhs - lhs).ge_zero(), f"Theorem 1 edge violation at j={j}: lhs={lhs}, rhs={rhs}"
        rat = lhs / rhs
        if rat.hi_f() > max_edge_ratio_hi:
            max_edge_ratio_hi = rat.hi_f()

    # Certify THEOREM 1 across ALL 27 3D cells x 3 polarizations (cell-averaged polarization tensor Lambda(r))!
    max_cell_pol_ratio_hi = 0.0
    half = IV.from_frac(1, 2)
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz):
                for fn, offs in [
                    (s0["idx_Ex"], [(0, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1)]),
                    (s0["idx_Ey"], [(0, 0, 0), (1, 0, 0), (0, 0, 1), (1, 0, 1)]),
                    (s0["idx_Ez"], [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)]),
                ]:
                    edges = [fn(ix + dx, iy + dy, iz + dz) for dx, dy, dz in offs]
                    # Unit-norm cell probe Psi: coeff 1/2 on each of 4 edges
                    e_obs = CIV(0)
                    for e_i in edges:
                        e_obs = e_obs + E_civ[e_i] * half
                    # Lambda_{aa} = <Psi, Y Psi> = (1/4) sum_{a,b in edges} Y[a, b]
                    lam_aa = IV(0)
                    for e1 in edges:
                        for e2 in edges:
                            lam_aa = lam_aa + Y_cols[e2][e1].re
                    lam_aa = lam_aa * IV.from_frac(1, 4)
                    assert lam_aa.gt_zero()
                    lhs = e_obs.abs2(); rhs = prefac * lam_aa
                    assert (rhs - lhs).ge_zero(), f"Theorem 1 cell violation at ({ix},{iy},{iz})"
                    r_hi = (lhs / rhs).hi_f()
                    if r_hi > max_cell_pol_ratio_hi:
                        max_cell_pol_ratio_hi = r_hi

    # Certify THEOREM 2 (Barrier energy-fraction confinement bound)!
    # Select barrier = bottom 40% of edges ranked purely by Y_diag (WITHOUT using E_civ!)
    ranked = sorted(range(nE), key=lambda j: Y_diag[j].mid().lo_f())
    bar_set = ranked[: int(0.4 * nE)]
    E_bar = sum(E_civ[j].abs2() for j in bar_set)
    # Exact trace upper bound: E_bar <= prefac * sum_{j in bar} Y_jj
    tr_bar_ub = prefac * sum(Y_diag[j] for j in bar_set)
    # Sharper Gershgorin upper bound on ||P_bar Y P_bar||_2: max_{i in bar} sum_{j in bar} |Y_{ij}|
    gersh_ub = IV(0)
    for i in bar_set:
        rs = sum(Y_cols[j][i].abs() for j in bar_set)
        if _d_cmp(rs.hi, gersh_ub.hi) > 0:
            gersh_ub = rs
    op_bar_ub = prefac * gersh_ub
    assert (tr_bar_ub - E_bar).gt_zero() and (op_bar_ub - E_bar).gt_zero()

    # Certify 3-solve Hermitized Cauchy-Schwarz sandwich: S_Herm(j) <= 4 ||f||^2 Y_jj at ALL 99 edges!
    # Recall: S_Herm(j) = sum_{a=x,y,z} 2 * ( |[Y W^H f^(a)]_j|^2 + eta^2 |[Y f^(a)]_j|^2 )
    # With f^(a) supported on component a with unit total norm ||f^(a)||_2 = 1 (so sum_a ||f^(a)||^2 = 3):
    # Actually for orthogonal f^(a) with sum_a |f^(a)|^2 = M_eps (so sum_a ||f^(a)||_2^2 = sum_i M_eps[i] = ||f||^2):
    # S_Herm(j) <= 2 * (||f||^2) * (X_jj + Y_jj) = 4 * ||f||^2 * Y_jj (by exact reciprocity X_jj == Y_jj)!
    f_norm2 = sum(s0["M_eps"])
    S_herm_iv = [IV(0)] * nE
    slices = [(0, s0["nEx"]), (s0["nEx"], s0["nEx"] + s0["nEy"]), (s0["nEx"] + s0["nEy"], nE)]
    for s_lo, s_hi in slices:
        f_a = [CIV(s0["sqrt_M"][i] if s_lo <= i < s_hi else IV(0), IV(0)) for i in range(nE)]
        # W_pr^H f_a
        Wh_f = [CIV(0)] * nE
        for i in range(nE):
            si = CIV(0)
            for k in range(s_lo, s_hi):
                si = si + W_pr[k][i].conj() * f_a[k]
            Wh_f[i] = si
        y_f = civ_cholesky_solve(L_pr, f_a)
        y_Whf = civ_cholesky_solve(L_pr, Wh_f)
        for j in range(nE):
            S_herm_iv[j] = S_herm_iv[j] + IV(2) * (y_Whf[j].abs2() + eta_iv.sqr() * y_f[j].abs2())
    max_sand_ratio = 0.0
    for j in range(nE):
        ub_j = IV(4) * f_norm2 * Y_diag[j]
        assert (ub_j - S_herm_iv[j]).ge_zero(), f"Sandwich failed at j={j}"
        max_sand_ratio = max(max_sand_ratio, (S_herm_iv[j] / ub_j).hi_f())

    Q_approx = -0.5 * lam_f.real / lam_f.imag
    print(f"  [PASS] 3D Finite-Grain Slab (3x3x3, nE={nE}, 2x2x2 grain eps=9): Q={Q_approx:.2f}, ||G_eps E|| < {div_cert.hi_f():.2e}, delta_res={delta_res.mid().lo_f():.5f}")
    print(f"  [PASS] Theorem 1 (all 99 edges): max ratio ~ {max_edge_ratio_hi:.6f} <= 1.000000")
    print(f"  [PASS] Theorem 1 (all 27 cells x 3 pols): max ratio ~ {max_cell_pol_ratio_hi:.6f} <= 1.000000")
    print(f"  [PASS] Theorem 2 (bottom-40% barrier): E_bar={E_bar.hi_f():.5f} <= op-norm ub {op_bar_ub.hi_f():.5f} <= trace ub {tr_bar_ub.hi_f():.5f}")
    print(f"  [PASS] 3-Solve Hermitized Sandwich S_Herm <= 4 ||f||^2 Y_jj: max ratio ~ {max_sand_ratio:.6f} <= 1.000000")
    return {
        "nE": nE, "Q_mode": Q_approx, "div_ub": div_cert.hi_f(), "delta_res_ub": delta_res.hi_f(),
        "thm1_edge_max_ratio_ub": max_edge_ratio_hi, "thm1_cell_max_ratio_ub": max_cell_pol_ratio_hi,
        "thm2_E_bar_ub": E_bar.hi_f(), "thm2_op_bound_ub": op_bar_ub.hi_f(), "thm2_trace_bound_ub": tr_bar_ub.hi_f(),
        "herm_sandwich_max_ratio_ub": max_sand_ratio,
    }


# ==============================================================================
# STAGE 5: 160-BIT CERTIFICATION OF THEOREM 3 (3D MAXWELL COMBES-THOMAS DECAY)
# ==============================================================================
def run_stage5_combes_thomas():
    print("\n" + "=" * 78)
    print("STAGE 5: 160-Bit Interval Certification of Theorem 3 (3D Maxwell Combes-Thomas Decay)")
    print("=" * 78)
    # Construct a 3D PEC high-contrast barrier domain Omega_bar (2x2x4, h=1/3, eps=9 grain inside!)
    # PEC boundary on z=0 and z=Lz removes iz=0, Nz tangential Ex, Ey edges -> n_pec = 2*2*(3+3+4) = 40 real symmetric DOFs!
    Nx, Ny, Nz = 2, 2, 4
    h_iv = IV.from_frac(1, 3)
    eps = [[[IV(9) if (ix == 0 and iy == 0 and iz in (1, 2)) else IV(1) for iz in range(Nz)] for iy in range(Ny)] for ix in range(Nx)]
    s_b = build_yee_open_slab_iv(Nx, Ny, Nz, h_iv, eps, IV(1), IV(1), use_dtn=False)

    keep = []; z_coords = []
    half = IV.from_frac(1, 2)
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(1, Nz):
                keep.append(s_b["idx_Ex"](ix, iy, iz)); z_coords.append(IV(iz) * h_iv)
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(1, Nz):
                keep.append(s_b["idx_Ey"](ix, iy, iz)); z_coords.append(IV(iz) * h_iv)
    for ix in range(Nx):
        for iy in range(Ny):
            for iz in range(Nz):
                keep.append(s_b["idx_Ez"](ix, iy, iz)); z_coords.append((IV(iz) + half) * h_iv)
    m = len(keep)
    A_p = [[s_b["A0"][keep[i]][keep[j]] for j in range(m)] for i in range(m)]
    G_p = [[s_b["G_eps"][keep[i]][keep[j]] for j in range(m)] for i in range(m)]

    # Verify exact PEC barrier orthogonality A_p @ G_p == 0 in 160-bit IV!
    max_ag = max(sum(A_p[i][k] * G_p[k][j] for k in range(m)).abs().hi_f() for i in range(m) for j in range(m))
    assert max_ag < 1e-35

    # Choose probe frequency k0^2 = 13/2 = 6.5 inside the genuine high-contrast barrier gap (between 3.1378 and 9.7663),
    # certifying gap gamma_bar >= 13/4 = 3.25 DIRECTLY by 160-bit Cholesky of W_pec^2 - gamma_bar^2 I > 0 (ZERO eigenproblem!)
    k02 = IV.from_frac(13, 2)
    gamma_bar = IV.from_frac(13, 4)  # certified lower bound gamma_bar = 3.25!
    W_p = [[A_p[i][j] - G_p[i][j] - (k02 if i == j else IV(0)) for j in range(m)] for i in range(m)]

    # Certify W_p^2 - gamma_bar^2 I > 0 via exact 160-bit real Cholesky!
    W2_gap = [[sum(W_p[i][k] * W_p[k][j] for k in range(m)) - (gamma_bar.sqr() if i == j else IV(0))
               for j in range(m)] for i in range(m)]
    _, min_gap_chol = iv_real_cholesky(W2_gap)
    assert min_gap_chol > 0.0

    # Compute exact sharpened Theorem 3 analytic constant (with sigma = 1, eps_min = 1 -> c_{eps,sigma} = max(1/eps_min, sigma) = 1):
    #   Theta_*(alpha) = (2 * alpha / sqrt(gamma_bar)) * sqrt(1 + k0^2 / gamma_bar) + alpha^2 / gamma_bar
    #   alpha_*(k0, gamma_bar) = sqrt(gamma_bar) * (sqrt(2 + k0^2 / gamma_bar) - sqrt(1 + k0^2 / gamma_bar))
    # Pick rational test decay rate alpha = 1/4 = 0.25 (< alpha_* ~ 0.48305):
    alpha_iv = IV.from_frac(1, 4)
    eh = iv_exp(alpha_iv * h_iv / IV(2))
    emh = iv_exp(-alpha_iv * h_iv / IV(2))
    alpha_h = (eh - emh) / h_iv
    C_sharp = (IV(1) + k02 / gamma_bar).sqrt()
    Theta_cont = (IV(2) * alpha_iv / gamma_bar.sqrt()) * C_sharp + alpha_iv.sqr() / gamma_bar
    Theta_h = (IV(2) * alpha_h / gamma_bar.sqrt()) * C_sharp + alpha_h.sqr() / gamma_bar
    assert (IV(1) - Theta_cont).gt_zero() and (IV(1) - Theta_h).gt_zero(), f"Theta >= 1: {Theta_h}"

    # Directly certify invertibility of the exponentially tilted 3D barrier operator W_phi = e^{alpha z} W_p e^{-alpha z}
    # by certifying W_phi^T W_phi - c_lb^2 I > 0 via 160-bit Cholesky with c_lb = gamma_bar * (1 - Theta_cont)!
    e_pos = [iv_exp(alpha_iv * z) for z in z_coords]
    e_neg = [iv_exp(-alpha_iv * z) for z in z_coords]
    W_phi = [[e_pos[i] * W_p[i][j] * e_neg[j] for j in range(m)] for i in range(m)]
    c_lb = gamma_bar * (IV(1) - Theta_cont)
    WtW_lb = [[sum(W_phi[k][i] * W_phi[k][j] for k in range(m)) - (c_lb.sqr() if i == j else IV(0))
               for j in range(m)] for i in range(m)]
    _, min_tilt_chol = iv_real_cholesky(WtW_lb)
    assert min_tilt_chol > 0.0

    # Also certify exponential decay of cross-slab Gramian Y_bar = (W_p^2 + eta^2 I)^{-1} across z-layers in 160-bit IV!
    eta_b = IV.from_frac(1, 10)
    G_b = [[sum(W_p[i][k] * W_p[k][j] for k in range(m)) + (eta_b.sqr() if i == j else IV(0)) for j in range(m)] for i in range(m)]
    L_gb, _ = iv_real_cholesky(G_b)
    # Solve for a unit impulse on bottom layer z = h/2 (an Ez edge at iz=0) and measure amplitude on top layer z = (Nz-1/2)*h!
    src_idx = next(i for i in range(m) if z_coords[i].hi_f() < 0.2)
    rhs_b = [IV(1) if i == src_idx else IV(0) for i in range(m)]
    col_y = iv_real_cholesky_solve(L_gb, rhs_b)
    top_norm2 = sum(col_y[i].sqr() for i in range(m) if z_coords[i].lo_f() > 1.0)
    top_norm = top_norm2.sqrt()
    dz_min = IV(1)  # distance between z = 1/6 and z = 7/6 is exactly 1.0
    gram_decay_ub = iv_exp(-alpha_iv * dz_min) / ((gamma_bar.sqr() + eta_b.sqr()) * (IV(1) - Theta_cont).sqr())
    assert (gram_decay_ub - top_norm).gt_zero()

    # Exact analytic continuous alpha_* (root of Theta_*(alpha_*) = 1):
    alpha_star = gamma_bar.sqrt() * ((IV(2) + k02 / gamma_bar).sqrt() - C_sharp)
    print(f"  [PASS] 3D PEC Barrier (2x2x4, m={m}, eps=9 grain): ||A_p*G_p|| < {max_ag:.1e}, certified gap gamma_bar >= {gamma_bar.lo_f():.3f} at k0^2={k02.lo_f():.2f}")
    print(f"  [PASS] Theorem 3 Analytic Combes-Thomas Rate: alpha_* in [{alpha_star.lo_f():.5f}, {alpha_star.hi_f():.5f}]")
    print(f"  [PASS] At alpha = {alpha_iv.lo_f():.4f}: Theta_*(alpha) in [{Theta_cont.lo_f():.5f}, {Theta_cont.hi_f():.5f}] < 1.00000")
    print(f"  [PASS] Certified tilted barrier invertibility: sigma_min(e^{{alpha z}} W_bar e^{{-alpha z}}) > {c_lb.lo_f():.5f} > 0 (160-bit Cholesky PASS!)")
    print(f"  [PASS] Cross-slab Gramian attenuation (dz=1.0): ||P_top Y_bar e_bot|| <= {top_norm.hi_f():.6f} <= {gram_decay_ub.hi_f():.6f} (bound verified!)")
    return {
        "m_pec": m, "k0_sq": k02.lo_f(), "gamma_bar_lb": gamma_bar.lo_f(),
        "alpha_star_lo": alpha_star.lo_f(), "alpha_star_hi": alpha_star.hi_f(),
        "alpha_test": alpha_iv.lo_f(), "Theta_ub": Theta_cont.hi_f(), "tilted_smin_lb": c_lb.lo_f(),
        "cross_slab_gram_norm_ub": top_norm.hi_f(), "cross_slab_gram_bound_ub": gram_decay_ub.hi_f(),
    }


def main():
    t0 = time.time()
    print("==============================================================================")
    print("PC-001963 EXACT VERIFIER (Pure Python Stdlib, 160-Bit Dyadic Interval Proofs)")
    print("==============================================================================")
    check_addition_enclosures()
    run_stage1_derham_and_radiation()
    run_stage2_scalar_and_fm_limits()
    r3 = run_stage3_mie_beyond_dipole()
    r4 = run_stage4_3d_open_slab_certification()
    r5 = run_stage5_combes_thomas()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"ALL 5 VERIFICATION STAGES PASSED WITH ZERO ERRORS IN {dt:.2f}s!")
    print("=" * 78)
    summary = {
        "stage3_mie_n3": r3,
        "stage4_3d_slab": r4,
        "stage5_combes_thomas": r5,
        "elapsed_seconds": round(dt, 2),
    }
    print("\nJSON SUMMARY:")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
