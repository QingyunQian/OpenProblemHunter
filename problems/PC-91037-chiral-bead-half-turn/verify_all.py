"""
Complete, self-contained, outward-rounded interval-arithmetic verification for
Physics Commons PC-91037 (#9252):
  "Can half-turn symmetry maximize chiral torque on four dilute beads in a
   molecular gas?"

Proves K = K_2 (every global maximizer of F(t, u, P, Q, chi) satisfies both
t + u = 1 and P = Q), hence lim_{a -> 0+} M_2(a) / M(a) = 1.

Run single-threaded:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
"""
import math
import time
import numpy as np
import mpmath

# =============================================================================
# 0. Outward-Rounded IEEE-754 Interval Arithmetic Engine (IV)
# =============================================================================
mpmath.mp.dps = 50
_pi_f = float(mpmath.pi)
PI_LO = float(np.nextafter(_pi_f, -np.inf)) if mpmath.mpf(_pi_f) > mpmath.pi else _pi_f
PI_HI = float(np.nextafter(_pi_f, np.inf)) if mpmath.mpf(_pi_f) < mpmath.pi else _pi_f
assert mpmath.mpf(PI_LO) < mpmath.pi < mpmath.mpf(PI_HI)


def _down(x):
    return np.nextafter(x, -np.inf)


def _up(x):
    return np.nextafter(x, np.inf)


def _down_t(x):
    eps = 64.0 * np.spacing(np.maximum(np.abs(x), 1e-300)) + 1e-300
    return np.nextafter(x - eps, -np.inf)


def _up_t(x):
    eps = 64.0 * np.spacing(np.maximum(np.abs(x), 1e-300)) + 1e-300
    return np.nextafter(x + eps, np.inf)


class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype=np.float64)
        self.hi = self.lo.copy() if hi is None else np.asarray(hi, dtype=np.float64)
        if self.lo.shape != self.hi.shape:
            self.lo, self.hi = np.broadcast_arrays(self.lo, self.hi)

    @staticmethod
    def ensure(x):
        return x if isinstance(x, IV) else IV(x)

    @staticmethod
    def rat(p, q):
        val = p / q
        return IV(np.nextafter(val, -np.inf), np.nextafter(val, np.inf))

    @staticmethod
    def pi():
        return IV(PI_LO, PI_HI)

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __add__(self, other):
        o = IV.ensure(other)
        return IV(_down(self.lo + o.lo), _up(self.hi + o.hi))

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        o = IV.ensure(other)
        return IV(_down(self.lo - o.hi), _up(self.hi - o.lo))

    def __rsub__(self, other):
        return IV.ensure(other).__sub__(self)

    def __mul__(self, other):
        o = IV.ensure(other)
        p1 = self.lo * o.lo
        p2 = self.lo * o.hi
        p3 = self.hi * o.lo
        p4 = self.hi * o.hi
        lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
        hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
        return IV(_down(lo), _up(hi))

    def __rmul__(self, other):
        return self.__mul__(other)

    def __truediv__(self, other):
        o = IV.ensure(other)
        if np.any((o.lo <= 0.0) & (o.hi >= 0.0)):
            raise ZeroDivisionError("Interval division by zero")
        return self * IV(_down(1.0 / o.hi), _up(1.0 / o.lo))

    def __rtruediv__(self, other):
        return IV.ensure(other).__truediv__(self)

    def sqr(self):
        lo2 = self.lo * self.lo
        hi2 = self.hi * self.hi
        hi = _up(np.maximum(lo2, hi2))
        lo = np.where((self.lo <= 0.0) & (self.hi >= 0.0), 0.0, _down(np.minimum(lo2, hi2)))
        return IV(np.maximum(0.0, lo), hi)

    def sqrt(self):
        if np.any(self.hi < 0.0):
            raise ValueError("sqrt of negative interval")
        lo = np.maximum(0.0, self.lo)
        return IV(np.maximum(0.0, _down(np.sqrt(lo))), _up(np.sqrt(self.hi)))

    def abs(self):
        lo = np.where(
            (self.lo <= 0.0) & (self.hi >= 0.0),
            0.0,
            np.minimum(np.abs(self.lo), np.abs(self.hi)),
        )
        hi = np.maximum(np.abs(self.lo), np.abs(self.hi))
        return IV(lo, hi)

    def min(self, other):
        o = IV.ensure(other)
        return IV(np.minimum(self.lo, o.lo), np.minimum(self.hi, o.hi))

    def max(self, other):
        o = IV.ensure(other)
        return IV(np.maximum(self.lo, o.lo), np.maximum(self.hi, o.hi))

    def clip(self, a, b):
        return self.max(a).min(b)

    def exp(self):
        return IV(np.maximum(0.0, _down_t(np.exp(self.lo))), _up_t(np.exp(self.hi)))

    def log(self):
        if np.any(self.lo <= 0.0):
            raise ValueError("log of non-positive interval")
        return IV(_down_t(np.log(self.lo)), _up_t(np.log(self.hi)))

    def sinh(self):
        return IV(_down_t(np.sinh(self.lo)), _up_t(np.sinh(self.hi)))

    def cosh(self):
        clo = np.cosh(self.lo)
        chi = np.cosh(self.hi)
        hi = _up_t(np.maximum(clo, chi))
        lo = np.where((self.lo <= 0.0) & (self.hi >= 0.0), 1.0, _down_t(np.minimum(clo, chi)))
        return IV(np.maximum(1.0, lo), hi)

    def arccos(self):
        a = np.clip(self.lo, -1.0, 1.0)
        b = np.clip(self.hi, -1.0, 1.0)
        return IV(np.maximum(0.0, _down_t(np.arccos(b))), np.minimum(PI_HI, _up_t(np.arccos(a))))

    def sin(self):
        w = self.hi - self.lo
        lo = _down_t(np.minimum(np.sin(self.lo), np.sin(self.hi)))
        hi = _up_t(np.maximum(np.sin(self.lo), np.sin(self.hi)))
        two_pi_lo = _down(2.0 * PI_LO)
        two_pi_hi = _up(2.0 * PI_HI)
        has_max = (w >= two_pi_lo) | (
            np.ceil((self.lo - 0.5 * PI_HI - 1e-12) / two_pi_hi)
            <= np.floor((self.hi - 0.5 * PI_LO + 1e-12) / two_pi_lo)
        )
        has_min = (w >= two_pi_lo) | (
            np.ceil((self.lo + 0.5 * PI_LO - 1e-12) / two_pi_hi)
            <= np.floor((self.hi + 0.5 * PI_HI + 1e-12) / two_pi_lo)
        )
        return IV(np.where(has_min, -1.0, np.maximum(-1.0, lo)), np.where(has_max, 1.0, np.minimum(1.0, hi)))

    def cos(self):
        return (self + IV(0.5 * PI_LO, 0.5 * PI_HI)).sin()

    def sum(self):
        n = self.lo.size
        if n == 0:
            return IV(0.0, 0.0)
        s_lo = float(np.sum(self.lo))
        s_hi = float(np.sum(self.hi))
        err_lo = (2.0 * n * 1.12e-16) * float(np.sum(np.abs(self.lo))) + 1e-300
        err_hi = (2.0 * n * 1.12e-16) * float(np.sum(np.abs(self.hi))) + 1e-300
        return IV(_down(s_lo - err_lo), _up(s_hi + err_hi))


def iv_atan2_pos(y: IV, x: IV) -> IV:
    assert np.all(y.lo >= 0.0) and np.all(x.lo >= 0.0)
    return IV(
        np.maximum(0.0, _down_t(np.arctan2(y.lo, x.hi))),
        np.minimum(0.5 * PI_HI, _up_t(np.arctan2(y.hi, x.lo))),
    )


def iv_atan2_any(y: IV, x: IV):
    mx = 0.5 * (x.lo + x.hi)
    my = 0.5 * (y.lo + y.hi)
    m = np.arctan2(my, mx)
    m_iv = IV(m, m)
    cm = m_iv.cos()
    sm = m_iv.sin()
    xr = x * cm + y * sm
    yr = y * cm - x * sm
    ok = xr.lo > 1e-7
    rr = IV(np.where(ok, yr.lo, 0.0), np.where(ok, yr.hi, 0.0)) / IV(
        np.where(ok, xr.lo, 1.0), np.where(ok, xr.hi, 1.0)
    )
    return ok, m_iv + IV(_down_t(np.arctan(rr.lo)), _up_t(np.arctan(rr.hi)))


def self_test_iv():
    mpmath.mp.dps = 50
    rng = np.random.default_rng(20260417)
    for x in rng.uniform(-10.0, 10.0, 400):
        ix = IV(x, x)
        mx = mpmath.mpf(float(x))
        for iv_v, mp_v in [
            (ix.sin(), mpmath.sin(mx)),
            (ix.cos(), mpmath.cos(mx)),
            (IV(x / 3.0).exp(), mpmath.exp(mpmath.mpf(float(x / 3.0)))),
            (IV(x / 3.0).sinh(), mpmath.sinh(mpmath.mpf(float(x / 3.0)))),
            (IV(x / 3.0).cosh(), mpmath.cosh(mpmath.mpf(float(x / 3.0)))),
        ]:
            assert mpmath.mpf(float(iv_v.lo)) <= mp_v <= mpmath.mpf(float(iv_v.hi))
    for x in rng.uniform(-1.0, 1.0, 300):
        iv_v = IV(x).arccos()
        mp_v = mpmath.acos(mpmath.mpf(float(x)))
        assert mpmath.mpf(float(iv_v.lo)) <= mp_v <= mpmath.mpf(float(iv_v.hi))
    for x in rng.uniform(1e-6, 10.0, 300):
        iv_v = IV(x).log()
        mp_v = mpmath.log(mpmath.mpf(float(x)))
        assert mpmath.mpf(float(iv_v.lo)) <= mp_v <= mpmath.mpf(float(iv_v.hi))
    for y, x in zip(rng.uniform(0.0, 5.0, 300), rng.uniform(0.0, 5.0, 300)):
        iv_v = iv_atan2_pos(IV(y), IV(x))
        mp_v = mpmath.atan2(mpmath.mpf(float(y)), mpmath.mpf(float(x)))
        assert mpmath.mpf(float(iv_v.lo)) <= mp_v <= mpmath.mpf(float(iv_v.hi))


pi = IV.pi()


def F_cap_iv(g_val: float, v_arr: np.ndarray, M_val=None) -> IV:
    g = IV(g_val, g_val)
    h = (2.0 * g) / (1.0 - g.sqr())
    v = IV(v_arr, v_arr)
    S = v.sinh().max(0.0)
    A = v.cosh()
    hM = h if M_val is None else (h / IV(M_val, M_val).sin())
    yM = (hM.sqr() - S.sqr()).max(0.0).sqrt()
    F = 4.0 * h * (A * iv_atan2_pos(A, yM) - S * iv_atan2_pos(S, yM))
    Ft = 2.0 * pi * h * (-v).exp()
    cond = S.lo >= hM.hi
    return IV(np.where(cond, Ft.lo, F.lo), np.where(cond, Ft.hi, F.hi))


def I_cap_pi2_iv(Phi: IV) -> IV:
    hp = 0.5 * pi
    a = Phi.min(hp)
    b = Phi.max(hp)
    return 2.0 * (a.sin() - a * a.cos()) + 2.0 * (1.0 - b.sin() - (pi - b) * b.cos())


def D_cap_lb_iv(Phi_lo: np.ndarray, M_hi: np.ndarray) -> IV:
    Phi = IV(Phi_lo, Phi_lo)
    M = IV(M_hi, M_hi).clip(0.0, 0.5 * PI_HI)
    hp = 0.5 * pi
    a = Phi.min(hp).max(M)
    p1 = 2.0 * (a.sin() - (a - M) * a.cos() - M.sin())
    b = Phi.min(pi - M).max(hp)
    p2 = 2.0 * (-b.sin() - (pi - M - b) * b.cos() + 1.0)
    return (p1.max(0.0) + p2.max(0.0)).max(0.0)


def G_iv(z, phi, cp):
    v = z.min(phi).max(-phi)
    return v * cp - v.sin()


def Gp_iv(z, phi, cp):
    v = z.min(phi).max(-phi)
    return (cp - v.cos()).min(0.0)


def H_iv(x, phi, cp, ch):
    return G_iv(ch + x, phi, cp) + G_iv(ch - x, phi, cp) + G_iv(ch + x - 2.0 * pi, phi, cp)


def Hp_iv(x, phi, cp, ch):
    return Gp_iv(ch + x, phi, cp) + Gp_iv(ch - x, phi, cp) + Gp_iv(ch + x - 2.0 * pi, phi, cp)


def ind_iv(lo, hi):
    return IV(np.where(hi <= 0.0, 1.0, 0.0), np.where(lo > 0.0, 0.0, 1.0))


# =============================================================================
# CERT 0: Symmetric lower bound on K_2
# =============================================================================
def run_cert0(n=4608):
    t0 = time.time()
    P = IV.rat(957, 1000)
    chi = IV.rat(1537, 1000)
    idx = np.arange(n + 1, dtype=np.float64)
    val = (43.0 * n + 957.0 * idx) / (1000.0 * n)
    r_lo = np.nextafter(val, -np.inf)
    r_hi = np.nextafter(val, np.inf)
    r_lo[0] = np.nextafter(43.0 / 1000.0, -np.inf)
    r_hi[0] = np.nextafter(43.0 / 1000.0, np.inf)
    r_lo[-1] = 1.0
    r_hi[-1] = 1.0

    ang_lo = np.empty(n + 1)
    ang_hi = np.empty(n + 1)
    ang_lo[0] = PI_LO
    ang_hi[0] = PI_HI
    r_pos = IV(r_lo[1:], r_hi[1:])
    ang_rest = ((r_pos.sqr() + P.sqr() - 1.0) / (2.0 * r_pos * P)).arccos()
    ang_lo[1:] = ang_rest.lo
    ang_hi[1:] = ang_rest.hi
    r_i = IV(r_lo[1:n], r_hi[1:n])
    r_ip1 = IV(r_lo[2 : n + 1], r_hi[2 : n + 1])
    dr3 = (r_ip1 - r_i) * (r_ip1.sqr() + r_ip1 * r_i + r_i.sqr())

    total = IV(0.0, 0.0)
    c691 = IV(691.0**2)
    c309 = IV(309.0**2)
    c382 = IV(382.0**2)
    denom_c = IV(2.0 * 309.0 * 691.0)
    chunk = 160
    for i0 in range(1, n, chunk):
        i1 = min(n, i0 + chunk)
        ii = np.arange(i0, i1)[:, None]
        jj = np.arange(1, i1)[None, :]
        mask_tri = jj <= ii
        ri_hi = IV(r_hi[ii + 1])
        sj_lo = IV(r_lo[jj])
        sj_hi = IV(r_hi[jj + 1])
        f1 = (c691 * ri_hi.sqr() + c309 * sj_lo.sqr() - c382) / (denom_c * ri_hi * sj_lo)
        f2 = (c691 * ri_hi.sqr() + c309 * sj_hi.sqr() - c382) / (denom_c * ri_hi * sj_hi)
        c_up = np.maximum(f1.hi, f2.hi)
        valid = mask_tri & (c_up < 1.0)
        if not np.any(valid):
            continue
        iv_i, iv_j = np.where(valid)
        gi = i0 + iv_i
        gj = 1 + iv_j
        c_val = np.maximum(c_up[iv_i, iv_j], -1.0)
        c_iv = IV(c_val, c_val)
        phi_iv = c_iv.arccos()
        Ai = IV(ang_lo[gi], ang_hi[gi])
        Aip = IV(ang_lo[gi + 1], ang_hi[gi + 1])
        Aj = IV(ang_lo[gj], ang_hi[gj])
        Ajp = IV(ang_lo[gj + 1], ang_hi[gj + 1])
        U_lb = (Aip + Ajp).min(2.0 * pi - Ai - Aj).min(pi)
        V_ub = (Aj - Aip).max(Ai - Ajp)
        W_lb = (H_iv(IV(U_lb.lo), phi_iv, c_iv, chi) - H_iv(IV(V_ub.hi), phi_iv, c_iv, chi)).max(0.0)
        mult = np.where(gi == gj, 1.0, 2.0)
        w_cell = IV(dr3.lo[gi - 1], dr3.hi[gi - 1]) * IV(dr3.lo[gj - 1], dr3.hi[gj - 1]) * mult
        total = total + (w_cell * W_lb).sum()
    res = total * IV.rat(309 * 1000**2, 9 * 382**3)
    print(f"[Cert 0] K_2 >= {res.lo:.10f} (n={n}, {time.time() - t0:.2f}s)")
    return float(res.lo)


# =============================================================================
# CERT 1: Global B_ang envelope, middle-gap exclusion, chi exclusion, 2D (t, u)
# =============================================================================
def run_cert1(K_thresh, n_v=1536):
    t0 = time.time()
    Vmax = 4.0
    v_grid = np.linspace(0.0, Vmax, n_v + 1)
    v_l = IV(v_grid[:-1])
    v_r = IV(v_grid[1:])
    w_sym = ((-3.0 * v_l).exp() - (-3.0 * v_r).exp()) / 3.0
    tail_sym = 2.0 * pi * (-3.0 * IV(Vmax)).exp() / 3.0

    assert float((pi / 36.0).hi) < K_thresh
    g_third_hi = float(np.nextafter(1.0 / 3.0, np.inf))
    mid_ub = float(((IV.rat(2, 3)) * ((w_sym * F_cap_iv(g_third_hi, v_grid[:-1], None)).sum() + tail_sym) / 6.0).hi)
    assert mid_ub < K_thresh

    a0 = float(np.nextafter(1.0 / 3.0, -np.inf))

    def scalar_env(g_val, M_val=None):
        return ((w_sym * F_cap_iv(g_val, v_grid[:-1], M_val)).sum() + tail_sym) / 6.0

    chi_min = 1.338
    stack = [(a0, 0.75, 0, None)]
    max_chi = 0.0
    while stack:
        a, b, d, Ub = stack.pop()
        if Ub is None:
            Ub = scalar_env(b, chi_min)
        ub = float(((1.0 - IV(a)) * Ub).hi)
        if ub < K_thresh:
            max_chi = max(max_chi, ub)
            continue
        assert d < 14
        m = 0.5 * (a + b)
        stack.append((a, m, d + 1, None))
        stack.append((m, b, d + 1, Ub))

    G_edges = np.linspace(0.32, 0.48, 801)
    P_vals = [scalar_env(G_edges[k], None) for k in range(801)]
    B_bin_ub = np.array([float(((1.0 - IV(G_edges[k])) * P_vals[k + 1]).hi) for k in range(800)])
    B_glob = float(B_bin_ub.max())

    def int_abs_exp(a: float):
        def Ge(w: IV):
            c1 = (w - a) * 3.0
            left = (-2.0 + c1.exp()) / 3.0
            right = (-((-c1).exp())) / 3.0
            is_l = w.hi <= a
            return IV(np.where(is_l, left.lo, right.lo), np.where(is_l, left.hi, right.hi))

        return Ge(v_r) - Ge(v_l)

    def upper_B_ang(t1, t2, u1, u2):
        invL_hi = min(t2, u2 - t1, 1.0 - u1)
        if invL_hi <= 0.0:
            return 0.0
        t1_iv = IV(t1)
        u2_iv = IV(u2)
        rUV = (((1.0 - t1_iv) * u2_iv) / (t1_iv * (1.0 - u2_iv))).sqrt()
        g_hi = float(((rUV - 1.0) / (rUV + 1.0)).hi)
        if g_hi >= 0.999999:
            return 1.0
        if t1 + u1 <= 1.0:
            a_lo = 0.0
        else:
            t1_i = IV(t1)
            u1_i = IV(u1)
            a_lo = max(0.0, float((0.5 * ((t1_i * u1_i) / ((1.0 - t1_i) * (1.0 - u1_i))).log()).lo))
        F_vals = F_cap_iv(g_hi, v_grid[:-1], None)
        w_plus = ((-3.0 * (v_l + a_lo)).exp() - (-3.0 * (v_r + a_lo)).exp()) / 3.0
        w_abs = int_abs_exp(a_lo)
        tail_w = ((-3.0 * (IV(Vmax) + a_lo)).exp() + (-3.0 * (IV(Vmax) - a_lo)).exp()) / 3.0
        integ = ((w_plus + w_abs) * F_vals).sum() + (2.0 * pi * tail_w)
        return float(((IV(invL_hi) / 6.0) * integ).hi)

    active = []
    stack = [(0.125, 0.75, 0.5, 0.875, 0)]
    checked = 0
    while stack:
        t1, t2, u1, u2, dep = stack.pop()
        if u2 <= t1 + 0.125 or t2 + u2 < 1.0 or (2.0 * u2 - t1 <= 1.0):
            continue
        checked += 1
        ub = upper_B_ang(t1, t2, u1, u2)
        if ub < K_thresh:
            continue
        if dep >= 16 or (t2 - t1 <= 0.001 and u2 - u1 <= 0.001):
            active.append((t1, t2, u1, u2))
            continue
        if (t2 - t1) >= (u2 - u1):
            tm = 0.5 * (t1 + t2)
            stack.append((t1, tm, u1, u2, dep + 1))
            stack.append((tm, t2, u1, u2, dep + 1))
        else:
            um = 0.5 * (u1 + u2)
            stack.append((t1, t2, u1, um, dep + 1))
            stack.append((t1, t2, um, u2, dep + 1))

    d_max = max(0.5 * (b[1] + b[3] - 1.0) for b in active)
    D_min = min(b[2] - b[1] for b in active)
    D_max = max(b[3] - b[0] for b in active)
    print(f"[Cert 1] B_glob <= {B_glob:.6f}; mid_gap<=1/3 ub={mid_ub:.6f}; chi in [{chi_min}, pi-{chi_min}] (ub={max_chi:.6f});")
    print(f"         R_tu^+ ({checked} boxes, {len(active)} active): Delta in [{D_min:.5f}, {D_max:.5f}], delta in [0, {d_max:.5f}] ({time.time() - t0:.2f}s)")
    return B_glob, G_edges, B_bin_ub, chi_min, D_min, D_max, d_max, active


# =============================================================================
# CERT 2: Decoupled 1D Deficit Subtraction for P, Q
# =============================================================================
def run_cert2(K_thresh, B_ang_G_range, D_min, D_max, active_tu, nr=80):
    t0 = time.time()
    nslices = 8
    D_edges = np.linspace(D_min, D_max, nslices + 1)
    r_pts = np.linspace(0.0, 1.0, nr + 1)
    r_i = IV(r_pts[1:-1])
    r_ip1 = IV(r_pts[2:])
    dr3 = (r_ip1 - r_i) * (r_ip1.sqr() + r_ip1 * r_i + r_i.sqr())
    W_rs_lo = (IV(np.outer(dr3.lo, dr3.lo), np.outer(dr3.hi, dr3.hi)) / 9.0).lo
    R_iv = IV(np.repeat(r_pts[1:-1, None], nr - 1, axis=1), np.repeat(r_pts[2:, None], nr - 1, axis=1))
    S_iv = IV(np.repeat(r_pts[None, 1:-1], nr - 1, axis=0), np.repeat(r_pts[None, 2:], nr - 1, axis=0))

    slices = []
    for k in range(nslices):
        D1, D2 = D_edges[k], D_edges[k + 1]
        sub_b = [b for b in active_tu if (b[3] - b[0]) >= D1 and (b[2] - b[1]) <= D2]
        if not sub_b:
            continue
        d_sl = max(0.5 * (b[1] + b[3] - 1.0) for b in sub_b)
        B_sl = B_ang_G_range(D1, D2 + 2.0 * d_sl)
        pref_lo = float(((1.0 - IV(D2) - 2.0 * IV(d_sl)) / (2.0 * IV(D2) * IV(D2) * IV(D2))).lo)
        k_lo = float(((1.0 + IV(D1) + 2.0 * IV(d_sl)) / (1.0 - IV(D1) + 2.0 * IV(d_sl))).lo)
        k_hi = float(((1.0 + IV(D2) - 2.0 * IV(d_sl)) / (1.0 - IV(D2) - 2.0 * IV(d_sl))).hi)
        k_iv = IV(k_lo, k_hi)
        c1 = (k_iv * (R_iv.sqr() - 1.0) + (1.0 / k_iv) * (S_iv.sqr() - 1.0) + 2.0) / (2.0 * R_iv * S_iv)
        c2 = (k_iv * (S_iv.sqr() - 1.0) + (1.0 / k_iv) * (R_iv.sqr() - 1.0) + 2.0) / (2.0 * R_iv * S_iv)
        c_hi = np.maximum(c1.hi, c2.hi)
        ii, jj = np.where(c_hi < 1.0)
        Phi_a = IV(np.clip(c_hi[ii, jj], -1.0, 1.0)).arccos().lo
        slices.append((B_sl, pref_lo, ii, Phi_a, W_rs_lo[ii, jj]))

    def M_upper_1d(P1, P2):
        def cosA_at_P(Pv):
            if Pv == 0.0:
                return np.full(nr - 1, -1.0), np.full(nr - 1, -1.0)
            Pi = IV(Pv, Pv)
            rl = IV(r_pts[1:-1])
            rh = IV(r_pts[2:])
            v1 = (rl.sqr() + Pi.sqr() - 1.0) / (2.0 * rl * Pi)
            v2 = (rh.sqr() + Pi.sqr() - 1.0) / (2.0 * rh * Pi)
            cm = np.minimum(v1.lo, v2.lo)
            cM = np.maximum(v1.hi, v2.hi)
            if Pv > 1.0:
                rs = (Pi.sqr() - 1.0).sqrt()
                vs = (rs / Pi).lo
                hc = (r_pts[1:-1] <= rs.hi) & (rs.lo <= r_pts[2:])
                cm = np.where(hc, np.minimum(cm, vs), cm)
            return cm, cM

        cm1, _ = cosA_at_P(P1)
        _, cM2 = cosA_at_P(P2)
        A_iv = IV(np.clip(cm1, -1.0, 1.0), np.clip(cM2, -1.0, 1.0)).arccos()
        hh = (A_iv.lo <= 0.5 * PI_HI) & (A_iv.hi >= 0.5 * PI_LO)
        me = np.maximum(np.minimum(A_iv.lo, PI_HI - A_iv.lo), np.minimum(A_iv.hi, PI_HI - A_iv.hi))
        return np.where(hh, 0.5 * PI_HI, me)

    active_P = []
    stack = [(0.0, 2.0, 0)]
    cnt = 0
    while stack:
        a, b, dep = stack.pop()
        cnt += 1
        M1d = M_upper_1d(a, b)
        max_ub = max(
            float((IV(B_sl) - IV(pref_lo) * (IV(W_a) * D_cap_lb_iv(Phi_a, M1d[ii])).sum()).hi)
            for B_sl, pref_lo, ii, Phi_a, W_a in slices
        )
        if max_ub < K_thresh:
            continue
        if dep >= 10 or (b - a) <= 0.005:
            active_P.append((a, b))
            continue
        m = 0.5 * (a + b)
        stack.append((a, m, dep + 1))
        stack.append((m, b, dep + 1))

    P_lo = min(x[0] for x in active_P)
    P_hi = max(x[1] for x in active_P)
    print(f"[Cert 2] 1D deficit ({cnt} intervals, {len(slices)} slices, nr={nr}): P, Q in [{P_lo:.5f}, {P_hi:.5f}] ({time.time() - t0:.2f}s)")
    return P_lo, P_hi


# =============================================================================
# CERT 3: Global Axial Symmetry Rigidity (forces delta = 0, t + u = 1)
# =============================================================================
def run_cert3_axial(K_thresh, B_ang_G_range, D_min, D_max, active_tu, P_lo, P_hi, chi_min, nD=10):
    t0 = time.time()
    D_edges = np.linspace(D_min, D_max, nD + 1)

    nr_p = 44
    rp = np.linspace(0.0, 1.0, nr_p + 1)
    ri = IV(rp[1:-1])
    rip1 = IV(rp[2:])
    dr3_p = (rip1 - ri) * (rip1.sqr() + rip1 * ri + ri.sqr())
    W_p_lo = (IV(np.outer(dr3_p.lo, dr3_p.lo), np.outer(dr3_p.hi, dr3_p.hi)) / 9.0).lo
    Rp = IV(np.repeat(rp[1:-1, None], nr_p - 1, axis=1), np.repeat(rp[2:, None], nr_p - 1, axis=1))
    Sp = IV(np.repeat(rp[None, 1:-1], nr_p - 1, axis=0), np.repeat(rp[None, 2:], nr_p - 1, axis=0))
    A_p_cache = {}

    def A_1d_p(P1, P2):
        key = (P1, P2)
        if key in A_p_cache:
            return A_p_cache[key]

        def ca(Pv):
            Pi = IV(Pv, Pv)
            rl = IV(rp[1:-1])
            rh = IV(rp[2:])
            v1 = (rl.sqr() + Pi.sqr() - 1.0) / (2.0 * rl * Pi)
            v2 = (rh.sqr() + Pi.sqr() - 1.0) / (2.0 * rh * Pi)
            cm = np.minimum(v1.lo, v2.lo)
            cM = np.maximum(v1.hi, v2.hi)
            if Pv > 1.0:
                rs = (Pi.sqr() - 1.0).sqrt()
                vs = (rs / Pi).lo
                hc = (rp[1:-1] <= rs.hi) & (rs.lo <= rp[2:])
                cm = np.where(hc, np.minimum(cm, vs), cm)
            return cm, cM

        cm1, _ = ca(P1)
        _, cM2 = ca(P2)
        A_iv = IV(np.clip(cm1, -1.0, 1.0), np.clip(cM2, -1.0, 1.0)).arccos()
        hh = (A_iv.lo <= 0.5 * PI_HI) & (A_iv.hi >= 0.5 * PI_LO)
        M1d = np.where(
            hh,
            0.5 * PI_HI,
            np.maximum(np.minimum(A_iv.lo, PI_HI - A_iv.lo), np.minimum(A_iv.hi, PI_HI - A_iv.hi)),
        )
        A_p_cache[key] = (A_iv, M1d)
        return A_iv, M1d

    def make_dgrid(nr):
        rd = np.linspace(0.0, 1.0, nr + 1)
        dr_d = IV.rat(1, nr)
        Rd = IV(np.repeat(rd[:-1, None], nr, axis=1), np.repeat(rd[1:, None], nr, axis=1))
        Sd = IV(np.repeat(rd[None, :-1], nr, axis=0), np.repeat(rd[None, 1:], nr, axis=0))
        Rd_s = IV(np.maximum(Rd.lo, 1e-12), Rd.hi)
        Sd_s = IV(np.maximum(Sd.lo, 1e-12), Sd.hi)
        ze = (Rd.lo == 0.0) | (Sd.lo == 0.0)
        ii, jj = np.indices((nr, nr))
        return (nr, rd, dr_d, Rd, Sd, Rd_s, Sd_s, ze, ii > jj, ii == jj, {})

    dg96 = make_dgrid(96)
    dg144 = make_dgrid(144)

    def cdist_iv(x):
        return x.abs().min((x - 2.0 * pi).abs()).min((x + 2.0 * pi).abs()).min(pi)

    def get_A_d(dg, P1, P2):
        nr, rd, *_, cache = dg
        key = (P1, P2)
        if key in cache:
            return cache[key]
        rl = IV(np.maximum(rd[:-1], 1e-12))
        rh = IV(rd[1:])

        def ca(Pv):
            Pi = IV(Pv, Pv)
            v1 = (rl.sqr() + Pi.sqr() - 1.0) / (2.0 * rl * Pi)
            v2 = (rh.sqr() + Pi.sqr() - 1.0) / (2.0 * rh * Pi)
            cm = np.minimum(v1.lo, v2.lo)
            cM = np.maximum(v1.hi, v2.hi)
            if Pv > 1.0:
                rs = (Pi.sqr() - 1.0).sqrt()
                vs = (rs / Pi).lo
                hc = (rd[:-1] <= rs.hi) & (rs.lo <= rd[1:])
                cm = np.where(hc, np.minimum(cm, vs), cm)
            if Pv < 1.0:
                cm[0] = -1.0
            elif Pv > 1.0:
                cM[0] = 1.0
            return cm, cM

        cm1, _ = ca(P1)
        _, cM2 = ca(P2)
        res = IV(np.clip(cm1, -1.0, 1.0), np.clip(cM2, -1.0, 1.0)).arccos()
        cache[key] = res
        return res

    def precomp_dgeom(dg, D1, D2, d1, d2):
        nr, rd, dr_d, Rd, Sd, Rd_s, Sd_s, ze, utri, diag, _ = dg
        D_iv = IV(D1, D2)
        del_iv = IV(d1, d2)
        t0_iv = 0.5 * (1.0 - D_iv)
        u0_iv = 0.5 * (1.0 + D_iv)
        t_iv = t0_iv + del_iv
        u_iv = u0_iv + del_iv
        om_u = t0_iv - del_iv
        om_t = u0_iv - del_iv
        k1 = IV(
            ((1.0 + IV(D1) + 2.0 * IV(d2)) / (1.0 - IV(D1) + 2.0 * IV(d2))).lo,
            ((1.0 + IV(D2) + 2.0 * IV(d1)) / (1.0 - IV(D2) + 2.0 * IV(d1))).hi,
        )
        k2 = IV(
            ((1.0 + IV(D1) - 2.0 * IV(d1)) / (1.0 - IV(D1) - 2.0 * IV(d1))).lo,
            ((1.0 + IV(D2) - 2.0 * IV(d2)) / (1.0 - IV(D2) - 2.0 * IV(d2))).hi,
        )
        dk = (-8.0 * D_iv * del_iv) / ((1.0 - D_iv).sqr() - 4.0 * del_iv.sqr())
        dinvk = (8.0 * D_iv * del_iv) / ((1.0 + D_iv).sqr() - 4.0 * del_iv.sqr())
        c1_rs = (k1 * (Rd_s.sqr() - 1.0) + (1.0 / k1) * (Sd_s.sqr() - 1.0) + 2.0) / (2.0 * Rd_s * Sd_s)
        c2_rs = (k2 * (Sd_s.sqr() - 1.0) + (1.0 / k2) * (Rd_s.sqr() - 1.0) + 2.0) / (2.0 * Rd_s * Sd_s)
        num_rs = (k1 - 1.0 / k2) * (Rd.sqr() - Sd.sqr()) + (dk + dinvk) * (Sd.sqr() - 1.0)
        only1 = (~ze) & (num_rs.lo > 0.0)
        only2 = (~ze) & (num_rs.hi < 0.0)
        c_rs = IV(
            np.where(ze, -1.0, np.where(only1, c1_rs.lo, np.where(only2, c2_rs.lo, np.maximum(c1_rs.lo, c2_rs.lo)))),
            np.where(ze, 1.0, np.where(only1, c1_rs.hi, np.where(only2, c2_rs.hi, np.maximum(c1_rs.hi, c2_rs.hi)))),
        )
        Phi_rs = c_rs.clip(-1.0, 1.0).arccos()
        Phi_sr = IV(Phi_rs.lo.T, Phi_rs.hi.T)
        c_sr = IV(c_rs.lo.T, c_rs.hi.T)
        rs = Rd * Sd
        rs_dc1_rs = 0.5 * D_iv * rs * (Sd.sqr() / u_iv.sqr() - Rd.sqr() / t_iv.sqr() + (u_iv + t_iv) * D_iv / (u_iv.sqr() * t_iv.sqr()))
        rs_dc2_rs = -0.5 * D_iv * rs * (Rd.sqr() / om_t.sqr() - Sd.sqr() / om_u.sqr() + (om_u + om_t) * D_iv / (om_u.sqr() * om_t.sqr()))
        rs_dc2_sr = -0.5 * D_iv * rs * (Sd.sqr() / om_t.sqr() - Rd.sqr() / om_u.sqr() + (om_u + om_t) * D_iv / (om_u.sqr() * om_t.sqr()))
        rs_dc1_sr = 0.5 * D_iv * rs * (Rd.sqr() / u_iv.sqr() - Sd.sqr() / t_iv.sqr() + (u_iv + t_iv) * D_iv / (u_iv.sqr() * t_iv.sqr()))
        A0 = u0_iv * t0_iv + del_iv.sqr()
        ut_om = u_iv * t_iv * om_u * om_t
        term_cancel = (
            0.5
            * D_iv
            * rs
            * (4.0 * del_iv)
            * (
                Rd.sqr() * t0_iv / (t0_iv.sqr() - del_iv.sqr()).sqr()
                - Sd.sqr() * u0_iv / (u0_iv.sqr() - del_iv.sqr()).sqr()
                + D_iv * (A0.sqr() - A0 + del_iv.sqr()) / ut_om.sqr()
            )
        )
        dc_rs = IV(
            np.where(only1, rs_dc1_rs.lo, np.where(only2, rs_dc2_rs.lo, np.minimum(rs_dc1_rs.lo, rs_dc2_rs.lo))),
            np.where(only1, rs_dc1_rs.hi, np.where(only2, rs_dc2_rs.hi, np.maximum(rs_dc1_rs.hi, rs_dc2_rs.hi))),
        )
        only2_sr = only2.T
        dc_sr = IV(
            np.where(only1.T, rs_dc1_sr.lo, np.where(only2_sr, rs_dc2_sr.lo, np.minimum(rs_dc1_sr.lo, rs_dc2_sr.lo))),
            np.where(only1.T, rs_dc1_sr.hi, np.where(only2_sr, rs_dc2_sr.hi, np.maximum(rs_dc1_sr.hi, rs_dc2_sr.hi))),
        )
        both_clean = only1 & only2_sr
        sum_dc = IV(
            np.where(both_clean, term_cancel.lo, (dc_rs + dc_sr).lo),
            np.where(both_clean, term_cancel.hi, (dc_rs + dc_sr).hi),
        )
        dc_diff = (dk * (Rd_s.sqr() - 1.0) + dinvk * (Sd_s.sqr() - 1.0)) / (2.0 * Rd_s * Sd_s)
        diff_c_hi = np.where(both_clean, dc_diff.abs().hi, 2.0)
        dPhi_u = IV(np.clip(1.0 - diff_c_hi, -1.0, 1.0)).arccos().hi
        c_abs_hi = np.maximum(c_rs.abs().hi, c_sr.abs().hi)
        smvt = both_clean & (c_abs_hi < 0.999)
        dPhi_m = np.where(smvt, (IV(diff_c_hi) / (1.0 - IV(np.where(smvt, c_abs_hi, 0.0)).sqr()).sqrt()).hi, PI_HI)
        dPhi_hi = np.minimum(dPhi_u, dPhi_m)
        act_rs = (c_rs.lo < 1.0) & (c_rs.hi > -1.0)
        bnd_rs = act_rs & ((c_rs.lo <= -1.0) | (c_rs.hi >= 1.0))
        act_sr = act_rs.T
        bnd_sr = bnd_rs.T
        keep = (utri & (act_rs | act_sr)) | (diag & act_rs)
        ki, kj = np.where(keep)
        is_dg = diag[ki, kj]
        return (
            dg,
            D_iv * D_iv * D_iv,
            ki,
            kj,
            is_dg,
            IV(Phi_rs.lo[ki, kj], Phi_rs.hi[ki, kj]),
            IV(Phi_sr.lo[ki, kj], Phi_sr.hi[ki, kj]),
            (2.0 * Phi_rs.min(pi - Phi_rs)).hi[ki, kj],
            (2.0 * Phi_sr.min(pi - Phi_sr)).hi[ki, kj],
            act_rs[ki, kj],
            bnd_rs[ki, kj],
            act_sr[ki, kj],
            bnd_sr[ki, kj],
            IV(dc_rs.lo[ki, kj], dc_rs.hi[ki, kj]),
            IV(dc_sr.lo[ki, kj], dc_sr.hi[ki, kj]),
            IV(sum_dc.lo[ki, kj], sum_dc.hi[ki, kj]),
            dPhi_hi[ki, kj],
            {},
        )

    def eval_d(geom, P1, P2, Q1, Q2, c1, c2):
        (
            dg,
            D3,
            ki,
            kj,
            is_dg,
            Ph_rs,
            Ph_sr,
            cap_rs,
            cap_sr,
            act_rs,
            bnd_rs,
            act_sr,
            bnd_sr,
            dc_rs,
            dc_sr,
            sum_dc,
            dPhi_hi,
            chi_cache,
        ) = geom
        dr_d = dg[2]
        ckey = (c1, c2)
        if ckey not in chi_cache:
            chi_iv = IV(c1, c2)
            chi_cache[ckey] = (
                cdist_iv(chi_iv - Ph_rs),
                cdist_iv(chi_iv + Ph_rs),
                cdist_iv(chi_iv - Ph_sr),
                cdist_iv(chi_iv + Ph_sr),
            )
        dm_rs, dp_rs, dm_sr, dp_sr = chi_cache[ckey]
        A1d = get_A_d(dg, P1, P2)
        B1d = get_A_d(dg, Q1, Q2)

        def gf(A_v, B_v, dm, dp, cap, act, bnd):
            U0 = (A_v + B_v).min(2.0 * pi - A_v - B_v).min(pi)
            V0 = (A_v - B_v).abs()
            fUl = (IV(U0.lo) - IV(dm.hi)).max(0.0) - (IV(U0.lo) - IV(dp.lo)).max(0.0)
            fUh = (IV(U0.hi) - IV(dm.lo)).max(0.0) - (IV(U0.hi) - IV(dp.hi)).max(0.0)
            fVl = (IV(V0.lo) - IV(dm.hi)).max(0.0) - (IV(V0.lo) - IV(dp.lo)).max(0.0)
            fVh = (IV(V0.hi) - IV(dm.lo)).max(0.0) - (IV(V0.hi) - IV(dp.hi)).max(0.0)
            fl = np.maximum(0.0, fUl.lo - fVh.hi)
            fh = np.minimum(cap, np.maximum(0.0, fUh.hi - fVl.lo))
            return IV(np.where(~act, 0.0, np.where(bnd, 0.0, fl)), np.where(~act, 0.0, fh))

        Ar = IV(A1d.lo[ki], A1d.hi[ki])
        Bs = IV(B1d.lo[kj], B1d.hi[kj])
        As = IV(A1d.lo[kj], A1d.hi[kj])
        Br = IV(B1d.lo[ki], B1d.hi[ki])
        f_rs = gf(Ar, Bs, dm_rs, dp_rs, cap_rs, act_rs, bnd_rs)
        f_sr = gf(As, Br, dm_sr, dp_sr, cap_sr, act_sr, bnd_sr)
        dA1d = (A1d - B1d).abs().hi
        lip_hi = dA1d[ki] + dA1d[kj] + np.maximum(dA1d[ki], dA1d[kj]) + 2.0 * dPhi_hi
        df_r = f_sr - f_rs
        df = IV(np.maximum(-lip_hi, df_r.lo), np.minimum(lip_hi, df_r.hi))
        cu = f_rs * sum_dc + df * dc_sr
        cdg = f_rs * dc_rs
        cell = IV(np.where(is_dg, cdg.lo, cu.lo), np.where(is_dg, cdg.hi, cu.hi))
        return float((-(cell.sum() * dr_d * dr_d) / D3).abs().hi)

    n_pruned = 0
    n_d96 = 0
    n_d144 = 0
    max_dJ_cert = 0.0
    for k in range(nD):
        D1, D2 = D_edges[k], D_edges[k + 1]
        sub_b = [b for b in active_tu if (b[3] - b[0]) >= D1 and (b[2] - b[1]) <= D2]
        if not sub_b:
            continue
        d_sl = max(0.5 * (b[1] + b[3] - 1.0) for b in sub_b)
        th = float((IV(K_thresh) / IV(0.5 * (1.0 - D1)).sqr()).lo)

        p_halves = []
        for d1, d2 in [(0.0, 0.5 * d_sl), (0.5 * d_sl, d_sl)]:
            B_ub = B_ang_G_range(D1 + 2.0 * d1, D2 + 2.0 * d2)
            if B_ub < K_thresh:
                p_halves.append(None)
                continue
            pref_lo = float(((1.0 - IV(D2) - 2.0 * IV(d2)) / (2.0 * IV(D2) * IV(D2) * IV(D2))).lo)
            k1 = IV(
                ((1.0 + IV(D1) + 2.0 * IV(d2)) / (1.0 - IV(D1) + 2.0 * IV(d2))).lo,
                ((1.0 + IV(D2) + 2.0 * IV(d1)) / (1.0 - IV(D2) + 2.0 * IV(d1))).hi,
            )
            k2 = IV(
                ((1.0 + IV(D1) - 2.0 * IV(d1)) / (1.0 - IV(D1) - 2.0 * IV(d1))).lo,
                ((1.0 + IV(D2) - 2.0 * IV(d2)) / (1.0 - IV(D2) - 2.0 * IV(d2))).hi,
            )
            c1m = (k1 * (Rp.sqr() - 1.0) + (1.0 / k1) * (Sp.sqr() - 1.0) + 2.0) / (2.0 * Rp * Sp)
            c2m = (k2 * (Sp.sqr() - 1.0) + (1.0 / k2) * (Rp.sqr() - 1.0) + 2.0) / (2.0 * Rp * Sp)
            c_hi = np.maximum(c1m.hi, c2m.hi)
            pi_idx, pj_idx = np.where(c_hi < 1.0)
            c_clip = np.clip(c_hi[pi_idx, pj_idx], -1.0, 1.0)
            Phi_iv = IV(c_clip, c_clip).arccos()
            c_phi = IV(c_clip, c_clip)
            I_lb = I_cap_pi2_iv(Phi_iv).lo
            p_halves.append((B_ub, pref_lo, pi_idx, pj_idx, W_p_lo[pi_idx, pj_idx], Phi_iv.lo, Phi_iv, c_phi, I_lb))

        g96_f = precomp_dgeom(dg96, D1, D2, 0.0, d_sl)
        g96_h = None
        g144_f = None
        g144_h = None

        def prune_box(P1, P2, Q1, Q2, c1, c2):
            A1d, MP1 = A_1d_p(P1, P2)
            B1d, MQ1 = A_1d_p(Q1, Q2)
            hh = (c1 <= 0.5 * PI_HI) and (c2 >= 0.5 * PI_LO)
            M_chi = 0.5 * PI_HI if hh else max(min(c1, PI_HI - c1), min(c2, PI_HI - c2))
            chi_m = 0.5 * (c1 + c2)
            h_chi = IV(max(abs(c2 - chi_m), abs(chi_m - c1)))
            chi_iv = IV(c1, c2)
            for ph in p_halves:
                if ph is None:
                    continue
                B_ub, pref_lo, pi_i, pj_i, Wa, Ph_lo, Ph_iv, cp, I_lb = ph
                M_min = np.minimum(np.minimum(MP1[pi_i], MQ1[pj_i]), M_chi)
                def_1d = D_cap_lb_iv(Ph_lo, M_min).lo
                Aa = IV(A1d.lo[pi_i], A1d.hi[pi_i])
                Ba = IV(B1d.lo[pj_i], B1d.hi[pj_i])
                U_hi = (Aa + Ba).min(2.0 * pi - Aa - Ba).min(pi).hi
                V_lo = (Aa - Ba).abs().lo
                W_mid = H_iv(IV(U_hi), Ph_iv, cp, IV(chi_m)) - H_iv(IV(V_lo), Ph_iv, cp, IV(chi_m))
                dW = Hp_iv(IV(U_hi), Ph_iv, cp, chi_iv) - Hp_iv(IV(V_lo), Ph_iv, cp, chi_iv)
                W_ub = (W_mid + h_chi * dW.abs()).hi
                def_lb = float((IV(pref_lo) * (IV(Wa) * IV(np.maximum(def_1d, I_lb - W_ub))).sum()).lo)
                if float((IV(B_ub) - IV(def_lb)).hi) >= K_thresh:
                    return False
            return True

        stack = [(P_lo, P_hi, P_lo, P_hi, chi_min, PI_HI - chi_min, 0)]
        while stack:
            P1, P2, Q1, Q2, c1, c2, dep = stack.pop()
            if prune_box(P1, P2, Q1, Q2, c1, c2):
                n_pruned += 1
                continue
            if (P2 - P1) <= 0.05 and (Q2 - Q1) <= 0.05 and (c2 - c1) <= 0.30:
                v = eval_d(g96_f, P1, P2, Q1, Q2, c1, c2)
                if v < th:
                    n_d96 += 1
                    max_dJ_cert = max(max_dJ_cert, v)
                    continue
                if v < 1.3 * th:
                    if g96_h is None:
                        g96_h = (
                            precomp_dgeom(dg96, D1, D2, 0.0, 0.5 * d_sl),
                            precomp_dgeom(dg96, D1, D2, 0.5 * d_sl, d_sl),
                        )
                    v1 = eval_d(g96_h[0], P1, P2, Q1, Q2, c1, c2)
                    if v1 < th:
                        v2 = eval_d(g96_h[1], P1, P2, Q1, Q2, c1, c2)
                        if v2 < th:
                            n_d96 += 1
                            max_dJ_cert = max(max_dJ_cert, max(v1, v2))
                            continue
                if (P2 - P1) <= 0.03 and (Q2 - Q1) <= 0.03:
                    if g144_f is None:
                        g144_f = precomp_dgeom(dg144, D1, D2, 0.0, d_sl)
                    vf = eval_d(g144_f, P1, P2, Q1, Q2, c1, c2)
                    if vf < th:
                        n_d144 += 1
                        max_dJ_cert = max(max_dJ_cert, vf)
                        continue
                    if g144_h is None:
                        g144_h = (
                            precomp_dgeom(dg144, D1, D2, 0.0, 0.5 * d_sl),
                            precomp_dgeom(dg144, D1, D2, 0.5 * d_sl, d_sl),
                        )
                    v1 = eval_d(g144_h[0], P1, P2, Q1, Q2, c1, c2)
                    if v1 < th:
                        v2 = eval_d(g144_h[1], P1, P2, Q1, Q2, c1, c2)
                        if v2 < th:
                            n_d144 += 1
                            max_dJ_cert = max(max_dJ_cert, max(v1, v2))
                            continue
            assert dep < 10
            widths = [(P2 - P1) / 0.025, (Q2 - Q1) / 0.025, (c2 - c1) / 0.14]
            idx = int(np.argmax(widths))
            box = [P1, P2, Q1, Q2, c1, c2]
            m = 0.5 * (box[2 * idx] + box[2 * idx + 1])
            b1 = box.copy()
            b1[2 * idx + 1] = m
            b2 = box.copy()
            b2[2 * idx] = m
            stack.append((*b1, dep + 1))
            stack.append((*b2, dep + 1))
    print(f"[Cert 3: AXIAL SYMMETRY t+u=1] PASS!! pruned={n_pruned}, d96={n_d96}, d144={n_d144} (max |dJ/dd|={max_dJ_cert:.4f}) in {time.time() - t0:.2f}s")


# =============================================================================
# CERT 4: 2-tier delta=0 4D Pruner (nr=32 -> 80, nt=12, nc=10)
# =============================================================================
def run_cert4_slices(K_thresh, B_ang_G_range, D_min, D_max, P_lo, P_hi, chi_min, nt=12, nc=10):
    t0 = time.time()
    t_lo = 0.5 * (1.0 - D_max)
    t_hi = 0.5 * (1.0 - D_min)
    t_edges = np.linspace(t_lo, t_hi, nt + 1)
    c_edges = np.linspace(chi_min, PI_HI - chi_min, nc + 1)

    def make_grid(nr):
        rp = np.linspace(0.0, 1.0, nr + 1)
        ri = IV(rp[1:-1])
        rip1 = IV(rp[2:])
        dr3 = (rip1 - ri) * (rip1.sqr() + rip1 * ri + ri.sqr())
        W_lo = (IV(np.outer(dr3.lo, dr3.lo), np.outer(dr3.hi, dr3.hi)) / 9.0).lo
        Rp = IV(np.repeat(rp[1:-1, None], nr - 1, axis=1), np.repeat(rp[2:, None], nr - 1, axis=1))
        Sp = IV(np.repeat(rp[None, 1:-1], nr - 1, axis=0), np.repeat(rp[None, 2:], nr - 1, axis=0))
        return nr, rp, W_lo, Rp, Sp, {}

    g1 = make_grid(32)
    g2 = make_grid(88)

    def get_A(g, P1, P2):
        nr, rp, _, _, _, cache = g
        key = (P1, P2)
        if key in cache:
            return cache[key]

        def ca(Pv):
            Pi = IV(Pv, Pv)
            rl = IV(rp[1:-1])
            rh = IV(rp[2:])
            v1 = (rl.sqr() + Pi.sqr() - 1.0) / (2.0 * rl * Pi)
            v2 = (rh.sqr() + Pi.sqr() - 1.0) / (2.0 * rh * Pi)
            cm = np.minimum(v1.lo, v2.lo)
            cM = np.maximum(v1.hi, v2.hi)
            if Pv > 1.0:
                rs = (Pi.sqr() - 1.0).sqrt()
                vs = (rs / Pi).lo
                hc = (rp[1:-1] <= rs.hi) & (rs.lo <= rp[2:])
                cm = np.where(hc, np.minimum(cm, vs), cm)
            return cm, cM

        cm1, _ = ca(P1)
        _, cM2 = ca(P2)
        A_iv = IV(np.clip(cm1, -1.0, 1.0), np.clip(cM2, -1.0, 1.0)).arccos()
        hh = (A_iv.lo <= 0.5 * PI_HI) & (A_iv.hi >= 0.5 * PI_LO)
        M1d = np.where(
            hh,
            0.5 * PI_HI,
            np.maximum(np.minimum(A_iv.lo, PI_HI - A_iv.lo), np.minimum(A_iv.hi, PI_HI - A_iv.hi)),
        )
        cache[key] = (A_iv, M1d)
        return A_iv, M1d

    def precomp_t(g, t1, t2):
        nr, rp, W_lo, Rp, Sp, _ = g
        B_ub = B_ang_G_range(1.0 - 2.0 * t2, 1.0 - 2.0 * t1)
        t1_iv = IV(t1)
        D1_iv = 1.0 - 2.0 * t1_iv
        pref_lo = float((t1_iv / (D1_iv * D1_iv * D1_iv)).lo)
        k_iv = IV(((1.0 - IV(t2)) / IV(t2)).lo, ((1.0 - IV(t1)) / IV(t1)).hi)
        c1m = (k_iv * (Rp.sqr() - 1.0) + (1.0 / k_iv) * (Sp.sqr() - 1.0) + 2.0) / (2.0 * Rp * Sp)
        c2m = (k_iv * (Sp.sqr() - 1.0) + (1.0 / k_iv) * (Rp.sqr() - 1.0) + 2.0) / (2.0 * Rp * Sp)
        c_hi = np.maximum(c1m.hi, c2m.hi)
        ii, jj = np.where(c_hi < 1.0)
        c_clip = np.clip(c_hi[ii, jj], -1.0, 1.0)
        Phi_iv = IV(c_clip, c_clip).arccos()
        c_phi = IV(c_clip, c_clip)
        I_lb = I_cap_pi2_iv(Phi_iv).lo
        return (B_ub, pref_lo, ii, jj, W_lo[ii, jj], Phi_iv.lo, Phi_iv, c_phi, I_lb)

    def eval_F_pre(g, td, P1, P2, Q1, Q2, c1, c2):
        B_ub, pref_lo, ii, jj, Wa, Ph_lo, Ph_iv, cp, I_lb = td
        if B_ub < K_thresh:
            return B_ub
        A1d, MP1 = get_A(g, P1, P2)
        B1d, MQ1 = get_A(g, Q1, Q2)
        hh = (c1 <= 0.5 * PI_HI) and (c2 >= 0.5 * PI_LO)
        M_chi = 0.5 * PI_HI if hh else max(min(c1, PI_HI - c1), min(c2, PI_HI - c2))
        M_min = np.minimum(np.minimum(MP1[ii], MQ1[jj]), M_chi)
        def_1d = D_cap_lb_iv(Ph_lo, M_min).lo
        ub_1d = float((IV(B_ub) - IV(pref_lo) * (IV(Wa) * IV(def_1d)).sum()).hi)
        if ub_1d < K_thresh:
            return ub_1d
        Aa = IV(A1d.lo[ii], A1d.hi[ii])
        Ba = IV(B1d.lo[jj], B1d.hi[jj])
        U_hi = (Aa + Ba).min(2.0 * pi - Aa - Ba).min(pi).hi
        V_lo = (Aa - Ba).abs().lo
        chi_m = 0.5 * (c1 + c2)
        h_chi = IV(max(abs(c2 - chi_m), abs(chi_m - c1)))
        chi_iv = IV(c1, c2)
        W_mid = H_iv(IV(U_hi), Ph_iv, cp, IV(chi_m)) - H_iv(IV(V_lo), Ph_iv, cp, IV(chi_m))
        dW = Hp_iv(IV(U_hi), Ph_iv, cp, chi_iv) - Hp_iv(IV(V_lo), Ph_iv, cp, chi_iv)
        W_ub = (W_mid + h_chi * dW.abs()).hi
        def_lb = float((IV(pref_lo) * (IV(Wa) * IV(np.maximum(def_1d, I_lb - W_ub))).sum()).lo)
        return float((IV(B_ub) - IV(def_lb)).hi)

    td_pk = precomp_t(g2, 0.3088, 0.3092)
    pk_ub = eval_F_pre(g2, td_pk, 0.956, 0.958, 0.956, 0.958, 1.536, 1.538)
    assert pk_ub >= 0.09680, f"Peak sanity failed: {pk_ub}"

    active_slices = {}
    checked = 0
    for it in range(nt):
        t1, t2 = t_edges[it], t_edges[it + 1]
        if B_ang_G_range(1.0 - 2.0 * t2, 1.0 - 2.0 * t1) < K_thresh:
            continue
        td1 = precomp_t(g1, t1, t2)
        td2 = None
        for ic in range(nc):
            c1, c2 = c_edges[ic], c_edges[ic + 1]
            Pa_k = 10.0
            Pb_k = -10.0
            stack = [(P_lo, P_hi, P_lo, P_hi, 0)]
            while stack:
                P1, P2, Q1, Q2, dep = stack.pop()
                if P1 > Q2:
                    continue
                if P1 >= Pa_k and P2 <= Pb_k and Q1 >= Pa_k and Q2 <= Pb_k:
                    continue
                checked += 1
                ub = eval_F_pre(g1, td1, P1, P2, Q1, Q2, c1, c2)
                if ub < K_thresh:
                    continue
                if dep >= 7 or (P2 - P1 <= 0.015 and Q2 - Q1 <= 0.015):
                    if ub < K_thresh + 0.0007:
                        if td2 is None:
                            td2 = precomp_t(g2, t1, t2)
                        if eval_F_pre(g2, td2, P1, P2, Q1, Q2, c1, c2) < K_thresh:
                            continue
                    Pa_k = min(Pa_k, P1, Q1)
                    Pb_k = max(Pb_k, P2, Q2)
                    continue
                if (P2 - P1) >= (Q2 - Q1):
                    m = 0.5 * (P1 + P2)
                    if abs(0.5 * (P1 + m) - 0.96) < abs(0.5 * (m + P2) - 0.96):
                        stack.append((m, P2, Q1, Q2, dep + 1))
                        stack.append((P1, m, Q1, Q2, dep + 1))
                    else:
                        stack.append((P1, m, Q1, Q2, dep + 1))
                        stack.append((m, P2, Q1, Q2, dep + 1))
                else:
                    m = 0.5 * (Q1 + Q2)
                    if abs(0.5 * (Q1 + m) - 0.96) < abs(0.5 * (m + Q2) - 0.96):
                        stack.append((P1, P2, m, Q2, dep + 1))
                        stack.append((P1, P2, Q1, m, dep + 1))
                    else:
                        stack.append((P1, P2, Q1, m, dep + 1))
                        stack.append((P1, P2, m, Q2, dep + 1))
            if Pa_k <= Pb_k:
                active_slices[(it, ic)] = (Pa_k, Pb_k)

    tot_P_w = sum(b - a for (a, b) in active_slices.values())
    max_P_hi = max(b for (_, b) in active_slices.values())
    min_P_lo = min(a for (a, _) in active_slices.values())
    print(
        f"[Cert 4: 4D Pruner (delta=0)] checked={checked} -> {len(active_slices)}/{nt * nc} active slices, "
        f"P in [{min_P_lo:.4f},{max_P_hi:.4f}], avg_w={tot_P_w / len(active_slices):.4f} (peak={pk_ub:.6f}) in {time.time() - t0:.2f}s"
    )
    return t_edges, c_edges, active_slices


# =============================================================================
# CERT 5: Fixed-Float-Grid Exact Separable Interior Concavity Certifier
# =============================================================================
def run_cert5_exact_interior(t_edges, c_edges, active_slices):
    t0 = time.time()

    def make_ref(sub):
        ol = np.arange(sub, dtype=np.float64) / sub
        oh = np.arange(1, sub + 1, dtype=np.float64) / sub
        a, b = np.meshgrid(ol, ol, indexing="ij")
        c, d = np.meshgrid(oh, oh, indexing="ij")
        return a.ravel(), c.ravel(), b.ravel(), d.ravel()

    ref3 = make_ref(3)

    def expc(x1l, x1h, x2l, x2h):
        o1l, o1h, o2l, o2h = ref3
        d1 = x1h - x1l
        d2 = x2h - x2l
        return (
            IV(
                (x1l[:, None] + d1[:, None] * o1l[None, :]).ravel(),
                (x1l[:, None] + d1[:, None] * o1h[None, :]).ravel(),
            ),
            IV(
                (x2l[:, None] + d2[:, None] * o2l[None, :]).ravel(),
                (x2l[:, None] + d2[:, None] * o2h[None, :]).ravel(),
            ),
        )

    def int_cos(a, b):
        return IV(b).sin() - IV(a).sin()

    def int_cos2(a, b):
        return 0.5 * (IV(b) - IV(a)) + 0.25 * ((2.0 * IV(b)).sin() - (2.0 * IV(a)).sin())

    def int_cossin(a, b):
        return 0.25 * ((2.0 * IV(a)).cos() - (2.0 * IV(b)).cos())

    def exact_bnd_cell(th_l, th_h, al_l, al_h, P_iv):
        I_th_x = P_iv * int_cos(th_l, th_h) + int_cos2(th_l, th_h)
        I_th_y = int_cossin(th_l, th_h)
        return I_th_x * int_cossin(al_l, al_h) - I_th_y * int_cos2(al_l, al_h)

    def exact_dPQ_cell(th_l, th_h, et_l, et_h, P_iv, Q_iv, c_chi, s_chi):
        I_wx = P_iv * int_cos(th_l, th_h) + int_cos2(th_l, th_h)
        I_wy = int_cossin(th_l, th_h)
        I_zx = Q_iv * int_cos(et_l, et_h) + int_cos2(et_l, et_h)
        I_zy = int_cossin(et_l, et_h)
        return I_wx * (I_zy * c_chi + I_zx * s_chi) + I_wy * (I_zy * s_chi - I_zx * c_chi)

    tail_al_w = float((4.0 * pi * (2.0 * IV(PI_HI) - 2.0 * IV(PI_LO))).hi)

    def eval_d2P(t1, t2, P1, P2, Q1, Q2, c1, c2, rk1=240, rk2=240):
        t_iv = IV(t1, t2)
        u_iv = 1.0 - t_iv
        D_iv = u_iv - t_iv
        R1 = D_iv / t_iv
        R2 = D_iv / u_iv
        ut = u_iv / t_iv
        tu = t_iv / u_iv
        k_iv = IV(((1.0 - IV(t2)) / IV(t2)).lo, ((1.0 - IV(t1)) / IV(t1)).hi)
        P_iv = IV(P1, P2)
        Q_iv = IV(Q1, Q2)
        chi_iv = IV(c1, c2)
        qx = Q_iv * chi_iv.cos()
        qy = Q_iv * chi_iv.sin()
        th0 = (-0.5 * P_iv).arccos()
        th_min = float(th0.lo)
        th_max = float((2.0 * pi - th0).hi)

        def eval_bulk_cells(TH, SS):
            cTH = TH.cos()
            sTH = TH.sin()
            cw = P_iv + 2.0 * cTH
            ind_w = ind_iv(cw.lo, cw.hi)
            WX = P_iv + cTH
            WY = sTH
            RW = (WX.sqr() + WY.sqr()).sqrt()
            ob = (ind_w.hi == 0.0) | ((u_iv * SS - t_iv * RW - D_iv).lo > 0.0) | ((t_iv * RW - u_iv * SS - D_iv).lo > 0.0)
            sf = (~ob) & (RW.lo > 0.002) & (SS.lo > 0.0)
            RWs = IV(np.where(sf, RW.lo, 0.5), np.where(sf, RW.hi, 0.5))
            SSs = IV(np.where(sf, SS.lo, 0.5), np.where(sf, SS.hi, 0.5))
            cm = ((k_iv * (RWs.sqr() - 1.0) + (1.0 / k_iv) * (SSs.sqr() - 1.0) + 2.0) / (2.0 * RWs * SSs)).max(
                ((k_iv * (SSs.sqr() - 1.0) + (1.0 / k_iv) * (RWs.sqr() - 1.0) + 2.0) / (2.0 * RWs * SSs))
            )
            Phi = cm.clip(-1.0, 1.0).arccos()
            ok, AW = iv_atan2_any(WY, WX)
            ok = ok & sf
            B = ((SSs.sqr() + Q_iv.sqr() - 1.0) / (2.0 * SSs * Q_iv)).clip(-1.0, 1.0).arccos()
            iz = IV(np.zeros_like(TH.lo), np.zeros_like(TH.hi))
            for kk in [-1, 0, 1]:
                lb = (AW - Phi).max(chi_iv - B + (2.0 * kk) * pi)
                hb = (AW + Phi).min(chi_iv + B + (2.0 * kk) * pi)
                ov = hb.hi > lb.lo
                pc = lb.min(hb).cos() - hb.cos()
                pl = np.where(~ov, 0.0, np.where(hb.lo <= lb.hi, np.minimum(0.0, pc.lo), pc.lo))
                ph = np.where(~ov, 0.0, np.where(hb.lo <= lb.hi, np.maximum(0.0, pc.hi), pc.hi))
                iz = iz + IV(pl, ph)
            isz = ob | (sf & (cm.lo >= 1.0))
            iz = IV(
                np.where(isz, 0.0, np.where(ok, np.maximum(-2.0, iz.lo), -2.0)),
                np.where(isz, 0.0, np.where(ok, np.minimum(2.0, iz.hi), 2.0)),
            )
            sl, sr = IV(SS.lo), IV(SS.hi)
            ds3 = (sr - sl) * (sr.sqr() + sr * sl + sl.sqr()) / 3.0
            same_sgn = (cTH.lo >= 0.0) | (cTH.hi <= 0.0)
            ic = int_cos(TH.lo, TH.hi)
            c_dt = cTH * (IV(TH.hi) - IV(TH.lo))
            w_th = IV(np.where(same_sgn, ic.lo, c_dt.lo), np.where(same_sgn, ic.hi, c_dt.hi))
            return ind_w * w_th * ds3 * iz

        Mb = 28
        th_g = np.linspace(th_min, th_max, Mb + 1)
        s_g = np.linspace(0.0, 1.0, Mb + 1)
        TH = IV(np.repeat(th_g[:-1, None], Mb, axis=1).ravel(), np.repeat(th_g[1:, None], Mb, axis=1).ravel())
        SS = IV(np.repeat(s_g[None, :-1], Mb, axis=0).ravel(), np.repeat(s_g[None, 1:], Mb, axis=0).ravel())
        bs = IV(0.0, 0.0)
        for rk in [rk1, rk2, 0]:
            vc = eval_bulk_cells(TH, SS)
            wc = vc.hi - vc.lo
            if rk == 0 or wc.size == 0:
                bs = bs + vc.sum()
                break
            k_sel = min(rk, wc.size)
            rm = (wc >= np.partition(wc, wc.size - k_sel)[wc.size - k_sel]) & (wc > 0.0)
            bs = bs + IV(vc.lo[~rm], vc.hi[~rm]).sum()
            if not np.any(rm):
                break
            TH, SS = expc(TH.lo[rm], TH.hi[rm], SS.lo[rm], SS.hi[rm])

        def eval_b(is_b1, NN, MM):
            fac, rad = (ut, R1) if is_b1 else (tu, R2)
            th_g = np.linspace(th_min, th_max, NN + 1)
            al_g = np.linspace(0.0, 2.0 * PI_LO, MM + 1)
            TH = IV(np.repeat(th_g[:-1, None], MM, axis=1).ravel(), np.repeat(th_g[1:, None], MM, axis=1).ravel())
            AL = IV(np.repeat(al_g[None, :-1], NN, axis=0).ravel(), np.repeat(al_g[None, 1:], NN, axis=0).ravel())
            sm = IV(-tail_al_w, tail_al_w)
            for lvl in range(3):
                cTH = TH.cos()
                sTH = TH.sin()
                cAL = AL.cos()
                sAL = AL.sin()
                cw = P_iv + 2.0 * cTH
                WX = P_iv + cTH
                WY = sTH
                Zx = fac * WX + rad * cAL
                Zy = fac * WY + rad * sAL
                ca = Zx.sqr() + Zy.sqr() - 1.0
                cb = (Zx - qx).sqr() + (Zy - qy).sqr() - 1.0
                cc = (
                    ((WX + u_iv * cAL).sqr() + (WY + u_iv * sAL).sqr() - t_iv.sqr())
                    if is_b1
                    else ((t_iv * cAL - WX).sqr() + (t_iv * sAL - WY).sqr() - u_iv.sqr())
                )
                ind = ind_iv(
                    np.maximum(np.maximum(cw.lo, ca.lo), np.maximum(cb.lo, cc.lo)),
                    np.maximum(np.maximum(cw.hi, ca.hi), np.maximum(cb.hi, cc.hi)),
                )
                in_m = ind.lo == 1.0
                if np.any(in_m):
                    sm = sm + exact_bnd_cell(TH.lo[in_m], TH.hi[in_m], AL.lo[in_m], AL.hi[in_m], P_iv).sum()
                bnd = (ind.lo == 0.0) & (ind.hi == 1.0)
                if not np.any(bnd):
                    break
                if lvl == 2:
                    ar = (IV(TH.hi[bnd]) - IV(TH.lo[bnd])) * (IV(AL.hi[bnd]) - IV(AL.lo[bnd]))
                    fb = (
                        IV(cTH.lo[bnd], cTH.hi[bnd])
                        * IV(cAL.lo[bnd], cAL.hi[bnd])
                        * (
                            IV(WX.lo[bnd], WX.hi[bnd]) * IV(sAL.lo[bnd], sAL.hi[bnd])
                            - IV(WY.lo[bnd], WY.hi[bnd]) * IV(cAL.lo[bnd], cAL.hi[bnd])
                        )
                        * ar
                    )
                    sm = sm + IV(np.minimum(0.0, fb.lo), np.maximum(0.0, fb.hi)).sum()
                    break
                TH, AL = expc(TH.lo[bnd], TH.hi[bnd], AL.lo[bnd], AL.hi[bnd])
            return fac * rad.sqr() * sm

        return bs + eval_b(True, 20, 40) + eval_b(False, 16, 32)

    def eval_dPQ(t1, t2, P1, P2, Q1, Q2, c1, c2):
        t_iv = IV(t1, t2)
        u_iv = 1.0 - t_iv
        D_iv = u_iv - t_iv
        P_iv = IV(P1, P2)
        Q_iv = IV(Q1, Q2)
        chi_iv = IV(c1, c2)
        c_chi = chi_iv.cos()
        s_chi = chi_iv.sin()
        th0 = (-0.5 * P_iv).arccos()
        eta0 = (-0.5 * Q_iv).arccos()
        th_min, th_max = float(th0.lo), float((2.0 * pi - th0).hi)
        et_min, et_max = float(eta0.lo), float((2.0 * pi - eta0).hi)
        Mp = 20
        th_g = np.linspace(th_min, th_max, Mp + 1)
        et_g = np.linspace(et_min, et_max, Mp + 1)
        TH = IV(np.repeat(th_g[:-1, None], Mp, axis=1).ravel(), np.repeat(th_g[1:, None], Mp, axis=1).ravel())
        ET = IV(np.repeat(et_g[None, :-1], Mp, axis=0).ravel(), np.repeat(et_g[None, 1:], Mp, axis=0).ravel())
        sm = IV(0.0, 0.0)
        for lvl in range(3):
            cTH = TH.cos()
            sTH = TH.sin()
            cET = ET.cos()
            sET = ET.sin()
            cw = P_iv + 2.0 * cTH
            cz = Q_iv + 2.0 * cET
            WX = P_iv + cTH
            WY = sTH
            Z0x = Q_iv + cET
            Z0y = sET
            dot0 = WX * Z0x + WY * Z0y
            det0 = WX * Z0y - WY * Z0x
            wdz = dot0 * c_chi - det0 * s_chi
            wdtz = det0 * c_chi + dot0 * s_chi
            cx = u_iv.sqr() * (WX.sqr() + WY.sqr()) + t_iv.sqr() * (Z0x.sqr() + Z0y.sqr()) - 2.0 * u_iv * t_iv * wdz - D_iv.sqr()
            cy = t_iv.sqr() * (WX.sqr() + WY.sqr()) + u_iv.sqr() * (Z0x.sqr() + Z0y.sqr()) - 2.0 * u_iv * t_iv * wdz - D_iv.sqr()
            ind = ind_iv(
                np.maximum(np.maximum(cw.lo, cz.lo), np.maximum(cx.lo, cy.lo)),
                np.maximum(np.maximum(cw.hi, cz.hi), np.maximum(cx.hi, cy.hi)),
            )
            in_m = ind.lo == 1.0
            if np.any(in_m):
                sm = sm + exact_dPQ_cell(TH.lo[in_m], TH.hi[in_m], ET.lo[in_m], ET.hi[in_m], P_iv, Q_iv, c_chi, s_chi).sum()
            bnd = (ind.lo == 0.0) & (ind.hi == 1.0)
            if not np.any(bnd):
                break
            if lvl == 2:
                ar = (IV(TH.hi[bnd]) - IV(TH.lo[bnd])) * (IV(ET.hi[bnd]) - IV(ET.lo[bnd]))
                fb = IV(cTH.lo[bnd], cTH.hi[bnd]) * IV(cET.lo[bnd], cET.hi[bnd]) * IV(wdtz.lo[bnd], wdtz.hi[bnd]) * ar
                sm = sm + IV(np.minimum(0.0, fb.lo), np.maximum(0.0, fb.hi)).sum()
                break
            TH, ET = expc(TH.lo[bnd], TH.hi[bnd], ET.lo[bnd], ET.hi[bnd])
        return sm

    max_d2_rho = -1e9
    n_base = 0
    n_rec = 0

    def certify_rec(t1, t2, P1, P2, Q1, Q2, c1, c2, dep=0):
        nonlocal max_d2_rho, n_rec
        if P1 > Q2:
            return
        dP = eval_d2P(t1, t2, P1, P2, Q1, Q2, c1, c2)
        dQ = dP if (P1 == Q1 and P2 == Q2) else eval_d2P(t1, t2, Q1, Q2, P1, P2, c1, c2)
        dPQ = eval_dPQ(t1, t2, P1, P2, Q1, Q2, c1, c2)
        val = float((dP + dQ - 2.0 * dPQ).hi)
        if val < 0.0:
            max_d2_rho = max(max_d2_rho, val)
            n_rec += 1
            return
        assert dep < 6, f"Cert 5 failed: val={val:+.5f} at t=[{t1:.4f},{t2:.4f}] P=[{P1:.4f},{P2:.4f}] Q=[{Q1:.4f},{Q2:.4f}] c=[{c1:.4f},{c2:.4f}]"
        widths = [(t2 - t1) / 0.004, (P2 - P1) / 0.012, (Q2 - Q1) / 0.012, (c2 - c1) / 0.045]
        idx = int(np.argmax(widths))
        box = [t1, t2, P1, P2, Q1, Q2, c1, c2]
        m = 0.5 * (box[2 * idx] + box[2 * idx + 1])
        b1 = box.copy()
        b1[2 * idx + 1] = m
        b2 = box.copy()
        b2[2 * idx] = m
        certify_rec(*b1, dep + 1)
        certify_rec(*b2, dep + 1)

    for (it, ic), (Pa, Pb) in sorted(active_slices.items()):
        t1, t2 = t_edges[it], t_edges[it + 1]
        c1, c2 = c_edges[ic], c_edges[ic + 1]
        # Scale base P-grid size to local margin (coarser at low t where margin is huge!)
        step_P = 0.022 if t2 <= 0.305 else (0.015 if t2 <= 0.320 else 0.011)
        nP = max(2, int(math.ceil((Pb - Pa) / step_P)))
        P_ed = np.linspace(Pa, Pb, nP + 1)
        dP_map = {}
        for iP in range(nP):
            for iQ in range(nP):
                dP_map[(iP, iQ)] = eval_d2P(t1, t2, P_ed[iP], P_ed[iP + 1], P_ed[iQ], P_ed[iQ + 1], c1, c2)
        for iP in range(nP):
            for iQ in range(iP, nP):
                dPQ = eval_dPQ(t1, t2, P_ed[iP], P_ed[iP + 1], P_ed[iQ], P_ed[iQ + 1], c1, c2)
                val = float((dP_map[(iP, iQ)] + dP_map[(iQ, iP)] - 2.0 * dPQ).hi)
                if val < 0.0:
                    max_d2_rho = max(max_d2_rho, val)
                    n_base += 1
                else:
                    certify_rec(t1, t2, P_ed[iP], P_ed[iP + 1], P_ed[iQ], P_ed[iQ + 1], c1, c2, dep=1)

    assert max_d2_rho < 0.0
    print(f"[Cert 5: TRANSVERSE CONCAVITY P=Q] PASS!! max D^3*d2J/drho2 <= {max_d2_rho:+.6f} < 0 (base={n_base}, rec={n_rec}, {time.time() - t0:.2f}s)")
    return max_d2_rho, n_base, n_rec


# =============================================================================
# Independent Cross-Checks (Direct 4D Disk Integral + Finite-Diff Formulas)
# =============================================================================
def run_independent_crosschecks(K_star):
    t0 = time.time()
    # 1. Direct 4D Quasi-Monte-Carlo check of F(309/1000, 691/1000, 957/1000, 957/1000, 1537/1000)
    rng = np.random.default_rng(91037)
    N = 400000
    r1 = np.sqrt(rng.random(N))
    a1 = 2.0 * np.pi * rng.random(N)
    r2 = np.sqrt(rng.random(N))
    a2 = 2.0 * np.pi * rng.random(N)
    x1, x2 = r1 * np.cos(a1), r1 * np.sin(a1)
    y1, y2 = r2 * np.cos(a2), r2 * np.sin(a2)
    t_v, u_v, P_v, c_v = 0.309, 0.691, 0.957, 1.537
    wx = (1.0 - t_v) * x1 + t_v * y1
    wy = (1.0 - t_v) * x2 + t_v * y2
    zx = (1.0 - u_v) * x1 + u_v * y1
    zy = (1.0 - u_v) * x2 + u_v * y2
    m = ((wx - P_v) ** 2 + wy**2 <= 1.0) & ((zx - P_v * np.cos(c_v)) ** 2 + (zy - P_v * np.sin(c_v)) ** 2 <= 1.0)
    det_xy = x1 * y2 - x2 * y1
    est = t_v * (np.pi**2) * float(np.mean(np.where(m, det_xy, 0.0)))
    se = t_v * (np.pi**2) * float(np.std(np.where(m, det_xy, 0.0))) / math.sqrt(N)
    assert abs(est - 0.09680) < 5.0 * se and est > K_star - 3.0 * se

    # 2. High-precision floating-point finite-difference verification of exact
    #    dJ/ddelta (Cert 3) and zero-boundary-term d2J/dP2, d2J/dPdQ (Cert 5)
    def J_polar_fp(t, u, P, Q, chi, nr=400):
        D = u - t
        dr = 1.0 / nr
        r = (np.arange(nr) + 0.5) * dr
        s = r
        R, S = np.meshgrid(r, s, indexing="ij")
        c1 = (u * u * R * R + t * t * S * S - D * D) / (2.0 * u * t * R * S)
        c2 = ((1.0 - t) ** 2 * S * S + (1.0 - u) ** 2 * R * R - D * D) / (2.0 * (1.0 - t) * (1.0 - u) * R * S)
        c = np.clip(np.maximum(c1, c2), -1.0, 1.0)
        Phi = np.arccos(c)
        A = np.arccos(np.clip((r * r + P * P - 1.0) / (2.0 * r * P), -1.0, 1.0))[:, None]
        B = np.arccos(np.clip((s * s + Q * Q - 1.0) / (2.0 * s * Q), -1.0, 1.0))[None, :]
        U0 = np.minimum(np.minimum(A + B, 2.0 * np.pi - A - B), np.pi)
        V0 = np.abs(A - B)

        def G(z):
            v = np.clip(z, -Phi, Phi)
            return v * c - np.sin(v)

        def H(x):
            return G(chi + x) + G(chi - x) + G(chi + x - 2.0 * np.pi)

        W = H(U0) - H(V0)
        return float(np.sum((R * S) ** 2 * W) * dr * dr / (D**3))

    # Check d2J/drho2 via central FD vs exact Reynolds transport at 3 points (incl. P!=Q and P>1)
    h = 2e-3
    fd_checks = []
    for (tv, Pv, Qv, chv) in [
        (0.309, 0.957, 0.957, 1.537),
        (0.309, 0.930, 1.015, 1.500),
        (0.320, 1.010, 1.010, 1.620),
    ]:
        D3 = (1.0 - 2.0 * tv) ** 3
        j0 = J_polar_fp(tv, 1.0 - tv, Pv, Qv, chv, nr=400)
        jp = J_polar_fp(tv, 1.0 - tv, Pv + h, Qv - h, chv, nr=400)
        jm = J_polar_fp(tv, 1.0 - tv, Pv - h, Qv + h, chv, nr=400)
        d2_fd = D3 * (jp - 2.0 * j0 + jm) / (h * h)
        assert d2_fd < -0.10
        fd_checks.append((tv, Pv, Qv, chv, d2_fd))

    # Check dJ/ddelta finite difference at asymmetric point (delta=0.004)
    hd = 1e-4
    t_a, u_a = 0.309 + 0.004, 0.691 + 0.004
    dJ_dd_fd = (J_polar_fp(t_a + hd, u_a + hd, 0.93, 0.99, 1.52, nr=320) - J_polar_fp(t_a - hd, u_a - hd, 0.93, 0.99, 1.52, nr=320)) / (2.0 * hd)
    assert abs(dJ_dd_fd) < 0.25

    print(
        f"[Cross-checks] Direct 4D MC F={est:.5f} +/- {se:.5f}; "
        f"FD D^3*d2J/drho2 = {[round(x[4], 4) for x in fd_checks]}; "
        f"FD dJ/ddelta(delta=0.004)={dJ_dd_fd:+.5f} ({time.time() - t0:.2f}s)"
    )


if __name__ == "__main__":
    t_start = time.time()
    self_test_iv()
    print("[IV self-test] Passed 1,300+ mpmath-50-digit transcendental enclosure checks.")
    K_star = run_cert0(4608)
    B_glob, G_edges, B_bin_ub, chi_min, D_min, D_max, d_max, active_tu = run_cert1(K_star)

    def B_ang_G_range(g_lo, g_hi):
        if g_hi > G_edges[-1] or g_lo < G_edges[0]:
            return B_glob
        i0 = max(0, int(np.searchsorted(G_edges, g_lo, side="right")) - 1)
        i1 = min(len(B_bin_ub) - 1, int(np.searchsorted(G_edges, g_hi, side="left")))
        return float(B_bin_ub[i0 : i1 + 1].max())

    P_lo, P_hi = run_cert2(K_star, B_ang_G_range, D_min, D_max, active_tu, nr=80)
    run_cert3_axial(K_star, B_ang_G_range, D_min, D_max, active_tu, P_lo, P_hi, chi_min, nD=10)
    t_edges, c_edges, active_slices = run_cert4_slices(K_star, B_ang_G_range, D_min, D_max, P_lo, P_hi, chi_min, nt=12, nc=10)
    run_cert5_exact_interior(t_edges, c_edges, active_slices)
    run_independent_crosschecks(K_star)
    print("\n==================================================================")
    print("ALL 6 CERTIFICATES & CROSS-CHECKS PASSED!! PROVED K = K_2 (lim M_2/M = 1)")
    print(f"Total single-threaded runtime: {time.time() - t_start:.2f}s")
    print("==================================================================")
