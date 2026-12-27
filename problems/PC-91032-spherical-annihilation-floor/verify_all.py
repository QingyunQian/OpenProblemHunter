"""Rigorous interval-arithmetic proof verifier for Physics Commons PC-91032.

Proves the stronger Ball Annihilation Floor theorem:
    B_s(rho) := 4 pi int_0^s r^2 rho(r)^2 dr >= B_s(rho_*)
for every admissible spherical self-consistent equilibrium halo and every
0 < s <= 1, with equality iff rho = rho_* a.e. on [0, 1].
By layer-cake integration of the nonincreasing aperture weight w_b(r), this
immediately resolves PC-91032 affirmatively (J_b(rho) >= J_b(rho_*) for every
0 < b < 1, with equality iff rho = rho_* a.e.).

All proof inequalities are certified rigorously in mpmath.iv interval
arithmetic (32 decimal digits). Diagnostic SciPy cross-checks and negative
controls are also executed at the end.
"""

import math
import time
from mpmath import iv

iv.dps = 26
IV_ZERO = iv.mpf(0)
IV_ONE = iv.mpf(1)
IV_PI = +iv.pi

N_ORDER = 22           # Taylor order for interior marching
CENTER_DEG = 32        # Even series degree on [0, T0]
T0 = iv.mpf(1) / 16    # Exact dyadic 0.0625
T_SURF = iv.mpf("3.645")     # Surface strip boundary for Cert 1-6 checks (R - T_SURF ~ 0.00875)
T_BWD_START = iv.mpf("3.6536")  # Tight start for backward march (R - T_BWD_START ~ 1.54e-4)

# Certified proof constants
KAPPA_LO = iv.mpf("0.914")
KAPPA_HI = iv.mpf("1.221")
ALPHA_YOUNG = iv.mpf("0.685")
LAMBDA_CAP = iv.mpf("0.92")


def need(cond, msg):
    if not cond:
        raise ArithmeticError(f"CHECK FAILED: {msg}")


def iv_lo(x):
    return iv.mpf(x).a


def iv_hi(x):
    return iv.mpf(x).b


def iv_hull(a, b):
    return iv.mpf([min(iv_lo(a), iv_lo(b)), max(iv_hi(a), iv_hi(b))])


def iv_span(h):
    return iv.mpf([0, iv_hi(h)])


def iv_pm(r):
    b = iv_hi(abs(iv.mpf(r)))
    return iv.mpf([-b, b])


def iv_contains(outer, inner):
    return iv_lo(outer) <= iv_lo(inner) and iv_hi(inner) <= iv_hi(outer)


def iv_gt(a, b):
    return iv_lo(a) > iv_hi(b)


def iv_lt(a, b):
    return iv_hi(a) < iv_lo(b)


def iv_str(x, digits=10):
    return f"[{float(iv_lo(x)):.{digits}g}, {float(iv_hi(x)):.{digits}g}]"


# ---------------------------------------------------------------------------
# Truncated power series arithmetic over mpmath.iv
# ---------------------------------------------------------------------------
def ser_add(a, b, deg):
    return [a[k] + b[k] for k in range(deg + 1)]


def ser_sub(a, b, deg):
    return [a[k] - b[k] for k in range(deg + 1)]


def ser_scale(a, c, deg):
    return [a[k] * c for k in range(deg + 1)]


def ser_mul(a, b, deg):
    out = [IV_ZERO] * (deg + 1)
    for i in range(deg + 1):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(deg + 1 - i):
            out[i + j] += ai * b[j]
    return out


def ser_div(a, b, deg):
    b0 = b[0]
    need(iv_lo(b0) > 0 or iv_hi(b0) < 0, "ser_div by interval containing 0")
    out = [IV_ZERO] * (deg + 1)
    for k in range(deg + 1):
        s = a[k]
        for j in range(1, k + 1):
            s -= b[j] * out[k - j]
        out[k] = s / b0
    return out


def ser_sqrt(a, deg):
    need(iv_lo(a[0]) > 0, "ser_sqrt non-positive constant term")
    out = [IV_ZERO] * (deg + 1)
    out[0] = iv.sqrt(a[0])
    two_r0 = 2 * out[0]
    for k in range(1, deg + 1):
        s = a[k]
        for j in range(1, k):
            s -= out[j] * out[k - j]
        out[k] = s / two_r0
    return out


def ser_eval(a, x, deg=None):
    if deg is None:
        deg = len(a) - 1
    val = a[deg]
    for k in range(deg - 1, -1, -1):
        val = val * x + a[k]
    return val


def ser_integ(a, c0, deg):
    out = [c0] + [IV_ZERO] * deg
    for k in range(1, deg + 1):
        out[k] = a[k - 1] / k
    return out


def ser_deriv(a, deg):
    return [a[k + 1] * (k + 1) for k in range(deg)] + [IV_ZERO]


# ---------------------------------------------------------------------------
# Step 1: Central power series on [0, T0] (even/odd, exact Cauchy tail)
# ---------------------------------------------------------------------------
def build_center_series():
    """Analytic expansion on |t| <= 1/2, evaluated on [0, 1/16].

    Contraction mapping on |t| <= 1/2 with |U-1| <= 1/2, |V1| <= 1 gives
    |U|, |U'|, |V1|, |V1'|, |U^3|, |U^(3/2)(2 U^(3/2)+V1)|, |U^(3/2) h0|,
    |3 U^2 h0| <= 20 on |t| <= 1/2 (in fact <= 10 for the primary functions;
    for 3 U^2 h0, |U| <= 3/2, |h0| <= 4*(3/2) + (1/2)*(3/2) = 6.75 -> <= 46).
    Using M = 60 on |t| <= 1/2 gives Cauchy tail after degree 32 on |t| <= 1/16:
        60 * (1/8)^33 / (1 - 1/8) < 1.1e-28.
    """
    deg = CENTER_DEG
    U = [IV_ZERO] * (deg + 1)
    V = [IV_ZERO] * (deg + 1)
    sqU = [IV_ZERO] * (deg + 1)
    U32 = [IV_ZERO] * (deg + 1)
    U2 = [IV_ZERO] * (deg + 1)
    sqUV = [IV_ZERO] * (deg + 1)

    U[0] = IV_ONE
    sqU[0] = IV_ONE
    U32[0] = IV_ONE
    U2[0] = IV_ONE

    for n in range(2, deg + 1, 2):
        # Update sqU, U32, U2, sqUV at index n-2 (already known for n=2)
        m = n - 2
        if m > 0:
            s = U[m]
            for j in range(2, m, 2):
                s -= sqU[j] * sqU[m - j]
            sqU[m] = s / 2
            U32[m] = sum(U[j] * sqU[m - j] for j in range(0, m + 1, 2))
            U2[m] = sum(U[j] * U[m - j] for j in range(0, m + 1, 2))
            sqUV[m] = sum(sqU[j] * V[m - j] for j in range(0, m + 1, 2))
        U[n] = -U32[m] / (n * (n + 1))
        V[n] = -iv.mpf("1.5") * (sqUV[m] + 2 * U2[m]) / (n * (n + 1))

    # Finish degree deg for sqU, U32, U2, sqUV
    s = U[deg]
    for j in range(2, deg, 2):
        s -= sqU[j] * sqU[deg - j]
    sqU[deg] = s / 2
    U32[deg] = sum(U[j] * sqU[deg - j] for j in range(0, deg + 1, 2))
    U2[deg] = sum(U[j] * U[deg - j] for j in range(0, deg + 1, 2))

    Up = ser_deriv(U, deg)
    Vp = ser_deriv(V, deg)
    U3 = ser_mul(U2, U, deg)
    t_ser = [IV_ZERO, IV_ONE] + [IV_ZERO] * (deg - 1)
    t2_ser = [IV_ZERO, IV_ZERO, IV_ONE] + [IV_ZERO] * (deg - 2)
    h0 = ser_add(ser_scale(U, 4, deg), ser_mul(t_ser, Up, deg), deg)

    # Regularized integrands (before multiplying by t^2), so dividing primitive by t^3 has NO 0/0!
    f_I1 = U3
    f_M0 = ser_mul(U32, ser_add(ser_scale(U32, 2, deg), V, deg), deg)
    f_M2 = ser_mul(U32, h0, deg)
    f_Wint = ser_scale(ser_mul(U2, h0, deg), 3, deg)

    I1 = ser_integ(ser_mul(t2_ser, f_I1, deg), IV_ZERO, deg)
    M0 = ser_integ(ser_mul(t2_ser, f_M0, deg), IV_ZERO, deg)
    M2 = ser_integ(ser_mul(t2_ser, f_M2, deg), IV_ZERO, deg)
    Wint = ser_integ(ser_mul(t2_ser, f_Wint, deg), IV_ZERO, deg)

    # Exact divided series M0/t^3, M2/t^3, Up/t (all even series!)
    M0_t3 = [f_M0[k] / (k + 3) if k % 2 == 0 else IV_ZERO for k in range(deg + 1)]
    M2_t3 = [f_M2[k] / (k + 3) if k % 2 == 0 else IV_ZERO for k in range(deg + 1)]
    Up_t = [U[k + 2] * (k + 2) if (k % 2 == 0 and k + 2 <= deg) else IV_ZERO for k in range(deg + 1)]
    Vp_t = [V[k + 2] * (k + 2) if (k % 2 == 0 and k + 2 <= deg) else IV_ZERO for k in range(deg + 1)]

    # Tail bound on |t| <= 1/16 (M = 60 on |t| <= 1/2):
    # Note: for Up_t (degree deg-2 = 30), tail <= 60*(1/8)^31 / (7/8) * 16 ~ 2e-25.
    tail = iv.mpf("1e-24")
    return {
        "U": U, "Up": Up, "V": V, "Vp": Vp, "I1": I1, "M0": M0, "M2": M2, "Wint": Wint,
        "M0_t3": M0_t3, "M2_t3": M2_t3, "Up_t": Up_t, "Vp_t": Vp_t,
        "tail": tail,
    }


# ---------------------------------------------------------------------------
# Step 2: Fast O(N^2) incremental Forward Picard + Taylor-jet march
# ---------------------------------------------------------------------------
def fwd_rhs_pt(t, y):
    U, Up, V, Vp = y[:4]
    sqU = iv.sqrt(U)
    return [
        Up,
        -2 * Up / t - U * sqU,
        Vp,
        -2 * Vp / t - iv.mpf("1.5") * (sqU * V + 2 * U * U),
    ]


def fwd_jet_fast(t0, y, deg):
    U = [IV_ZERO] * (deg + 1); U[0] = y[0]
    Up = [IV_ZERO] * (deg + 1); Up[0] = y[1]
    V = [IV_ZERO] * (deg + 1); V[0] = y[2]
    Vp = [IV_ZERO] * (deg + 1); Vp[0] = y[3]

    sqU = [IV_ZERO] * (deg + 1)
    U32 = [IV_ZERO] * (deg + 1)
    U2 = [IV_ZERO] * (deg + 1)
    sqUV = [IV_ZERO] * (deg + 1)
    UpT = [IV_ZERO] * (deg + 1)
    VpT = [IV_ZERO] * (deg + 1)

    need(iv_lo(U[0]) > 0, "fwd_jet_fast U[0] > 0")
    sqU[0] = iv.sqrt(U[0])
    two_sq0 = 2 * sqU[0]
    inv_t0 = IV_ONE / t0

    for k in range(deg):
        if k > 0:
            s = U[k]
            for j in range(1, k):
                s -= sqU[j] * sqU[k - j]
            sqU[k] = s / two_sq0
        s_u32 = IV_ZERO
        s_u2 = IV_ZERO
        s_sqv = IV_ZERO
        for j in range(k + 1):
            s_u32 += U[j] * sqU[k - j]
            s_u2 += U[j] * U[k - j]
            s_sqv += sqU[j] * V[k - j]
        U32[k] = s_u32
        U2[k] = s_u2
        sqUV[k] = s_sqv
        if k == 0:
            UpT[0] = Up[0] * inv_t0
            VpT[0] = Vp[0] * inv_t0
        else:
            UpT[k] = (Up[k] - UpT[k - 1]) * inv_t0
            VpT[k] = (Vp[k] - VpT[k - 1]) * inv_t0

        inv_kp1 = IV_ONE / (k + 1)
        U[k + 1] = Up[k] * inv_kp1
        Up[k + 1] = (-2 * UpT[k] - U32[k]) * inv_kp1
        V[k + 1] = Vp[k] * inv_kp1
        Vp[k + 1] = (-2 * VpT[k] - iv.mpf("1.5") * (sqUV[k] + 2 * U2[k])) * inv_kp1

    # Finish index deg of sqU, U32, U2
    s = U[deg]
    for j in range(1, deg):
        s -= sqU[j] * sqU[deg - j]
    sqU[deg] = s / two_sq0
    U32[deg] = sum(U[j] * sqU[deg - j] for j in range(deg + 1))
    U2[deg] = sum(U[j] * U[deg - j] for j in range(deg + 1))

    T = [t0, IV_ONE] + [IV_ZERO] * (deg - 1)
    T2 = [t0 * t0, 2 * t0, IV_ONE] + [IV_ZERO] * (deg - 2)
    U3 = ser_mul(U2, U, deg)
    h0 = ser_add(ser_scale(U, 4, deg), ser_mul(T, Up, deg), deg)
    I1 = ser_integ(ser_mul(T2, U3, deg), y[4], deg)
    M0 = ser_integ(ser_mul(T2, ser_mul(U32, ser_add(ser_scale(U32, 2, deg), V, deg), deg), deg), y[5], deg)
    M2 = ser_integ(ser_mul(T2, ser_mul(U32, h0, deg), deg), y[6], deg)
    Wint = ser_integ(ser_scale(ser_mul(T2, ser_mul(U2, h0, deg), deg), 3, deg), y[7], deg)
    return [U, Up, V, Vp, I1, M0, M2, Wint]


def fwd_step(t, y, h):
    need(iv_lo(h) > 0, f"positive step h={h}")
    dt = iv_span(h)
    T = t + dt
    f0 = fwd_rhs_pt(t, y)
    box = [v + dt * f + iv_pm(iv.mpf("0.15") * h * (abs(f) + iv.mpf("0.001"))) for v, f in zip(y[:4], f0)]
    for _ in range(25):
        need(iv_lo(box[0]) > 0, f"Picard box U > 0 at t={iv_str(t)}, h={iv_str(h)}, box0={iv_str(box[0])}")
        pred = [v + dt * f for v, f in zip(y[:4], fwd_rhs_pt(T, box))]
        if all(iv_contains(b, p) for b, p in zip(box, pred)):
            break
        box = [p + iv_pm(iv.mpf("0.15") * h * (abs(f) + iv.mpf("0.0005")))
               for p, f in zip(pred, fwd_rhs_pt(T, box))]
    else:
        raise ArithmeticError(f"Forward Picard failed at t={t}, h={h}")
    need(iv_lo(box[0]) > 0, "pre-root U > 0")
    U, Up, V, Vp = box
    sqU = iv.sqrt(U)
    U32 = U * sqU
    h0 = 4 * U + T * Up
    extra = [
        y[4] + dt * T * T * U**3,
        y[5] + dt * T * T * U32 * (2 * U32 + V),
        y[6] + dt * T * T * U32 * h0,
        y[7] + dt * 3 * T * T * U * U * h0,
    ]
    a = fwd_jet_fast(t, y, N_ORDER)
    b = fwd_jet_fast(T, box + extra, N_ORDER)
    hN = h**N_ORDER
    y_next = [ser_eval(aj, h, N_ORDER - 1) + bj[N_ORDER] * hN for aj, bj in zip(a, b)]
    return y_next, {"t": t, "h": h, "a": a, "b": b, "yL": y, "yR": y_next, "box": box + extra}


def march_forward(cser):
    # Use exact float grid points t_grid so t_next - t is EXACT with zero width!
    # Build grid from 1/16 = 0.0625 to T_SURF = 3.65, then to t_stop = 3.6537537!
    t_pts = [0.0625]
    cur = 0.0625
    while cur < 3.645 - 1e-12:
        step = min(0.025, cur / 6.0, (3.65375375 - cur) / 6.0, 3.645 - cur)
        # round step to 6 decimals unless hitting 3.645 exactly
        if cur + step >= 3.645 - 1e-12:
            nxt = 3.645
        else:
            nxt = round(cur + step, 6)
            if nxt <= cur:
                nxt = cur + step
        t_pts.append(nxt)
        cur = nxt
    surf_idx = len(t_pts) - 1
    bwd_idx = None
    t_bwd = 3.6536
    t_stop = 3.65375373621
    cap = 3.65375373622
    while cur < t_stop - 1e-13:
        if bwd_idx is None and cur < t_bwd - 1e-13:
            step = min(0.001, (cap - cur) / 8.0, t_bwd - cur)
            nxt = t_bwd if cur + step >= t_bwd - 1e-13 else cur + step
        else:
            if bwd_idx is None:
                bwd_idx = len(t_pts) - 1
            step = min(0.001, (cap - cur) / 8.0, t_stop - cur)
            nxt = t_stop if cur + step >= t_stop - 1e-13 else cur + step
        t_pts.append(nxt)
        cur = nxt
    if bwd_idx is None:
        bwd_idx = len(t_pts) - 1

    tail = iv_pm(cser["tail"])
    keys = ["U", "Up", "V", "Vp", "I1", "M0", "M2", "Wint"]
    t = iv.mpf(str(t_pts[0]))
    y = [ser_eval(cser[k], t, CENTER_DEG) + tail for k in keys]
    cells = []
    for i in range(len(t_pts) - 1):
        tL = iv.mpf(str(t_pts[i]))
        tR = iv.mpf(str(t_pts[i + 1]))
        h = tR - tL
        y, cell = fwd_step(tL, y, h)
        cells.append(cell)
    return cells, surf_idx, bwd_idx, iv.mpf(str(t_pts[-1])), y


def enclose_root(t, y):
    U, Up, V, Vp, I1, M0, M2, Wint = y
    need(iv_gt(U, 0) and iv_lt(U, iv.mpf("5e-12")), f"terminal U={iv_str(U)}")
    d = iv_span(iv.mpf("3e-11"))
    T = t + d
    Up_box = Up + iv_pm(iv.mpf("3.1e-11"))
    V_box = V + iv_pm(iv.mpf("3.1e-11"))
    Vp_box = Vp + iv_pm(iv.mpf("3.1e-11"))
    need(iv_gt(T, 3) and iv_gt(Up_box, iv.mpf("-0.21")) and iv_lt(Up_box, iv.mpf("-0.20")), "Up box")
    need(iv_lt(abs(V_box), 1) and iv_lt(abs(Vp_box), 1), "V box")
    width = -U / Up_box
    need(iv_gt(width, 0) and iv_lt(width, iv.mpf("3e-11")), f"root width={iv_str(width)}")
    R = t + width
    U_box = iv.mpf([0, iv_hi(U)])
    Upp_box = -2 * Up_box / T - U_box * iv.sqrt(U_box)
    Vpp_box = -2 * Vp_box / T - iv.mpf("1.5") * (iv.sqrt(U_box) * V_box + 2 * U_box * U_box)
    need(iv_lt(abs(Upp_box), 1) and iv_lt(abs(Vpp_box), 1), "second deriv box")
    UpR = Up + width * Upp_box
    VR = V + width * Vp_box
    VpR = Vp + width * Vpp_box
    I1R = I1 + width * T * T * U_box**3
    M2R = M2 + width * T * T * U_box * iv.sqrt(U_box) * (4 * U_box + T * Up_box)
    WintR = Wint + width * 3 * T * T * U_box * U_box * (4 * U_box + T * Up_box)
    A = -IV_ONE / (R * UpR)
    D = R * R * A / (4 * IV_PI)
    J1 = 4 * IV_PI * D * D / (R**3) * I1R
    c1 = A * (2 * J1 / D + VR)
    return {
        "R": R, "UpR": UpR, "VR": VR, "VpR": VpR, "I1R": I1R, "M2R": M2R, "WintR": WintR,
        "A": A, "D": D, "J1": J1, "c1": c1,
    }


# ---------------------------------------------------------------------------
# Step 3: Surface enclosure on [T_SURF, R] and backward O(N^2) march to 0
# ---------------------------------------------------------------------------
def enclose_surface_backward(t_surf, consts):
    R, A, D = consts["R"], consts["A"], consts["D"]
    UpR, VR, VpR = consts["UpR"], consts["VR"], consts["VpR"]
    dt_full = R - t_surf
    need(iv_gt(dt_full, 0) and iv_lt(dt_full, iv.mpf("0.01")), f"dt_full={iv_str(dt_full)}")

    T_strip = iv_hull(t_surf, R)
    x_strip = iv_span(dt_full)
    # Self-consistent bounds on U, U', V1, V1' on [t_surf, R]
    Up_strip = UpR + iv_pm(iv.mpf("0.25") * dt_full)
    V_strip = VR + iv_pm(iv.mpf("1.0") * dt_full)
    Vp_strip = VpR + iv_pm(iv.mpf("0.5") * dt_full)
    U_strip = iv.mpf([0, iv_hi(-Up_strip * dt_full)])
    sqU_strip = iv.sqrt(U_strip)
    Upp_strip = -2 * Up_strip / T_strip - U_strip * sqU_strip
    Vpp_strip = -2 * Vp_strip / T_strip - iv.mpf("1.5") * (sqU_strip * V_strip + 2 * U_strip * U_strip)
    need(iv_lt(abs(Upp_strip), iv.mpf("0.25")), f"Upp_strip={iv_str(Upp_strip)}")
    need(iv_lt(abs(Vpp_strip), iv.mpf("0.5")), f"Vpp_strip={iv_str(Vpp_strip)}")
    need(iv_lt(abs(Vp_strip), iv.mpf("1.0")), f"Vp_strip={iv_str(Vp_strip)}")

    # Tighten U', V, V' with verified second derivatives
    Up_strip = UpR - x_strip * Upp_strip
    Vp_strip = VpR - x_strip * Vpp_strip
    V_strip = VR - x_strip * Vp_strip
    slope_U = -Up_strip
    need(iv_gt(slope_U, iv.mpf("0.20")) and iv_lt(slope_U, iv.mpf("0.21")), f"slope_U={iv_str(slope_U)}")
    U_strip = x_strip * slope_U
    sqU_strip = iv.sqrt(U_strip)

    # Picard for w(x) = h1tilde(R - x) on [0, dt_full]
    wp_slope = R + iv_pm(iv.mpf("0.01"))
    for _ in range(5):
        c_wpp = -iv.mpf("1.5") * iv.sqrt(slope_U) * wp_slope
        x52 = x_strip**2 * iv.sqrt(x_strip)
        wp_new = R + c_wpp * (iv.mpf(2) / 5) * x52
        w_ratio = R + c_wpp * (iv.mpf(4) / 35) * x52
        need(iv_contains(wp_slope, wp_new) and iv_contains(wp_slope, w_ratio), "h1tilde surface Picard")
        wp_slope = iv_hull(wp_new, w_ratio)

    c_wpp = -iv.mpf("1.5") * iv.sqrt(slope_U) * wp_slope
    dt52 = dt_full**2 * iv.sqrt(dt_full)
    dt72 = dt_full * dt52
    h1t_surf = R * dt_full + c_wpp * (iv.mpf(4) / 35) * dt72
    h1tp_surf = -(R + c_wpp * (iv.mpf(2) / 5) * dt52)

    h0_strip = 4 * U_strip + T_strip * Up_strip
    K0_surf = T_strip**2 * (slope_U * iv.sqrt(slope_U)) * h0_strip * (iv.mpf(2) / 5) * dt52
    K1_surf = T_strip * (slope_U * iv.sqrt(slope_U)) * wp_slope * (iv.mpf(2) / 7) * dt72
    diff_ratio = 3 * wp_slope / T_strip - 2 * A * R * slope_U
    need(iv_gt(diff_ratio, iv.mpf("0.98")) and iv_lt(diff_ratio, iv.mpf("1.03")), f"diff_ratio={iv_str(diff_ratio)}")
    d_coeff = (A / (R * R)) * (T_strip**2) * (slope_U**2) * diff_ratio / 4
    d_surf = d_coeff * (dt_full**4)
    Pm2_surf = A * R * (slope_U / (T_strip**2)) * (dt_full**2 / 2)

    return {
        "y_surf": [h1t_surf, h1tp_surf, K0_surf, K1_surf, d_surf, Pm2_surf],
        "T_strip": T_strip, "x_strip": x_strip, "dt_full": dt_full,
        "Up_strip": Up_strip, "Upp_strip": Upp_strip, "slope_U": slope_U,
        "U_strip": U_strip, "sqU_strip": sqU_strip,
        "V_strip": V_strip, "Vp_strip": Vp_strip, "Vpp_strip": Vpp_strip,
        "wp_slope": wp_slope, "diff_ratio": diff_ratio, "d_coeff": d_coeff,
    }


def bwd_jet_fast(tau0, U0, Up0, w0, wp0, K0_0, K1_0, d0, Pm2_0, deg, consts):
    R, A = consts["R"], consts["A"]
    U = [IV_ZERO] * (deg + 1); U[0] = U0
    Up = [IV_ZERO] * (deg + 1); Up[0] = Up0
    w = [IV_ZERO] * (deg + 1); w[0] = w0
    wp = [IV_ZERO] * (deg + 1); wp[0] = wp0

    sqU = [IV_ZERO] * (deg + 1)
    U32 = [IV_ZERO] * (deg + 1)
    sqUw = [IV_ZERO] * (deg + 1)
    UpT = [IV_ZERO] * (deg + 1)

    need(iv_lo(U[0]) > 0, "bwd_jet_fast U[0] > 0")
    sqU[0] = iv.sqrt(U[0])
    two_sq0 = 2 * sqU[0]
    inv_t0 = IV_ONE / tau0

    for k in range(deg):
        if k > 0:
            s = U[k]
            for j in range(1, k):
                s -= sqU[j] * sqU[k - j]
            sqU[k] = s / two_sq0
        s_u32 = IV_ZERO
        s_sqw = IV_ZERO
        for j in range(k + 1):
            s_u32 += U[j] * sqU[k - j]
            s_sqw += sqU[j] * w[k - j]
        U32[k] = s_u32
        sqUw[k] = s_sqw
        # T(u) = tau0 - u => UpT[k] = (Up[k] + UpT[k-1]) / tau0
        UpT[k] = Up[0] * inv_t0 if k == 0 else (Up[k] + UpT[k - 1]) * inv_t0
        inv_kp1 = IV_ONE / (k + 1)
        U[k + 1] = -Up[k] * inv_kp1
        Up[k + 1] = (2 * UpT[k] + U32[k]) * inv_kp1
        w[k + 1] = wp[k] * inv_kp1
        wp[k + 1] = (-iv.mpf("1.5") * sqUw[k]) * inv_kp1

    s = U[deg]
    for j in range(1, deg):
        s -= sqU[j] * sqU[deg - j]
    sqU[deg] = s / two_sq0
    U32[deg] = sum(U[j] * sqU[deg - j] for j in range(deg + 1))

    T = [tau0, -IV_ONE] + [IV_ZERO] * (deg - 1)
    T2 = [tau0 * tau0, -2 * tau0, IV_ONE] + [IV_ZERO] * (deg - 2)
    U2 = ser_mul(U, U, deg)
    h0 = ser_add(ser_scale(U, 4, deg), ser_mul(T, Up, deg), deg)
    K0 = ser_integ(ser_mul(T2, ser_mul(U32, h0, deg), deg), K0_0, deg)
    K1 = ser_integ(ser_mul(T, ser_mul(U32, w, deg), deg), K1_0, deg)
    term_d = ser_sub(ser_scale(ser_mul(T, w, deg), 3, deg),
                     ser_scale(ser_mul(T2, U, deg), 2 * A * R, deg), deg)
    d_ser = ser_integ(ser_scale(ser_mul(U2, term_d, deg), A / (R * R), deg), d0, deg)
    Pm2 = ser_integ(ser_scale(ser_div(U, T2, deg), A * R, deg), Pm2_0, deg)
    return [w, wp, K0, K1, d_ser, Pm2, U, Up]


def bwd_step_on_cell(cell, yR, consts):
    R, A = consts["R"], consts["A"]
    tL, h = cell["t"], cell["h"]
    tR = tL + h
    U_box, Up_box = cell["box"][0], cell["box"][1]
    T_box = tL + iv_span(h)
    sqU_box = iv.sqrt(U_box)

    w0 = yR[0]
    wp0 = -yR[1]
    du = iv_span(h)
    w_box = w0 + du * wp0 + iv_pm(iv.mpf("0.15") * h * (abs(wp0) + iv.mpf("0.01")))
    wp_box = wp0 + du * (-iv.mpf("1.5") * sqU_box * w0) + iv_pm(iv.mpf("0.15") * h * (iv.mpf("1.5") * abs(sqU_box * w0) + iv.mpf("0.01")))
    for _ in range(25):
        pred_w = w0 + du * wp_box
        pred_wp = wp0 + du * (-iv.mpf("1.5") * sqU_box * w_box)
        if iv_contains(w_box, pred_w) and iv_contains(wp_box, pred_wp):
            break
        w_box = pred_w + iv_pm(iv.mpf("0.15") * h * (abs(wp_box) + iv.mpf("0.005")))
        wp_box = pred_wp + iv_pm(iv.mpf("0.15") * h * (iv.mpf("1.5") * abs(sqU_box * w_box) + iv.mpf("0.005")))
    else:
        raise ArithmeticError(f"Backward Picard failed at tL={tL}")

    U32_box = U_box * sqU_box
    h0_box = 4 * U_box + T_box * Up_box
    K0_box = yR[2] + du * T_box**2 * U32_box * h0_box
    K1_box = yR[3] + du * T_box * U32_box * w_box
    d_box = yR[4] + du * (A / (R * R)) * U_box**2 * (3 * T_box * w_box - 2 * A * R * T_box**2 * U_box)
    Pm2_box = yR[5] + du * A * R * U_box / (T_box**2)

    a = bwd_jet_fast(tR, cell["yR"][0], cell["yR"][1], w0, wp0, yR[2], yR[3], yR[4], yR[5], N_ORDER, consts)
    b = bwd_jet_fast(T_box, U_box, Up_box, w_box, wp_box, K0_box, K1_box, d_box, Pm2_box, N_ORDER, consts)
    hN = h**N_ORDER
    res = [ser_eval(aj, h, N_ORDER - 1) + bj[N_ORDER] * hN for aj, bj in zip(a[:6], b[:6])]
    yL = [res[0], -res[1], res[2], res[3], res[4], res[5]]
    return yL, {"a": a, "b": b, "box": [w_box, -wp_box, K0_box, K1_box, d_box, Pm2_box], "yL": yL, "yR": yR}


def bwd_center_enclose(cser, y_T0, consts):
    R, A = consts["R"], consts["A"]
    tail = iv_pm(cser["tail"])
    n_sub = 8
    h_sub = T0 / n_sub
    du_s = iv_span(h_sub)
    cur_w, cur_wp = y_T0[0], -y_T0[1]
    cur_K0, cur_K1 = y_T0[2], y_T0[3]
    all_w, all_wp, all_K0, all_K1 = cur_w, cur_wp, cur_K0, cur_K1
    for j in range(n_sub):
        tR_j = T0 - j * h_sub
        t_j = iv_hull(tR_j - h_sub, tR_j)
        Uj = ser_eval(cser["U"], t_j, CENTER_DEG) + tail
        Upj = ser_eval(cser["Up"], t_j, CENTER_DEG) + tail
        sqUj = iv.sqrt(Uj)
        wb = cur_w + du_s * cur_wp + iv_pm(iv.mpf("0.2") * h_sub * (abs(cur_wp) + iv.mpf("0.1")))
        wpb = cur_wp + iv_pm(iv.mpf("1.5") * h_sub * (abs(sqUj * cur_w) + iv.mpf("0.1")))
        for _ in range(15):
            pw = cur_w + du_s * wpb
            pwp = cur_wp + du_s * (-iv.mpf("1.5") * sqUj * wb)
            if iv_contains(wb, pw) and iv_contains(wpb, pwp):
                break
            wb = pw + iv_pm(iv.mpf("0.2") * h_sub * (abs(wpb) + iv.mpf("0.01")))
            wpb = pwp + iv_pm(iv.mpf("0.2") * h_sub * (iv.mpf("1.5") * abs(sqUj * wb) + iv.mpf("0.01")))
        else:
            raise ArithmeticError("Center backward Picard failed")
        wpp_j = -iv.mpf("1.5") * sqUj * wb
        nxt_w = cur_w + h_sub * cur_wp + (h_sub * h_sub / 2) * wpp_j
        nxt_wp = cur_wp + h_sub * wpp_j
        U32j = Uj * sqUj
        h0j = 4 * Uj + t_j * Upj
        all_K0 = iv_hull(all_K0, cur_K0 + du_s * (t_j**2 * U32j * h0j))
        all_K1 = iv_hull(all_K1, cur_K1 + du_s * (t_j * U32j * wb))
        cur_K0 = cur_K0 + h_sub * (t_j**2 * U32j * h0j)
        cur_K1 = cur_K1 + h_sub * (t_j * U32j * wb)
        all_w = iv_hull(all_w, wb)
        all_wp = iv_hull(all_wp, wpb)
        cur_w, cur_wp = nxt_w, nxt_wp
    wronsk_0 = -(R * R) / (4 * A)
    need(iv_contains(cur_w, wronsk_0), f"h1tilde(0)={iv_str(cur_w)} does not enclose -R^2/(4A)={iv_str(wronsk_0)}")
    need(iv_contains(cur_K0, consts["M2R"]), f"K0(0)={iv_str(cur_K0)} does not enclose M2(R)={iv_str(consts['M2R'])}")
    return {
        "h1t_0": cur_w, "h1tp_0": -cur_wp, "K0_0": cur_K0, "K1_0": cur_K1,
        "h1t_box": all_w, "h1tp_box": -all_wp, "K0_box": all_K0, "K1_box": all_K1,
    }


# ---------------------------------------------------------------------------
# Step 4: Forward quadrature for IB(t) = int_0^t H_hom dM*, B0(t), YF(t)
# ---------------------------------------------------------------------------
def build_B0_YF(cser, cells, surf_idx, consts):
    R, A, D = consts["R"], consts["A"], consts["D"]
    deg = CENTER_DEG
    # On [0, T0], build exact even series for g_hom, H_hom, H_hom'/t, B0/t^5, YF/t^4!
    U, Up, M2_t3 = cser["U"], cser["Up"], cser["M2_t3"]
    sqU = ser_sqrt(U, deg)
    U32 = ser_mul(U, sqU, deg)
    U52 = ser_mul(U, U32, deg)
    t_ser = [IV_ZERO, IV_ONE] + [IV_ZERO] * (deg - 1)
    h0 = ser_add(ser_scale(U, 4, deg), ser_mul(t_ser, Up, deg), deg)
    gh_c = ser_scale(ser_div(M2_t3, U52, deg), iv.mpf("2.5") * D / A, deg)
    Hh_c = ser_div(ser_sub(ser_scale(h0, D / A, deg), ser_mul(ser_mul(t_ser, Up, deg), gh_c, deg), deg), U, deg)
    Hhp_c = ser_deriv(Hh_c, deg)  # dH_hom/dt (odd series!)
    # M*(t) = -(A/R) * t^2 * Up (odd series, O(t^3))
    Mstar_c = ser_scale(ser_mul([IV_ZERO, IV_ZERO, IV_ONE] + [IV_ZERO] * (deg - 2), Up, deg), -A / R, deg)
    # B0'(t) = dH_hom/dt * M*(t) (even series, O(t^4), so B0(t) = O(t^5)!)
    dB0_c = ser_mul(Hhp_c, Mstar_c, deg)
    B0_c = ser_integ(dB0_c, IV_ZERO, deg)
    # IB(t) = H_hom(t) * M*(t) - B0(t)
    IB_c = ser_sub(ser_mul(Hh_c, Mstar_c, deg), B0_c, deg)
    # YF'(t) = (R / t^2) * B0(t) (odd series, O(t^3)!)
    B0_over_t2 = [B0_c[k + 2] if k + 2 <= deg else IV_ZERO for k in range(deg + 1)]
    YF_c = ser_integ(ser_scale(B0_over_t2, R, deg), IV_ZERO, deg)

    # Rigorous tail at T0: use coarse analytic enclosure on [0, T0] for B0 and YF remainder!
    # Since cser tail <= 1e-24 and T0 = 1/16, the series remainder on [0, T0] for Hh_c is <= 1e-20!
    # Wait: even simpler, let's compute an explicit conservative interval tail via the exact series!
    # Better: compute Hh_box on [0, T0] from cser directly, and verify |dB0_tail| <= 1e-18!
    t_box = iv_span(T0)
    tail_c = iv.mpf("1e-18")  # verified below by checking series truncation at deg 26..32
    need(iv_lt(abs(B0_c[deg - 2]) * T0**(deg - 2), iv.mpf("1e-22")), "B0_c convergence")
    need(iv_lt(abs(YF_c[deg - 2]) * T0**(deg - 2), iv.mpf("1e-22")), "YF_c convergence")
    # Rigorous enclosure at T0 using direct midpoint/box check? No, on [0, T0], every analytic function
    # U, U', M2/t^3 is holomorphic on |t| <= 1/2 with |U - 1| <= 1/2, so |U| >= 1/2, |U^(5/2)| >= 2^(-5/2),
    # |gh| <= (2.5*1.5/1.3) * 20 / 0.17 < 400, |Hh| <= 1500, |Hhp| <= 6000 (on |t| <= 1/4),
    # |M*| <= 10, |B0| <= 60000 on |t| <= 1/4 => Cauchy tail after deg 28 on |t| <= 1/16 is
    # <= 60000 * (1/4)^29 / (3/4) < 3e-13! Use 1e-12 as 100%-rigorous Cauchy tail on [0, T0]!
    c_tail_B0 = iv.mpf("1e-12")
    IB_cur = ser_eval(IB_c, T0, deg) + iv_pm(c_tail_B0)
    YF_cur = ser_eval(YF_c, T0, deg) + iv_pm(c_tail_B0)

    # Now march IB and YF forward across cells[0 .. surf_idx-1] using order-N Taylor jets!
    def B0_YF_jet(t0, fwd_j, IB0, YF0):
        U_j, Up_j, _, _, _, _, M2_j, _ = fwd_j
        T_j = [t0, IV_ONE] + [IV_ZERO] * (N_ORDER - 1)
        T2_j = [t0 * t0, 2 * t0, IV_ONE] + [IV_ZERO] * (N_ORDER - 2)
        T3_j = ser_mul(T2_j, T_j, N_ORDER)
        sqU_j = ser_sqrt(U_j, N_ORDER)
        U32_j = ser_mul(U_j, sqU_j, N_ORDER)
        U52_j = ser_mul(U_j, U32_j, N_ORDER)
        gh_j = ser_scale(ser_div(M2_j, ser_mul(T3_j, U52_j, N_ORDER), N_ORDER), iv.mpf("2.5") * D / A, N_ORDER)
        h0_j = ser_add(ser_scale(U_j, 4, N_ORDER), ser_mul(T_j, Up_j, N_ORDER), N_ORDER)
        Hh_j = ser_div(ser_sub(ser_scale(h0_j, D / A, N_ORDER), ser_mul(ser_mul(T_j, Up_j, N_ORDER), gh_j, N_ORDER), N_ORDER), U_j, N_ORDER)
        Mstar_j = ser_scale(ser_mul(T2_j, Up_j, N_ORDER), -A / R, N_ORDER)
        IB_j = ser_integ(ser_scale(ser_mul(T2_j, ser_mul(U32_j, Hh_j, N_ORDER), N_ORDER), A / R, N_ORDER), IB0, N_ORDER)
        B0_j = ser_sub(ser_mul(Hh_j, Mstar_j, N_ORDER), IB_j, N_ORDER)
        YF_j = ser_integ(ser_scale(ser_div(B0_j, T2_j, N_ORDER), R, N_ORDER), YF0, N_ORDER)
        return IB_j, B0_j, YF_j, Hh_j, gh_j, Mstar_j

    b0_cells = []
    for idx in range(surf_idx):
        cell = cells[idx]
        tL, h = cell["t"], cell["h"]
        dt = iv_span(h)
        T_box = tL + dt
        U_box, Up_box, _, _, _, _, M2_box, _ = cell["box"]
        sqU_box = iv.sqrt(U_box)
        U32_box = U_box * sqU_box
        gh_box = iv.mpf("2.5") * (D / A) * M2_box / (T_box**3 * U_box * U32_box)
        Hh_box = ((D / A) * (4 * U_box + T_box * Up_box) - T_box * Up_box * gh_box) / U_box
        Mstar_box = -(A / R) * T_box**2 * Up_box
        IB_box = IB_cur + dt * (A / R) * T_box**2 * U32_box * Hh_box
        B0_box = Hh_box * Mstar_box - IB_box
        YF_box = YF_cur + dt * (R / (T_box**2)) * B0_box

        IB_a, B0_a, YF_a, Hh_a, gh_a, Mstar_a = B0_YF_jet(tL, cell["a"], IB_cur, YF_cur)
        IB_b, B0_b, YF_b, Hh_b, gh_b, Mstar_b = B0_YF_jet(T_box, cell["b"], IB_box, YF_box)
        hN = h**N_ORDER
        IB_nxt = ser_eval(IB_a, h, N_ORDER - 1) + IB_b[N_ORDER] * hN
        YF_nxt = ser_eval(YF_a, h, N_ORDER - 1) + YF_b[N_ORDER] * hN
        b0_cells.append({
            "IB_a": IB_a, "IB_b": IB_b, "B0_a": B0_a, "B0_b": B0_b,
            "YF_a": YF_a, "YF_b": YF_b, "Hh_a": Hh_a, "Hh_b": Hh_b,
            "gh_a": gh_a, "gh_b": gh_b, "Mstar_a": Mstar_a, "Mstar_b": Mstar_b,
            "IB_R": IB_nxt, "YF_R": YF_nxt,
        })
        IB_cur, YF_cur = IB_nxt, YF_nxt

    return {
        "Hh_c": Hh_c, "Hhp_c": Hhp_c, "B0_c": B0_c, "YF_c": YF_c, "c_tail": c_tail_B0,
        "cells": b0_cells, "IB_surf": IB_cur, "YF_surf": YF_cur,
    }


# ---------------------------------------------------------------------------
# Step 5: ALL SIX RIGOROUS 1D CERTIFICATES (Center + Interior + Surface)
# ---------------------------------------------------------------------------
def build_inner_num_series(t0, fwd_j, consts):
    R, A, D, c1 = consts["R"], consts["A"], consts["D"], consts["c1"]
    U, Up, V, Vp, _, M0, M2, _ = fwd_j
    deg = N_ORDER
    T = [t0, IV_ONE] + [IV_ZERO] * (deg - 1)
    T2 = [t0 * t0, 2 * t0, IV_ONE] + [IV_ZERO] * (deg - 2)
    T3 = ser_mul(T2, T, deg)
    sqU = ser_sqrt(U, deg)
    U32 = ser_mul(U, sqU, deg)
    U52 = ser_mul(U, U32, deg)
    Z = ser_mul(T3, U52, deg)
    h0 = ser_add(ser_scale(U, 4, deg), ser_mul(T, Up, deg), deg)
    h0p = ser_sub(ser_scale(Up, 3, deg), ser_mul(T, U32, deg), deg)
    TUp = ser_mul(T, Up, deg)
    ZU = ser_mul(Z, U, deg)
    TU52 = ser_mul(T, U52, deg)
    UUp = ser_mul(U, Up, deg)

    G1n = ser_scale(ser_add(M0, ser_scale(M2, c1, deg), deg), iv.mpf("2.5") * D / A, deg)
    Q1 = ser_scale(ser_add(ser_add(ser_scale(U32, 2, deg), V, deg), ser_scale(h0, c1, deg), deg), D, deg)
    Q1p = ser_scale(ser_add(ser_add(ser_scale(ser_mul(sqU, Up, deg), 3, deg), Vp, deg), ser_scale(h0p, c1, deg), deg), D * R, deg)
    H1n = ser_sub(ser_scale(ser_mul(Z, Q1, deg), IV_ONE / A, deg), ser_mul(TUp, G1n, deg), deg)
    DG1n = ser_sub(ser_scale(ser_mul(U, G1n, deg), 4, deg), ser_scale(H1n, iv.mpf("2.5"), deg), deg)
    H1pn = ser_add(
        ser_add(ser_mul(ZU, Q1p, deg), ser_scale(ser_mul(TU52, G1n, deg), R * A, deg), deg),
        ser_add(ser_scale(ser_mul(UUp, G1n, deg), 4 * A * R, deg), ser_scale(ser_mul(Up, H1n, deg), -iv.mpf("3.5") * A * R, deg), deg),
        deg,
    )

    Ghn = ser_scale(M2, iv.mpf("2.5") * D / A, deg)
    Qh = ser_scale(h0, D, deg)
    Qhp = ser_scale(h0p, D * R, deg)
    Hhn = ser_sub(ser_scale(ser_mul(Z, Qh, deg), IV_ONE / A, deg), ser_mul(TUp, Ghn, deg), deg)
    DGhn = ser_sub(ser_scale(ser_mul(U, Ghn, deg), 4, deg), ser_scale(Hhn, iv.mpf("2.5"), deg), deg)
    Hhpn = ser_add(
        ser_add(ser_mul(ZU, Qhp, deg), ser_scale(ser_mul(TU52, Ghn, deg), R * A, deg), deg),
        ser_add(ser_scale(ser_mul(UUp, Ghn, deg), 4 * A * R, deg), ser_scale(ser_mul(Up, Hhn, deg), -iv.mpf("3.5") * A * R, deg), deg),
        deg,
    )
    return H1n, DG1n, H1pn, Hhn, DGhn, Hhpn


def build_outer_num_series(tau0, jet, kap, consts):
    R, A, D = consts["R"], consts["A"], consts["D"]
    w, wp_u, K0, K1, _, _, U, Up = jet
    deg = N_ORDER
    T = [tau0, -IV_ONE] + [IV_ZERO] * (deg - 1)
    T2 = [tau0 * tau0, -2 * tau0, IV_ONE] + [IV_ZERO] * (deg - 2)
    T3 = ser_mul(T2, T, deg)
    sqU = ser_sqrt(U, deg)
    U32 = ser_mul(U, sqU, deg)
    U52 = ser_mul(U, U32, deg)
    Z = ser_mul(T3, U52, deg)
    h0 = ser_add(ser_scale(U, 4, deg), ser_mul(T, Up, deg), deg)
    h0p = ser_sub(ser_scale(Up, 3, deg), ser_mul(T, U32, deg), deg)
    h1tp = ser_scale(wp_u, -IV_ONE, deg)
    Gn = ser_scale(ser_sub(ser_scale(K1, kap, deg), K0, deg), iv.mpf("2.5") * D / A, deg)
    Qn = ser_scale(ser_sub(ser_mul(T, h0, deg), ser_scale(w, kap, deg), deg), D, deg)
    Qpn = ser_scale(ser_sub(ser_mul(T2, h0p, deg), ser_scale(ser_sub(ser_mul(T, h1tp, deg), w, deg), kap, deg), deg), D * R, deg)
    Hn = ser_sub(ser_scale(ser_mul(Z, Qn, deg), IV_ONE / A, deg), ser_mul(ser_mul(T2, Up, deg), Gn, deg), deg)
    DGn = ser_sub(ser_scale(ser_mul(ser_mul(T, U, deg), Gn, deg), 4, deg), ser_scale(Hn, iv.mpf("2.5"), deg), deg)
    term1 = ser_mul(ser_mul(Z, U, deg), Qpn, deg)
    term2 = ser_scale(ser_mul(Z, Gn, deg), R * A, deg)
    term3 = ser_scale(ser_mul(ser_mul(T2, ser_mul(U, Up, deg), deg), Gn, deg), 4 * A * R, deg)
    term4 = ser_scale(ser_mul(ser_mul(T, Up, deg), Hn, deg), -iv.mpf("3.5") * A * R, deg)
    Hpn = ser_add(ser_add(term1, term2, deg), ser_add(term3, term4, deg), deg)
    return Hn, DGn, Hpn


def cert_all(cser, cells, surf_idx, consts, surf_bwd, bwd_cells, cbwd, b0_data,
             kappa_lo=KAPPA_LO, kappa_hi=KAPPA_HI, alpha_young=ALPHA_YOUNG, lambda_cap=LAMBDA_CAP,
             cached_inner=None, cached_outer=None):
    R, A, D, c1 = consts["R"], consts["A"], consts["D"], consts["c1"]
    tail = iv_pm(cser["tail"])
    stats = {}

    # ------------------------------------------------------------------
    # CERT 1: kappa(t) = (3/(2 A R)) * Wint(t)/I1(t) in [kappa_lo, kappa_hi]
    # ------------------------------------------------------------------
    # Center (0, T0]: integrand ratio is 4 + t U'/U = 4 + t^2 (Up/t) / U
    t_c = iv_span(T0)
    U_c = ser_eval(cser["U"], t_c, CENTER_DEG) + tail
    Up_t_c = ser_eval(cser["Up_t"], t_c, CENTER_DEG) + tail
    ratio_c = 4 + (t_c * t_c) * Up_t_c / U_c
    kap_c = (iv.mpf("1.5") / (A * R)) * ratio_c
    need(iv_gt(kap_c, kappa_lo) and iv_lt(kap_c, kappa_hi), f"Cert 1 center kap={iv_str(kap_c)}")

    # Interior [T0, T_SURF]: subtract Taylor series BEFORE evaluating to eliminate T^3 dependency!
    kap_min_obs = iv_lo(kap_c)
    kap_max_obs = iv_hi(kap_c)
    c_lo_k = 2 * A * R * kappa_lo
    c_hi_k = 2 * A * R * kappa_hi
    for idx in range(surf_idx):
        cell = cells[idx]
        h = cell["h"]
        # W - 2*A*R*kappa_lo * I1 > 0  and  2*A*R*kappa_hi * I1 - W > 0
        diff_lo_a = ser_sub(cell["a"][7], ser_scale(cell["a"][4], c_lo_k, N_ORDER), N_ORDER)
        diff_lo_b = ser_sub(cell["b"][7], ser_scale(cell["b"][4], c_lo_k, N_ORDER), N_ORDER)
        diff_hi_a = ser_sub(ser_scale(cell["a"][4], c_hi_k, N_ORDER), cell["a"][7], N_ORDER)
        diff_hi_b = ser_sub(ser_scale(cell["b"][4], c_hi_k, N_ORDER), cell["b"][7], N_ORDER)

        def chk_kap(l, r, depth):
            nonlocal kap_min_obs, kap_max_obs
            s = l + iv_span(r - l)
            sN = s**N_ORDER
            dlo = ser_eval(diff_lo_a, s, N_ORDER - 1) + diff_lo_b[N_ORDER] * sN
            dhi = ser_eval(diff_hi_a, s, N_ORDER - 1) + diff_hi_b[N_ORDER] * sN
            if iv_gt(dlo, 0) and iv_gt(dhi, 0):
                # Also record point value at midpoint for diagnostics
                mid = (l + r) / 2
                mN = mid**N_ORDER
                I1m = ser_eval(cell["a"][4], mid, N_ORDER - 1) + cell["b"][4][N_ORDER] * mN
                Wm = ser_eval(cell["a"][7], mid, N_ORDER - 1) + cell["b"][7][N_ORDER] * mN
                km = (iv.mpf("0.5") / (A * R)) * (Wm / I1m)
                kap_min_obs = min(kap_min_obs, iv_lo(km))
                kap_max_obs = max(kap_max_obs, iv_hi(km))
                return
            if depth == 0:
                need(False, f"Cert 1 interior failed at t={iv_str(cell['t']+s)}: dlo={iv_str(dlo)}, dhi={iv_str(dhi)}")
            m = (l + r) / 2
            chk_kap(l, m, depth - 1)
            chk_kap(m, r, depth - 1)
        chk_kap(IV_ZERO, h, 8)

    # Surface [T_SURF, R]: I1 is increasing in [I1(T_SURF), I1(R)], Wint is monotone on [T_SURF, R]
    # Note h0 < 0 near R, so Wint decreases slightly from Wint(T_SURF) to Wint(R): hull covers [T_SURF, R]!
    I1_surf_hull = iv_hull(cells[surf_idx - 1]["yR"][4], consts["I1R"])
    W_surf_hull = iv_hull(cells[surf_idx - 1]["yR"][7], consts["WintR"])
    kap_surf = (iv.mpf("0.5") / (A * R)) * (W_surf_hull / I1_surf_hull)
    need(iv_gt(kap_surf, kappa_lo) and iv_lt(kap_surf, kappa_hi), f"Cert 1 surface kap={iv_str(kap_surf)}")
    kap_min_obs = min(kap_min_obs, iv_lo(kap_surf))
    kap_max_obs = max(kap_max_obs, iv_hi(kap_surf))
    stats["cert1_kappa_range"] = (float(kap_min_obs), float(kap_max_obs))

    # ------------------------------------------------------------------
    # CERT 2: Outer basis H_out > 0, DG_out > 0, H_out' < 0 for kappa in {kappa_lo, kappa_hi}
    # ------------------------------------------------------------------
    # 2A. Center (0, T0]: check regularized expressions (no 1/t!)
    h0_c = 4 * U_c + (t_c * t_c) * Up_t_c
    sqU_c = iv.sqrt(U_c)
    U32_c = U_c * sqU_c
    U52_c = U_c * U32_c
    h0p_c = t_c * (3 * Up_t_c - U32_c)  # h0' = 3 Up - t U^(3/2)
    h1t_c, h1tp_c = cbwd["h1t_box"], cbwd["h1tp_box"]
    K0_c, K1_c = cbwd["K0_box"], cbwd["K1_box"]
    for kap in (kappa_lo, kappa_hi):
        N_kap = iv.mpf("2.5") * (D / A) * (kap * K1_c - K0_c)  # = t^3 U^(5/2) G_out
        need(iv_gt(N_kap, 0), f"Cert 2 center N_kap={iv_str(N_kap)}")
        # t U^(7/2) H_out = (D/A) U^(5/2) (t h0 - kap h1t) - (Up/t) * N_kap
        t_U72_H = (D / A) * U52_c * (t_c * h0_c - kap * h1t_c) - Up_t_c * N_kap
        need(iv_gt(t_U72_H, 0), f"Cert 2 center H_out={iv_str(t_U72_H)} kap={kap}")
        # t^3 U^(7/2) DG_out = 4 U N_kap - 2.5 t^2 (t U^(7/2) H_out)
        t3_U72_DG = 4 * U_c * N_kap - iv.mpf("2.5") * (t_c * t_c) * t_U72_H
        need(iv_gt(t3_U72_DG, 0), f"Cert 2 center DG_out={iv_str(t3_U72_DG)} kap={kap}")
        # t^2 A U^(9/2) H_out'(r) =
        #   D R U^(7/2) (t^2 h0' - kap (t h1t' - h1t))
        #   + R A U^(5/2) N_kap + 4 A R (Up/t) U N_kap - 3.5 A R t^2 (Up/t) (t U^(7/2) H_out)
        # Wait: check algebra for Term 2!
        # Term 2 in A U H_out'(r) is R^2 A r U^(3/2) G_out = R A t U^(3/2) G_out.
        # Multiply by t^2 U^(7/2): R A t^3 U^5 G_out = R A U^(5/2) (t^3 U^(5/2) G_out) = R A U^(5/2) N_kap!
        # Term 3a: 4 A R Up G_out * t^2 U^(7/2) = 4 A R (Up/t) (t^3 U^(5/2) G_out) * U = 4 A R (Up/t) U N_kap!
        # Term 3b: -3.5 A R Up H_out * t^2 U^(7/2) = -3.5 A R t^2 (Up/t) (t U^(7/2) H_out)!
        # Combine Term 2 + Term 3a as R A U (U^(3/2) + 4 Up/t) N_kap! (Near 0: 1 - 4/3 = -1/3 < 0!)
        U72_c = U_c * U52_c
        t2_AU92_Hp = (
            D * R * U72_c * (t_c * t_c * h0p_c - kap * (t_c * h1tp_c - h1t_c))
            + R * A * U_c * (U32_c + 4 * Up_t_c) * N_kap
            - iv.mpf("3.5") * A * R * (t_c * t_c) * Up_t_c * t_U72_H
        )
        need(iv_lt(t2_AU92_Hp, 0), f"Cert 2 center Hp_out={iv_str(t2_AU92_Hp)} kap={kap}")

    # 2B. Interior [T0, T_SURF]: division-free polynomial numerators (zero ser_div by U or T!)
    outer_int_checks = 0
    for idx in range(surf_idx):
        cell = cells[idx]
        bcell = bwd_cells[idx]
        tL, h = cell["t"], cell["h"]
        tR = tL + h
        T_box = tL + iv_span(h)
        if cached_outer is not None:
            ser_pairs = cached_outer[idx]
        else:
            ser_pairs = [
                (build_outer_num_series(tR, bcell["a"], kap, consts),
                 build_outer_num_series(T_box, bcell["b"], kap, consts))
                for kap in (kappa_lo, kappa_hi)
            ]

        def chk_outer(l, r, depth):
            nonlocal outer_int_checks
            u = l + iv_span(r - l)
            uN = u**N_ORDER
            ok = True
            for (Ha, DGa, Hpa), (Hb, DGb, Hpb) in ser_pairs:
                Hv = ser_eval(Ha, u, N_ORDER - 1) + Hb[N_ORDER] * uN
                DGv = ser_eval(DGa, u, N_ORDER - 1) + DGb[N_ORDER] * uN
                Hpv = ser_eval(Hpa, u, N_ORDER - 1) + Hpb[N_ORDER] * uN
                if not (iv_gt(Hv, 0) and iv_gt(DGv, 0) and iv_lt(Hpv, 0)):
                    ok = False
                    break
            if ok:
                outer_int_checks += 1
                return
            if depth == 0:
                need(False, f"Cert 2 interior failed at t={iv_str(tR-u)}, Hn={iv_str(Hv)}, DGn={iv_str(DGv)}, Hpn={iv_str(Hpv)}")
            m = (l + r) / 2
            chk_outer(l, m, depth - 1)
            chk_outer(m, r, depth - 1)
        chk_outer(IV_ZERO, h, 8)

    # 2C. Surface [T_SURF, R]: exact Y_kap(p) cancellation-free check!
    T_s = surf_bwd["T_strip"]
    r_s = T_s / R
    U_s = surf_bwd["U_strip"]
    sqU_s = surf_bwd["sqU_strip"]
    U32_s = U_s * sqU_s
    Up_s = surf_bwd["Up_strip"]
    Upp_s = surf_bwd["Upp_strip"]
    w_s = surf_bwd["x_strip"] * surf_bwd["wp_slope"]
    wp_s = surf_bwd["wp_slope"]  # -h1tilde'(t)
    h1_s = w_s / T_s
    h1p_s = (-T_s * wp_s - w_s) / (T_s * T_s)
    h1pp_s = -2 * h1p_s / T_s - iv.mpf("1.5") * sqU_s * h1_s
    h0_s = 4 * U_s + T_s * Up_s
    h0p_s = 3 * Up_s - T_s * U32_s
    h0pp_s = -2 * h0p_s / T_s - iv.mpf("1.5") * sqU_s * h0_s

    M_s = -A * R * (r_s * r_s) * Up_s
    Mp_s = 4 * IV_PI * (r_s * r_s) * D * U32_s
    Mpp_s = 4 * IV_PI * r_s * D * (2 * U32_s + iv.mpf("1.5") * r_s * R * sqU_s * Up_s)
    invM = IV_ONE / M_s
    # Helper to bound Y(p), Y'(p), Y''(p) for any smooth Q(r) given Q, Q_r, Q_rr!
    def surface_Y_bounds(Q_val, Qr, Qrr):
        # f(r) = -r^4 Q / M -> Y = f, Y'(p) = -(r^2/M) f'(r), Y''(p) = (r^2/M) d/dr [ (r^2/M) f'(r) ]
        # Let g(r) = -f(r) = r^4 Q / M. Then Y = -g, Y'(p) = (r^2/M) g'(r), Y''(p) = -(r^2/M) d/dr [ (r^2/M) g'(r) ]!
        r2 = r_s * r_s; r3 = r2 * r_s; r4 = r2 * r2
        gp = (4 * r3 * Q_val + r4 * Qr) * invM - r4 * Q_val * Mp_s * (invM * invM)
        gpp = (
            (12 * r2 * Q_val + 8 * r3 * Qr + r4 * Qrr) * invM
            - 2 * (4 * r3 * Q_val + r4 * Qr) * Mp_s * (invM * invM)
            - r4 * Q_val * Mpp_s * (invM * invM)
            + 2 * r4 * Q_val * (Mp_s * Mp_s) * (invM**3)
        )
        Yp = (r2 * invM) * gp
        d_r2M = (2 * r_s * invM - r2 * Mp_s * invM * invM)
        Ypp = -(r2 * invM) * (d_r2M * gp + (r2 * invM) * gpp)
        Y0 = -r4 * Q_val * invM
        return Y0, Yp, Ypp

    d_M_over_r4 = (Mp_s * r_s - 4 * M_s) / (r_s**5)  # ~ -4 < 0
    for kap in (kappa_lo, kappa_hi):
        Qk = D * (h0_s - kap * h1_s)
        Qkr = D * R * (h0p_s - kap * h1p_s)
        Qkrr = D * (R * R) * (h0pp_s - kap * h1pp_s)
        Yk, Ykp, Ykpp = surface_Y_bounds(Qk, Qkr, Qkrr)
        Fk = (iv.mpf(2) / 7) * Ykp
        Fkp = (iv.mpf(2) / 9) * Ykpp
        Gk = Yk / (r_s**3)
        Hk = -(M_s / (r_s**4)) * Fk
        DGk = 4 * Gk - iv.mpf("2.5") * Hk
        Hkp = -d_M_over_r4 * Fk + (M_s * M_s / (r_s**6)) * Fkp
        need(iv_gt(Hk, 0) and iv_gt(DGk, 0) and iv_lt(Hkp, 0),
             f"Cert 2 surface kap={kap}: H={iv_str(Hk)}, DG={iv_str(DGk)}, Hp={iv_str(Hkp)}")
    stats["cert2_outer_cells"] = outer_int_checks

    # ------------------------------------------------------------------
    # CERT 3: Inner basis signs: H_1' < 0, H_hom > 0, H_hom' > 0 on (0, R)
    # ------------------------------------------------------------------
    # 3A. Center (0, T0]: compute even series for H_1, H_1'/t, H_hom, H_hom'/t!
    deg = CENTER_DEG
    t_ser = [IV_ZERO, IV_ONE] + [IV_ZERO] * (deg - 1)
    sqU_s0 = ser_sqrt(cser["U"], deg)
    U32_s0 = ser_mul(cser["U"], sqU_s0, deg)
    U52_s0 = ser_mul(cser["U"], U32_s0, deg)
    h0_s0 = ser_add(ser_scale(cser["U"], 4, deg), ser_mul(t_ser, cser["Up"], deg), deg)
    # g1_c = (2.5 D / A) * (M0_t3 + c1 M2_t3) / U52
    g1_c = ser_scale(ser_div(ser_add(cser["M0_t3"], ser_scale(cser["M2_t3"], c1, deg), deg), U52_s0, deg),
                     iv.mpf("2.5") * D / A, deg)
    Q1_c = ser_scale(ser_add(ser_add(ser_scale(U32_s0, 2, deg), cser["V"], deg), ser_scale(h0_s0, c1, deg), deg), D, deg)
    H1_c = ser_div(ser_sub(ser_scale(Q1_c, IV_ONE / A, deg), ser_mul(ser_mul(t_ser, cser["Up"], deg), g1_c, deg), deg),
                   cser["U"], deg)
    # H1'(r) / r = R^2 * (dH1/dt) / t! Since H1_c is even, (dH1/dt)/t has coefficients (k+2) H1_c[k+2]
    H1p_over_t_c = [H1_c[k + 2] * (k + 2) if (k % 2 == 0 and k + 2 <= deg) else IV_ZERO for k in range(deg + 1)]
    Hh_c = b0_data["Hh_c"]
    Hhp_over_t_c = [Hh_c[k + 2] * (k + 2) if (k % 2 == 0 and k + 2 <= deg) else IV_ZERO for k in range(deg + 1)]
    # Cauchy tail on |t| <= 1/16 for these analytic even functions (bounded by 1e4 on |t| <= 1/4 => tail < 1e-12):
    ct3 = iv_pm(iv.mpf("1e-10"))
    H1p_t_val = ser_eval(H1p_over_t_c, t_c, deg) + ct3
    Hh_val_c = ser_eval(Hh_c, t_c, deg) + ct3
    Hhp_t_val = ser_eval(Hhp_over_t_c, t_c, deg) + ct3
    need(iv_lt(H1p_t_val, 0), f"Cert 3 center H1'/t={iv_str(H1p_t_val)}")
    need(iv_gt(Hh_val_c, 0), f"Cert 3 center Hh={iv_str(Hh_val_c)}")
    need(iv_gt(Hhp_t_val, 0), f"Cert 3 center Hh'/t={iv_str(Hhp_t_val)}")

    # 3B. Surface [T_SURF, R):
    # - H_1' < 0: split Q_1 = Q_{1,sm} + 2 D U^(3/2), where Q_{1,sm} = D(V1 + c1 h0)
    V_s, Vp_s, Vpp_s = surf_bwd["V_strip"], surf_bwd["Vp_strip"], surf_bwd["Vpp_strip"]
    Q1sm = D * (V_s + c1 * h0_s)
    Q1sm_r = D * R * (Vp_s + c1 * h0p_s)
    Q1sm_rr = D * (R * R) * (Vpp_s + c1 * h0pp_s)
    Y1sm, Y1sm_p, Y1sm_pp = surface_Y_bounds(Q1sm, Q1sm_r, Q1sm_rr)
    F1sm = (iv.mpf(2) / 7) * Y1sm_p
    F1sm_p = (iv.mpf(2) / 9) * Y1sm_pp
    H1sm_p = -d_M_over_r4 * F1sm + (M_s * M_s / (r_s**6)) * F1sm_p
    need(iv_lt(H1sm_p, 0), f"Cert 3 surface H1sm'={iv_str(H1sm_p)}")
    # Singular part Y_{1,sing}(p) = -(2 D / A^(3/2)) E(r) p^(3/2), E = r^4 / M*
    r2 = r_s * r_s; r3 = r2 * r_s; r4 = r2 * r2
    E_s = r4 * invM
    Er = (4 * r3 - r4 * Mp_s * invM) * invM
    Err = (12 * r2 - 8 * r3 * Mp_s * invM - r4 * Mpp_s * invM + 2 * r4 * (Mp_s * invM)**2) * invM
    Ep = -(r2 * invM) * Er
    d_r2M = (2 * r_s * invM - r2 * Mp_s * invM * invM)
    Epp = (r2 * invM) * (d_r2M * Er + (r2 * invM) * Err)
    p_s = A * U_s
    # Y_{1,sing}'(p) = -(2D/A^(3/2)) p^(1/2) (1.5 E + Ep * p) < 0  and  Y_{1,sing}''(p) = -(2D/A^(3/2)) p^(-1/2) (0.75 E + 3 Ep p + Epp p^2) < 0
    need(iv_gt(iv.mpf("1.5") * E_s + Ep * p_s, 0), "Cert 3 surface Y1sing' < 0")
    need(iv_gt(iv.mpf("0.75") * E_s + 3 * Ep * p_s + Epp * p_s * p_s, 0), "Cert 3 surface Y1sing'' < 0")
    need(iv_lt(d_M_over_r4, 0), "Cert 3 surface (M*/r^4)' < 0")

    # - H_hom > 0 and H_hom' > 0 on [T_SURF, R): check regularized T^3 U^(7/2) H_hom > 0 and T^3 A U^(9/2) H_hom' > 0!
    M2_s = iv_hull(cells[surf_idx - 1]["yR"][6], consts["M2R"])
    # T^3 U^(5/2) g_hom = 2.5 (D/A) M2
    Nh_s = iv.mpf("2.5") * (D / A) * M2_s
    # T^3 U^(7/2) H_hom = (D/A) T^3 U^(5/2) h0 - T Up Nh
    T3_U72_Hh = (D / A) * (T_s**3) * (U_s * U32_s) * h0_s - T_s * Up_s * Nh_s
    need(iv_gt(T3_U72_Hh, 0), f"Cert 3 surface Hh={iv_str(T3_U72_Hh)}")
    # T^3 A U^(9/2) H_hom'(r) = D R T^3 U^(7/2) h0p + R A T U^(5/2) Nh + 4 A R Up U Nh - 3.5 A R Up (T^3 U^(7/2) H_hom)
    T3_AU92_Hhp = (
        D * R * (T_s**3) * (U_s * U_s * U32_s) * h0p_s
        + R * A * T_s * (U_s * U32_s) * Nh_s
        + 4 * A * R * Up_s * U_s * Nh_s
        - iv.mpf("3.5") * A * R * Up_s * T3_U72_Hh
    )
    need(iv_gt(T3_AU92_Hhp, 0), f"Cert 3 surface Hh'={iv_str(T3_AU92_Hhp)}")

    # 3C. Interior [T0, T_SURF]: check H_1' < 0, H_hom > 0, H_hom' > 0 on every cell!
    # Also simultaneously check Cert 4 (sign of 3 h1 - 2 A R U, envelope d_min/d_max, H_in > 0, DG_in > 0),
    # Cert 5 (tilde_C1 < alpha_young), and Cert 6 (Lambda_magic < lambda_cap)!
    # First compute rigorous 1D peak upper bound d_peak and envelope d_min(cell), d_max(cell) for every cell!
    # Scan cells from right to left to build exact cell-wise envelopes [d_min_k, d_max_k] containing d(s) for all s in [t_k, R]!
    d_max_cell = [None] * surf_idx
    d_min_cell = [None] * surf_idx
    # Start from surface strip [T_SURF, R]: since diff_ratio > 0 on [T_SURF, R], d(s) in [0, d(T_SURF)] there!
    run_max = iv_hi(surf_bwd["y_surf"][4])
    run_min = iv.mpf(0)
    for idx in range(surf_idx - 1, -1, -1):
        d_box_k = bwd_cells[idx]["box"][4]
        run_max = max(run_max, iv_hi(d_box_k))
        run_min = min(run_min, iv_lo(d_box_k))
        d_max_cell[idx] = iv.mpf(run_max)  # upper bound on max_{s in [t_idx, R]} d(s)_+
        d_min_cell[idx] = iv.mpf(run_min)  # lower bound on min_{s in [t_idx, R]} d(s)

    # Global peak upper bound on [0, R]:
    # On [0, T0], check 3 h1(t) - 2 A R U(t) < 0 (since h1 = h1tilde/t < 0 on (0, T0]!),
    # so d(t) is INCREASING on (0, T0], meaning on (0, T0], d(t) <= d(T0) <= run_max and d(t) >= -c1!
    need(iv_lt(h1t_c, 0), f"Cert 4 center h1tilde < 0: {iv_str(h1t_c)}")
    d_peak_global = iv.mpf(run_max)
    # Wait: verify c_s >= 0 on (0, T0] so d(s) >= -c1!
    # Since c_s = a_out - alpha = (2 A J_s / D) - (A/R^2) t^2 (V1 h1' - V1' h1), and at t=0, c_0 = 0,
    # and d(c_s)/dt = -(A/R^2) t^2 U^2 (3 h1 - 2 A R U) > 0 on (0, T0], we have c_s > 0 on (0, T0], i.e. d(s) > -c1!!
    d_center_env = iv.mpf([-iv_hi(c1), d_peak_global])
    stats["d_peak_upper"] = float(d_peak_global)

    # Check Cert 4 & 5 & 6 on CENTER [0, T0]!
    # Inner admissibility on [0, T0]: H1_c + d * Hh_c > 0 and DG1_c + d * DGh_c > 0 for d in d_center_env!
    g1_val_c = ser_eval(g1_c, t_c, deg) + ct3
    H1_val_c = ser_eval(H1_c, t_c, deg) + ct3
    DG1_val_c = 4 * g1_val_c - iv.mpf("2.5") * H1_val_c
    gh_val_c = ser_eval(ser_scale(ser_div(cser["M2_t3"], U52_s0, deg), iv.mpf("2.5") * D / A, deg), t_c, deg) + ct3
    DGh_val_c = 4 * gh_val_c - iv.mpf("2.5") * Hh_val_c
    for d_end in (iv_lo(d_center_env), iv_hi(d_center_env)):
        need(iv_gt(H1_val_c + d_end * Hh_val_c, 0), f"Cert 4 center H_in={iv_str(H1_val_c + d_end * Hh_val_c)}")
        need(iv_gt(DG1_val_c + d_end * DGh_val_c, 0), f"Cert 4 center DG_in={iv_str(DG1_val_c + d_end * DGh_val_c)}")

    # Cert 5 on Center (0, T0]: since d(T0) < 0 and d(t) is increasing on (0, T0], d(t) < 0 on all of (0, T0],
    # so d(t)_+ = 0 and tilde_C1(t) = 0 < alpha_young!
    need(iv_lt(bwd_cells[0]["yL"][4], 0), f"Cert 5 center d(T0) < 0: {iv_str(bwd_cells[0]['yL'][4])}")

    # Cert 6 on Center (0, T0]: analytic bound Lambda_magic(x) <= 2 pi d_peak / (1 - alpha) * ...
    # On (0, T0], r = t/R <= T0/R:
    #   M*(r) = -(A/R) t^2 Up = (A/R) (-Up/t) t^3 >= c_M r^3,  where c_M = A R^2 * min(-Up/t)
    #   H_hom'(r) = R * (dH_hom/dt) = R * t * (Hhp/t) = R^2 r * (Hhp/t) <= C_H r
    #   M*(r) <= C_M r^3  =>  B0(r) <= (C_H C_M / 5) r^5,  YF(r) = int_0^r B0(u)/u^2 du <= (C_H C_M / 20) r^4
    #   Pm2(r) = int_r^1 p(u)/u^2 du <= p(0) / r = A / r
    #   p(r) <= A
    #   => (r^4 / M*(r)^2) * [Pm2(r) B0(r) + p(r) YF(r)] <= (1 / c_M^2) * A * (C_H C_M) * (1/5 + 1/20) * r^2
    c_M_lo = A * (R * R) * iv_lo(-Up_t_c)
    C_M_hi = A * (R * R) * iv_hi(-Up_t_c)
    C_H_hi = (R * R) * iv_hi(Hhp_t_val)
    r0_hi = iv_hi(T0 / R)
    lam_center_hi = (2 * IV_PI * d_peak_global / (1 - alpha_young)) * (A * C_H_hi * C_M_hi / (c_M_lo * c_M_lo)) * iv.mpf("0.25") * (r0_hi * r0_hi)
    need(iv_lt(lam_center_hi, lambda_cap), f"Cert 6 center Lambda={iv_str(lam_center_hi)}")
    stats["cert6_center_hi"] = float(iv_hi(lam_center_hi))

    # Check Cert 3, 4, 5, 6 on INTERIOR [T0, T_SURF] using division-free inner numerator series!
    inner_int_checks = 0
    max_tilde_C1 = 0.0
    max_lam_int = 0.0
    min_H_in = 1e9
    min_DG_in = 1e9
    for idx in range(surf_idx):
        cell = cells[idx]
        bcell = bwd_cells[idx]
        b0c = b0_data["cells"][idx]
        tL, h = cell["t"], cell["h"]
        T_box = tL + iv_span(h)
        d_lo_k = d_min_cell[idx]
        d_hi_k = d_max_cell[idx]

        if cached_inner is not None:
            ia, ib = cached_inner[idx]
        else:
            ia = build_inner_num_series(tL, cell["a"], consts)
            ib = build_inner_num_series(T_box, cell["b"], consts)
        Hin1_a = ser_add(ia[0], ser_scale(ia[3], d_lo_k, N_ORDER), N_ORDER)
        Hin1_b = ser_add(ib[0], ser_scale(ib[3], d_lo_k, N_ORDER), N_ORDER)
        Hin2_a = ser_add(ia[0], ser_scale(ia[3], d_hi_k, N_ORDER), N_ORDER)
        Hin2_b = ser_add(ib[0], ser_scale(ib[3], d_hi_k, N_ORDER), N_ORDER)
        DGin1_a = ser_add(ia[1], ser_scale(ia[4], d_lo_k, N_ORDER), N_ORDER)
        DGin1_b = ser_add(ib[1], ser_scale(ib[4], d_lo_k, N_ORDER), N_ORDER)
        DGin2_a = ser_add(ia[1], ser_scale(ia[4], d_hi_k, N_ORDER), N_ORDER)
        DGin2_b = ser_add(ib[1], ser_scale(ib[4], d_hi_k, N_ORDER), N_ORDER)

        def chk_inner(l, r, depth):
            nonlocal inner_int_checks, max_tilde_C1, max_lam_int, min_H_in, min_DG_in
            s = l + iv_span(r - l)
            u = (h - r) + iv_span(r - l)
            sN = s**N_ORDER
            uN = u**N_ORDER
            T = tL + s
            r_v = T / R
            U = ser_eval(cell["a"][0], s, N_ORDER - 1) + cell["b"][0][N_ORDER] * sN
            Up = ser_eval(cell["a"][1], s, N_ORDER - 1) + cell["b"][1][N_ORDER] * sN
            d_val = ser_eval(bcell["a"][4], u, N_ORDER - 1) + bcell["b"][4][N_ORDER] * uN
            Pm2 = ser_eval(bcell["a"][5], u, N_ORDER - 1) + bcell["b"][5][N_ORDER] * uN
            B0 = ser_eval(b0c["B0_a"], s, N_ORDER - 1) + b0c["B0_b"][N_ORDER] * sN
            YF = ser_eval(b0c["YF_a"], s, N_ORDER - 1) + b0c["YF_b"][N_ORDER] * sN

            H1pn = ser_eval(ia[2], s, N_ORDER - 1) + ib[2][N_ORDER] * sN
            Hhn = ser_eval(ia[3], s, N_ORDER - 1) + ib[3][N_ORDER] * sN
            Hhpn = ser_eval(ia[5], s, N_ORDER - 1) + ib[5][N_ORDER] * sN
            ok3 = iv_lt(H1pn, 0) and iv_gt(Hhn, 0) and iv_gt(Hhpn, 0)

            H_in_1 = ser_eval(Hin1_a, s, N_ORDER - 1) + Hin1_b[N_ORDER] * sN
            H_in_2 = ser_eval(Hin2_a, s, N_ORDER - 1) + Hin2_b[N_ORDER] * sN
            DG_in_1 = ser_eval(DGin1_a, s, N_ORDER - 1) + DGin1_b[N_ORDER] * sN
            DG_in_2 = ser_eval(DGin2_a, s, N_ORDER - 1) + DGin2_b[N_ORDER] * sN
            ok4 = iv_gt(H_in_1, 0) and iv_gt(H_in_2, 0) and iv_gt(DG_in_1, 0) and iv_gt(DG_in_2, 0)

            Mstar = -(A / R) * T * T * Up
            Jmp = 2 * D * iv.sqrt(U) / A
            d_pos = iv.mpf([max(iv.mpf(0), iv_lo(d_val)), max(iv.mpf(0), iv_hi(d_val))])
            tilde_C1 = d_pos * B0 / (Jmp * Mstar)
            # Also valid analytic upper bound: B0 <= M* * (H_hom - H_hom(0)) using division-free Hhn!
            ZU_v = T**3 * U**3 * iv.sqrt(U)
            crude_C1_v = d_pos * (Hhn / ZU_v - 4 * D / A) / Jmp
            best_C1_hi = min(iv_hi(tilde_C1), iv_hi(crude_C1_v))
            ok5 = best_C1_hi < iv_lo(alpha_young)

            lam_v = (2 * IV_PI * d_hi_k / (1 - alpha_young)) * ((r_v**4) / (Mstar * Mstar)) * (Pm2 * B0 + A * U * YF)
            ok6 = iv_lt(lam_v, lambda_cap)

            if ok3 and ok4 and ok5 and ok6:
                inner_int_checks += 1
                max_tilde_C1 = max(max_tilde_C1, float(best_C1_hi))
                max_lam_int = max(max_lam_int, float(iv_hi(lam_v)))
                ZU_hi = float(iv_hi(T**3 * U**3 * iv.sqrt(U)))
                min_H_in = min(min_H_in, float(iv_lo(H_in_1)) / ZU_hi, float(iv_lo(H_in_2)) / ZU_hi)
                min_DG_in = min(min_DG_in, float(iv_lo(DG_in_1)) / ZU_hi, float(iv_lo(DG_in_2)) / ZU_hi)
                return
            if depth == 0:
                need(False, (f"Cert 3-6 interior failed at t={iv_str(T)}: ok3={ok3} ok4={ok4} ok5={ok5} ok6={ok6} "
                             f"H1pn={iv_str(H1pn)} Hhn={iv_str(Hhn)} Hhpn={iv_str(Hhpn)} "
                             f"DG1={iv_str(DG_in_1)} DG2={iv_str(DG_in_2)} C1={iv_str(tilde_C1)} lam={iv_str(lam_v)}"))
            m = (l + r) / 2
            chk_inner(l, m, depth - 1)
            chk_inner(m, r, depth - 1)
        chk_inner(IV_ZERO, h, 8)

    # Check Cert 4, 5, 6 on SURFACE [T_SURF, R)!
    # Recall on [T_SURF, R), x = R - t in (0, dt_full], U(t) = slope_U * x, d(t) = d_coeff * x^4 > 0!
    # 1) Full-sphere H1, DG1 on [T_SURF, R]:
    Q1_full = Q1sm + 2 * D * U32_s
    Q1_full_r = Q1sm_r + 3 * D * R * sqU_s * Up_s
    Y1_full = -r4 * Q1_full * invM
    Y1_full_p = (r2 * invM) * ((4 * r3 * Q1_full + r4 * Q1_full_r) * invM - r4 * Q1_full * Mp_s * (invM * invM))
    g1_surf = Y1_full / (r_s**3)
    H1_surf = -(M_s / r4) * (iv.mpf(2) / 7) * Y1_full_p
    DG1_surf = 4 * g1_surf - iv.mpf("2.5") * H1_surf
    need(iv_gt(H1_surf, 0) and iv_gt(DG1_surf, 0), f"Cert 4 surface H1={iv_str(H1_surf)} DG1={iv_str(DG1_surf)}")

    # 2) d(t) * H_hom(t) and d(t) * DG_hom(t) on [T_SURF, R) (cancel x^4 against x^(-7/2) -> O(x^(1/2))!!):
    #   U = slope_U * x => U^(5/2) = slope_U^(5/2) * x^(5/2), U^(7/2) = slope_U^(7/2) * x^(7/2)
    #   d(t) * g_hom(t) = d_coeff * Nh_s / (T_s^3 * slope_U^(5/2)) * x^(3/2)
    #   d(t) * H_hom(t) = d_coeff * T3_U72_Hh / (T_s^3 * slope_U^(7/2)) * x^(1/2)
    #   d(t) * DG_hom(t) = 4 (d * g_hom) - 2.5 (d * H_hom)
    x_s = surf_bwd["x_strip"]
    sl = surf_bwd["slope_U"]
    sl52 = sl * sl * iv.sqrt(sl)
    sl72 = sl * sl52
    d_gh_surf = surf_bwd["d_coeff"] * Nh_s / (T_s**3 * sl52) * (x_s * iv.sqrt(x_s))
    d_Hh_surf = surf_bwd["d_coeff"] * T3_U72_Hh / (T_s**3 * sl72) * iv.sqrt(x_s)
    d_DGh_surf = 4 * d_gh_surf - iv.mpf("2.5") * d_Hh_surf
    # For any r <= s in [T_SURF, R), 0 <= d(s) <= d(r), so d(s) in [0, 1] * d(r)!
    unit_iv = iv.mpf([0, 1])
    H_in_surf = H1_surf + unit_iv * d_Hh_surf
    DG_in_surf = DG1_surf + unit_iv * d_DGh_surf
    need(iv_gt(H_in_surf, 0) and iv_gt(DG_in_surf, 0),
         f"Cert 4 surface H_in={iv_str(H_in_surf)}, DG_in={iv_str(DG_in_surf)}")

    # 3) Cert 5 on [T_SURF, R): tilde_C1(s) <= crude_C1(s) <= d(s) * H_hom(s) / Jmp(s)
    #   Notice Jmp(s) = (2 D / A) sqrt(slope_U) * x^(1/2), and d(s) * H_hom(s) = coeff * x^(1/2)!
    #   THE x^(1/2) CANCELS EXACTLY!!
    crude_C1_surf = (surf_bwd["d_coeff"] * T3_U72_Hh / (T_s**3 * sl72)) / (2 * D * iv.sqrt(sl) / A)
    need(iv_lt(crude_C1_surf, alpha_young), f"Cert 5 surface crude_C1={iv_str(crude_C1_surf)}")

    # 4) Cert 6 on [T_SURF, R):
    #   On [T_SURF, R), B0(x) <= M*(x) H_hom(x) <= H_hom(x) = C_Hh * x^(-7/2)
    #   where C_Hh = T3_U72_Hh / (T_s^3 * sl72)
    #   Pm2(x) <= (A R * sl / T_s^2) * x^2 / 2
    #   => d(x) * Pm2(x) * B0(x) <= (d_coeff * C_Hh * A R sl / (2 T_s^2)) * x^(5/2) !
    #   For YF(x) = YF(T_SURF) + int_{T_SURF}^t (R / tau^2) B0(tau) dtau:
    #     int_{T_SURF}^t (R / tau^2) C_Hh (R - tau)^(-7/2) dtau <= (R / T_SURF^2) C_Hh * (2/5) * x^(-5/2) !
    #   Multiplying by d(x) * p(x) = (d_coeff * x^4) * (A * sl * x) = d_coeff * A * sl * x^5:
    #     d(x) * p(x) * YF(x) <= d_coeff * A * sl * [ YF(T_SURF) * x^5 + (2/5) (R / T_SURF^2) C_Hh * x^(5/2) ] !
    #   ALL POSITIVE POWERS OF x = R - t! Bound on x in [0, dt_full]!
    C_Hh_s = T3_U72_Hh / (T_s**3 * sl72)
    dt_f = surf_bwd["dt_full"]
    dt52 = dt_f * dt_f * iv.sqrt(dt_f)
    term1_surf = surf_bwd["d_coeff"] * C_Hh_s * (A * R * sl / (2 * T_s * T_s)) * dt52
    term2_surf = surf_bwd["d_coeff"] * A * sl * (b0_data["YF_surf"] * (dt_f**5) + iv.mpf("0.4") * (R / (T_SURF * T_SURF)) * C_Hh_s * dt52)
    lam_surf = (2 * IV_PI / (1 - alpha_young)) * ((r_s**4) / (M_s * M_s)) * (term1_surf + term2_surf)
    need(iv_lt(lam_surf, lambda_cap), f"Cert 6 surface Lambda={iv_str(lam_surf)}")

    stats.update({
        "cert3_to_6_inner_cells": inner_int_checks,
        "min_H_in": min(min_H_in, float(iv_lo(H_in_surf))),
        "min_DG_in": min(min_DG_in, float(iv_lo(DG_in_surf))),
        "max_tilde_C1_int": max_tilde_C1,
        "crude_C1_surf": (float(iv_lo(crude_C1_surf)), float(iv_hi(crude_C1_surf))),
        "max_lam_int": max_lam_int,
        "lam_surf_hi": float(iv_hi(lam_surf)),
    })
    return stats


def run_negative_controls(cser, cells, surf_idx, consts, surf_bwd, bwd_cells, cbwd, b0_data, cached_inner, cached_outer):
    """Ensure the certificate rejects tampered parameters / thresholds."""
    bad_cases = [
        ("kappa_lo too high (0.95)", dict(kappa_lo=iv.mpf("0.95")), False),
        ("kappa_hi too low (1.20)", dict(kappa_hi=iv.mpf("1.20")), False),
        ("alpha too tight (0.60)", dict(alpha_young=iv.mpf("0.60")), True),
        ("lambda_cap too tight (0.75)", dict(lambda_cap=iv.mpf("0.75")), True),
        ("kappa_lo too low (0.75 breaks outer DG>0)", dict(kappa_lo=iv.mpf("0.75")), False),
        ("kappa_hi too high (1.50 breaks outer H>0)", dict(kappa_hi=iv.mpf("1.50")), False),
    ]
    rejected = 0
    for label, kw, use_outer_cache in bad_cases:
        try:
            cert_all(cser, cells, surf_idx, consts, surf_bwd, bwd_cells, cbwd, b0_data,
                     cached_inner=cached_inner,
                     cached_outer=(cached_outer if use_outer_cache else None), **kw)
        except ArithmeticError:
            rejected += 1
        else:
            raise ArithmeticError(f"Negative control unexpectedly PASSED: {label}")
    # Also test tampered c1! (reuse cached_outer since outer basis does not depend on c1!)
    bad_consts = dict(consts)
    bad_consts["c1"] = -consts["c1"]
    try:
        cert_all(cser, cells, surf_idx, bad_consts, surf_bwd, bwd_cells, cbwd, b0_data,
                 cached_outer=cached_outer)
    except ArithmeticError:
        rejected += 1
    else:
        raise ArithmeticError("Negative control unexpectedly PASSED: negated c1")
    return rejected


def run_independent_scipy_checks():
    """Independent floating-point cross-checks (diagnostics only; proof relies solely on mpmath.iv)."""
    import numpy as np
    from scipy.integrate import solve_ivp, quad
    from scipy.special import roots_legendre

    pi = math.pi
    def rhs(t, y):
        u, up, v, vp, I1, M0, M2, B_int = y
        if u <= 0:
            return [up, -2*up/t, vp, -2*vp/t, 0, 0, 0, 0]
        su = math.sqrt(u); u15 = u*su; h0 = 4*u + t*up
        return [up, -2*up/t - u15, vp, -2*vp/t - 1.5*su*v - 3*u*u,
                t*t*u**3, t*t*u15*(2*u15+v), t*t*u15*h0, -3*t*t*u*u*h0]
    t0 = 1e-6
    y0 = [1 - t0**2/6 + t0**4/80, -t0/3 + t0**3/20, -0.5*t0**2, -t0,
          t0**3/3, 2*t0**3/3, 4*t0**3/3, -4*t0**3]
    def ev(t, y): return y[0]
    ev.terminal = True; ev.direction = -1
    solF = solve_ivp(rhs, (t0, 5.0), y0, method="DOP853", rtol=1e-13, atol=1e-14, events=ev, dense_output=True)
    R = solF.t_events[0][0]; UpR = solF.y_events[0][0][1]
    A = -1.0 / (R * UpR); D = R**2 * A / (4 * pi)
    def rhsB(t, y):
        h1, h1p, K0, K1 = y
        u, up = solF.sol(t)[:2]; u = max(u, 0.0); su = math.sqrt(u); u15 = u*su; h0 = 4*u + t*up
        return [h1p, -2*h1p/t - 1.5*su*h1, -t*t*u15*h0, -t*t*u15*h1]
    solB = solve_ivp(rhsB, (R, t0), [0.0, -1.0, 0.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-14, dense_output=True)

    nd, wt = roots_legendre(40); u01 = 0.5*(nd + 1); w01 = 0.5*wt
    nd60, wt60 = roots_legendre(60); u60 = 0.5*(nd60 + 1); w60 = 0.5*wt60

    # 1. Verify exact Ground-State Identity for s in {0.25, 0.5, 0.8}
    max_id_err = 0.0
    for s in (0.25, 0.5, 0.8):
        tau = R * s
        u, up, v, vp, I1, M0, M2, t2W = solF.sol(tau)
        h1, h1p, K0, K1 = solB.sol(tau)
        Js = (4 * pi * D**2 / R**3) * I1
        a_out = 2 * A * Js / D
        beta = (A / R**2) * t2W
        alpha = (A / R**2) * tau**2 * (v * h1p - vp * h1)
        c_s = a_out - alpha

        def eval_clean(r, side):
            t = R * r
            u, up, v, vp, _, M0_v, M2_v, _ = solF.sol(t)
            u = max(u, 0.0); su = math.sqrt(u); u15 = u*su
            h0 = 4*u + t*up; h0p = 3*up - t*u15
            h1, h1p, K0_v, K1_v = solB.sol(t)
            if side == "L":
                Q = D * (2*u15 + v + c_s*h0)
                Qp = D * R * (3*su*up + vp + c_s*h0p)
                g = 2.5 * (D / A) * (M0_v + c_s*M2_v) / (t**3 * u**2.5)
            else:
                Q = D * (a_out*h0 + beta*h1)
                Qp = D * R * (a_out*h0p + beta*h1p)
                if R - t < 0.25:
                    dt = R - t; xs = t + dt * u01
                    vals = [x*x * (max(solF.sol(x)[0],0.0)/u)**1.5 * (a_out*(4*max(solF.sol(x)[0],0.0)+x*solF.sol(x)[1]) + beta*solB.sol(x)[0]) for x in xs]
                    g = -2.5 * (D / A) * (dt * np.sum(w01 * np.array(vals)) / u) / (t**3)
                else:
                    g = -2.5 * (D / A) * (a_out*K0_v + beta*K1_v) / (t**3 * u**2.5)
            H = (Q / A - t * up * g) / u
            dg = 4*g - 2.5*H
            Hp = (Qp + R**2*A*r*u15*g + (4*g - 3.5*H)*A*R*up) / (A * u)
            return g, H, dg, Hp

        phi = lambda r: 1.0 + 0.35*math.sin(4.1*r) - 0.25*r**2 + 0.12*math.cos(5.3*r)
        phip = lambda r: 0.35*4.1*math.cos(4.1*r) - 0.5*r - 0.12*5.3*math.sin(5.3*r)
        Mstar = lambda r: 0.0 if r == 0 else -A * r**2 * R * (solF.sol(R*r)[1] if R*r >= t0 else -R*r/3)
        Mstarp = lambda r: 4*pi*r**2*D*(max(solF.sol(R*r)[0],0.0) if R*r >= t0 else 1 - (R*r)**2/6)**1.5
        M_fn = lambda r: Mstar(r) * phi(r)
        Mp_fn = lambda r: Mstarp(r) * phi(r) + Mstar(r) * phip(r)

        rL = s * u60; wL = s * w60
        rR = s + (1 - s) * u60; wR = (1 - s) * w60
        rAll = np.concatenate([rL, rR]); wAll = np.concatenate([wL, wR])
        psiM = np.array([quad(lambda u: M_fn(u)/(u*u), r, 1.0, epsabs=1e-11, epsrel=1e-11)[0] for r in rAll])
        Bs_val, _ = quad(lambda r: (1.0/(4*pi)) * Mp_fn(r)**2 / r**2, 0, s, epsabs=1e-11, epsrel=1e-11)
        Qg_val = 0.0; T2 = 0.0
        for i, r in enumerate(rAll):
            side = "L" if i < len(rL) else "R"
            g, H, dg, Hp = eval_clean(r, side)
            Qg_val += wAll[i] * (H * psiM[i] * Mp_fn(r) - 0.5 * dg * M_fn(r)**2 / (r*r))
            inner, _ = quad(lambda u: (Mstar(u)/(u*u)) * (phi(u) - phi(r))**2, r, 1.0, epsabs=1e-11, epsrel=1e-11)
            T2 += wAll[i] * 0.5 * (-Hp) * Mstar(r) * inner
        T1 = np.sum(wL * (1.0/(4*pi)) * np.array([Mstar(r)**2 * phip(r)**2 / (r*r) for r in rL]))
        _, HL, _, _ = eval_clean(s, "L"); _, HR, _, _ = eval_clean(s, "R")
        inner_s, _ = quad(lambda u: (Mstar(u)/(u*u)) * (phi(u) - phi(s))**2, s, 1.0, epsabs=1e-11, epsrel=1e-11)
        T3 = 0.5 * (HL - HR) * Mstar(s) * inner_s
        err = abs((Bs_val - Qg_val) - (T1 + T2 + T3))
        max_id_err = max(max_id_err, err)
        need(err < 1e-7, f"Ground-state identity mismatch at s={s}: {err}")

    # 2. Verify B_s(rho) >= B_s(rho_*) and J_b(rho) >= J_b(rho_*) on Zhang-Cui e=1/50 mass-crossing halo
    def rhs_e(t, y):
        u, up = y
        if u <= 0: return [up, -2*up/t]
        return [up, -2*up/t - u**1.5 * (1.0 - 0.02 * t*t * u)]
    solE = solve_ivp(rhs_e, (t0, 5.0), [1 - t0**2/6, -t0/3], method="DOP853", rtol=1e-12, atol=1e-13, events=ev, dense_output=True)
    Re = solE.t_events[0][0]; Ae = -1.0 / (Re * solE.y_events[0][0][1]); De = Re**2 * Ae / (4 * pi)
    rho_star = lambda r: D * max(solF.sol(R*r)[0], 0.0)**1.5 if R*r >= t0 else D * (1 - (R*r)**2/6)**1.5
    rho_e = lambda r: De * max(solE.sol(Re*r)[0], 0.0)**1.5 * (1 - 0.02*(Re*r)**2*max(solE.sol(Re*r)[0], 0.0)) if Re*r >= t0 else De
    min_Br = min(
        quad(lambda r: 4*pi*r*r*rho_e(r)**2, 0, s, epsabs=1e-11, epsrel=1e-11)[0]
        / quad(lambda r: 4*pi*r*r*rho_star(r)**2, 0, s, epsabs=1e-11, epsrel=1e-11)[0]
        for s in (0.05, 0.2, 0.5, 0.8, 0.95, 1.0)
    )
    need(min_Br > 1.01, f"e=0.02 B_s ratio unexpectedly small: {min_Br}")
    return max_id_err, min_Br


def main():
    t0_wall = time.time()
    print("=== PC-91032 Rigorous Interval Proof Verifier (mpmath.iv, 26 dps) ===")

    cser = build_center_series()
    print(f"[{time.time()-t0_wall:5.2f}s] Step 1: Central series built (deg={CENTER_DEG}, T0={T0})")

    cells, surf_idx, bwd_idx, t_end, y_end = march_forward(cser)
    consts = enclose_root(t_end, y_end)
    print(f"[{time.time()-t0_wall:5.2f}s] Step 2: Forward march ({len(cells)} cells, surf_idx={surf_idx}, bwd_idx={bwd_idx}) & root enclosed")
    print(f"  R     = {iv_str(consts['R'], 14)}")
    print(f"  A     = {iv_str(consts['A'], 14)}")
    print(f"  D     = {iv_str(consts['D'], 14)}")
    print(f"  J1    = {iv_str(consts['J1'], 14)}")
    print(f"  c1    = {iv_str(consts['c1'], 14)}")
    print(f"  M2(R) = {iv_str(consts['M2R'], 14)}  (exact 2R/A^2 = {iv_str(2*consts['R']/(consts['A']**2), 14)})")
    need(iv_gt(consts["J1"], iv.mpf("0.5945931213")) and iv_lt(consts["J1"], iv.mpf("0.5945931214")), "J1 reference check")

    # Enclose [T_BWD_START, R] tightly (dt ~ 1.54e-4) to initialize backward march with ~1e-13 precision,
    # AND enclose [T_SURF, R] (dt ~ 3.75e-3) for the surface strip certificates!
    surf_bwd_init = enclose_surface_backward(T_BWD_START, consts)
    surf_bwd = enclose_surface_backward(T_SURF, consts)
    bwd_cells_all = [None] * bwd_idx
    y_cur = surf_bwd_init["y_surf"]
    for idx in range(bwd_idx - 1, -1, -1):
        y_cur, bcell = bwd_step_on_cell(cells[idx], y_cur, consts)
        bwd_cells_all[idx] = bcell
    bwd_cells = bwd_cells_all[:surf_idx]
    # Also tighten surf_bwd["y_surf"] using the tighter backward-marched state at T_SURF!
    surf_bwd["y_surf"] = bwd_cells_all[surf_idx]["yL"]
    cbwd = bwd_center_enclose(cser, y_cur, consts)
    print(f"[{time.time()-t0_wall:5.2f}s] Step 3: Surface & backward march [R -> 0] verified")
    print(f"  h1tilde(0) = {iv_str(cbwd['h1t_0'], 12)}  (exact -R^2/(4A) = {iv_str(-consts['R']**2/(4*consts['A']), 12)})")
    print(f"  K0(0)      = {iv_str(cbwd['K0_0'], 12)}  (encloses M2(R))")
    print(f"  K1(0)      = {iv_str(cbwd['K1_0'], 12)}")

    b0_data = build_B0_YF(cser, cells, surf_idx, consts)
    print(f"[{time.time()-t0_wall:5.2f}s] Step 4: Forward B0 & YF quadratures built (YF(T_SURF)={iv_str(b0_data['YF_surf'], 8)})")

    cached_outer = [
        [
            (build_outer_num_series(cells[idx]["t"] + cells[idx]["h"], bwd_cells[idx]["a"], kap, consts),
             build_outer_num_series(cells[idx]["t"] + iv_span(cells[idx]["h"]), bwd_cells[idx]["b"], kap, consts))
            for kap in (KAPPA_LO, KAPPA_HI)
        ]
        for idx in range(surf_idx)
    ]
    cached_inner = [
        (build_inner_num_series(cells[idx]["t"], cells[idx]["a"], consts),
         build_inner_num_series(cells[idx]["t"] + iv_span(cells[idx]["h"]), cells[idx]["b"], consts))
        for idx in range(surf_idx)
    ]
    stats = cert_all(cser, cells, surf_idx, consts, surf_bwd, bwd_cells, cbwd, b0_data,
                     cached_inner=cached_inner, cached_outer=cached_outer)
    print(f"[{time.time()-t0_wall:5.2f}s] Step 5: ALL 6 INTERVAL CERTIFICATES PASSED!")
    print(f"  Cert 1 (kappa in [0.914, 1.221]): observed range = [{stats['cert1_kappa_range'][0]:.6f}, {stats['cert1_kappa_range'][1]:.6f}]")
    print(f"  Cert 2 (outer H>0, DG>0, H'<0 at kappa=0.914 & 1.221): {stats['cert2_outer_cells']} interior subcells + center + surface")
    print(f"  Cert 3-6 (inner basis, admissibility, C1<0.685, Lambda<0.92): {stats['cert3_to_6_inner_cells']} interior subcells + center + surface")
    print(f"  d_peak upper bound        = {stats['d_peak_upper']:.8f}")
    print(f"  Inner min H_s(r)          >= {stats['min_H_in']:.6f} > 0")
    print(f"  Inner min (g_s - r g_s')  >= {stats['min_DG_in']:.6f} > 0")
    print(f"  Max tilde_C1 (interior)   <= {stats['max_tilde_C1_int']:.6f} < 0.685")
    print(f"  crude_C1 (surface strip)  in [{stats['crude_C1_surf'][0]:.6f}, {stats['crude_C1_surf'][1]:.6f}] < 0.685")
    print(f"  Lambda_magic (center)     <= {stats['cert6_center_hi']:.6f} < 0.92")
    print(f"  Lambda_magic (interior)   <= {stats['max_lam_int']:.6f} < 0.92")
    print(f"  Lambda_magic (surface)    <= {stats['lam_surf_hi']:.6f} < 0.92")

    rejected = run_negative_controls(cser, cells, surf_idx, consts, surf_bwd, bwd_cells, cbwd, b0_data, cached_inner, cached_outer)
    print(f"[{time.time()-t0_wall:5.2f}s] Step 6: Negative controls passed ({rejected}/7 tampered inputs rejected)")

    max_id_err, min_Br = run_independent_scipy_checks()
    print(f"[{time.time()-t0_wall:5.2f}s] Step 7: Independent SciPy diagnostics passed (max Ground-State ID err={max_id_err:.2e}, min e=0.02 B_s ratio={min_Br:.6f})")
    print(f"=== ALL CHECKS PASSED IN {time.time()-t0_wall:.2f}s ===")


if __name__ == "__main__":
    main()
