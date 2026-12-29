from __future__ import annotations

import math
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root
import sympy as sp
import mpmath as mp

mp.mp.dps = 25


# =============================================================================
# SHARED NUMERICAL KERNELS (EXTERIOR SCHWARZSCHILD + INTERIOR AdS4)
# =============================================================================
def exterior_Lp_vec(
    w_arr: np.ndarray,
    l: int,
    R: float = 2.25,
    M: float = 1.0,
    parity: str = "polar",
    n_steps: int = 240,
    romberg3: bool = False,
) -> np.ndarray:
    """Vectorized outgoing exterior Schwarzschild logarithmic derivative
    L_+(w) = f(R) * Psi'_+(R) / Psi_+(R) via A-stable implicit midpoint +
    Richardson extrapolation on the factored envelope Psi = exp(i*w*r_*) A,
    initialized with 3-term WKB outgoing asymptotics.
    """
    w_arr = np.atleast_1d(np.asarray(w_arr, dtype=np.complex128))
    lam_L = float(l * (l + 1))
    lam_z = 0.5 * (lam_L - 2.0)
    r_max = max(80.0 * M, 15.0 * (l + 1) * M)

    def V_fn(r: float | np.ndarray) -> float | np.ndarray:
        f = 1.0 - 2.0 * M / r
        if parity == "axial":
            return f * (lam_L / (r * r) - 6.0 * M / (r ** 3))
        num = (
            2.0 * lam_z ** 2 * (lam_z + 1.0) * r ** 3
            + 6.0 * lam_z ** 2 * M * r ** 2
            + 18.0 * lam_z * M ** 2 * r
            + 18.0 * M ** 3
        )
        return f * num / (r ** 3 * (lam_z * r + 3.0 * M) ** 2)

    def wkb_y0(r_hi: float) -> np.ndarray:
        def s0_at(rv: float) -> np.ndarray:
            s = 1.0j * np.sqrt(w_arr * w_arr - V_fn(rv) + 0.0j)
            fl = (np.real(s) > 0.0) | ((np.abs(np.real(s)) < 1e-14) & (np.imag(s) * np.real(w_arr) < 0.0))
            return np.where(fl, -s, s)
        dr0 = 1e-3 * r_hi
        sm_ = s0_at(r_hi - dr0)
        s0_ = s0_at(r_hi)
        sp_ = s0_at(r_hi + dr0)
        sp0_ = (sp_ - sm_) / (2.0 * dr0)
        spp0_ = (sp_ - 2.0 * s0_ + sm_) / (dr0 * dr0)
        f0_ = 1.0 - 2.0 * M / r_hi
        fp0_ = 2.0 * M / (r_hi * r_hi)
        y1_ = -f0_ * sp0_ / (2.0 * s0_)
        y1p_ = -(fp0_ * sp0_ + f0_ * spp0_) / (2.0 * s0_) + f0_ * sp0_ * sp0_ / (2.0 * s0_ * s0_)
        y2_ = -(y1_ * y1_ + f0_ * y1p_) / (2.0 * s0_)
        return s0_ + y1_ + y2_

    def integrate_cn(n_st: int) -> np.ndarray:
        r_grid = np.geomspace(r_max, R, n_st + 1)
        A = np.ones_like(w_arr)
        C = (wkb_y0(r_max) - 1.0j * w_arr) * A
        w2 = 2.0j * w_arr
        for i in range(n_st):
            r0, r1 = r_grid[i], r_grid[i + 1]
            dr = r1 - r0
            rm = 0.5 * (r0 + r1)
            fm = 1.0 - 2.0 * M / rm
            Vm = V_fn(rm)
            h2 = 0.5 * dr / fm
            rhs0 = A + h2 * C
            rhs1 = h2 * Vm * A + (1.0 - h2 * w2) * C
            det = (1.0 + h2 * w2) - h2 * h2 * Vm
            A = ((1.0 + h2 * w2) * rhs0 + h2 * rhs1) / det
            C = (h2 * Vm * rhs0 + rhs1) / det
            if (i & 31) == 31:
                sc = np.maximum(np.abs(A), np.abs(C))
                A /= sc
                C /= sc
        return C / A + 1.0j * w_arr

    if romberg3:
        n_eff = min(max(n_steps, 80 * l), 900)
        L1 = integrate_cn(n_eff)
        L2 = integrate_cn(2 * n_eff)
        L4 = integrate_cn(4 * n_eff)
        R1 = (4.0 * L2 - L1) / 3.0
        R2 = (4.0 * L4 - L2) / 3.0
        return (16.0 * R2 - R1) / 15.0
    L1 = integrate_cn(n_steps)
    L2 = integrate_cn(2 * n_steps)
    return (4.0 * L2 - L1) / 3.0


def exterior_Lp_dop853(
    w: complex, l: int, R: float = 2.25, M: float = 1.0, parity: str = "polar"
) -> complex:
    """Independent reference solver using adaptive DOP853 (rtol=1e-12, atol=1e-13)."""
    lam_L = float(l * (l + 1))
    lam_z = 0.5 * (lam_L - 2.0)
    r_max = max(120.0 * M, 20.0 * (l + 1) * M)

    def V_fn(r: float) -> float:
        f = 1.0 - 2.0 * M / r
        if parity == "axial":
            return f * (lam_L / (r * r) - 6.0 * M / (r ** 3))
        num = (
            2.0 * lam_z ** 2 * (lam_z + 1.0) * r ** 3
            + 6.0 * lam_z ** 2 * M * r ** 2
            + 18.0 * lam_z * M ** 2 * r
            + 18.0 * M ** 3
        )
        return f * num / (r ** 3 * (lam_z * r + 3.0 * M) ** 2)

    def s0_at(rv: float) -> complex:
        s = 1.0j * np.sqrt(w * w - V_fn(rv) + 0.0j)
        if s.real > 0.0 or (abs(s.real) < 1e-14 and s.imag * w.real < 0.0):
            s = -s
        return complex(s)

    dr0 = 1e-3 * r_max
    sm_, s0_, sp_ = s0_at(r_max - dr0), s0_at(r_max), s0_at(r_max + dr0)
    sp0_ = (sp_ - sm_) / (2.0 * dr0)
    spp0_ = (sp_ - 2.0 * s0_ + sm_) / (dr0 * dr0)
    f0_ = 1.0 - 2.0 * M / r_max
    fp0_ = 2.0 * M / (r_max * r_max)
    y1_ = -f0_ * sp0_ / (2.0 * s0_)
    y1p_ = -(fp0_ * sp0_ + f0_ * spp0_) / (2.0 * s0_) + f0_ * sp0_ * sp0_ / (2.0 * s0_ * s0_)
    y2_ = -(y1_ * y1_ + f0_ * y1p_) / (2.0 * s0_)
    y_inf = s0_ + y1_ + y2_

    def rhs(r: float, y: np.ndarray) -> np.ndarray:
        f = 1.0 - 2.0 * M / r
        return np.array([y[1] / f, (V_fn(r) * y[0] - 2.0j * w * y[1]) / f])

    y0 = np.array([1.0 + 0.0j, y_inf - 1.0j * w], dtype=np.complex128)
    sol = solve_ivp(rhs, (r_max, R), y0, method="DOP853", rtol=1e-12, atol=1e-13)
    assert sol.success, f"DOP853 failed at w={w}, l={l}"
    return complex(sol.y[1, -1] / sol.y[0, -1] + 1.0j * w)


def interior_u_l_exact(
    w_arr: np.ndarray, l: int, R: float, M: float, k: float
) -> np.ndarray:
    """Exact regular interior AdS4 logarithmic derivative
    u_l(x_R) = (dPsi_-/dx) / Psi_- at x_R = arctan(k*R), with h_-*Psi'_-(R)/Psi_-(R) = k*u_l.
    Uses forward ladder for k*R >= 2 and unconditionally stable Miller backward
    continued-fraction recurrence for k*R < 2.
    """
    w_arr = np.atleast_1d(np.asarray(w_arr, dtype=np.complex128))
    f0 = 1.0 - 2.0 * M / R
    hm = 1.0 + (k * R) ** 2
    al0 = f0 / hm
    w_hat = w_arr / (k * math.sqrt(al0))
    xR = math.atan(k * R)
    cotx = 1.0 / (k * R)
    if k * R >= 2.0:
        z = 1.0j * w_hat * xR
        rz = np.real(z)
        u = np.empty_like(w_hat)
        small = np.abs(w_hat) < 1e-12
        u[small] = 1.0 / xR
        neg = (~small) & (rz <= 0.0)
        if np.any(neg):
            e2z = np.exp(2.0 * z[neg])
            u[neg] = -1.0j * w_hat[neg] * (1.0 + e2z) / (1.0 - e2z)
        pos = (~small) & (rz > 0.0)
        if np.any(pos):
            em2z = np.exp(-2.0 * z[pos])
            u[pos] = 1.0j * w_hat[pos] * (1.0 + em2z) / (1.0 - em2z)
        for j in range(1, l + 1):
            u = -j * cotx - (w_hat * w_hat - j * j) / (u - j * cotx)
        return u
    # Miller backward recurrence (numerically stable for small k*R and large l):
    n_top = l + max(60, int(2.5 * np.max(np.abs(w_hat))) + 20)
    u = (n_top + 1.0) * cotx + 0.0j * w_hat
    for j in range(n_top, l, -1):
        u = j * cotx - (w_hat * w_hat - j * j) / (u + j * cotx)
    return u


def eval_finite_kR_polar_det(
    w: np.ndarray,
    Lp: np.ndarray,
    um: np.ndarray,
    l: int,
    R: float,
    M: float,
    k: float,
    cs2: float | None = None,
    dg_ricci_params: tuple[float, float] | None = None,
) -> np.ndarray:
    """Exact pole-free 3x3 finite-kR isotropic polar dispersion determinant on
    [Z_+, Zhat_-, xi] for arbitrary (R, M, k, l, w).
    """
    w = np.atleast_1d(np.asarray(w, dtype=np.complex128))
    N = len(w)
    lam_L = float(l * (l + 1))
    lam_z = 0.5 * (lam_L - 2.0)
    hp = 1.0 - 2.0 * M / R
    f0 = hp
    sp_v = math.sqrt(hp)
    hm = 1.0 + (k * R) ** 2
    sm = math.sqrt(hm)
    hpp = 2.0 * M / (R * R)
    hpm = 2.0 * k * k * R
    hppp = -4.0 * M / (R ** 3)
    hppm = 2.0 * k * k
    al_m = f0 / hm
    fpp, fpm, fppp, fppm = hpp, al_m * hpm, hppp, al_m * hppm

    denom_p = lam_z * R + 3.0 * M
    Kp = (lam_z * (lam_z + 1.0) * R * R + 3.0 * lam_z * M * R + 6.0 * M * M) / (
        R * R * denom_p
    ) + Lp
    H1p_iw = -(
        (lam_z * R * R - 3.0 * lam_z * M * R - 3.0 * M * M) / (R * hp * denom_p)
        + (R / hp) * Lp
    )
    H1p = 1.0j * w * H1p_iw
    H0p = (
        (lam_L / 2.0 - 1.0 + R * hpp / 2.0 * (1.0 - R * hpp / (2.0 * hp)) - w * w * R * R / f0)
        * Kp
        + (-w * w * R * hp / f0 + lam_L / 4.0 * hpp) * H1p_iw
    ) / (lam_L / 2.0 - hp + R * hpp / 2.0)
    Kpp = (H0p - Kp) / R + (hpp / (2.0 * hp)) * Kp - (lam_L / (2.0 * R * R)) * H1p_iw
    H0pp = Kpp - (hpp / hp) * H0p - 1.0j * w / f0 * H1p

    Lm = k * um
    Km_u = (lam_L / (2.0 * R) + Lm) / sm
    H1m_u_iw = -(1.0 + R * Lm) / (hm * sm)
    H1m_u = 1.0j * w * H1m_u_iw
    H0m_u = (
        (lam_L / 2.0 - 1.0 + R * hpm / 2.0 * (1.0 - R * hpm / (2.0 * hm)) - w * w * R * R / f0)
        * Km_u
        + (-w * w * R * hm / f0 + lam_L / 4.0 * hpm) * H1m_u_iw
    ) / (lam_L / 2.0 - hm + R * hpm / 2.0)
    Kpm_u = (H0m_u - Km_u) / R + (hpm / (2.0 * hm)) * Km_u - (lam_L / (2.0 * R * R)) * H1m_u_iw
    H0pm_u = Kpm_u - (hpm / hm) * H0m_u - 1.0j * w / f0 * H1m_u

    e0 = np.array([1.0, 0.0, 0.0], dtype=np.complex128)
    e1 = np.array([0.0, 1.0, 0.0], dtype=np.complex128)
    e2 = np.array([0.0, 0.0, 1.0], dtype=np.complex128)

    dsig = (
        (H0p * sp_v / R - Kpp * sp_v)[:, None] * e0
        - (H0m_u * sm / R - Kpm_u * sm)[:, None] * e1
        + (
            sp_v * (-hpp / (R * sp_v) + 2.0 * sp_v / R ** 2 - lam_L / (R ** 2 * sp_v))
            - sm * (-hpm / (R * sm) + 2.0 * sm / R ** 2 - lam_L / (R ** 2 * sm))
        )
        * e2
    )
    dp = -(
        (
            H0pp * sp_v / 2.0
            + 1.0j * H1p * sp_v * w / f0
            + H0p * (fpp * sp_v / (4.0 * f0) + sp_v / (2.0 * R))
            - Kpp * sp_v / 2.0
        )[:, None]
        * e0
        - (
            H0pm_u * sm / 2.0
            + 1.0j * H1m_u * sm * w / f0
            + H0m_u * (fpm * sm / (4.0 * f0) + sm / (2.0 * R))
            - Kpm_u * sm / 2.0
        )[:, None]
        * e1
        + (
            sp_v
            * (
                -fpp * hpp / (4.0 * f0 * sp_v)
                - fppp * sp_v / (2.0 * f0)
                + w * w / (f0 * sp_v)
                + fpp ** 2 * sp_v / (2.0 * f0 ** 2)
                - hpp / (2.0 * R * sp_v)
                + sp_v / R ** 2
                - lam_L / (2.0 * R ** 2 * sp_v)
            )
            - sm
            * (
                -fpm * hpm / (4.0 * f0 * sm)
                - fppm * sm / (2.0 * f0)
                + w * w / (f0 * sm)
                + fpm ** 2 * sm / (2.0 * f0 ** 2)
                - hpm / (2.0 * R * sm)
                + sm / R ** 2
                - lam_L / (2.0 * R ** 2 * sm)
            )
        )[:, None]
        * e2
    )

    if dg_ricci_params is not None:
        alpha, beta = dg_ricci_params
        kR = k * R
        rho_g0_8 = 8.0 * np.pi * (kR + (kR - 1.0) * sm) / (12.0 * np.pi * k * R * R * sm)
        rho_s0_8 = 8.0 * np.pi / (16.0 * np.pi * k * R * R)
        sig0_p0_8 = ((3.0 * M / R - 1.0) / sp_v + 1.0 / sm) / R
        aR0 = M / (R * R * sp_v)
        J_iw = -sp_v * (
            (H1p_iw * sp_v / (2.0 * f0))[:, None] * e0
            - (H1m_u_iw * sm / (2.0 * f0))[:, None] * e1
        )
        gam_A = Kp[:, None] * e0 + (2.0 * sp_v / R) * e2
        gam_TT = H0p[:, None] * e0 - (fpp * sp_v / f0) * e2
        th_iw = -(1.0 / sp_v) * gam_A - (lam_L / (R * R * sig0_p0_8)) * J_iw
        drho_s = (2.0 * rho_s0_8 * sp_v) * th_iw
        daR = (
            (-H0pp * sp_v / 2.0 - 1.0j * H1p * sp_v * w / f0 - H0p * fpp * sp_v / (4.0 * f0))[
                :, None
            ]
            * e0
            + (
                sp_v
                * (
                    fpp * hpp / (4.0 * f0 * sp_v)
                    + fppp * sp_v / (2.0 * f0)
                    - w * w / (f0 * sp_v)
                    - fpp ** 2 * sp_v / (2.0 * f0 ** 2)
                )
            )[:, None]
            * e2
        )
        dR3 = ((lam_L - 2.0) / (R * R) - 2.0 * w * w / f0)[:, None] * gam_A - (
            lam_L / (R * R)
        ) * gam_TT
        drho_tau = -3.0 * rho_g0_8 * (
            alpha * (daR / aR0) + 0.5 * beta * (-dR3 / (2.0 / (R * R)))
        )
        r2 = dp - 0.5 * dsig + 1.5 * drho_tau - 0.5 * drho_s
    else:
        assert cs2 is not None
        r2 = dp - cs2 * dsig

    M3 = np.zeros((N, 3, 3), dtype=np.complex128)
    M3[:, 0, 0] = Kp
    M3[:, 0, 1] = -Km_u
    M3[:, 0, 2] = 2.0 * (sp_v - sm) / R
    M3[:, 1, 0] = H0p
    M3[:, 1, 1] = -H0m_u
    M3[:, 1, 2] = (fpm * sm - fpp * sp_v) / f0
    M3[:, 2, :] = r2
    return np.linalg.det(M3)



if __name__=='__main__':
    R=2.25
    for l in [2,3,4,6,10,20,41]:
        for eps,n in [(1e-4,260),(1e-5,520),(1e-6,1040)]:
            w=np.array([eps*1j])
            L=exterior_Lp_vec(w,l,n_steps=n)
            def f(x,m=0):
                k=math.sqrt(x)
                U=interior_u_l_exact(w,l,R,1.,k)
                if m==0:
                    opts=dict(dg_ricci_params=(0.,0.))
                elif m==1:
                    opts=dict(cs2=.5+1/(2*k*R*(1+1/math.sqrt(1+(k*R)**2))))
                else:opts=dict(cs2=.5)
                return eval_finite_kR_polar_det(w,L,U,l,R,1.,k,**opts).real[0]
            roots=[]
            for m in range(3):
                roots.append(brentq(lambda x:f(x,m),.03,.25,xtol=1e-12))
            print('l eps n, three-component, effective scalar, comparison shell',l,eps,n,*roots,flush=True)
            assert abs(roots[0]-roots[1])<1e-7
            if l==2:assert .057<roots[0]<.059 and .187<roots[2]<.19

# growth
    k=math.sqrt(.057)
    x=k*R
    h=math.sqrt(1+x*x)
    g=(2./3)*(1/h+1-1/x)
    stiff=.5/x
    brane=2*(h-1/3)-g-stiff
    print('8pi R(g,s,tau)',g,stiff,brane)
    assert min(g,stiff,brane)>0
    def imag(a,dop):
        w=np.array([1j*a])
        L=np.array([exterior_Lp_dop853(w[0],2)]) if dop else exterior_Lp_vec(w,2,n_steps=450)
        U=interior_u_l_exact(w,2,R,1.,k)
        return eval_finite_kR_polar_det(w,L,U,2,R,1.,k,dg_ricci_params=(0.,0.))[0].real
    roots=[]
    for dop in [False,True]:
        a,b=1e-5,.1
        print('x=.057, D(a), D(b)',imag(a,dop),imag(b,dop))
        r=brentq(imag,a,b,args=(dop,))
        roots.append(r)
        print('x=.057, DOP853?, Im(w), residual',dop,r,imag(r,dop))
    assert abs(roots[0]-roots[1])<1e-6
