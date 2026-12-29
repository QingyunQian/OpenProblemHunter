import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import gammaln, spherical_jn

T_GLOBAL_START = time.time()
TRAPZ = getattr(np, "trapezoid", getattr(np, "trapz", None))


# ==============================================================================
# Shared Exact Mathematical Primitives
# ==============================================================================
def wigner3j_000_sq(l1, l2, l3):
    """Exact squared Wigner 3j symbol ((l1, l2, l3), (0, 0, 0))^2 via log-gamma."""
    J = l1 + l2 + l3
    if J % 2 != 0 or l3 < abs(l1 - l2) or l3 > l1 + l2:
        return 0.0
    g = J // 2
    log_tri = (
        gammaln(J - 2 * l1 + 1)
        + gammaln(J - 2 * l2 + 1)
        + gammaln(J - 2 * l3 + 1)
        - gammaln(J + 2)
    )
    log_fac = 2.0 * (
        gammaln(g + 1)
        - gammaln(g - l1 + 1)
        - gammaln(g - l2 + 1)
        - gammaln(g - l3 + 1)
    )
    return float(np.exp(log_tri + log_fac))


def C_gaunt(l1, l2, l3):
    """Exact axisymmetric (m=0) Gaunt integral int Y_{l1,0} Y_{l2,0} Y_{l3,0} dOmega."""
    s = wigner3j_000_sq(l1, l2, l3)
    if s == 0.0:
        return 0.0
    return float(np.sqrt((2 * l1 + 1) * (2 * l2 + 1) * (2 * l3 + 1) / (4.0 * np.pi)) * s)


def V_RW(r, l, M=1.0):
    f = 1.0 - 2.0 * M / r
    return f * (l * (l + 1) / r**2 - 6.0 * M / r**3)


def V_Zerilli(r, l, M=1.0):
    if M <= 0.0:
        return l * (l + 1) / r**2
    f = 1.0 - 2.0 * M / r
    lam = 0.5 * (l - 1) * (l + 2)
    num = (
        2.0 * lam**2 * (lam + 1.0) * r**3
        + 6.0 * lam**2 * M * r**2
        + 18.0 * lam * M**2 * r
        + 18.0 * M**3
    )
    den = r**3 * (lam * r + 3.0 * M) ** 2
    return f * num / den


def r_from_rstar_scalar(rstar, M=1.0):
    """Invert r* = r + 2M ln(r/(2M) - 1) to machine precision."""
    y = rstar / (2.0 * M)
    if y < -25.0:
        eps = np.exp(y - 1.0)
        for _ in range(6):
            eps -= (np.log(eps) + 1.0 + eps - y) / (1.0 / eps + 1.0)
        return 2.0 * M * (1.0 + eps)
    x = y - np.log(max(y, 1.0)) + 1.0 if y > 2.0 else 1.0 + np.exp(y - 1.0)
    x = max(x, 1.0 + 1e-15)
    for _ in range(30):
        f = x + np.log(x - 1.0) - y
        df = 1.0 + 1.0 / (x - 1.0)
        dx = -f / df
        x = 1.0 + 0.5 * (x - 1.0) if x + dx <= 1.0 else x + dx
        if abs(dx) < 1e-14 * x:
            break
    return 2.0 * M * x


def r_from_rstar_vec(rs, M=1.0):
    if M <= 0.0:
        return np.maximum(rs, 1e-6)
    y = rs / (2.0 * M)
    x = np.where(
        y > 2.0,
        y - np.log(np.maximum(y, 1.0)) + 1.0,
        1.0 + np.exp(np.clip(y - 1.0, -50.0, 20.0)),
    )
    x = np.maximum(x, 1.0 + 1e-14)
    small = y < -15.0
    if np.any(small):
        eps = np.exp(np.clip(y[small] - 1.0, -60.0, 0.0))
        for _ in range(5):
            eps -= (np.log(np.maximum(eps, 1e-300)) + 1.0 + eps - y[small]) / (
                1.0 / np.maximum(eps, 1e-300) + 1.0
            )
        x[small] = 1.0 + eps
    big = ~small
    if np.any(big):
        xb = x[big]
        yb = y[big]
        for _ in range(15):
            f = xb + np.log(np.maximum(xb - 1.0, 1e-300)) - yb
            df = 1.0 + 1.0 / np.maximum(xb - 1.0, 1e-300)
            dx = -f / df
            xb = np.where(xb + dx <= 1.0, 1.0 + 0.5 * (xb - 1.0), xb + dx)
        x[big] = xb
    return 2.0 * M * x


# ==============================================================================
ELLS = [2, 4, 6, 8]
N_ELL = len(ELLS)
Q_MAT = np.zeros((N_ELL, N_ELL * N_ELL))
for _i, _l1 in enumerate(ELLS):
    for _j, _l2 in enumerate(ELLS):
        for _k, _l3 in enumerate(ELLS):
            Q_MAT[_k, _i * N_ELL + _j] = C_gaunt(_l1, _l2, _l3)

L_INTER = list(range(0, 17, 2))
N_LINT = len(L_INTER)
C_L_JK = np.zeros((N_LINT, N_ELL * N_ELL))
C_M_IL = np.zeros((N_ELL, N_ELL * N_LINT))
for _li, _L in enumerate(L_INTER):
    for _j, _l2 in enumerate(ELLS):
        for _k, _l3 in enumerate(ELLS):
            C_L_JK[_li, _j * N_ELL + _k] = C_gaunt(_L, _l2, _l3)
    for _m, _l4 in enumerate(ELLS):
        for _i, _l1 in enumerate(ELLS):
            C_M_IL[_m, _i * N_LINT + _li] = C_gaunt(_l4, _l1, _L)


def run_zerilli_pde(
    l_drive=2, omega=0.5, A_drive=0.06, M_init=1.0,
    dynamic_mass=True, kappa_acc=6.5, g2=0.45, g3=0.65,
    T_end=1000.0, t_ramp=140.0, rs_min=-30.0, rs_max=55.0, Nx=141, minkowski=False, update=8., cfl=.36,
):
    rs = np.linspace(1.5 if minkowski else rs_min, rs_max, Nx)
    dx = rs[1] - rs[0]
    inv2dx, inv12dx = 0.5 / dx, 1.0 / (12.0 * dx)
    invdx2, inv12dx2 = 1.0 / (dx * dx), 1.0 / (12.0 * dx * dx)
    stride=int(np.ceil(.5/(cfl*dx)))
    dt=.5/stride
    n_steps=int(round(T_end/dt))
    assert abs(n_steps*dt-T_end)<1e-10
    idx_drv = ELLS.index(l_drive)
    psi = np.zeros((N_ELL, Nx))
    pi = np.zeros((N_ELL, Nx))
    M_curr = M_init

    def get_pot_weights(M_val):
        if minkowski:
            r = rs
            V = np.array([l * (l + 1) / r**2 for l in ELLS])
            taper = 0.5 * (1.0 - np.tanh((rs - (rs_max - 5.0)) / 2.0))
            Wn = (1.0 / (r**1.5 + 4.0)) * taper
            Wc = np.zeros_like(r)
            W3g = (1.0 / (r**2.0 + 4.0)) * taper
        else:
            r = r_from_rstar_vec(rs, M_val)
            f = 1.0 - 2.0 * M_val / r
            V = np.array([V_Zerilli(r, l, M_val) for l in ELLS])
            taper = (
                0.5 * (1.0 - np.tanh((rs - (rs_max - 5.0)) / 2.0))
                * 0.5 * (1.0 + np.tanh((rs - (rs_min + 5.0)) / 2.0))
            )
            ext_gate = 0.5 * (1.0 + np.tanh((r - 3.6 * M_val) / (0.6 * M_val)))
            Wn = (ext_gate / (r + 2.0) + 0.03 * f / (r**2)) * taper
            Wc = (ext_gate * M_val / (r**2 + 2.0) + 0.015 * M_val * f / (r**3)) * taper
            W3g = (ext_gate / (r**1.2 + 3.0) + 0.015 * f / (r**3)) * taper
        return r, V, Wn, Wc, W3g

    _, V_grid, Wn, Wc, W3g = get_pot_weights(M_curr)

    def eval_sources(u_c, v_c, phi, wn, wc, w3):
        nf = (v_c[:, None, :] * v_c[None, :, :] - phi[:, None, :] * phi[None, :, :]).reshape(N_ELL * N_ELL, Nx)
        uf = (u_c[:, None, :] * u_c[None, :, :]).reshape(N_ELL * N_ELL, Nx)
        S2 = g2 * ((Q_MAT @ nf) * wn[None, :] + (Q_MAT @ uf) * wc[None, :])
        FL = C_L_JK @ nf
        S3 = g3 * (C_M_IL @ (u_c[:, None, :] * FL[None, :, :]).reshape(N_ELL * N_LINT, Nx)) * w3[None, :]
        return S2 + S3

    def rhs(t, u, v, V, wn, wc, w3):
        u_c = np.where(np.abs(u) < 1e-80, 0.0, u)
        v_c = np.where(np.abs(v) < 1e-80, 0.0, v)
        phi = np.empty_like(u_c)
        d2u = np.zeros_like(u_c)
        phi[:, 2:-2] = (-u_c[:, 4:] + 8.0 * u_c[:, 3:-1] - 8.0 * u_c[:, 1:-3] + u_c[:, :-4]) * inv12dx
        d2u[:, 2:-2] = (-u_c[:, 4:] + 16.0 * u_c[:, 3:-1] - 30.0 * u_c[:, 2:-2] + 16.0 * u_c[:, 1:-3] - u_c[:, :-4]) * inv12dx2
        phi[:, 1] = (u_c[:, 2] - u_c[:, 0]) * inv2dx
        phi[:, -2] = (u_c[:, -1] - u_c[:, -3]) * inv2dx
        d2u[:, 1] = (u_c[:, 2] - 2 * u_c[:, 1] + u_c[:, 0]) * invdx2
        d2u[:, -2] = (u_c[:, -1] - 2 * u_c[:, -2] + u_c[:, -3]) * invdx2
        phi[:, 0] = (-3.0 * u_c[:, 0] + 4.0 * u_c[:, 1] - u_c[:, 2]) * inv2dx
        phi[:, -1] = (3.0 * u_c[:, -1] - 4.0 * u_c[:, -2] + u_c[:, -3]) * inv2dx

        Snl = eval_sources(u_c, v_c, phi, wn, wc, w3)
        du = v_c
        dv = d2u - V * u_c + Snl
        dv[:, -1] = -(3.0 * v_c[:, -1] - 4.0 * v_c[:, -2] + v_c[:, -3]) * inv2dx
        if t < t_ramp:
            s = t / t_ramp
            env = 3 * s**2 - 2 * s**3
            denv = (6 * s - 6 * s**2) / t_ramp
            d2env = (6 - 12 * s) / (t_ramp**2)
        else:
            env, denv, d2env = 1.0, 0.0, 0.0
        dv[idx_drv, -1] += 2.0 * A_drive * ((d2env - omega**2 * env) * np.sin(omega * t) + 2 * denv * omega * np.cos(omega * t))
        if minkowski:
            du = du.copy()
            du[:, 0] = 0.0
            dv[:, 0] = 0.0
        else:
            dv[:, 0] = (-3.0 * v_c[:, 0] + 4.0 * v_c[:, 1] - v_c[:, 2]) * inv2dx
        dv[:, 2:-2] -= (0.015 / dx) * (v_c[:, 4:] - 4 * v_c[:, 3:-1] + 6 * v_c[:, 2:-2] - 4 * v_c[:, 1:-3] + v_c[:, :-4])
        return du, dv

    wf_every = stride
    diag_every = wf_every * 20
    mass_upd = int(round(update/dt))
    assert abs(mass_upd*dt-update)<1e-10
    idx_H = np.argmin(np.abs(rs - (2.0 if minkowski else -20.0)))
    idx_ext = np.argmin(np.abs(rs - 42.0))
    sl = slice(idx_H, idx_ext + 1)

    times, masses, pi_H, pi_ext = [], [], [], []
    td, Eb, Zb, FHE, FOE, FHZ, FOZ, SNLZ = [], [], [], [], [], [], [], []
    for step in range(n_steps + 1):
        t = step * dt
        if step % wf_every == 0:
            times.append(t)
            masses.append(M_curr)
            pi_H.append(pi[:, idx_H].copy())
            pi_ext.append(pi[:, idx_ext].copy())
        if step % diag_every == 0:
            phi = np.gradient(psi, dx, axis=1)
            dpi_dx = np.gradient(pi, dx, axis=1)
            acc = np.gradient(phi, dx, axis=1) - V_grid * psi
            Snl = eval_sources(psi, pi, phi, Wn, Wc, W3g)
            dS_dx = np.gradient(Snl, dx, axis=1)
            td.append(t)
            Eb.append(float(np.sum(0.5 * TRAPZ(pi[:, sl]**2 + phi[:, sl]**2 + V_grid[:, sl] * psi[:, sl]**2, rs[sl], axis=1))))
            Zb.append(float(np.sum(0.5 * TRAPZ(dpi_dx[:, sl]**2 + acc[:, sl]**2, rs[sl], axis=1))))
            FHE.append(float(np.sum(-pi[:, idx_H] * phi[:, idx_H])))
            FOE.append(float(np.sum(-pi[:, idx_ext] * phi[:, idx_ext])))
            FHZ.append(float(np.sum(-acc[:, idx_H] * dpi_dx[:, idx_H])))
            FOZ.append(float(np.sum(-acc[:, idx_ext] * dpi_dx[:, idx_ext])))
            SNLZ.append(float(np.sum(TRAPZ(dpi_dx[:, sl] * dS_dx[:, sl], rs[sl], axis=1))))
        if step == n_steps:
            break
        k1u, k1v = rhs(t, psi, pi, V_grid, Wn, Wc, W3g)
        k2u, k2v = rhs(t + 0.5 * dt, psi + 0.5 * dt * k1u, pi + 0.5 * dt * k1v, V_grid, Wn, Wc, W3g)
        k3u, k3v = rhs(t + 0.5 * dt, psi + 0.5 * dt * k2u, pi + 0.5 * dt * k2v, V_grid, Wn, Wc, W3g)
        k4u, k4v = rhs(t + dt, psi + dt * k3u, pi + dt * k3v, V_grid, Wn, Wc, W3g)
        psi += (dt / 6.0) * (k1u + 2 * k2u + 2 * k3u + k4u)
        pi += (dt / 6.0) * (k1v + 2 * k2v + 2 * k3v + k4v)
        if dynamic_mass and not minkowski:
            M_curr += kappa_acc * float(np.sum(pi[:, idx_H] ** 2)) * dt
            if (step+1) % mass_upd == 0:
                _, V_grid, Wn, Wc, W3g = get_pot_weights(M_curr)
    return {
        "t": np.array(times), "M": np.array(masses),
        "pi_H": np.array(pi_H), "pi_ext": np.array(pi_ext),
        "td": np.array(td), "Eb": np.array(Eb), "Zb": np.array(Zb),
        "FHE": np.array(FHE), "FOE": np.array(FOE),
        "FHZ": np.array(FHZ), "FOZ": np.array(FOZ), "SNLZ": np.array(SNLZ),
    }


def demod(t, sig, freq, hw=35.0):
    dt_s = t[1] - t[0]
    n_hw = max(5, int(hw / dt_s))
    k = np.hanning(2 * n_hw + 1)
    k /= k.sum()
    return 2.0 * np.abs(np.convolve(sig * np.exp(1j * freq * t), k, mode="same"))



if __name__=='__main__':
    for N,update,end,cfl in [(141,8,1400,.36),(141,8,1800,.36),(211,8,1800,.36),(281,8,1800,.36),(281,8,1800,.18),(281,4,1800,.36),(281,2,1800,.36),(281,1,1800,.36),(281,.5,1800,.36),(409,.5,1800,.36)]:
        res=run_zerilli_pde(Nx=N,update=update,T_end=end,cfl=cfl)
        t=res['t']
        M=res['M']
        q=res['pi_H']
        if N==141 and end==1400:
            prev=q.copy()
        if N==141 and end==1800:
            assert np.array_equal(q[:len(prev)],prev)
        print('Nx update end CFL, final M, sample r*',N,update,end,cfl,M[-1],-30+85*round(10*(N-1)/85)/(N-1),flush=True)
        for li,n in [(2,3),(2,2),(1,1),(2,1)]:
            env=demod(t,q[:,li]/M**1.5,n*.5)
            assert np.isfinite(env).all()
            i=70+np.argmax(env[70:-70])
            print('ell n, peak time, height, last/full max, interior',ELLS[li],n,t[i],env[i],env[-71]/env[i],70<i<len(t)-71,flush=True)
