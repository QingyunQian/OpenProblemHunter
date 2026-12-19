from math import log
def basis(x):
    # Reduction-of-order integral via y=1/t
    a=x*x-1
    n=4096
    j=sum(((i+.5)/(n*x))**4/(1-((i+.5)/(n*x))**2)**3 for i in range(n))/(n*x)
    return a,-15*a*j
for x,y,z in ((4,6,7),(8,11,12)):
    a,b=basis(x);c,d=basis(y);g,h=basis(z)
    det=a*d-b*c
    if not det>0:raise ArithmeticError
    u,v=3*a-7*b,3*c-7*d
    e=(u*d-v*b)/det;q=(a*v-c*u)/det
    if abs(e-3)+abs(q+7)>1e-7:raise ArithmeticError
    print("determinant, E, Q, third-shell residual",det,e,q,g*(e-3)+h*(q+7))

from math import pi,cos
def nodes(n):
    for i in range(n):
        x=cos(pi*(i+.75)/(n+.5))
        for _ in range(12):
            a,b=1.,x
            for j in range(2,n+1):
                a,b=b,((2*j-1)*x*b-(j-1)*a)/j
            d=n*(a-x*b)/(1-x*x)
            x-=b/d
        yield x,2/((1-x*x)*d*d)
def curvature(r,m,fluid,n):
    R,M,D=1.,1e-6,7.
    num=den=0.
    for x,w in nodes(n):
        u=-3*m*(r*D)**2/(D*D+r*r-2*r*D*x)**2.5
        a,b,c,d,e,f=1.,x,0.,1.,0.,0.
        for l in range(2,19):
            a,b,c,d,e,f=b,((2*l-1)*x*b-(l-1)*a)/l,d,((2*l-1)*(b+x*d)-(l-1)*c)/l,f,((2*l-1)*(2*d+x*f)-(l-1)*e)/l
            gs=M/R**2
            zeta=(m*R**l/D**(l+1))/(gs-3*gs/(2*l+1))
            if fluid: u-=3*gs*zeta*(R/r)**(l+1)*f/(2*l+1)
        t=(1-x*x)*u/r**2
        z=3*(1-x*x)
        num+=w*t*z
        den+=w*z*z
    return 2*r*r*num/den
def fit(r,y):
    a,b,c=[z*z for z in r]
    d,e,f=[-3/z**3 for z in r]
    u,v,w=y
    E=(u*e-v*d)/(a*e-b*d)
    Q=(a*v-b*u)/(a*e-b*d)
    return -Q/E,abs(w-c*E-f*Q)/abs(w),E
for r in [(1.2,1.6,2.),(1.5,2.3,2.7),(1.2,2.7,1.6)]:
    for m in [1e-7,1e-9]:
        for fluid in (False,True):
            for n in (24,48):
                lam,res,E=fit(r,[curvature(x,m,fluid,n) for x in r])
                if max(abs(lam-.5*fluid),res,abs(E/(-2*m/343)-1))>1e-9:raise ArithmeticError
            print(r,m,fluid,"lambda %.10g residual %.3g"%(lam,res))
    print("nonresponsive + r^4",r,"lambda %.8g residual %.6g"%fit(r,[x*x+.001*x**4 for x in r])[:2])

# ==============================================================================
# Relativistic static tidally perturbed TOV star (n=1 polytrope, C=0.15, 0.18)
# and perturbed Schwarzschild exterior (k_2 = 0) using proper-distance screens,
# 4D Regge-Wheeler Weyl electric curvature, and Schwarzschild A/B columns.
# ==============================================================================
from math import sqrt, sin

def basis_exact(r, M):
    X = r / M - 1.0
    A = M * M * (X * X - 1.0)
    B = (15.0 / (16.0 * M ** 3)) * (
        3.0 * (X * X - 1.0) * log((X - 1.0) / (X + 1.0))
        + (6.0 * X ** 3 - 10.0 * X) / (X * X - 1.0)
    )
    return A, B

def basis_dAB(r, M):
    X = r / M - 1.0
    A, B = basis_exact(r, M)
    dA = 2.0 * M * X
    dB_dX = (15.0 / (16.0 * M ** 3)) * (
        6.0 * X * log((X - 1.0) / (X + 1.0))
        + 6.0
        + (18.0 * X * X - 10.0) / (X * X - 1.0)
        - 2.0 * X * (6.0 * X ** 3 - 10.0 * X) / ((X * X - 1.0) ** 2)
    )
    return A, B, dA, dB_dX / M

def k2_hinderer_eq23(C, y):
    num = (8.0 / 5.0) * (C ** 5) * ((1.0 - 2.0 * C) ** 2) * (2.0 + 2.0 * C * (y - 1.0) - y)
    den = (
        2.0 * C * (6.0 - 3.0 * y + 3.0 * C * (5.0 * y - 8.0))
        + 4.0 * (C ** 3) * (13.0 - 11.0 * y + C * (3.0 * y - 2.0) + 2.0 * (C ** 2) * (1.0 + y))
        + 3.0 * ((1.0 - 2.0 * C) ** 2) * (2.0 - y + 2.0 * C * (y - 1.0)) * log(1.0 - 2.0 * C)
    )
    return num / den

def eos_n1(p, K_eos=100.0):
    if p <= 0.0:
        return 0.0, 0.0
    rho0 = sqrt(p / K_eos)
    eps = rho0 + p
    deps_dp = 1.0 + 1.0 / (2.0 * sqrt(K_eos * p))
    return eps, deps_dp

def integrate_tov_and_H(rho_c, dr=1e-2, K_eos=100.0):
    # Evolve rest-mass density rho0 directly so p = K*rho0^2, eps = rho0 + K*rho0^2,
    # and (eps+p)*deps/dp = (1 + K*rho0)*(rho0 + 1/(2K)) are completely smooth at rho0 = 0!
    p_c = K_eos * rho_c * rho_c
    eps_c = rho_c + p_c
    ep_depsdp_c = (1.0 + K_eos * rho_c) * (rho_c + 0.5 / K_eos)
    r0 = 1e-4
    m = (4.0 / 3.0) * pi * eps_c * (r0 ** 3)
    # dp/dr = 2*K*rho0*drho0/dr => drho0/dr = -(1+K*rho0)*(m + 4*pi*r^3*p)/(2*K*r^2*f)
    rho0 = rho_c - (1.0 / (3.0 * K_eos)) * pi * (1.0 + K_eos * rho_c) * (eps_c + 3.0 * p_c) * (r0 ** 2)
    ell = r0
    c2 = -(2.0 * pi / 7.0) * (eps_c / 3.0 + 11.0 * p_c + ep_depsdp_c)
    H = r0 * r0 * (1.0 + c2 * r0 * r0)
    dH = 2.0 * r0 * (1.0 + 2.0 * c2 * r0 * r0)
    d_ell_int = 0.0

    def rhs(r, state):
        mm, r0v, ee_l, hh, dhh, dli = state
        rv = max(r0v, 0.0)
        pp = K_eos * rv * rv
        eps = rv + pp
        ep_depsdp = (1.0 + K_eos * rv) * (rv + 0.5 / K_eos)
        f = 1.0 - 2.0 * mm / r
        dm = 4.0 * pi * r * r * eps
        dr0 = -(1.0 + K_eos * rv) * (mm + 4.0 * pi * (r ** 3) * pp) / (2.0 * K_eos * r * r * f)
        dnu = 2.0 * (mm + 4.0 * pi * (r ** 3) * pp) / (r * r * f)
        dell = 1.0 / sqrt(f)
        c1 = 2.0 / r + (2.0 * mm / (r * r) + 4.0 * pi * r * (pp - eps)) / f
        c0 = -6.0 / (r * r * f) + 4.0 * pi * (5.0 * eps + 9.0 * pp + ep_depsdp) / f - dnu * dnu
        ddhh = -c1 * dhh - c0 * hh
        return (dm, dr0, dell, dhh, ddhh, hh / sqrt(f))

    def rk4_step(r, st, h):
        k1 = rhs(r, st)
        k2 = rhs(r + 0.5 * h, tuple(s + 0.5 * h * k for s, k in zip(st, k1)))
        k3 = rhs(r + 0.5 * h, tuple(s + 0.5 * h * k for s, k in zip(st, k2)))
        k4 = rhs(r + h, tuple(s + h * k for s, k in zip(st, k3)))
        return tuple(s + (h / 6.0) * (a + 2.0 * b + 2.0 * c + d) for s, a, b, c, d in zip(st, k1, k2, k3, k4))

    r = r0
    st = (m, rho0, ell, H, dH, d_ell_int)
    while r < 0.02:
        h = min(1e-3, 0.02 - r)
        st = rk4_step(r, st, h)
        r += h
    while st[1] > 0.0 and r < 40.0:
        nxt = rk4_step(r, st, dr)
        if nxt[1] <= 0.0:
            lo, hi = 0.0, dr
            for _ in range(52):
                mid = 0.5 * (lo + hi)
                sm = rk4_step(r, st, mid)
                if sm[1] > 0.0:
                    lo = mid
                else:
                    hi = mid
            h_fin = lo
            st = rk4_step(r, st, h_fin)
            r += h_fin
            break
        st = nxt
        r += dr
    M, _, ell_R, H_R, dH_R, dli_R = st
    C = M / r
    y = r * dH_R / H_R
    k2 = k2_hinderer_eq23(C, y)
    lam = (2.0 / 3.0) * k2 * (r ** 5)
    return dict(M=M, R=r, C=C, y=y, k2=k2, lam=lam, ell_R=ell_R, H_R=H_R, dH_R=dH_R, dli_R=dli_R)

def solve_rho_c_for_C(C_target, dr=2e-2):
    lo, hi = 0.0004, 0.0030
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        res = integrate_tov_and_H(mid, dr=dr)
        if res["C"] < C_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def vac_K(r, M, H, dH):
    return (M * M * r * dH + M * M * H - 0.5 * M * r * r * dH + M * r * H - r * r * H) / (r * (2.0 * M - r))

def vac_H_dH(r, M, cE, cQ):
    A, B, dA, dB = basis_dAB(r, M)
    return cE * A + cQ * B, cE * dA + cQ * dB

def proper_dist_vac(r, R, M, ell_R):
    # Exact integral of (1 - 2M/r')^(-1/2) from R to r using midpoint+Simpson or antiderivative
    def F_pd(x):
        return sqrt(x * (x - 2.0 * M)) + 2.0 * M * log(sqrt(x) + sqrt(x - 2.0 * M))
    return ell_R + F_pd(r) - F_pd(R)

def metric_4d(r, th, M, cE, cQ, eps):
    f = 1.0 - 2.0 * M / r
    P2 = 0.5 * (3.0 * cos(th) ** 2 - 1.0)
    H, dH = vac_H_dH(r, M, cE, cQ)
    K = vac_K(r, M, H, dH)
    s2 = sin(th) ** 2
    g00 = -f * (1.0 + eps * H * P2)
    g11 = (1.0 / f) * (1.0 - eps * H * P2)
    g22 = r * r * (1.0 - eps * K * P2)
    g33 = r * r * s2 * (1.0 - eps * K * P2)
    return (g00, g11, g22, g33)

def weyl_diff_and_ricci(r, th, M, cE, cQ, eps):
    """Evaluate 4D orthonormal (E_thth - E_phph) and max vacuum |R_ab| directly from metric_4d by 4th-order FD."""
    hr = 2.5e-3 * r
    ht = 2.5e-3 * min(th, pi - th)
    def christoffel(rv, tv):
        g = metric_4d(rv, tv, M, cE, cQ, eps)
        # 4th-order central derivatives wrt r (1) and th (2)
        gm2r = metric_4d(rv - 2*hr, tv, M, cE, cQ, eps)
        gm1r = metric_4d(rv - hr, tv, M, cE, cQ, eps)
        gp1r = metric_4d(rv + hr, tv, M, cE, cQ, eps)
        gp2r = metric_4d(rv + 2*hr, tv, M, cE, cQ, eps)
        dgr = tuple((gm2r[i] - 8*gm1r[i] + 8*gp1r[i] - gp2r[i]) / (12.0 * hr) for i in range(4))
        gm2t = metric_4d(rv, tv - 2*ht, M, cE, cQ, eps)
        gm1t = metric_4d(rv, tv - ht, M, cE, cQ, eps)
        gp1t = metric_4d(rv, tv + ht, M, cE, cQ, eps)
        gp2t = metric_4d(rv, tv + 2*ht, M, cE, cQ, eps)
        dgt = tuple((gm2t[i] - 8*gm1t[i] + 8*gp1t[i] - gp2t[i]) / (12.0 * ht) for i in range(4))
        dg = ((0.0,)*4, dgr, dgt, (0.0,)*4)
        G = [[[0.0]*4 for _ in range(4)] for _ in range(4)]
        for mu in range(4):
            invg = 1.0 / g[mu]
            for a in range(4):
                for b in range(4):
                    s = 0.0
                    if a == mu: s += dg[b][mu]
                    if b == mu: s += dg[a][mu]
                    if a == b: s -= dg[mu][a]
                    G[mu][a][b] = 0.5 * invg * s
        return g, G

    g0, G0 = christoffel(r, th)
    # 4th-order central derivatives of G wrt r and th
    _, Grm2 = christoffel(r - 2*hr, th); _, Grm1 = christoffel(r - hr, th)
    _, Grp1 = christoffel(r + hr, th);   _, Grp2 = christoffel(r + 2*hr, th)
    _, Gtm2 = christoffel(r, th - 2*ht); _, Gtm1 = christoffel(r, th - ht)
    _, Gtp1 = christoffel(r, th + ht);   _, Gtp2 = christoffel(r, th + 2*ht)
    def dG(c, mu, a, b):
        if c == 1:
            return (Grm2[mu][a][b] - 8*Grm1[mu][a][b] + 8*Grp1[mu][a][b] - Grp2[mu][a][b]) / (12.0 * hr)
        if c == 2:
            return (Gtm2[mu][a][b] - 8*Gtm1[mu][a][b] + 8*Gtp1[mu][a][b] - Gtp2[mu][a][b]) / (12.0 * ht)
        return 0.0
    def R_down(a, b, c, d):
        val = dG(c, a, b, d) - dG(d, a, b, c)
        for e in range(4):
            val += G0[a][c][e] * G0[e][b][d] - G0[a][d][e] * G0[e][b][c]
        return g0[a] * val
    E22 = R_down(2, 0, 2, 0) / ((-g0[0]) * g0[2])
    E33 = R_down(3, 0, 3, 0) / ((-g0[0]) * g0[3])
    # Vacuum Ricci check (orthonormal-scaled diagonal + R_12)
    def ric(b, d):
        s = 0.0
        for a in range(4):
            s += dG(a, a, b, d) - dG(d, a, b, a)
            for e in range(4):
                s += G0[a][a][e] * G0[e][b][d] - G0[a][d][e] * G0[e][b][a]
        return s
    ric_max = max(
        abs(ric(0, 0) / g0[0]),
        abs(ric(1, 1) / g0[1]),
        abs(ric(2, 2) / g0[2]),
        abs(ric(3, 3) / g0[3]),
        abs(ric(1, 2) / sqrt(abs(g0[1] * g0[2]))),
    )
    return E22 - E33, ric_max

def fit_AB(rs, vals, M):
    a = [basis_exact(rv, M)[0] for rv in rs]
    b = [basis_exact(rv, M)[1] for rv in rs]
    det = a[0] * b[1] - b[0] * a[1]
    E = (vals[0] * b[1] - vals[1] * b[0]) / det
    Q = (a[0] * vals[1] - a[1] * vals[0]) / det
    lam = -Q / E
    res3 = abs(vals[2] - (a[2] * E + b[2] * Q)) / abs(vals[2])
    return lam, res3, E, Q

def fit_newt(rs, vals):
    a = [rv * rv for rv in rs]
    b = [-3.0 / (rv ** 3) for rv in rs]
    det = a[0] * b[1] - b[0] * a[1]
    E = (vals[0] * b[1] - vals[1] * b[0]) / det
    Q = (a[0] * vals[1] - a[1] * vals[0]) / det
    lam = -Q / E
    res3 = abs(vals[2] - (a[2] * E + b[2] * Q)) / abs(vals[2])
    return lam, res3

# Cross-check exact closed-form B(r) against quadrature basis(X)
for Xtest in (4.0, 6.0, 8.0, 11.0):
    a_q, b_q = basis(Xtest)
    a_e, b_e = basis_exact(Xtest + 1.0, 1.0)
    if max(abs(a_q - a_e), abs(b_q - b_e) / abs(b_e)) > 1e-7:
        raise ArithmeticError("B(r) exact vs quadrature mismatch")
print("\n=== RELATIVISTIC TOV + SCHWARZSCHILD EXTERIOR PROPER-DISTANCE SCREEN TESTS ===")
print("Exact closed-form B(r) matches reduction-of-order quadrature (< 1e-7 rel): PASS")

from math import acos
for C_tgt in (0.15, 0.18):
    rho_c = solve_rho_c_for_C(C_tgt, dr=2e-2)
    sol_c = integrate_tov_and_H(rho_c, dr=1e-2)
    sol_f = integrate_tov_and_H(rho_c, dr=5e-3)
    conv_err = max(abs(sol_f[k] - sol_c[k]) / abs(sol_f[k]) for k in ("M", "R", "y", "k2", "lam"))
    if conv_err > 1e-7:
        raise ArithmeticError(f"TOV convergence too large: {conv_err}")
    M, R, lam_H = sol_f["M"], sol_f["R"], sol_f["lam"]
    cE = 1.0 / (R * R)  # normalize dimensionless tidal strength eps*H ~ O(eps) on screens!
    cQ = -lam_H * cE
    # Verify interior H matches exterior A - lam_H B at r = R!
    Hr_ext, dHr_ext = vac_H_dH(R, M, cE, cQ)
    match_err = abs((R * dHr_ext / Hr_ext) - sol_f["y"]) / abs(sol_f["y"])
    if match_err > 1e-11:
        raise ArithmeticError("H matching failed")

    rs = [1.5 * R, 2.0 * R, 2.6 * R, 3.3 * R]
    ells = [proper_dist_vac(rv, R, M, sol_f["ell_R"]) for rv in rs]
    def dli_vac(rv):
        n_q = 64
        s = 0.0
        for i in range(n_q):
            rm = R + (i + 0.5) * (rv - R) / n_q
            Hm, _ = vac_H_dH(rm, M, cE, cQ)
            s += Hm / sqrt(1.0 - 2.0 * M / rm)
        return sol_f["dli_R"] * cE * R * R / sol_f["H_R"] * (Hr_ext / (cE * R * R)) + s * (rv - R) / n_q
    drs = [0.5 * sqrt(1.0 - 2.0 * M / rv) * dli_vac(rv) for rv in rs]

    eps_fd = 1e-6
    proj_lin = []
    proj_fin = []
    ric_max_all = 0.0
    for rv, drv in zip(rs, drs):
        for n_ang in (24, 48):
            num_l = num_f = den = 0.0
            for x, w in nodes(n_ang):
                th = acos(x)
                P2 = 0.5 * (3.0 * x * x - 1.0)
                Z = 3.0 * (1.0 - x * x)
                rp_p = rv + eps_fd * drv * P2
                rp_m = rv - eps_fd * drv * P2
                tp, rmp = weyl_diff_and_ricci(rp_p, th, M, cE, cQ, +eps_fd)
                tm, rmm = weyl_diff_and_ricci(rp_m, th, M, cE, cQ, -eps_fd)
                ric_max_all = max(ric_max_all, rmp * rv * rv, rmm * rv * rv)
                t_lin = (tp - tm) / (2.0 * eps_fd * cE)
                t_fin = tp / (eps_fd * cE)
                num_l += w * t_lin * Z
                num_f += w * t_fin * Z
                den += w * Z * Z
            val_l = 2.0 * rv * rv * num_l / den
            val_f = 2.0 * rv * rv * num_f / den
        proj_lin.append(val_l)
        proj_fin.append(val_f)

    print(f"\nTOV n=1 polytrope: C={sol_f['C']:.6f}, M={M:.6f}, R={R:.6f}, y={sol_f['y']:.6f}, k2={sol_f['k2']:.8f}, lam_Hinderer={lam_H:.6f}")
    print(f"  RK4 step-halving rel err={conv_err:.2e}, max 4D vacuum r^2|R_ab|={ric_max_all:.2e} (O(eps^2) nonlinear + FD)")
    if ric_max_all > 1e-6:
        raise ArithmeticError(f"Vacuum Ricci residual too large: {ric_max_all}")
    for i1, i2, i3 in ((0, 1, 2), (0, 2, 3), (1, 2, 3), (0, 3, 1)):
        rp3 = [rs[i1], rs[i2], rs[i3]]
        lam_l, res_l, _, _ = fit_AB(rp3, [proj_lin[i1], proj_lin[i2], proj_lin[i3]], M)
        lam_f, res_f, _, _ = fit_AB(rp3, [proj_fin[i1], proj_fin[i2], proj_fin[i3]], M)
        lam_n, res_n = fit_newt(rp3, [proj_lin[i1], proj_lin[i2], proj_lin[i3]])
        err_l = abs(lam_l - lam_H) / lam_H
        err_f = abs(lam_f - lam_H) / lam_H
        err_n = abs(lam_n - lam_H) / lam_H
        print(f"  shells ({rs[i1]/R:.1f}R,{rs[i2]/R:.1f}R; 3rd={rs[i3]/R:.1f}R) "
              f"l=({ells[i1]/R:.2f}R,{ells[i2]/R:.2f}R): "
              f"lam_scr={lam_l:.6f} (rel err={err_l:.2e}, 3rd res={res_l:.2e}) | "
              f"finite-eps err={err_f:.2e}, res={res_f:.2e} | "
              f"Newt-bias={err_n:.3f}, res={res_n:.2e}")
        if err_l > 5e-5 or res_l > 1e-6 or err_f > 5e-4 or res_f > 1e-4:
            raise ArithmeticError(f"Relativistic TOV screen check failed: err_l={err_l} res_l={res_l} err_f={err_f} res_f={res_f}")

# Perturbed Schwarzschild exterior (black hole, k2 = 0, H = A(r))
M_bh = 1.0
rs_bh = [3.0, 4.0, 5.2, 6.5]
proj_bh = []
for rv in rs_bh:
    num = den = 0.0
    for x, w in nodes(24):
        th = acos(x)
        Z = 3.0 * (1.0 - x * x)
        tp, _ = weyl_diff_and_ricci(rv, th, M_bh, 1.0, 0.0, +1e-6)
        tm, _ = weyl_diff_and_ricci(rv, th, M_bh, 1.0, 0.0, -1e-6)
        num += w * ((tp - tm) / 2e-6) * Z
        den += w * Z * Z
    proj_bh.append(2.0 * rv * rv * num / den)
lam_bh, res_bh, _, _ = fit_AB(rs_bh[:3], proj_bh[:3], M_bh)
print(f"\nPerturbed Schwarzschild BH (M=1, k2=0, shells 3M,4M; 3rd=5.2M): lam_scr={lam_bh:.3e}, 3rd res={res_bh:.3e}")
if abs(lam_bh) > 1e-6 or res_bh > 1e-7:
    raise ArithmeticError("Schwarzschild BH check failed")
print("ALL RELATIVISTIC TOV + SCHWARZSCHILD TESTS PASSED")
