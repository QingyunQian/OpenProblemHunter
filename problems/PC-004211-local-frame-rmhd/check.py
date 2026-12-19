"""Numerical verification for PC-4211:
Local-frame Reduced MHD asymptotics with three-band intermediate-scale
decomposition and closed perpendicular/parallel pressure estimates.

All tests run on explicit smooth 3D divergence-free vector fields using
exact spectral (FFT) differentiation/Poisson inversion and analytical
identities. Zero external data required; deterministic seeded randomness.

Usage:
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
    NUMEXPR_NUM_THREADS=1 python3 -I -W error check.py
"""

from __future__ import annotations

import math
import numpy as np


# ---------------------------------------------------------------------------
# Spectral helpers on T^3 = [0, 2*pi)^3 (or anisotropic [0, 2*pi)^2 x [0, 2*pi*lz_factor))
# ---------------------------------------------------------------------------

def make_grid(n: int, lz_factor: float = 1.0):
    """Return coordinates (x, y, z) and spectral wavenumbers (kx, ky, kz, k2)."""
    lx = 2.0 * math.pi
    ly = 2.0 * math.pi
    lz = 2.0 * math.pi * lz_factor
    x1 = np.linspace(0.0, lx, n, endpoint=False)
    y1 = np.linspace(0.0, ly, n, endpoint=False)
    z1 = np.linspace(0.0, lz, n, endpoint=False)
    x, y, z = np.meshgrid(x1, y1, z1, indexing="ij")

    k1x = np.fft.fftfreq(n, d=lx / (2.0 * math.pi * n))
    k1y = np.fft.fftfreq(n, d=ly / (2.0 * math.pi * n))
    k1z = np.fft.fftfreq(n, d=lz / (2.0 * math.pi * n))
    kx, ky, kz = np.meshgrid(k1x, k1y, k1z, indexing="ij")
    k2 = kx * kx + ky * ky + kz * kz
    return (x, y, z), (kx, ky, kz, k2)


def grad_scalar(f: np.ndarray, kvecs) -> np.ndarray:
    """Return shape (3, n, n, n) gradient of scalar field f."""
    kx, ky, kz, _ = kvecs
    fh = np.fft.fftn(f)
    return np.stack([
        np.fft.ifftn(1j * kx * fh).real,
        np.fft.ifftn(1j * ky * fh).real,
        np.fft.ifftn(1j * kz * fh).real,
    ], axis=0)


def grad_vector(v: np.ndarray, kvecs) -> np.ndarray:
    """Return gv[a, b] = d_a v_b, shape (3, 3, n, n, n)."""
    kx, ky, kz, _ = kvecs
    out = np.empty((3, 3) + v.shape[1:], dtype=float)
    for b in range(3):
        vh = np.fft.fftn(v[b])
        out[0, b] = np.fft.ifftn(1j * kx * vh).real
        out[1, b] = np.fft.ifftn(1j * ky * vh).real
        out[2, b] = np.fft.ifftn(1j * kz * vh).real
    return out


def div_vector(v: np.ndarray, kvecs) -> np.ndarray:
    kx, ky, kz, _ = kvecs
    vh0 = np.fft.fftn(v[0])
    vh1 = np.fft.fftn(v[1])
    vh2 = np.fft.fftn(v[2])
    return np.fft.ifftn(1j * (kx * vh0 + ky * vh1 + kz * vh2)).real


def curl_vector(v: np.ndarray, kvecs) -> np.ndarray:
    g = grad_vector(v, kvecs)
    return np.stack([
        g[1, 2] - g[2, 1],
        g[2, 0] - g[0, 2],
        g[0, 1] - g[1, 0],
    ], axis=0)


def lap_scalar(f: np.ndarray, kvecs) -> np.ndarray:
    _, _, _, k2 = kvecs
    return np.fft.ifftn(-k2 * np.fft.fftn(f)).real


def inv_neg_lap_3d(s: np.ndarray, kvecs) -> np.ndarray:
    """Solve (-Delta) phi = s with zero mean."""
    _, _, _, k2 = kvecs
    sh = np.fft.fftn(s)
    inv = np.zeros_like(k2)
    mask = k2 > 0.0
    inv[mask] = 1.0 / k2[mask]
    return np.fft.ifftn(inv * sh).real


def inv_neg_lap_2d(s: np.ndarray, kvecs) -> np.ndarray:
    """Solve (-(d_x^2 + d_y^2)) phi = s with zero slice mean."""
    kx, ky, _, _ = kvecs
    kp2 = kx * kx + ky * ky
    sh = np.fft.fftn(s)
    inv = np.zeros_like(kp2)
    mask = kp2 > 0.0
    inv[mask] = 1.0 / kp2[mask]
    return np.fft.ifftn(inv * sh).real


def gauss_filter(f: np.ndarray, kvecs, width: float) -> np.ndarray:
    """Unit-mass Gaussian filter exp(-width^2 k^2 / 2)."""
    _, _, _, k2 = kvecs
    g = np.exp(-0.5 * (width ** 2) * k2)
    if f.ndim == 3:
        return np.fft.ifftn(g * np.fft.fftn(f)).real
    return np.stack([np.fft.ifftn(g * np.fft.fftn(f[i])).real for i in range(f.shape[0])], axis=0)


def advect(a: np.ndarray, b: np.ndarray, kvecs) -> np.ndarray:
    """Compute (a . grad) b."""
    gb = grad_vector(b, kvecs)
    return np.einsum("a...,ab...->b...", a, gb)


def dir_deriv(e: np.ndarray, f: np.ndarray, kvecs) -> np.ndarray:
    """Compute (e . grad) f for scalar f or vector f (shape (3, ...))."""
    if f.ndim == 3:
        gf = grad_scalar(f, kvecs)
        return np.einsum("a...,a...->...", e, gf)
    gf = grad_vector(f, kvecs)
    return np.einsum("a...,ab...->b...", e, gf)


def build_frame_from_B(B: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Construct smooth oriented orthonormal frame E (shape (3, 3, ...))
    with columns e_0=e1, e_1=e2, e_2=e3=B/|B|, using fixed reference axis y-hat
    or x-hat orthogonal to e3 (here x-hat, valid whenever |B_x/B| < 1).
    Returns (E, Bmag) where E[cart, local, ...].
    """
    bmag = np.sqrt(np.sum(B * B, axis=0))
    e3 = B / bmag
    dot = e3[0]
    e1_raw = np.stack([1.0 - dot * e3[0], -dot * e3[1], -dot * e3[2]], axis=0)
    e1_norm = np.sqrt(np.sum(e1_raw * e1_raw, axis=0))
    e1 = e1_raw / e1_norm
    e2 = np.cross(e3, e1, axis=0)
    E = np.stack([e1, e2, e3], axis=1)
    return E, bmag


def frame_connections(E: np.ndarray, U: np.ndarray, kvecs, dE_dt: np.ndarray):
    """Compute skew connection matrices Omega_i = E^T d_i E (local i=0,1,2)
    and Omega_D = E^T D E, where D = d_t + U . grad.
    Returns Omega (shape (3, 3, 3, ...)) with Omega[dir_i, row_a, col_b, ...],
    and Omega_D (shape (3, 3, ...)).
    """
    shape = E.shape[2:]
    Omega = np.empty((3, 3, 3) + shape, dtype=float)
    for i in range(3):
        ei = E[:, i]
        diE = np.stack([dir_deriv(ei, E[:, b], kvecs) for b in range(3)], axis=1)
        Omega[i] = np.einsum("ca...,cb...->ab...", E, diE)
    UgradE = np.stack([dir_deriv(U, E[:, b], kvecs) for b in range(3)], axis=1)
    DE = dE_dt + UgradE
    Omega_D = np.einsum("ca...,cb...->ab...", E, DE)
    return Omega, Omega_D


def to_local(E: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Compute v = E^T w."""
    return np.einsum("ca...,c...->a...", E, w)


def l2_norm(f: np.ndarray) -> float:
    return float(np.sqrt(np.mean(f * f)))


def l2_vec_norm(v: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum(v * v, axis=0))))


def linf_vec_norm(v: np.ndarray) -> float:
    return float(np.max(np.sqrt(np.sum(v * v, axis=0))))


def max_abs(f: np.ndarray) -> float:
    return float(np.max(np.abs(f)))


# ---------------------------------------------------------------------------
# Test 1: Exact moving-frame identities on a curved, twisted, evolving field
# ---------------------------------------------------------------------------

def test_moving_frame_identities() -> None:
    print("=== Test 1: Exact Moving-Frame Differential Identities ===")
    n = 32
    (x, y, z), kvecs = make_grid(n)

    def make_B(t: float) -> np.ndarray:
        A = np.stack([
            0.35 * np.sin(y + 0.3 * t) + 0.25 * np.cos(z - 0.2 * t),
            0.30 * np.cos(x - 0.4 * t) + 0.20 * np.sin(z + 0.1 * t),
            0.28 * np.sin(x + y + 0.2 * t) + 0.22 * np.cos(y - z - 0.3 * t),
        ], axis=0)
        B = curl_vector(A, kvecs)
        B[2] += 5.0
        return B

    def make_U(t: float) -> np.ndarray:
        A = np.stack([
            0.40 * np.cos(z + 0.2 * t),
            0.35 * np.sin(x - 0.3 * t),
            0.30 * np.cos(x - y + 0.15 * t),
        ], axis=0)
        return curl_vector(A, kvecs)

    def make_wp(t: float) -> np.ndarray:
        A = np.stack([
            0.12 * np.sin(2 * x + y + 0.5 * t) + 0.08 * np.cos(y - z),
            0.10 * np.cos(x - 2 * y - 0.4 * t) + 0.07 * np.sin(x + z),
            0.09 * np.sin(x + 2 * z + 0.3 * t),
        ], axis=0)
        return curl_vector(A, kvecs)

    def make_wm(t: float) -> np.ndarray:
        A = np.stack([
            0.11 * np.cos(2 * x - y - 0.3 * t) + 0.06 * np.sin(y + 2 * z),
            0.09 * np.sin(x + 2 * y + 0.6 * t) - 0.05 * np.cos(2 * z),
            0.08 * np.cos(2 * y + z - 0.2 * t),
        ], axis=0)
        return curl_vector(A, kvecs)

    t0 = 0.37
    dt = 1e-6
    B0 = make_B(t0)
    U0 = make_U(t0)
    wp0 = make_wp(t0)
    wm0 = make_wm(t0)

    E0, bmag0 = build_frame_from_B(B0)
    Ep, _ = build_frame_from_B(make_B(t0 + dt))
    Em, _ = build_frame_from_B(make_B(t0 - dt))
    dE_dt = (Ep - Em) / (2.0 * dt)
    dwp_dt = (make_wp(t0 + dt) - make_wp(t0 - dt)) / (2.0 * dt)

    vp0 = to_local(E0, wp0)
    vm0 = to_local(E0, wm0)
    dvp_dt = (to_local(Ep, make_wp(t0 + dt)) - to_local(Em, make_wp(t0 - dt))) / (2.0 * dt)

    EtE = np.einsum("ca...,cb...->ab...", E0, E0)
    eye = np.eye(3)[:, :, None, None, None]
    ortho_err = max_abs(EtE - eye)
    divB_err = max_abs(div_vector(B0, kvecs))
    divwp_err = max_abs(div_vector(wp0, kvecs))

    Omega, Omega_D = frame_connections(E0, U0, kvecs, dE_dt)
    skew_err = max_abs(Omega + np.swapaxes(Omega, 1, 2))
    skew_D_err = max_abs(Omega_D + np.swapaxes(Omega_D, 0, 1))

    # Twist e3 . (curl e3) and exact relation e3 . (d1 e2 - d2 e1) = -e3 . (curl e3)
    e1, e2, e3 = E0[:, 0], E0[:, 1], E0[:, 2]
    curl_e3 = curl_vector(e3, kvecs)
    twist = np.sum(e3 * curl_e3, axis=0)
    twist_lhs = np.sum(e3 * (dir_deriv(e1, e2, kvecs) - dir_deriv(e2, e1, kvecs)), axis=0)
    twist_id_err = max_abs(twist_lhs + twist)
    twist_rms = l2_norm(twist)

    # 1a. Exact moving-frame Elsasser transport identity
    lhs_cart = dwp_dt + advect(U0 - B0 + wm0, wp0, kvecs)
    lhs_proj = to_local(E0, lhs_cart)

    Dvp = dvp_dt + dir_deriv(U0, vp0, kvecs)
    d3_vp = dir_deriv(e3, vp0, kvecs)
    adv_local = np.zeros_like(vp0)
    for i in range(3):
        adv_local += vm0[i][None, ...] * dir_deriv(E0[:, i], vp0, kvecs)
    conn_mat = Omega_D - bmag0[None, None, ...] * Omega[2] + np.einsum("i...,iab...->ab...", vm0, Omega)
    conn_term = np.einsum("ab...,b...->a...", conn_mat, vp0)
    rhs_local = Dvp - bmag0[None, ...] * d3_vp + adv_local + conn_term
    elsasser_err = max_abs(rhs_local - lhs_proj)

    # 1b. Exact moving-frame divergence identity
    div_local = np.zeros_like(bmag0)
    for a in range(3):
        ea = E0[:, a]
        div_local += dir_deriv(ea, vp0[a], kvecs) + div_vector(ea, kvecs) * vp0[a]
    div_id_err = max_abs(div_local - div_vector(wp0, kvecs))

    # 1c. Exact frame non-integrability commutator [d1, d2] f
    f_test = np.sin(x + 2 * y - z) + 0.5 * np.cos(2 * x - y + 3 * z)
    comm_lhs = (dir_deriv(e1, dir_deriv(e2, f_test, kvecs), kvecs)
                - dir_deriv(e2, dir_deriv(e1, f_test, kvecs), kvecs))
    comm_rhs = np.zeros_like(f_test)
    for c in range(3):
        comm_rhs += (Omega[0, c, 1] - Omega[1, c, 0]) * dir_deriv(E0[:, c], f_test, kvecs)
    comm_err = max_abs(comm_lhs - comm_rhs)

    # 1d. Exact rotation invariance of Poisson source (d_j w^-_k)(d_k w^+_j)
    gwm = grad_vector(wm0, kvecs)
    gwp = grad_vector(wp0, kvecs)
    src_cart = np.einsum("jk...,kj...->...", gwm, gwp)
    cov_m = np.empty((3, 3) + bmag0.shape, dtype=float)
    cov_p = np.empty((3, 3) + bmag0.shape, dtype=float)
    for a in range(3):
        cov_m[a] = dir_deriv(E0[:, a], vm0, kvecs) + np.einsum("bc...,c...->b...", Omega[a], vm0)
        cov_p[a] = dir_deriv(E0[:, a], vp0, kvecs) + np.einsum("bc...,c...->b...", Omega[a], vp0)
    src_local = np.einsum("ab...,ba...->...", cov_m, cov_p)
    src_inv_err = max_abs(src_local - src_cart)

    # 1e. Exact [Delta_x, d_3] pi commutator identity
    pi_test = np.sin(2 * x - y + z) + 0.4 * np.cos(x + 2 * y - 2 * z)
    lap_d3 = lap_scalar(dir_deriv(e3, pi_test, kvecs), kvecs)
    d3_lap = dir_deriv(e3, lap_scalar(pi_test, kvecs), kvecs)
    lap_e3 = np.stack([lap_scalar(e3[c], kvecs) for c in range(3)], axis=0)
    gpi = grad_scalar(pi_test, kvecs)
    g2pi = grad_vector(gpi, kvecs)
    ge3 = grad_vector(e3, kvecs)
    lap_comm_rhs = (np.einsum("c...,c...->...", lap_e3, gpi)
                    + 2.0 * np.einsum("jc...,jc...->...", ge3, g2pi))
    lap_comm_err = max_abs((lap_d3 - d3_lap) - lap_comm_rhs)

    # 1f. Exact 2D-divergence vs bilinear-gradient Poisson source relation
    d_loc_vp = np.stack([dir_deriv(E0[:, a], vp0, kvecs) for a in range(3)], axis=0)
    d_loc_vm = np.stack([dir_deriv(E0[:, a], vm0, kvecs) for a in range(3)], axis=0)
    S_perp_bilin = np.einsum("ab...,ba...->...", d_loc_vm[:2, :2], d_loc_vp[:2, :2])
    adv_perp = np.einsum("b...,ba...->a...", vm0[:2], d_loc_vp[:2, :2])
    div_perp_adv = dir_deriv(e1, adv_perp[0], kvecs) + dir_deriv(e2, adv_perp[1], kvecs)
    div_perp_vp = d_loc_vp[0, 0] + d_loc_vp[1, 1]
    term_div = np.einsum(
        "b...,b...->...",
        vm0[:2],
        np.stack([dir_deriv(e1, div_perp_vp, kvecs), dir_deriv(e2, div_perp_vp, kvecs)], axis=0),
    )
    term_comm = np.zeros_like(bmag0)
    for alpha in range(2):
        for beta in range(2):
            comm_ab = (dir_deriv(E0[:, alpha], dir_deriv(E0[:, beta], vp0[alpha], kvecs), kvecs)
                       - dir_deriv(E0[:, beta], dir_deriv(E0[:, alpha], vp0[alpha], kvecs), kvecs))
            term_comm += vm0[beta] * comm_ab
    S_perp_diff_err = max_abs((div_perp_adv - S_perp_bilin) - (term_div + term_comm))

    # 1g. Exact 2D divergence-free Constantin-E-Titi advection commutator identity:
    #     P_ell(A . grad z) - A . grad(P_ell z)
    #     = int (d_{y_j} K_ell(y)) (A_j(x-y) - A_j(x)) (z(x-y) - z(x)) dy   (div A = 0)
    m = 32
    xg = np.linspace(0.0, 2.0 * math.pi, m, endpoint=False)
    dx = 2.0 * math.pi / m
    XX, YY = np.meshgrid(xg, xg, indexing="ij")
    yy = np.linspace(-math.pi, math.pi, m, endpoint=False)
    Y1, Y2 = np.meshgrid(yy, yy, indexing="ij")
    R2 = Y1 * Y1 + Y2 * Y2
    w1, w2 = 0.35, 0.70
    k2d = (np.exp(-0.5 * R2 / (w1 * w1)) / (2.0 * math.pi * w1 * w1)
           - np.exp(-0.5 * R2 / (w2 * w2)) / (2.0 * math.pi * w2 * w2))
    k2d -= np.mean(k2d)
    km = np.fft.fftfreq(m, d=dx / (2.0 * math.pi))
    KM1, KM2 = np.meshgrid(km, km, indexing="ij")
    k_sh = np.fft.ifftshift(k2d)
    kh = np.fft.fftn(k_sh)
    dk1 = np.fft.ifftn(1j * KM1 * kh).real
    dk2 = np.fft.ifftn(1j * KM2 * kh).real
    # Exact divergence-free 2D advecting field A = (d_y psi, -d_x psi)
    psi_a = np.sin(XX) * np.cos(YY) + 0.3 * np.cos(2 * XX - YY)
    psih = np.fft.fftn(psi_a)
    A_x = np.fft.ifftn(1j * KM2 * psih).real
    A_y = -np.fft.ifftn(1j * KM1 * psih).real
    z2 = np.cos(2 * XX + YY) + 0.4 * np.sin(XX - 3 * YY)
    z2h = np.fft.fftn(z2)
    Agradz = (A_x * np.fft.ifftn(1j * KM1 * z2h).real
              + A_y * np.fft.ifftn(1j * KM2 * z2h).real)
    da = dx * dx
    P_Agradz = np.fft.ifftn(kh * da * np.fft.fftn(Agradz)).real
    Pz2 = np.fft.ifftn(kh * da * z2h).real
    Pz2h = np.fft.fftn(Pz2)
    AgradPz = (A_x * np.fft.ifftn(1j * KM1 * Pz2h).real
               + A_y * np.fft.ifftn(1j * KM2 * Pz2h).real)
    lhs_cet = P_Agradz - AgradPz
    rhs_cet = np.zeros_like(z2)
    for j1 in range(m):
        for j2 in range(m):
            c1 = dk1[j1, j2]
            c2 = dk2[j1, j2]
            dAx = np.roll(np.roll(A_x, j1, axis=0), j2, axis=1) - A_x
            dAy = np.roll(np.roll(A_y, j1, axis=0), j2, axis=1) - A_y
            dz2 = np.roll(np.roll(z2, j1, axis=0), j2, axis=1) - z2
            rhs_cet += (c1 * dAx + c2 * dAy) * dz2 * da
    cet_err = max_abs(lhs_cet - rhs_cet)

    print(f"  orthogonality max|E^T E - I|          = {ortho_err:.3e}")
    print(f"  max|div B|={divB_err:.3e}, max|div w+|={divwp_err:.3e}")
    print(f"  skew-symmetry max|Omega + Omega^T|    = {skew_err:.3e}")
    print(f"  skew-symmetry max|Omega_D+Omega_D^T|  = {skew_D_err:.3e}")
    print(f"  twist rms(e3 . curl e3)               = {twist_rms:.6f}")
    print(f"  twist identity err                    = {twist_id_err:.3e}")
    print(f"  moving-frame Elsasser identity err    = {elsasser_err:.3e}")
    print(f"  moving-frame divergence identity err  = {div_id_err:.3e}")
    print(f"  non-integrable [d1, d2] comm err      = {comm_err:.3e}")
    print(f"  Poisson source rotation inv err       = {src_inv_err:.3e}")
    print(f"  [Delta_x, d3] pi commutator err       = {lap_comm_err:.3e}")
    print(f"  2D div vs bilinear source id err      = {S_perp_diff_err:.3e}")
    print(f"  CET bandpass commutator identity err  = {cet_err:.3e}")

    assert ortho_err < 1e-13
    assert divB_err < 1e-12 and divwp_err < 1e-12
    assert skew_err < 1e-11
    assert skew_D_err < 1e-9
    assert twist_rms > 1e-2
    assert twist_id_err < 1e-12
    assert elsasser_err < 1e-8
    assert div_id_err < 1e-12
    assert comm_err < 1e-10
    assert src_inv_err < 1e-11
    assert lap_comm_err < 1e-10
    assert S_perp_diff_err < 1e-10
    assert cet_err < 1e-12


# ---------------------------------------------------------------------------
# Test 2: Three-band decomposition & intermediate-band sweeping/stress hierarchy
# ---------------------------------------------------------------------------

def make_multiscale_shell_field(kvecs, seed: int, h: float, k_min: int, k_max: int) -> np.ndarray:
    """Create a 3D exact divergence-free field with shell amplitude ~ k^{-h}."""
    rng = np.random.default_rng(seed)
    kx, ky, kz, k2 = kvecs
    n = kx.shape[0]
    vh = np.zeros((3, n, n, n), dtype=complex)
    kmag = np.sqrt(k2)
    raw = rng.standard_normal((3, n, n, n))
    for i in range(3):
        vh[i] = np.fft.fftn(raw[i])
    mask = (kmag >= k_min - 0.5) & (kmag <= k_max + 0.5)
    inv = np.zeros_like(k2)
    inv[k2 > 0] = 1.0 / k2[k2 > 0]
    kdot = kx * vh[0] + ky * vh[1] + kz * vh[2]
    for i, ki in enumerate((kx, ky, kz)):
        vh[i] = (vh[i] - ki * inv * kdot) * mask
    shape_w = np.zeros_like(kmag)
    nz = mask & (kmag > 0)
    shape_w[nz] = kmag[nz] ** (-(1.5 + h))
    for i in range(3):
        vh[i] *= shape_w
    return np.stack([np.fft.ifftn(vh[i]).real for i in range(3)], axis=0)


def test_three_band_and_stress_scaling() -> None:
    print("\n=== Test 2: Three-Band Decomposition & Intermediate-Band Hierarchy ===")
    n = 48
    _, kvecs = make_grid(n)

    wp_raw = make_multiscale_shell_field(kvecs, seed=101, h=1.0 / 3.0, k_min=1, k_max=16)
    wm_raw = make_multiscale_shell_field(kvecs, seed=202, h=1.0 / 3.0, k_min=1, k_max=16)
    mu_w = 0.25
    delta_w = 0.70
    Zp_D = gauss_filter(wp_raw, kvecs, delta_w)
    Zp_m = gauss_filter(wp_raw, kvecs, mu_w)
    Zm_m = gauss_filter(wm_raw, kvecs, mu_w)

    w_int_p = Zp_m - Zp_D
    w_mu_p = wp_raw - Zp_m
    w_D_p = wp_raw - Zp_D

    decomp_err = max_abs(w_D_p - (w_int_p + w_mu_p))
    assert decomp_err < 1e-13

    tau = np.empty((3, 3, n, n, n), dtype=float)
    for i in range(3):
        for j in range(3):
            tau[i, j] = gauss_filter(wp_raw[i] * wm_raw[j], kvecs, mu_w) - Zp_m[i] * Zm_m[j]
    kx, ky, kz, _ = kvecs
    div_tau = np.zeros((3, n, n, n), dtype=float)
    for i in range(3):
        t0 = np.fft.fftn(tau[i, 0])
        t1 = np.fft.fftn(tau[i, 1])
        t2 = np.fft.fftn(tau[i, 2])
        div_tau[i] = np.fft.ifftn(1j * (kx * t0 + ky * t1 + kz * t2)).real

    # Exact 3D unit-mass Gaussian constant:
    # C1 = int_{R^3} |grad G_1(u)| du = int_{R^3} |u| G_1(u) du = sqrt(2) * 2 / sqrt(pi) = 2*sqrt(2/pi)
    c1_3d = 2.0 * math.sqrt(2.0 / math.pi)
    d_mu_global = max(
        2.0 * linf_vec_norm(wp_raw - np.mean(wp_raw, axis=(1, 2, 3), keepdims=True)),
        2.0 * linf_vec_norm(wm_raw - np.mean(wm_raw, axis=(1, 2, 3), keepdims=True)),
    )
    stress_ratio = linf_vec_norm(div_tau) / (4.0 * c1_3d * d_mu_global ** 2 / mu_w)
    print(f"  exact 3-band split err max|w_D-(w_int+w_mu)| = {decomp_err:.3e}")
    print(f"  C1 (3D Gaussian, int|u|G_1)                  = {c1_3d:.6f}")
    print(f"  ||div tau_mu||_inf / (4 C1 d_mu^2 / mu)      = {stress_ratio:.6f} (must be <= 1)")
    print(f"  |w_int|_rms = {l2_vec_norm(w_int_p):.6f}, |w_mu|_rms = {l2_vec_norm(w_mu_p):.6f}")
    assert stress_ratio <= 1.0

    # Explicit 3-band hierarchy (normalized by u*^2/ell) for h=1/3
    print("\n  Explicit 3-band hierarchy (normalized by u*^2/ell) for h=1/3:")
    print("    Delta/ell   u_int.grad_p   b_int.grad_p   boosted_res   shear(mu=D)   stress(mu=D)")
    for ratio in (8, 64, 512):
        h = 1.0 / 3.0
        d_D = ratio ** h
        u_sweep = d_D
        b_tilt = d_D
        boost_res = d_D / ratio
        shear = d_D / ratio
        stress = (d_D ** 2) / ratio
        print(f"    {ratio:9d}   {u_sweep:12.6f}   {b_tilt:12.6f}   {boost_res:11.6f}   {shear:11.6f}   {stress:12.6f}")

    # Direct 3D PDE check: velocity boost cancels constant u_int sweeping, NOT b_int tilting
    n2 = 48
    (x2, y2, _), kvecs2 = make_grid(n2)
    h_test = 1.0 / 3.0
    ell_k = 12.0
    int_k = 2.0
    u_star = 1.0
    d_int = u_star * (ell_k / int_k) ** h_test
    w_ell = np.stack([u_star * np.sin(ell_k * y2), np.zeros_like(y2), np.zeros_like(y2)], axis=0)
    u_int = np.stack([np.zeros_like(x2), d_int * np.cos(int_k * x2), np.zeros_like(x2)], axis=0)
    b_int = np.stack([np.zeros_like(x2), d_int * np.sin(int_k * x2), np.zeros_like(x2)], axis=0)
    assert max_abs(div_vector(w_ell, kvecs2)) < 1e-12
    assert max_abs(div_vector(u_int, kvecs2)) < 1e-12
    assert max_abs(div_vector(b_int, kvecs2)) < 1e-12
    target_nl = (u_star ** 2) * ell_k
    u_sweep_3d = linf_vec_norm(advect(u_int, w_ell, kvecs2)) / target_nl
    b_tilt_3d = linf_vec_norm(advect(b_int, w_ell, kvecs2)) / target_nl
    u_int_boost = u_int - u_int[:, 0:1, 0:1, 0:1]
    patch_mask = (np.abs(x2) <= math.pi / ell_k) | (np.abs(x2 - 2 * math.pi) <= math.pi / ell_k)
    adv_boost = advect(u_int_boost, w_ell, kvecs2)
    boost_res_3d = float(np.max(np.sqrt(np.sum(adv_boost * adv_boost, axis=0))[patch_mask])) / target_nl
    adv_btilt = advect(b_int, w_ell, kvecs2)
    b_tilt_after_boost = float(np.max(np.sqrt(np.sum(adv_btilt * adv_btilt, axis=0))[patch_mask])) / target_nl
    print(f"\n  3D direct check (k_ell={int(ell_k)}, k_int={int(int_k)}, d_int/u*={d_int:.6f}):")
    print(f"    |u_int.grad w_ell|_inf / (u*^2/ell)         = {u_sweep_3d:.6f}")
    print(f"    |b_int.grad w_ell|_inf / (u*^2/ell)         = {b_tilt_3d:.6f}")
    print(f"    |delta u_int.grad w_ell|_patch / (u*^2/ell) = {boost_res_3d:.6f}")
    print(f"    |b_int.grad w_ell|_patch after u-boost      = {b_tilt_after_boost:.6f}")
    assert abs(u_sweep_3d - d_int) < 1e-10
    assert abs(b_tilt_3d - d_int) < 1e-10
    assert boost_res_3d < 0.25 * u_sweep_3d
    assert b_tilt_after_boost > 0.5 * d_int

    # Sub-mu stress scaling exponent sweep across h
    print("\n  Sub-mu stress ratio (ell/mu)^{1-2h} across h (mu/ell = 64 vs 4096):")
    for h in (0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0):
        r64 = 64.0 ** (-(1.0 - 2.0 * h))
        r4096 = 4096.0 ** (-(1.0 - 2.0 * h))
        regime = "decays" if h < 0.5 else ("marginal" if h == 0.5 else "GROWS (obstruction)")
        print(f"    h={h:.4f}: (mu/ell=64) {r64:.6f}, (mu/ell=4096) {r4096:.6f}  [{regime}]")

    # Optimal mu-frame closure window mu/ell = eps^{-2/(1+2h)}
    print("\n  Optimal mu-frame closure window mu/ell = eps^{-2/(1+2h)}:")
    for name, h in (("GS95 h=1/3", 1.0 / 3.0), ("Alignment h=1/4", 0.25)):
        alpha = 2.0 / (1.0 + 2.0 * h)
        print(f"    {name} (alpha={alpha:.6f}):")
        print("      eps        mu/ell       eps_mu       eps*(mu/ell)^{2h}   gamma_mu     l_par/mu     mu/L")
        for eps in (1e-1, 1e-2, 1e-3, 1e-4):
            mu_over_l = eps ** (-alpha)
            eps_mu = eps * (mu_over_l ** h)
            long_err = eps * (mu_over_l ** (2.0 * h))
            gamma_mu = mu_over_l ** (-(1.0 - 2.0 * h))
            lpar_over_mu = (1.0 / eps) / mu_over_l
            L_over_l = eps ** (-1.0 / h)
            mu_over_L = mu_over_l / L_over_l
            print(f"      {eps:8.1e}   {mu_over_l:10.3e}   {eps_mu:10.3e}   {long_err:17.3e}   {gamma_mu:10.3e}   {lpar_over_mu:10.3e}   {mu_over_L:10.3e}")
            assert long_err <= 1.0 and gamma_mu <= 1.0 and lpar_over_mu <= 1.0 and mu_over_L <= 1.0


# ---------------------------------------------------------------------------
# Test 3: Exact 3D pressure Poisson decomposition & Plancherel inequalities
# ---------------------------------------------------------------------------

def test_pressure_closure_and_plancherel() -> None:
    print("\n=== Test 3: Exact 3D Pressure Poisson Closure & Plancherel Bounds ===")
    n = 32

    def make_aniso_field(seed: int, eps: float):
        lz_factor = 1.0 / eps
        (x, y, z), kvecs = make_grid(n, lz_factor=lz_factor)
        r = np.random.default_rng(seed)
        wp = np.zeros((3, n, n, n), dtype=float)
        wm = np.zeros((3, n, n, n), dtype=float)
        for kp_pair in ((2, 0), (0, 2), (2, 2), (3, -2), (1, 4), (-3, 3)):
            kx0, ky0 = kp_pair
            for nz in (1, 2):
                kz0 = nz * eps
                ph1, ph2, ph3, ph4 = r.uniform(0, 2 * math.pi, 4)
                a1, a2 = r.uniform(0.3, 1.0, 2)
                kvec = np.array([kx0, ky0, kz0], dtype=float)
                e_a = np.array([-ky0, kx0, 0.0])
                e_a /= np.linalg.norm(e_a)
                e_s = np.cross(kvec, e_a)
                e_s /= np.linalg.norm(e_s)
                kvec_m = np.array([kx0, -ky0, kz0], dtype=float)
                e_am = np.array([ky0, kx0, 0.0])
                e_am /= np.linalg.norm(e_am)
                e_sm = np.cross(kvec_m, e_am)
                e_sm /= np.linalg.norm(e_sm)
                cp = a1 * np.cos(kx0 * x + ky0 * y + kz0 * z + ph1)
                cm = a2 * np.cos(kx0 * x - ky0 * y + kz0 * z + ph2)
                c_a_p, c_s_p = math.cos(ph3), 0.5 * math.sin(ph3)
                c_a_m, c_s_m = math.cos(ph4), 0.5 * math.sin(ph4)
                for c in range(3):
                    wp[c] += (c_a_p * e_a[c] + c_s_p * e_s[c]) * cp
                    wm[c] += (c_a_m * e_am[c] + c_s_m * e_sm[c]) * cm
        return (x, y, z), kvecs, wp, wm

    print("  Anisotropy sweep (exact 3D FFT Poisson vs 2D RMHD Poisson):")
    print("    eps       ||gp(pi-P)||/||gp P||   ||gp(piT-PT)||/||d3 T||   ||d3 piT||/||d3 T||   ||d3 pi||/||gp P||")
    prev_err_3d2d = None
    prev_d3_ratio = None
    for eps in (1.0, 0.25, 0.125, 0.0625, 0.03125):
        _, kvecs, wp, wm = make_aniso_field(seed=303, eps=eps)
        assert max_abs(div_vector(wp, kvecs)) < 1e-12
        assert max_abs(div_vector(wm, kvecs)) < 1e-12

        gwm = grad_vector(wm, kvecs)
        gwp = grad_vector(wp, kvecs)
        S_3d = np.einsum("jk...,kj...->...", gwm, gwp)
        S_perp = np.einsum("ab...,ba...->...", gwm[:2, :2], gwp[:2, :2])
        T = np.einsum("b...,a...->ab...", wm[:2], wp[:2])
        kx, ky, kz, _ = kvecs
        ST_h = np.zeros_like(wp[0], dtype=complex)
        kxy = (kx, ky)
        for a in range(2):
            for b in range(2):
                ST_h += (-kxy[a] * kxy[b]) * np.fft.fftn(T[a, b])
        S_T = np.fft.ifftn(ST_h).real

        pi_3d = inv_neg_lap_3d(S_3d, kvecs)
        P_rmhd = inv_neg_lap_2d(S_perp, kvecs)
        pi_T = inv_neg_lap_3d(S_T, kvecs)
        P_T = inv_neg_lap_2d(S_T, kvecs)

        gp_pi = grad_scalar(pi_3d, kvecs)
        gp_P = grad_scalar(P_rmhd, kvecs)
        gp_diff = gp_pi[:2] - gp_P[:2]
        gp_T_diff = grad_scalar(pi_T - P_T, kvecs)[:2]
        d3_piT = grad_scalar(pi_T, kvecs)[2]
        d3_T = np.stack([grad_scalar(T[a, b], kvecs)[2] for a in range(2) for b in range(2)], axis=0)
        d3_T_norm = l2_vec_norm(d3_T)

        r_full = l2_vec_norm(gp_diff) / l2_vec_norm(gp_P[:2])
        r_planch_diff = l2_vec_norm(gp_T_diff) / d3_T_norm
        r_planch_d3 = l2_norm(d3_piT) / d3_T_norm
        r_d3_pi = l2_norm(gp_pi[2]) / l2_vec_norm(gp_P[:2])

        print(f"    {eps:7.5f}   {r_full:21.6f}   {r_planch_diff:23.6f}   {r_planch_d3:19.6f}   {r_d3_pi:18.6f}")
        assert r_planch_diff <= 0.5 + 1e-12
        assert r_planch_d3 <= 1.0 + 1e-12
        if eps < 1.0:
            if prev_err_3d2d is not None:
                assert r_full < prev_err_3d2d
            if prev_d3_ratio is not None:
                assert r_d3_pi < prev_d3_ratio
            prev_err_3d2d = r_full
            prev_d3_ratio = r_d3_pi

    # Exact Plancherel bounds for pi_sub and pi_cross on a general 3D multiscale field
    # Use k_max=7 on n=32 so quadratic products (max mode 14 < Nyquist 16) are strictly alias-free!
    _, kvecs_m = make_grid(n, lz_factor=1.0)
    zp = make_multiscale_shell_field(kvecs_m, seed=404, h=1.0 / 3.0, k_min=1, k_max=7)
    zm = make_multiscale_shell_field(kvecs_m, seed=505, h=1.0 / 3.0, k_min=1, k_max=7)
    mu_w = 0.35
    Zp = gauss_filter(zp, kvecs_m, mu_w)
    Zm = gauss_filter(zm, kvecs_m, mu_w)
    wp = zp - Zp
    wm = zm - Zm
    tau = np.empty((3, 3, n, n, n), dtype=float)
    for i in range(3):
        for j in range(3):
            tau[i, j] = gauss_filter(zp[i] * zm[j], kvecs_m, mu_w) - Zp[i] * Zm[j]
    kx, ky, kz, _ = kvecs_m
    div_tau = np.zeros((3, n, n, n), dtype=float)
    for i in range(3):
        div_tau[i] = np.fft.ifftn(
            1j * (kx * np.fft.fftn(tau[i, 0]) + ky * np.fft.fftn(tau[i, 1]) + kz * np.fft.fftn(tau[i, 2]))
        ).real
    S_sub = div_vector(div_tau, kvecs_m)
    pi_sub = inv_neg_lap_3d(S_sub, kvecs_m)
    r_sub = l2_vec_norm(grad_scalar(pi_sub, kvecs_m)) / l2_vec_norm(div_tau)

    cross_vec = advect(wp, Zm, kvecs_m) + advect(wm, Zp, kvecs_m)
    S_cross = div_vector(cross_vec, kvecs_m)
    pi_cross = inv_neg_lap_3d(S_cross, kvecs_m)
    r_cross = l2_vec_norm(grad_scalar(pi_cross, kvecs_m)) / l2_vec_norm(cross_vec)

    p_tot = inv_neg_lap_3d(
        np.einsum("jk...,kj...->...", grad_vector(zm, kvecs_m), grad_vector(zp, kvecs_m)), kvecs_m
    )
    pi_exact = p_tot - gauss_filter(p_tot, kvecs_m, mu_w)
    S_ww = np.einsum("jk...,kj...->...", grad_vector(wm, kvecs_m), grad_vector(wp, kvecs_m))
    pi_rhs = inv_neg_lap_3d(S_ww + S_cross - S_sub, kvecs_m)
    pi_id_err = max_abs(pi_exact - pi_rhs)

    print(f"\n  Exact Plancherel ratios on 3D multiscale field:")
    print(f"    ||grad pi_sub||_L2 / ||div tau_mu||_L2       = {r_sub:.6f} (must be <= 1)")
    print(f"    ||grad pi_cross||_L2 / ||cross_vec||_L2      = {r_cross:.6f} (must be <= 1)")
    print(f"    exact high-pass Poisson split max|pi-pi_rhs| = {pi_id_err:.3e}")
    assert r_sub <= 1.0 + 1e-12
    assert r_cross <= 1.0 + 1e-12
    assert pi_id_err < 1e-12


# ---------------------------------------------------------------------------
# Test 4: Curved guide-field moving-frame vs frozen-frame pressure & transport
# ---------------------------------------------------------------------------

def test_curved_frame_vs_frozen_frame() -> None:
    print("\n=== Test 4: Curved Guide-Field Moving Frame vs Frozen Frame ===")
    n = 32
    eps = 0.05
    (x, y, z), kvecs = make_grid(n, lz_factor=1.0 / eps)

    V = 20.0
    u_star = V * eps  # = 1.0
    theta_max = 0.10  # = 2 * eps (violates frozen-axis o(eps) condition!)
    B_mu = np.stack([
        V * theta_max * np.sin(eps * z),
        np.zeros_like(z),
        np.full_like(z, V),
    ], axis=0)
    assert max_abs(div_vector(B_mu, kvecs)) < 1e-13
    E_mu, bmag = build_frame_from_B(B_mu)
    e1, e2, e3 = E_mu[:, 0], E_mu[:, 1], E_mu[:, 2]

    # Exact field-line label: e3 . grad xi = 0 identically!
    xi = x + (theta_max / eps) * np.cos(eps * z)
    psi_p = (u_star / 2.0) * np.sin(2.0 * xi) * np.sin(2.0 * y)
    w_p = curl_vector(np.stack([psi_p * e3[0], psi_p * e3[1], psi_p * e3[2]], axis=0), kvecs)
    psi_m = (u_star / 2.0) * np.cos(2.0 * xi + 0.7) * np.sin(2.0 * y - 0.4)
    w_m = curl_vector(np.stack([psi_m * e3[0], psi_m * e3[1], psi_m * e3[2]], axis=0), kvecs)
    assert max_abs(div_vector(w_p, kvecs)) < 1e-12
    assert max_abs(div_vector(w_m, kvecs)) < 1e-12

    S_3d = np.einsum("jk...,kj...->...", grad_vector(w_m, kvecs), grad_vector(w_p, kvecs))
    pi_3d = inv_neg_lap_3d(S_3d, kvecs)
    gpi = grad_scalar(pi_3d, kvecs)

    d3_pi_local = np.sum(e3 * gpi, axis=0)
    d3_pi_frozen = gpi[2]
    perp_pi_rms = l2_vec_norm(to_local(E_mu, gpi)[:2])

    alfven_local = bmag * dir_deriv(e3, w_p, kvecs)
    alfven_frozen = V * grad_vector(w_p, kvecs)[2]
    scale_nl = u_star ** 2 * 2.0

    vp = to_local(E_mu, w_p)
    div_perp_vp = dir_deriv(e1, vp[0], kvecs) + dir_deriv(e2, vp[1], kvecs)
    div_perp_err = l2_norm(div_perp_vp) / (u_star * 2.0)

    ratio_d3_local = l2_norm(d3_pi_local) / perp_pi_rms
    ratio_d3_frozen = l2_norm(d3_pi_frozen) / perp_pi_rms
    ratio_alf_local = l2_vec_norm(alfven_local) / scale_nl
    ratio_alf_frozen = l2_vec_norm(alfven_frozen) / scale_nl

    print(f"  eps={eps:.3f}, max angle theta_max={theta_max:.3f} (theta_max/eps={theta_max/eps:.1f}):")
    print(f"    moving-frame |div_perp v+|_L2 / (u*/ell)     = {div_perp_err:.6f}")
    print(f"    moving-frame |d3_loc pi|_L2 / |grad_p pi|_L2 = {ratio_d3_local:.6f}")
    print(f"    frozen-frame |d_z pi|_L2 / |grad_p pi|_L2    = {ratio_d3_frozen:.6f}")
    print(f"    moving-frame ||B| d3_loc w+|_L2 / (u*^2/ell) = {ratio_alf_local:.6f}")
    print(f"    frozen-frame |V d_z w+|_L2 / (u*^2/ell)      = {ratio_alf_frozen:.6f}")
    assert ratio_d3_local < ratio_d3_frozen
    assert ratio_alf_local < 0.25 * ratio_alf_frozen
    assert div_perp_err < 0.05


# ---------------------------------------------------------------------------
# Test 5: Exact radial compactly supported high-pass Poisson kernel support
#         and far-field pressure gradient integral bound
# ---------------------------------------------------------------------------

def test_radial_highpass_green_kernel() -> None:
    print("\n=== Test 5: Radial High-Pass Poisson Kernel Support & Far-Field Bound ===")
    ng = 4000
    s = np.linspace(0.0, 1.0, ng + 1)
    g_unnorm = np.zeros_like(s)
    inside = s < 1.0
    g_unnorm[inside] = np.exp(-1.0 / (1.0 - s[inside] ** 2))
    mass = 4.0 * math.pi * float(np.trapezoid(s * s * g_unnorm, s))
    g = g_unnorm / mass

    max_err_outside = 0.0
    for R in (0.25, 0.5, 0.75, 1.0, 1.05, 1.5, 3.0):
        if R < 1.0:
            m_in = s <= R
            m_out = s >= R
            phi_g = (float(np.trapezoid(s[m_in] ** 2 * g[m_in], s[m_in])) / R
                     + float(np.trapezoid(s[m_out] * g[m_out], s[m_out])))
        else:
            phi_g = float(np.trapezoid(s * s * g, s)) / R
        k_hi = 1.0 / (4.0 * math.pi * R) - phi_g
        if R >= 1.0:
            max_err_outside = max(max_err_outside, abs(k_hi))
        print(f"  R/mu={R:4.2f}: K_hi(R) = {k_hi:.6e}")
    assert max_err_outside < 1e-14

    print("\n  Far-field pressure gradient integral int_{R}^{mu} r^{2h-2} dr (ell=1, mu/ell=10^6):")
    mu_r = 1e6
    for h in (0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0):
        vals = []
        for R in (8.0, 64.0, 512.0):
            if abs(h - 0.5) < 1e-12:
                val = math.log(mu_r / R)
            else:
                val = (mu_r ** (2 * h - 1) - R ** (2 * h - 1)) / (2 * h - 1)
            vals.append(val)
        asym = ("converges ~ R^{-(1-2h)}" if h < 0.5
                else ("log divergence" if abs(h - 0.5) < 1e-12 else "diverges ~ mu^{2h-1}"))
        print(f"    h={h:.4f}: R=8 -> {vals[0]:.6e}, R=64 -> {vals[1]:.6e}, R=512 -> {vals[2]:.6e}  [{asym}]")


# ---------------------------------------------------------------------------
# Test 6: Original angle-rotation check & h=1/3 scaling table (continuity)
# ---------------------------------------------------------------------------

def test_original_checks() -> None:
    print("\n=== Test 6: Angle-Rotation Identity & h=1/3 Scaling Table ===")
    def rot(a, v):
        x, y, z = v
        return (x * math.cos(a) + z * math.sin(a), y, -x * math.sin(a) + z * math.cos(a))

    max_rot_err = 0.0
    for a in (0.2, 0.8, 1.3):
        v = (0.1, 0.3, -0.6)
        hh = 1e-6
        d = [(x - y) / (2 * hh) for x, y in zip(rot(a + hh, v), rot(a - hh, v))]
        err = max(abs(x - y) for x, y in zip(rot(-a, d), (v[2], 0.0, -v[0])))
        max_rot_err = max(max_rot_err, err)
        assert err < 1e-8
    print(f"  max angle-rotation derivative err = {max_rot_err:.3e}")
    for ratio in (8, 64, 512, 4096):
        print(f"  Delta/ell and strain, stress bounds for h=1/3 {ratio} {ratio**(-2/3):.16f} {ratio**(-1/3):.16f}")


def main() -> None:
    test_moving_frame_identities()
    test_three_band_and_stress_scaling()
    test_pressure_closure_and_plancherel()
    test_curved_frame_vs_frozen_frame()
    test_radial_highpass_green_kernel()
    test_original_checks()
    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
