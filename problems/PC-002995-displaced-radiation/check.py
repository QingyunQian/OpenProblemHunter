"""Verification checks for PC-2995: displaced-frame evolution and a posteriori certificate.

Part 1 reproduces the analytically soluble single-mode conserved-source overlap test
and projected constant-force dynamics.
Part 2 simulates a regulated Coulomb-gauge Dirac fermion model (with filled reference
sea, projected instantaneous Coulomb interaction, and non-Hermitian traveling-wave
current coupling) driven by an intense overlapping coherent laser mode, evaluating
R, W, sum_i ||B_i||^2, exact reference errors, energy balance, and scaling with
matter basis size N_f, mode count M, and residual Fock cutoff K.
"""

from math import comb, exp, factorial, sqrt
import math
import time
import numpy as np
from scipy.linalg import svdvals
from scipy.sparse import csc_matrix, eye as speye, kron
from scipy.sparse.linalg import expm_multiply


def run_conserved_source_sanity_checks():
    print("=== PART 1: Analytically soluble conserved-source overlap sanity test ===")
    for K in (2, 4, 8, 12, 16):
        C = []
        for s in (-1, 1):
            v = [exp(-0.5)]
            for k in range(1, K + 1):
                v.append(v[-1] * s * 1j / sqrt(k))
            norm = sum(abs(x) ** 2 for x in v)
            C.append([x / sqrt(norm) for x in v])
        n = sum(k * abs(x) ** 2 for v in C for k, x in enumerate(v)) / 2
        b = sum(sqrt(k) * v[k - 1].conjugate() * v[k] for v in C for k in range(1, len(v))) / 2
        tail = 1.0 - norm
        missed = tail + norm * abs(C[0][-1]) ** 2
        if abs(1.0 - n) > missed + 1e-13 or abs(b) > 1e-13:
            raise ArithmeticError("Conserved-source overlap bound failed")
        print(
            f"source K={K:2d} loss={16 - abs(1 + b) ** 2:.1f} "
            f"total={round(n + 1 + 2 * b.real, 12)} upper_error={missed + 2e-14:.3g}"
        )

    for K in (3, 7, 12):
        def rhs(v):
            return [
                (sqrt(i) * v[i - 1] if i else 0.0) - (sqrt(i + 1) * v[i + 1] if i < K else 0.0)
                for i in range(K + 1)
            ]

        def step(v, u, h):
            return [x + h * y for x, y in zip(v, u)]

        h = 0.0005
        v = [1.0] + [0.0] * K
        for _ in range(2000):
            k1 = rhs(v)
            k2 = rhs(step(v, k1, h / 2))
            k3 = rhs(step(v, k2, h / 2))
            k4 = rhs(step(v, k3, h))
            v = [x + h * (a + 2 * b + 2 * c + d) / 6 for x, a, b, c, d in zip(v, k1, k2, k3, k4)]
        R = exp(0.5) / sqrt(factorial(K + 1))
        W = R * (sqrt(K + 2) + 1.0 / (K + 2))
        n = sum(i * x * x for i, x in enumerate(v))
        bound = (2 * sqrt(n) + W) * W
        if abs(n - 1.0) > bound + 1e-10:
            raise ArithmeticError("Constant-force residual bound failed")
        print(f"constant_force K={K:2d} n_res={n:.12f} residual_bound={bound:.6e}")


def build_dirac_model(Nf, M, m=0.5, dk=0.35, g=0.35, gC=0.15, eta=0.25):
    """Build finite-regulator Coulomb-gauge Dirac operators in the Q=0 sector.

    Each momentum mode p = 0..Nf-1 carries electron (c_p) and positron (d_p) orbitals
    derived from the 2-component Dirac Hamiltonian h_D(k_p) = m sigma_z + k_p sigma_x
    with reference Dirac sea filled. Total normal-ordered charge Q = sum(n_c - n_d) = 0
    has dimension d_f = comb(2*Nf, Nf).
    """
    states = []
    mask_c = (1 << Nf) - 1
    for mask in range(1 << (2 * Nf)):
        if (mask & mask_c).bit_count() == (mask >> Nf).bit_count():
            states.append(mask)
    idx = {s: i for i, s in enumerate(states)}
    df = len(states)
    assert df == comb(2 * Nf, Nf)

    kp = [dk * (p - 0.5 * (Nf - 1)) for p in range(Nf)]
    Ep = [sqrt(m * m + k * k) for k in kp]
    th = [math.atan2(k, m) for k in kp]

    def apply_fermion(mask, bit, create):
        occ = (mask >> bit) & 1
        if create:
            if occ:
                return None, 0
            sgn = -1 if (mask & ((1 << bit) - 1)).bit_count() % 2 else 1
            return mask | (1 << bit), sgn
        if not occ:
            return None, 0
        sgn = -1 if (mask & ((1 << bit) - 1)).bit_count() % 2 else 1
        return mask ^ (1 << bit), sgn

    def bilinear_matrix(bit_a, create_a, bit_b, create_b):
        mat = np.zeros((df, df), dtype=np.complex128)
        for j, s in enumerate(states):
            s1, sgn1 = apply_fermion(s, bit_b, create_b)
            if s1 is None:
                continue
            s2, sgn2 = apply_fermion(s1, bit_a, create_a)
            if s2 is None:
                continue
            row = idx.get(s2)
            if row is not None:
                mat[row, j] += sgn1 * sgn2
        return mat

    Hf = np.zeros((df, df), dtype=np.complex128)
    for j, s in enumerate(states):
        e = 0.0
        for p in range(Nf):
            if (s >> p) & 1:
                e += Ep[p]
            if (s >> (Nf + p)) & 1:
                e += Ep[p]
        Hf[j, j] = e

    u = [np.array([math.cos(t / 2.0), math.sin(t / 2.0)], dtype=np.complex128) for t in th]
    v = [np.array([-math.sin(t / 2.0), math.cos(t / 2.0)], dtype=np.complex128) for t in th]

    def dirac_bilinear(q, p, spin_mat):
        uu = np.vdot(u[q], spin_mat @ u[p])
        uv = np.vdot(u[q], spin_mat @ v[p])
        vu = np.vdot(v[q], spin_mat @ u[p])
        vv = np.vdot(v[q], spin_mat @ v[p])
        Mop = np.zeros((df, df), dtype=np.complex128)
        if abs(uu) > 0.0:
            Mop += uu * bilinear_matrix(q, True, p, False)
        if abs(uv) > 0.0:
            Mop += uv * bilinear_matrix(q, True, Nf + p, True)
        if abs(vu) > 0.0:
            Mop += vu * bilinear_matrix(Nf + q, False, p, False)
        if abs(vv) > 0.0:
            Mop -= vv * bilinear_matrix(Nf + p, True, Nf + q, False)
        return Mop

    # Projected instantaneous Coulomb interaction (momentum transfers ell >= 1)
    I2 = np.eye(2, dtype=np.complex128)
    for ell in range(1, Nf):
        rho = np.zeros((df, df), dtype=np.complex128)
        for p in range(Nf - ell):
            rho += dirac_bilinear(p + ell, p, I2)
        Hf += (gC / (ell * ell)) * (rho.conj().T @ rho)

    # Verify Hermiticity of Hf
    if float(np.max(np.abs(Hf - Hf.conj().T))) > 1e-14:
        raise ArithmeticError("Hf is not Hermitian")

    # M overlapping transverse radiation modes in the band [1.05, 1.05 + 0.08*(M-1)]
    sigma_y = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    omegas = [1.05 + 0.08 * i for i in range(M)]
    J_list = []
    for i in range(M):
        c_diag = 1.0 if i == 0 else 0.45
        c_recoil = eta if i == 0 else 0.7 * eta
        Ji = np.zeros((df, df), dtype=np.complex128)
        for p in range(Nf):
            Ji += c_diag * dirac_bilinear(p, p, sigma_y)
            if p + 1 < Nf:
                Ji += c_recoil * dirac_bilinear(p + 1, p, sigma_y)
        Ji *= -g / sqrt(2.0 * omegas[i])
        J_list.append(Ji)

    return Hf, J_list, omegas, df


def make_fock_ops(M, K, omegas):
    basis = []

    def rec(rem_m, rem_k, cur):
        if rem_m == 1:
            for n in range(rem_k + 1):
                basis.append(cur + (n,))
            return
        for n in range(rem_k + 1):
            rec(rem_m - 1, rem_k - n, cur + (n,))

    rec(M, K, ())
    nb = len(basis)
    assert nb == comb(M + K, K)
    bidx = {b: i for i, b in enumerate(basis)}

    raise_in = [[] for _ in range(M)]
    for idx_s, nvec in enumerate(basis):
        if sum(nvec) < K:
            for i in range(M):
                n2 = list(nvec)
                n2[i] += 1
                raise_in[i].append((idx_s, bidx[tuple(n2)], sqrt(nvec[i] + 1)))
    r_src = [np.array([x[0] for x in lst], dtype=np.intp) for lst in raise_in]
    r_dst = [np.array([x[1] for x in lst], dtype=np.intp) for lst in raise_in]
    r_fac = [np.array([x[2] for x in lst], dtype=np.float64)[:, None] for lst in raise_in]

    shell_K_plus_1 = {}
    for idx_s, nvec in enumerate(basis):
        if sum(nvec) == K:
            for i in range(M):
                n2 = list(nvec)
                n2[i] += 1
                shell_K_plus_1.setdefault(tuple(n2), []).append((i, idx_s, sqrt(nvec[i] + 1)))

    E_phot = np.array([sum(omegas[i] * nvec[i] for i in range(M)) for nvec in basis], dtype=np.float64)[:, None]
    N_tot_vec = np.array([sum(nvec) for nvec in basis], dtype=np.float64)[:, None]
    n_mode_vecs = [np.array([nvec[i] for nvec in basis], dtype=np.float64)[:, None] for i in range(M)]
    return {
        "basis": basis,
        "nb": nb,
        "bidx": bidx,
        "r_src": r_src,
        "r_dst": r_dst,
        "r_fac": r_fac,
        "shell": shell_K_plus_1,
        "E_phot": E_phot,
        "N_tot_vec": N_tot_vec,
        "n_mode_vecs": n_mode_vecs,
    }


def evolve_displaced_system(Hf, J_list, omegas, alpha0, K, K_ref=None, T=4.0, nsteps=800):
    """Integrate the coupled displaced-frame (chi_K, alpha) dynamics via RK4.

    If K_ref is given, also integrates a high-cutoff reference chi_ref in the EXACT
    same prescribed frame (alpha(t), c(t)) driven one-way by chi_K inside each RK4 stage.
    Timing measures ONLY the truncated (chi_K, alpha) solver when K_ref is None.
    """
    M = len(omegas)
    df = Hf.shape[0]
    ops = make_fock_ops(M, K, omegas)
    ops_ref = make_fock_ops(M, K_ref, omegas) if K_ref is not None else None

    chi = np.zeros((ops["nb"], df), dtype=np.complex128)
    chi[0, 0] = 1.0
    alpha = np.array(alpha0, dtype=np.complex128)

    chi_ref = None
    embed_idx = None
    if ops_ref is not None:
        chi_ref = np.zeros((ops_ref["nb"], df), dtype=np.complex128)
        chi_ref[0, 0] = 1.0
        embed_idx = np.array([ops_ref["bidx"][b] for b in ops["basis"]], dtype=np.intp)

    J_dag = [J.conj().T for J in J_list]
    J_T = [J.T for J in J_list]
    omegas_arr = np.array(omegas, dtype=np.float64)
    dt = T / nsteps
    Id = np.eye(df, dtype=np.complex128)

    def get_c(chi_cur):
        return np.array([np.vdot(chi_cur, chi_cur @ J_T[i]) for i in range(M)], dtype=np.complex128)

    def rhs_chi(chi_cur, alpha_cur, c_cur, op):
        Hloc = Hf.copy()
        for i in range(M):
            Hloc += np.conj(alpha_cur[i]) * J_list[i] + alpha_cur[i] * J_dag[i]
        out = chi_cur @ Hloc.T + op["E_phot"] * chi_cur
        for i in range(M):
            Bi = J_list[i] - c_cur[i] * Id
            Bdi = Bi.conj().T
            if len(op["r_src"][i]) > 0:
                out[op["r_dst"][i]] += op["r_fac"][i] * (chi_cur[op["r_src"][i]] @ Bi.T)
                out[op["r_src"][i]] += op["r_fac"][i] * (chi_cur[op["r_dst"][i]] @ Bdi.T)
        return -1j * out

    def residual_and_Bsum(chi_cur, c_cur):
        B_mats = [J_list[i] - c_cur[i] * Id for i in range(M)]
        B_norm_sq = sum(float(svdvals(B)[0]) ** 2 for B in B_mats)
        r_sq = 0.0
        for terms in ops["shell"].values():
            vec = np.zeros(df, dtype=np.complex128)
            for i, idx_s, fac in terms:
                vec -= fac * (B_mats[i] @ chi_cur[idx_s])
            r_sq += float(np.vdot(vec, vec).real)
        return sqrt(r_sq), B_norm_sq

    r_hist = np.empty(nsteps + 1, dtype=np.float64)
    Bsum_hist = np.empty(nsteps + 1, dtype=np.float64)

    t0 = time.perf_counter()
    for step in range(nsteps + 1):
        c0 = get_c(chi)
        r_hist[step], Bsum_hist[step] = residual_and_Bsum(chi, c0)
        if step == nsteps:
            break

        def deriv_all(ch, al, ch_r):
            cc = get_c(ch)
            dch = rhs_chi(ch, al, cc, ops)
            dal = -1j * (omegas_arr * al + cc)
            dch_r = rhs_chi(ch_r, al, cc, ops_ref) if ch_r is not None else None
            return dch, dal, dch_r

        k1_c, k1_a, k1_r = deriv_all(chi, alpha, chi_ref)
        k2_c, k2_a, k2_r = deriv_all(
            chi + 0.5 * dt * k1_c,
            alpha + 0.5 * dt * k1_a,
            None if chi_ref is None else chi_ref + 0.5 * dt * k1_r,
        )
        k3_c, k3_a, k3_r = deriv_all(
            chi + 0.5 * dt * k2_c,
            alpha + 0.5 * dt * k2_a,
            None if chi_ref is None else chi_ref + 0.5 * dt * k2_r,
        )
        k4_c, k4_a, k4_r = deriv_all(
            chi + dt * k3_c,
            alpha + dt * k3_a,
            None if chi_ref is None else chi_ref + dt * k3_r,
        )
        chi = chi + (dt / 6.0) * (k1_c + 2.0 * k2_c + 2.0 * k3_c + k4_c)
        alpha = alpha + (dt / 6.0) * (k1_a + 2.0 * k2_a + 2.0 * k3_a + k4_a)
        if chi_ref is not None:
            chi_ref = chi_ref + (dt / 6.0) * (k1_r + 2.0 * k2_r + 2.0 * k3_r + k4_r)
    elapsed = time.perf_counter() - t0

    # Cumulative R(t) and weighted bound W(t) matching proof.md definitions
    B_sqrt = np.sqrt(Bsum_hist)
    R_arr = np.zeros(nsteps + 1, dtype=np.float64)
    for k in range(nsteps):
        R_arr[k + 1] = R_arr[k] + 0.5 * dt * (r_hist[k] + r_hist[k + 1])
    R_T = float(R_arr[-1])
    W_T = float(np.trapezoid(sqrt(K + 2) * r_hist + R_arr * B_sqrt, dx=dt))

    def compute_observables(ch, al, op):
        b = np.zeros(M, dtype=np.complex128)
        n_res = np.zeros(M, dtype=np.float64)
        for i in range(M):
            if len(op["r_src"][i]) > 0:
                b[i] = np.vdot(ch[op["r_src"][i]], op["r_fac"][i] * ch[op["r_dst"][i]])
            n_res[i] = float(np.sum(op["n_mode_vecs"][i] * (np.abs(ch) ** 2)))
        m_amp = al + b
        n_conn = n_res - np.abs(b) ** 2
        N_tot = np.abs(m_amp) ** 2 + n_conn
        E_mf0 = float(np.sum(omegas_arr * (np.abs(alpha0) ** 2)))
        E_mfT = float(np.sum(omegas_arr * (np.abs(m_amp) ** 2)))
        E_conn = float(np.sum(omegas_arr * n_conn))

        Hloc = Hf.copy()
        for i in range(M):
            Hloc += np.conj(al[i]) * J_list[i] + al[i] * J_dag[i]
        E_mi = float(np.vdot(ch, ch @ Hloc.T).real)
        for i in range(M):
            if len(op["r_src"][i]) > 0:
                term = np.vdot(ch[op["r_dst"][i]], op["r_fac"][i] * (ch[op["r_src"][i]] @ J_T[i]))
                E_mi += 2.0 * float(term.real)
        return {
            "b": b,
            "m": m_amp,
            "n_res": n_res,
            "n_conn": n_conn,
            "N_tot": N_tot,
            "loss_mf": E_mf0 - E_mfT,
            "E_mf0": E_mf0,
            "E_conn": E_conn,
            "E_mi": E_mi,
            "E_tot": E_mfT + E_conn + E_mi,
        }

    obs = compute_observables(chi, alpha, ops)
    chi0 = np.zeros((ops["nb"], df), dtype=np.complex128)
    chi0[0, 0] = 1.0
    obs0 = compute_observables(chi0, np.array(alpha0, dtype=np.complex128), ops)

    # Per-mode certificate bounds from proof.md
    norm_a = np.sqrt(obs["n_res"])
    delta = W_T + R_T * norm_a
    bnd_nres = (2.0 * norm_a + W_T) * W_T
    bnd_N = bnd_nres + 2.0 * np.abs(alpha) * delta
    bnd_loss = float(np.sum(omegas_arr * (2.0 * np.abs(obs["m"]) + delta) * delta))

    # Operation count per RK4 step: (1 local Hloc + 2M raising/lowering) * 4 stages
    nnz_edges = sum(len(ops["r_src"][i]) for i in range(M))
    matvec_work = 4 * df * df * (ops["nb"] + 2 * nnz_edges)

    res = {
        "dim": ops["nb"] * df,
        "nb": ops["nb"],
        "df": df,
        "matvec_work": matvec_work,
        "elapsed": elapsed,
        "norm_err": abs(float(np.linalg.norm(chi)) - 1.0),
        "energy_bal_err": abs(obs["E_tot"] - obs0["E_tot"]),
        "obs": obs,
        "alpha": alpha,
        "R": R_T,
        "W": W_T,
        "min_Bsum": float(np.min(Bsum_hist)),
        "max_Bsum": float(np.max(Bsum_hist)),
        "int_Bsqrt": float(np.trapezoid(B_sqrt, dx=dt)),
        "delta": delta,
        "bnd_nres": bnd_nres,
        "bnd_N": bnd_N,
        "bnd_loss": bnd_loss,
    }

    if chi_ref is not None:
        obs_r = compute_observables(chi_ref, alpha, ops_ref)
        diff = chi_ref.copy()
        diff[embed_idx] -= chi
        err_e = float(np.linalg.norm(diff))
        err_we = float(np.linalg.norm(np.sqrt(ops_ref["N_tot_vec"] + 1.0) * diff))
        err_m = np.abs(obs_r["m"] - obs["m"])
        err_nres = np.abs(obs_r["n_res"] - obs["n_res"])
        err_N = np.abs(obs_r["N_tot"] - obs["N_tot"])
        err_loss = abs(obs_r["loss_mf"] - obs["loss_mf"])

        # Assert every single certificate inequality holds!
        tol = 1e-10
        if err_e > R_T + tol:
            raise ArithmeticError(f"State bound violated: {err_e} > {R_T}")
        if err_we > W_T + tol:
            raise ArithmeticError(f"Weighted norm bound violated: {err_we} > {W_T}")
        if np.any(err_m > delta + tol):
            raise ArithmeticError(f"Amplitude bound violated: {err_m} > {delta}")
        if np.any(err_nres > bnd_nres + tol):
            raise ArithmeticError(f"Residual occupation bound violated: {err_nres} > {bnd_nres}")
        if np.any(err_N > bnd_N + tol):
            raise ArithmeticError(f"Photon spectrum bound violated: {err_N} > {bnd_N}")
        if err_loss > bnd_loss + tol:
            raise ArithmeticError(f"Mean-field loss bound violated: {err_loss} > {bnd_loss}")

        res["ref"] = {
            "obs": obs_r,
            "err_e": err_e,
            "err_we": err_we,
            "err_m": err_m,
            "err_nres": err_nres,
            "err_N": err_N,
            "err_loss": err_loss,
        }
    return res


def exact_undisplaced_single_mode(Hf, J1, omega1, alpha0, T=4.0, N_raw=80):
    """Exact time-independent undisplaced evolution exp(-i H T) |0>_f x |alpha0>."""
    df = Hf.shape[0]
    n_dim = N_raw + 1
    a_mat = csc_matrix(
        (np.sqrt(np.arange(1, n_dim, dtype=np.float64)), (np.arange(N_raw), np.arange(1, n_dim))),
        shape=(n_dim, n_dim),
    )
    adag_mat = a_mat.conj().T
    n_mat = csc_matrix(
        (np.arange(n_dim, dtype=np.float64), (np.arange(n_dim), np.arange(n_dim))),
        shape=(n_dim, n_dim),
    )
    H_full = (
        kron(speye(n_dim, format="csc"), csc_matrix(Hf), format="csc")
        + omega1 * kron(n_mat, speye(df, format="csc"), format="csc")
        + kron(adag_mat, csc_matrix(J1), format="csc")
        + kron(a_mat, csc_matrix(J1.conj().T), format="csc")
    )
    coh = np.zeros(n_dim, dtype=np.complex128)
    coh[0] = exp(-0.5 * abs(alpha0) ** 2)
    for k in range(1, n_dim):
        coh[k] = coh[k - 1] * alpha0 / sqrt(k)
    if abs(1.0 - float(np.sum(np.abs(coh) ** 2))) > 1e-15:
        raise ArithmeticError("Raw Fock cutoff too small for initial coherent state")
    psi0 = np.zeros((n_dim, df), dtype=np.complex128)
    psi0[:, 0] = coh
    psiT = expm_multiply(-1j * T * H_full, psi0.ravel()).reshape(n_dim, df)
    top_weight = float(np.sum(np.abs(psiT[-1]) ** 2))
    if top_weight > 1e-14:
        raise ArithmeticError(f"Undisplaced top-shell weight too large: {top_weight}")
    m_amp = np.vdot(psiT[:-1], np.sqrt(np.arange(1, n_dim))[:, None] * psiT[1:])
    N_tot = float(np.sum(np.arange(n_dim)[:, None] * (np.abs(psiT) ** 2)))
    loss_mf = omega1 * (abs(alpha0) ** 2 - abs(m_amp) ** 2)
    return {
        "m": m_amp,
        "N_tot": N_tot,
        "n_conn": N_tot - abs(m_amp) ** 2,
        "loss_mf": loss_mf,
        "top_weight": top_weight,
    }


def run_dynamical_dirac_checks():
    print("\n=== PART 2A: Dynamical Dirac matter (Nf=2, df=6, M=1, alpha0=3.0, T=4.0) ===")
    Hf, J_list, omegas, df = build_dirac_model(Nf=2, M=1)
    ex = exact_undisplaced_single_mode(Hf, J_list[0], omegas[0], 3.0 + 0.0j, T=4.0, N_raw=80)
    print(
        f"exact_undisplaced(N_raw=80,dim={81 * df}): m={ex['m'].real:.8f}{ex['m'].imag:+.8f}j "
        f"N_tot={ex['N_tot']:.8f} n_conn={ex['n_conn']:.8f} "
        f"loss_mf={ex['loss_mf']:.8f} ({100.0 * ex['loss_mf'] / (omegas[0] * 9.0):.2f}%) "
        f"top_weight={ex['top_weight']:.2e}"
    )

    # Step-halving check at K=16 to confirm time-step residual << truncation residual
    r800 = evolve_displaced_system(Hf, J_list, omegas, [3.0 + 0.0j], K=16, K_ref=None, T=4.0, nsteps=800)
    r1600 = evolve_displaced_system(Hf, J_list, omegas, [3.0 + 0.0j], K=16, K_ref=None, T=4.0, nsteps=1600)
    dt_diff_N = abs(r1600["obs"]["N_tot"][0] - r800["obs"]["N_tot"][0])
    dt_diff_L = abs(r1600["obs"]["loss_mf"] - r800["obs"]["loss_mf"])
    print(f"rk4_step_check(K=16, nsteps=800 vs 1600): dN={dt_diff_N:.2e} dLoss={dt_diff_L:.2e}")

    for K in (4, 6, 8, 10, 12, 16):
        r = evolve_displaced_system(Hf, J_list, omegas, [3.0 + 0.0j], K=K, K_ref=26, T=4.0, nsteps=1600)
        rf = r["ref"]
        err_N_ex = abs(ex["N_tot"] - r["obs"]["N_tot"][0])
        err_L_ex = abs(ex["loss_mf"] - r["obs"]["loss_mf"])
        err_m_ex = abs(ex["m"] - r["obs"]["m"][0])
        # Verify bounds ALSO hold against the independent exact undisplaced evolution!
        if err_m_ex > r["delta"][0] + 1e-8 or err_N_ex > r["bnd_N"][0] + 1e-8 or err_L_ex > r["bnd_loss"] + 1e-8:
            raise ArithmeticError("Exact undisplaced error exceeded certificate bound")
        print(
            f"M=1 K={K:2d} dim={r['dim']:3d} "
            f"B2=[{r['min_Bsum']:.4f},{r['max_Bsum']:.4f}] intB={r['int_Bsqrt']:.4f} "
            f"R={r['R']:.3e} (e={rf['err_e']:.3e}) W={r['W']:.3e} (we={rf['err_we']:.3e}) "
            f"errN={err_N_ex:.2e}<={r['bnd_N'][0]:.2e} "
            f"errL={err_L_ex:.2e}<={r['bnd_loss']:.2e} Ebal={r['energy_bal_err']:.2e}"
        )

    print("\n=== PART 2B: Two-mode overlapping radiation (Nf=2, df=6, M=2, omega=[1.05,1.13]) ===")
    Hf2, J2, om2, _ = build_dirac_model(Nf=2, M=2)
    for K in (4, 6, 8, 10, 12):
        r = evolve_displaced_system(Hf2, J2, om2, [3.0 + 0.0j, 0.0j], K=K, K_ref=16, T=4.0, nsteps=800)
        rf = r["ref"]
        print(
            f"M=2 K={K:2d} dim={r['dim']:3d} loss={r['obs']['loss_mf']:.5f} "
            f"N1={r['obs']['N_tot'][0]:.5f}(conn={r['obs']['n_conn'][0]:.4f}) "
            f"N2={r['obs']['N_tot'][1]:.5f}(coh={abs(r['obs']['m'][1])**2:.4f},conn={r['obs']['n_conn'][1]:.4f}) "
            f"B2max={r['max_Bsum']:.4f} R={r['R']:.3e}(e={rf['err_e']:.3e}) W={r['W']:.3e} "
            f"errN1={rf['err_N'][0]:.2e}<={r['bnd_N'][0]:.2e} "
            f"errN2={rf['err_N'][1]:.2e}<={r['bnd_N'][1]:.2e}"
        )

    print("\n=== PART 2C: Matter-basis scaling (M=1, K=12, Nf=1..4; timed without reference) ===")
    for Nf in (1, 2, 3, 4):
        Hf_n, J_n, om_n, df_n = build_dirac_model(Nf=Nf, M=1)
        r = evolve_displaced_system(Hf_n, J_n, om_n, [3.0 + 0.0j], K=12, K_ref=None, T=4.0, nsteps=800)
        print(
            f"Nf={Nf} df={df_n:2d} dim={r['dim']:4d} work={r['matvec_work']:9d} t={r['elapsed']:.3f}s "
            f"loss={r['obs']['loss_mf']:.4f} ({100.0 * r['obs']['loss_mf'] / (om_n[0] * 9.0):.1f}%) "
            f"n_conn={r['obs']['n_conn'][0]:.4f} B2max={r['max_Bsum']:.4f} "
            f"R={r['R']:.3e} W={r['W']:.3e} bndN={r['bnd_N'][0]:.3e}"
        )

    print("\n=== PART 2D: Radiation-mode scaling (Nf=2, df=6, K=8, M=1..4; timed without reference) ===")
    for M in (1, 2, 3, 4):
        Hf_m, J_m, om_m, _ = build_dirac_model(Nf=2, M=M)
        a0 = [3.0 + 0.0j] + [0.0j] * (M - 1)
        r = evolve_displaced_system(Hf_m, J_m, om_m, a0, K=8, K_ref=None, T=4.0, nsteps=800)
        # Also run reference verification separately for M <= 3
        ref_tag = ""
        if M <= 3:
            K_ref = 14 if M <= 2 else 11
            rv = evolve_displaced_system(Hf_m, J_m, om_m, a0, K=8, K_ref=K_ref, T=4.0, nsteps=800)
            ref_tag = f" [verified err_e={rv['ref']['err_e']:.2e}<=R, errN1={rv['ref']['err_N'][0]:.2e}<=bndN1]"
        print(
            f"M={M} nb={r['nb']:3d} dim={r['dim']:4d} work={r['matvec_work']:9d} t={r['elapsed']:.3f}s "
            f"loss={r['obs']['loss_mf']:.4f} n_conn_tot={float(np.sum(r['obs']['n_conn'])):.4f} "
            f"B2max={r['max_Bsum']:.4f} R={r['R']:.3e} W={r['W']:.3e} bndN1={r['bnd_N'][0]:.3e}{ref_tag}"
        )

    print("\nALL PC-2995 VERIFICATION CHECKS PASSED")


if __name__ == "__main__":
    run_conserved_source_sanity_checks()
    run_dynamical_dirac_checks()
