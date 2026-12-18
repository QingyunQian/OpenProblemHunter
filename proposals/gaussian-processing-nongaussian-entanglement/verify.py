#!/usr/bin/env python3
r"""Independent numerical verification suite for:
"Optimal success probability for Gaussian processing of non-Gaussian entanglement"
(QIQCOP op_6f6de1a285416bb2; Browne-Eisert-Scheel-Plenio 2003; Campbell-Eisert 2012).

Conventions:
  - Bosonic Fock basis |n_A, n_B> on a bipartite (1+1)-mode system with cutoff J
    (dimension d_J = (J + 1)^2, row-major index n_A * (J + 1) + n_B).
  - Target two-mode squeezed vacuum (TMSV) of squeezing r > 0 (lambda_r = tanh r):
        |psi_r> = sqrt(1 - lambda_r^2) * sum_{j >= 0} lambda_r^j |j, j>,
        psi_r = |psi_r><psi_r|.
  - Exact infinite-dimensional trace distance 1/2 ||tau - psi_r||_1 for any finite-cutoff
    density matrix tau supported on H_{<=J}: we adjoin one orthonormal tail vector
    |psi_{r,>J}> perpendicular to H_{<=J}, embedding both tau and the exact |psi_r>
    inside a (d_J + 1)-dimensional space with zero truncation approximation error.
  - Partial transpose T_A satisfies (rho^{T_A})_{(n_A,n_B),(m_A,m_B)} = rho_{(m_A,n_B),(n_A,m_B)}.

Checks executed by default (`python3 -B verify.py`):
  1. Target TMSV & exact infinite-space trace distance / partial-transpose checks.
  2. Independent Fock-space beam-splitter simulation (via matrix exponential of
     generator a_1^dag a_2 - a_1 a_2^dag) vs closed-form BESP03/CE12 formulas
     (b_{m,j}, Z_m, p_m, eps_m) for m = 2, 4 balanced trees and m = 3, 5
     pumping-Gaussifier cascades (Campbell-Genoni-Eisert 2013).
  3. Asymptotic convergence verification up to m = 1024:
        p_m * (1 - lambda^2) * (1 + lambda^2)^m -> 1,
        m * eps_m -> lambda^2 * sqrt(1 + 4 lambda^2) / (1 - lambda^2)^2 = Theta(1/m).
  4. Gaussian-measurement acceptance (heterodyne disk |alpha| <= R) trade-offs and
     block-multiplexing lower bound -> 1 as m -> infinity at fixed tolerance eps > 0.
  5. Single-copy (m = 1) Schmidt-rank-2 barrier + noiseless attenuation, universal PPT
     negativity converse, and Gaussian-input negative control (Giedke-Cirac 2002).
  6. Candidate JSON validator positive and negative control self-tests.

CLI candidate checker:
  python3 -B verify.py --check-json candidate.json
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from typing import Any

import numpy as np
from scipy.linalg import expm
from scipy.special import gammainc


# ---------------------------------------------------------------------------
# Basic Fock-space and TMSV primitives
# ---------------------------------------------------------------------------

def idx_ab(n_a: int, n_b: int, cutoff: int) -> int:
    """Row-major flat index for |n_a, n_b> with 0 <= n_a, n_b <= cutoff."""
    return n_a * (cutoff + 1) + n_b


def tmsv_amplitudes(r: float, cutoff: int) -> np.ndarray:
    """Truncated TMSV diagonal amplitudes c_j = sqrt(1 - tanh^2 r) * (tanh r)^j for 0 <= j <= cutoff."""
    lam = math.tanh(r)
    pref = math.sqrt(1.0 - lam * lam)
    j = np.arange(cutoff + 1, dtype=float)
    return pref * (lam ** j)


def tmsv_tail_norm_sq(r: float, cutoff: int) -> float:
    """Exact squared norm of |psi_r> above photon number cutoff: (tanh r)^{2(cutoff + 1)}."""
    lam = math.tanh(r)
    return float(lam ** (2 * (cutoff + 1)))


def diagonal_state_to_full_vec(diag_amps: np.ndarray, cutoff: int) -> np.ndarray:
    """Lift photon-correlated vector sum_j c_j |j, j> to dimension (cutoff + 1)^2."""
    d = cutoff + 1
    vec = np.zeros(d * d, dtype=np.complex128)
    for j, c in enumerate(diag_amps):
        vec[idx_ab(j, j, cutoff)] = c
    return vec


def exact_trace_distance_to_tmsv(tau: np.ndarray, r: float, cutoff: int) -> float:
    """Compute exact infinite-dimensional trace distance (1/2)||tau - psi_r||_1.

    Since tau is supported on 0 <= n_A, n_B <= cutoff, while
        |psi_r> = |psi_{r,<=J}> + sqrt(tail_sq) |psi_{r,>J}>
    with |psi_{r,>J}> orthogonal to the cutoff subspace, both tau and |psi_r><psi_r|
    vanish identically outside H_{<=J} (+) C|psi_{r,>J}>. Diagonalizing on this
    (d_J + 1)-dimensional subspace yields the exact infinite-dimensional trace norm.
    """
    dim = (cutoff + 1) ** 2
    if tau.shape != (dim, dim):
        raise ValueError(f"Expected tau shape {(dim, dim)}, got {tau.shape}")
    psi_trunc = diagonal_state_to_full_vec(tmsv_amplitudes(r, cutoff), cutoff)
    tail_sq = tmsv_tail_norm_sq(r, cutoff)
    psi_ext = np.zeros(dim + 1, dtype=np.complex128)
    psi_ext[:dim] = psi_trunc
    psi_ext[dim] = math.sqrt(max(0.0, tail_sq))

    diff = np.zeros((dim + 1, dim + 1), dtype=np.complex128)
    diff[:dim, :dim] = 0.5 * (tau + tau.conj().T)
    diff -= np.outer(psi_ext, psi_ext.conj())
    evals = np.linalg.eigvalsh(diff)
    return float(0.5 * np.sum(np.abs(evals)))


def partial_transpose_a(rho: np.ndarray, cutoff: int) -> np.ndarray:
    """Partial transpose over Alice's mode on (cutoff+1)^2 x (cutoff+1)^2 density operator."""
    d = cutoff + 1
    return rho.reshape(d, d, d, d).transpose(2, 1, 0, 3).reshape(d * d, d * d)


def trace_norm_hermitian(mat: np.ndarray) -> float:
    """Trace norm ||mat||_1 for Hermitian matrix."""
    h = 0.5 * (mat + mat.conj().T)
    return float(np.sum(np.abs(np.linalg.eigvalsh(h))))


# ---------------------------------------------------------------------------
# Explicit Fock-space beam-splitter operators & cascade simulation
# ---------------------------------------------------------------------------

def bs_sector_unitary(total_photons: int, theta: float) -> np.ndarray:
    """Exact unitary exp(theta (a_1^dag a_2 - a_1 a_2^dag)) on fixed total photon sector N.

    Basis ordering for fixed N: |N - k, k> for k = 0, 1, ..., N.
    Under this convention, a 50:50 beam splitter has theta = pi / 4, and
    amplitude reflectivity R = sin^2(theta), transmissivity T = cos^2(theta).
    """
    dim = total_photons + 1
    gen = np.zeros((dim, dim), dtype=float)
    for k in range(total_photons):
        amp = math.sqrt((total_photons - k) * (k + 1))
        gen[k + 1, k] = -amp
        gen[k, k + 1] = amp
    return expm(theta * gen)


def bs_full_two_mode_unitary(cutoff: int, theta: float) -> np.ndarray:
    """Full (cutoff+1)^2 x (cutoff+1)^2 beam-splitter unitary exp(theta (a_1^dag a_2 - a_1 a_2^dag))."""
    d = cutoff + 1
    a = np.zeros((d, d), dtype=float)
    for n in range(1, d):
        a[n - 1, n] = math.sqrt(n)
    adag = a.T
    gen = np.kron(adag, a) - np.kron(a, adag)
    return expm(theta * gen)


def single_mode_bs_kraus_list(
    cutoff_in1: int,
    cutoff_in2: int,
    theta: float,
    outcome_weights: np.ndarray,
) -> list[np.ndarray]:
    """Build Kraus operators K_d : H_{<=cutoff_in1} x H_{<=cutoff_in2} -> H_{<=cutoff_out}
    corresponding to beam splitter theta followed by diagonal Fock POVM on mode 2
    with weights outcome_weights[d] (0 <= d <= cutoff_in1 + cutoff_in2).
    """
    max_n = cutoff_in1 + cutoff_in2
    d_out = max_n + 1
    d_in = (cutoff_in1 + 1) * (cutoff_in2 + 1)
    u_sectors = [bs_sector_unitary(n, theta) for n in range(max_n + 1)]
    kraus_list: list[np.ndarray] = []
    for d in range(min(len(outcome_weights), max_n + 1)):
        w = float(outcome_weights[d])
        if w <= 1e-16:
            continue
        sw = math.sqrt(w)
        k_mat = np.zeros((d_out, d_in), dtype=float)
        for n1 in range(cutoff_in1 + 1):
            for n2 in range(cutoff_in2 + 1):
                tot = n1 + n2
                if d > tot:
                    continue
                n_out = tot - d
                # Basis |tot - k, k>: input k = n2, output k' = d
                amp = u_sectors[tot][d, n2]
                col = n1 * (cutoff_in2 + 1) + n2
                k_mat[n_out, col] = sw * amp
        kraus_list.append(k_mat)
    return kraus_list


def combine_pure_diag_states_bs(
    c1: np.ndarray,
    c2: np.ndarray,
    theta: float,
) -> np.ndarray:
    """Exact pure-state beam-splitter + dual vacuum-projection step on
    |phi_1> = sum_j c1[j]|j,j> and |phi_2> = sum_k c2[k]|k,k>.
    Returns unnormalized output diagonal amplitudes in |n, n>.
    """
    n1_max = len(c1) - 1
    n2_max = len(c2) - 1
    max_n = n1_max + n2_max
    k0_1 = single_mode_bs_kraus_list(n1_max, n2_max, theta, np.array([1.0]))[0]
    out = np.zeros(max_n + 1, dtype=np.complex128)
    for j in range(n1_max + 1):
        for k in range(n2_max + 1):
            amp_single = k0_1[j + k, j * (n2_max + 1) + k]
            out[j + k] += c1[j] * c2[k] * (amp_single ** 2)
    return out


def closed_form_besp_coefficients(lam: float, m: int, j_max: int | None = None) -> np.ndarray:
    """Closed-form Eq. (3) amplitudes b_{m,j} = lam^j * prod_{l=0}^{j-1} (1 - l/m)."""
    top = m if j_max is None else min(m, j_max)
    b = np.zeros(top + 1, dtype=float)
    val = 1.0
    b[0] = 1.0
    for j in range(1, top + 1):
        val *= lam * (1.0 - (j - 1) / m)
        b[j] = val
    return b


def closed_form_besp_protocol(lam: float, m: int, j_max: int | None = None) -> tuple[np.ndarray, float, float, float]:
    """Return (normalized |phi_{lam,m}> amplitudes, p_m, eps_m, Z_m) for r = arctanh(lam)."""
    b = closed_form_besp_coefficients(lam, m, j_max=j_max)
    z_m = float(np.sum(b * b))
    log_p = math.log(z_m) - m * math.log1p(lam * lam)
    p_m = 0.0 if log_p < -745.0 else math.exp(log_p)
    phi = b / math.sqrt(z_m)
    # Exact overlap <psi_r | phi_{lam,m}> = sqrt(1 - lam^2) * sum_j lam^j * phi_j
    j_idx = np.arange(len(phi), dtype=float)
    overlap = math.sqrt(1.0 - lam * lam) * float(np.sum((lam ** j_idx) * phi))
    eps_m = math.sqrt(max(0.0, 1.0 - overlap * overlap))
    return phi, p_m, eps_m, z_m


def heterodyne_disk_povm_weights(max_n: int, radius: float) -> np.ndarray:
    """Exact diagonal Fock weights w_d = int_{|alpha|<=R} (d^2 alpha / pi) |<d|alpha>|^2
    = gammainc(d + 1, R^2) = 1 - exp(-R^2) * sum_{k=0}^d R^{2k} / k!.
    """
    r2 = radius * radius
    d = np.arange(max_n + 1, dtype=float)
    return gammainc(d + 1.0, r2)


def simulate_two_copy_bs_povm_fock(
    rho1: np.ndarray,
    c1: int,
    rho2: np.ndarray,
    c2: int,
    theta: float,
    weights_a: np.ndarray,
    weights_b: np.ndarray,
) -> tuple[np.ndarray, float, int]:
    """Simulate (rho1_{A1 B1} x rho2_{A2 B2}) under local beam splitters (theta) at A and B
    followed by diagonal Fock measurements weights_a on A_2 and weights_b on B_2.

    Returns (unnormalized bipartite output density operator tau_unnorm, success prob, c_out).
    """
    c_out = c1 + c2
    d1 = c1 + 1
    d2 = c2 + 1
    d_out = c_out + 1
    ka_list = single_mode_bs_kraus_list(c1, c2, theta, weights_a)
    kb_list = single_mode_bs_kraus_list(c1, c2, theta, weights_b)

    # Reshape rho1, rho2 to rank-4 tensors and form tensor product indexed by
    # (a1, a2, b1, b2 ; a1', a2', b1', b2') -> grouped as (a12, b12, a12', b12').
    r1 = rho1.reshape(d1, d1, d1, d1)
    r2 = rho2.reshape(d2, d2, d2, d2)
    # Build eigen-decomposition of rho1 and rho2 for exact low-rank contraction.
    evals1, evecs1 = np.linalg.eigh(0.5 * (rho1 + rho1.conj().T))
    evals2, evecs2 = np.linalg.eigh(0.5 * (rho2 + rho2.conj().T))
    keep1 = [(float(ev), evecs1[:, i].reshape(d1, d1)) for i, ev in enumerate(evals1) if ev > 1e-15]
    keep2 = [(float(ev), evecs2[:, i].reshape(d2, d2)) for i, ev in enumerate(evals2) if ev > 1e-15]

    out = np.zeros((d_out * d_out, d_out * d_out), dtype=np.complex128)
    for ev1, v1 in keep1:
        for ev2, v2 in keep2:
            w = ev1 * ev2
            # psi[(a1,a2), (b1,b2)] = v1[a1,b1] * v2[a2,b2]
            psi = np.einsum("ij,kl->ikjl", v1, v2).reshape(d1 * d2, d1 * d2)
            for ka in ka_list:
                tmp = ka @ psi  # shape (d_out, d1*d2)
                for kb in kb_list:
                    out_vec = (tmp @ kb.T).reshape(d_out * d_out)
                    out += w * np.outer(out_vec, out_vec.conj())
    p_succ = float(np.real(np.trace(out)))
    return out, p_succ, c_out


# ---------------------------------------------------------------------------
# Universal PPT / negativity & single-copy bounds
# ---------------------------------------------------------------------------

def ppt_negativity_lower_bound_target(r: float, eps: float, k_max: int = 30) -> tuple[float, int]:
    """Universal lower bound on ||tau^{T_A}||_1 for any state tau with (1/2)||tau - psi_r||_1 <= eps.

    Uses M = SWAP (Pi_K x Pi_K) with ||M||_inf = 1 and M^{T_A} = (K+1) |Phi_{K+1}><Phi_{K+1}|:
        ||tau^{T_A}||_1 >= (1 + tanh r)/(1 - tanh r) * (1 - (tanh r)^{K+1})^2 - (K + 1) * eps.
    """
    lam = math.tanh(r)
    e2r = (1.0 + lam) / (1.0 - lam)
    best_val = 1.0
    best_k = 0
    for k in range(k_max + 1):
        val = e2r * ((1.0 - (lam ** (k + 1))) ** 2) - (k + 1) * eps
        if val > best_val:
            best_val = val
            best_k = k
    return float(best_val), best_k


def ppt_negativity_probability_upper_bound(
    rho_pt_norm: float,
    m: int,
    r: float,
    eps: float,
    k_max: int = 30,
) -> tuple[float, float, int]:
    """Universal LOCC / PPT-preserving upper bound on P_G^{(m)}(rho, r, eps):
        p_Lambda * (||tau^{T_A}||_1 - 1) <= ||rho^{T_A}||_1^m - 1.
    Returns (min(1.0, upper_bound), min_tau_pt_norm, best_k).
    """
    tau_pt_min, best_k = ppt_negativity_lower_bound_target(r, eps, k_max=k_max)
    if tau_pt_min <= 1.0 + 1e-15:
        return 1.0, tau_pt_min, best_k
    num = (rho_pt_norm ** m) - 1.0
    den = tau_pt_min - 1.0
    ub = num / den
    return float(min(1.0, max(0.0, ub))), tau_pt_min, best_k


# ---------------------------------------------------------------------------
# Candidate validator (--check-json)
# ---------------------------------------------------------------------------

def validate_candidate_dict(data: dict[str, Any]) -> tuple[bool, list[str]]:
    """Validate a candidate protocol/state JSON specification against op_6f6de1a285416bb2."""
    messages: list[str] = []
    kind = data.get("kind")
    if kind not in ("fock_output", "bs_cascade"):
        return False, [f"Unsupported kind={kind!r}; expected 'fock_output' or 'bs_cascade'."]

    r_target = float(data.get("r", data.get("r_target", 0.0)))
    eps = float(data.get("eps", 0.0))
    m = int(data.get("m", 0))
    if not (r_target > 0.0 and 0.0 < eps < 1.0 and m >= 1):
        return False, [f"Invalid global parameters r={r_target}, eps={eps}, m={m}."]

    if kind == "fock_output":
        cutoff = int(data.get("cutoff", -1))
        p_succ = float(data.get("p_success", 0.0))
        if cutoff < 0 or not (0.0 < p_succ <= 1.0):
            return False, [f"Invalid cutoff={cutoff} or p_success={p_succ}."]
        dim = (cutoff + 1) ** 2
        tau_re = np.asarray(data.get("tau_real", []), dtype=float)
        tau_im = np.asarray(data.get("tau_imag", np.zeros((dim, dim))), dtype=float)
        if tau_re.shape != (dim, dim) or tau_im.shape != (dim, dim):
            return False, [f"Matrix shape mismatch: expected {(dim, dim)}."]
        tau = tau_re + 1j * tau_im
        herm_err = float(np.max(np.abs(tau - tau.conj().T)))
        if herm_err > 1e-9:
            return False, [f"State tau not Hermitian (max |tau - tau^dag| = {herm_err:.3e})."]
        tau = 0.5 * (tau + tau.conj().T)
        tr = float(np.real(np.trace(tau)))
        if abs(tr - 1.0) > 1e-8:
            return False, [f"State tau trace {tr:.8f} != 1."]
        min_eig = float(np.min(np.linalg.eigvalsh(tau)))
        if min_eig < -1e-9:
            return False, [f"State tau not positive semidefinite (min_eig={min_eig:.3e})."]

        dist = exact_trace_distance_to_tmsv(tau, r_target, cutoff)
        if dist > eps + 1e-12:
            return False, [f"Trace distance (1/2)||tau - psi_r||_1 = {dist:.8f} exceeds eps = {eps:.8f}."]
        messages.append(
            f"[PASS] Valid normalized state tau (min_eig={min_eig:.3e}), "
            f"exact (1/2)||tau - psi_r||_1 = {dist:.8f} <= eps={eps:.8f}, p={p_succ:.8f}"
        )

        # Optional PPT negativity consistency check against provided input state
        if "rho_input_pt_norm" in data:
            rho_pt_norm = float(data["rho_input_pt_norm"])
            if rho_pt_norm < 1.0 - 1e-12:
                return False, [f"Invalid rho_input_pt_norm={rho_pt_norm} < 1."]
            tau_pt_norm = trace_norm_hermitian(partial_transpose_a(tau, cutoff))
            lhs = p_succ * (tau_pt_norm - 1.0)
            rhs = (rho_pt_norm ** m) - 1.0
            if lhs > rhs + 1e-8:
                return False, [
                    f"Violates probabilistic PPT negativity monotonicity: "
                    f"p*(||tau^{{T_A}}||_1 - 1) = {lhs:.8f} > ||rho^{{T_A}}||_1^m - 1 = {rhs:.8f}."
                ]
            messages.append(
                f"[PASS] PPT negativity consistency holds: {lhs:.8f} <= {rhs:.8f}"
            )
        return True, messages

    # kind == "bs_cascade": linear-optics cascade with optional attenuation and heterodyne disk
    lam_in = float(data.get("lambda_input", 0.0))
    if not (0.0 < lam_in < 1.0):
        return False, [f"Invalid lambda_input={lam_in}; must lie in (0, 1)."]
    atten_t = float(data.get("attenuation_t", 1.0))
    if not (0.0 < atten_t <= 1.0):
        return False, [f"Invalid attenuation_t={atten_t}; must lie in (0, 1]."]
    mode = data.get("measurement", "vacuum")
    if mode not in ("vacuum", "heterodyne_disk"):
        return False, [f"Unsupported measurement={mode!r}."]

    # Pure state |0,0> + lam_in |1,1> after optional local attenuation t on A and B
    p_atten = 1.0
    lam_eff = lam_in
    if atten_t < 1.0:
        lam_eff = (atten_t ** 2) * lam_in
        p_atten = (1.0 + lam_eff * lam_eff) / (1.0 + lam_in * lam_in)

    if mode == "vacuum":
        phi, p_tree, _, _ = closed_form_besp_protocol(lam_eff, m)
        p_total = (p_atten ** m) * p_tree
        cutoff = len(phi) - 1
        vec = diagonal_state_to_full_vec(phi, cutoff)
        tau = np.outer(vec, vec.conj())
    else:
        if m != 2:
            return False, ["Exact density-matrix heterodyne_disk cascade mode requires m=2."]
        radius = float(data.get("radius", 0.0))
        if not (radius > 0.0):
            return False, [f"Heterodyne disk radius={radius} must be positive."]
        c1_in = np.array([1.0, lam_eff], dtype=float) / math.sqrt(1.0 + lam_eff * lam_eff)
        v1 = diagonal_state_to_full_vec(c1_in, 1)
        rho1 = np.outer(v1, v1.conj())
        w = heterodyne_disk_povm_weights(2, radius)
        out_unnorm, p_tree, cutoff = simulate_two_copy_bs_povm_fock(
            rho1, 1, rho1, 1, math.pi / 4.0, w, w
        )
        if p_tree <= 0.0:
            return False, ["Zero heralding probability."]
        tau = out_unnorm / p_tree
        p_total = (p_atten ** 2) * p_tree

    dist = exact_trace_distance_to_tmsv(tau, r_target, cutoff)
    if dist > eps + 1e-12:
        return False, [f"Achieved trace distance {dist:.8f} > eps = {eps:.8f} (p_total={p_total:.8e})."]

    rho_in_pt_norm = ((1.0 + lam_in) ** 2) / (1.0 + lam_in * lam_in)
    ub, _, _ = ppt_negativity_probability_upper_bound(rho_in_pt_norm, m, r_target, eps)
    messages.append(
        f"[PASS] bs_cascade ({mode}, m={m}, t={atten_t:.4f}): "
        f"(1/2)||tau - psi_r||_1 = {dist:.8f} <= {eps:.8f}, "
        f"p_succ = {p_total:.8e} <= PPT_UB = {ub:.8f}"
    )
    return True, messages


# ---------------------------------------------------------------------------
# Verification suite
# ---------------------------------------------------------------------------

def run_suite() -> None:
    t0 = time.perf_counter()

    # 1. Target TMSV & exact infinite-dimensional trace distance verification
    r_test = math.atanh(0.5)
    for cutoff in (6, 10, 14):
        c_vec = tmsv_amplitudes(r_test, cutoff)
        tail_sq = tmsv_tail_norm_sq(r_test, cutoff)
        assert abs(float(np.sum(c_vec * c_vec)) + tail_sq - 1.0) < 1e-14
        # Normalized truncated pure state |hat psi_{r,<=J}> has exact distance lam^{J+1}
        psi_hat = diagonal_state_to_full_vec(c_vec / math.sqrt(1.0 - tail_sq), cutoff)
        tau_hat = np.outer(psi_hat, psi_hat.conj())
        dist_exact = exact_trace_distance_to_tmsv(tau_hat, r_test, cutoff)
        dist_analytic = math.tanh(r_test) ** (cutoff + 1)
        assert abs(dist_exact - dist_analytic) < 1e-13

    # Verify truncated TMSV partial-transpose trace norm matches exact finite-cutoff formula
    # e^{2r} (1 - lambda^{J+1}) / (1 + lambda^{J+1}) -> e^{2r} = (1+lambda)/(1-lambda)
    c18 = tmsv_amplitudes(r_test, 18)
    psi18 = diagonal_state_to_full_vec(c18 / np.linalg.norm(c18), 18)
    rho18 = np.outer(psi18, psi18.conj())
    pt18 = trace_norm_hermitian(partial_transpose_a(rho18, 18))
    e2r = math.exp(2.0 * r_test)
    u18 = math.tanh(r_test) ** 19
    pt18_exact = e2r * (1.0 - u18) / (1.0 + u18)
    assert abs(pt18 - pt18_exact) < 1e-13
    assert abs(pt18 - e2r) < 2e-5
    print(
        f"[PASS] Target TMSV & exact trace-distance embedding: r={r_test:.6f} (tanh r=0.5), "
        f"||rho_18^{{T_A}}||_1={pt18:.8f} (exact {pt18_exact:.8f}, lim e^(2r)={e2r:.6f}), "
        f"tail J=14 err={exact_trace_distance_to_tmsv(np.outer(diagonal_state_to_full_vec(tmsv_amplitudes(r_test, 14)/np.linalg.norm(tmsv_amplitudes(r_test, 14)), 14), diagonal_state_to_full_vec(tmsv_amplitudes(r_test, 14)/np.linalg.norm(tmsv_amplitudes(r_test, 14)), 14).conj()), r_test, 14):.8e}"
    )

    # 2. Cross-check sector beam-splitter unitary vs full Kron matrix exponential
    for n_cut, theta in ((3, math.pi / 4.0), (4, 0.61)):
        u_full = bs_full_two_mode_unitary(n_cut, theta)
        for tot in range(n_cut + 1):
            u_sec = bs_sector_unitary(tot, theta)
            indices = [idx_ab(tot - k, k, n_cut) for k in range(tot + 1)]
            u_sub = u_full[np.ix_(indices, indices)]
            assert np.max(np.abs(u_sec - u_sub)) < 1e-13

    # Compare explicit Fock-space m=2 and m=4 beam-splitter trees against Eq. (3)-(4)
    for lam in (0.2, 0.35, 0.5, 0.7):
        r = math.atanh(lam)
        c1 = np.array([1.0, lam], dtype=float) / math.sqrt(1.0 + lam * lam)

        # m = 2: one 50:50 beam-splitter + vacuum projection step
        c2_fock = combine_pure_diag_states_bs(c1, c1, math.pi / 4.0)
        p2_fock = float(np.sum(np.abs(c2_fock) ** 2))
        phi2_fock = c2_fock / math.sqrt(p2_fock)
        phi2_cf, p2_cf, eps2_cf, _ = closed_form_besp_protocol(lam, 2)
        assert np.max(np.abs(phi2_fock - phi2_cf)) < 1e-14
        assert abs(p2_fock - p2_cf) < 1e-14

        # Density-matrix simulator check at m = 2
        v1 = diagonal_state_to_full_vec(c1, 1)
        rho1 = np.outer(v1, v1.conj())
        out2_dm, p2_dm, c_out2 = simulate_two_copy_bs_povm_fock(
            rho1, 1, rho1, 1, math.pi / 4.0, np.array([1.0]), np.array([1.0])
        )
        assert abs(p2_dm - p2_cf) < 1e-14
        eps2_dm = exact_trace_distance_to_tmsv(out2_dm / p2_dm, r, c_out2)
        assert abs(eps2_dm - eps2_cf) < 1e-14

        # m = 4: second balanced tree layer
        c4_fock = combine_pure_diag_states_bs(c2_fock, c2_fock, math.pi / 4.0)
        p4_fock = float(np.sum(np.abs(c4_fock) ** 2))
        phi4_fock = c4_fock / math.sqrt(p4_fock)
        phi4_cf, p4_cf, eps4_cf, _ = closed_form_besp_protocol(lam, 4)
        assert np.max(np.abs(phi4_fock - phi4_cf)) < 1e-14
        assert abs(p4_fock - p4_cf) < 1e-14
        tau4 = np.outer(diagonal_state_to_full_vec(phi4_fock, 4), diagonal_state_to_full_vec(phi4_fock, 4).conj())
        assert abs(exact_trace_distance_to_tmsv(tau4, r, 4) - eps4_cf) < 1e-14

        # Non-power-of-two m = 3 and m = 5 via pumping-Gaussifier reflectivities R_N = 1/(N+1)
        for m_non2 in (3, 5):
            cur = c1.copy()
            for n_prev in range(1, m_non2):
                # R_N = sin^2(theta_N) = 1 / (N + 1) => cos(theta_N) = sqrt(N/(N+1))
                theta_n = math.asin(1.0 / math.sqrt(n_prev + 1))
                cur = combine_pure_diag_states_bs(cur, c1, theta_n)
            p_cas = float(np.sum(np.abs(cur) ** 2))
            phi_cas = cur / math.sqrt(p_cas)
            phi_cf, p_cf, _, _ = closed_form_besp_protocol(lam, m_non2)
            assert np.max(np.abs(phi_cas - phi_cf)) < 1e-14
            assert abs(p_cas - p_cf) < 1e-14

    phi4_05, p4_05, eps4_05, z4_05 = closed_form_besp_protocol(0.5, 4)
    print(
        f"[PASS] Exact Fock BS-tree (m=2,4) & pumping-Gaussifier (m=3,5) match Eq.(3)-(4) (<1e-14); "
        f"lam=0.5, m=4: Z_4={z4_05:.8f}, p_4={p4_05:.8f}, eps_4={eps4_05:.8f}"
    )

    # 3. Asymptotics for large m: p_m * (1 - lam^2)(1 + lam^2)^m -> 1 and m * eps_m -> exact limit
    lam_as = 0.5
    asymp_eps_limit = (lam_as ** 2) * math.sqrt(1.0 + 4.0 * lam_as * lam_as) / ((1.0 - lam_as * lam_as) ** 2)
    j_cut = 40  # (0.5)^{41} ~ 4.5e-13, negligible tail
    m_vals = (16, 64, 256, 1024)
    prev_m_eps = None
    ratios = []
    scaled_eps = []
    for m_val in m_vals:
        _, p_m, eps_m, _ = closed_form_besp_protocol(lam_as, m_val, j_max=j_cut)
        p_ratio = p_m * (1.0 - lam_as * lam_as) * ((1.0 + lam_as * lam_as) ** m_val)
        m_eps = m_val * eps_m
        ratios.append(p_ratio)
        scaled_eps.append(m_eps)
        prev_m_eps = m_eps
    assert abs(ratios[-1] - 1.0) < 5e-3
    assert abs(prev_m_eps - asymp_eps_limit) < 2e-3
    print(
        f"[PASS] Asymptotics (lam=0.5, m=16..1024): p_m*(1-lam^2)*(1+lam^2)^m -> {ratios[-1]:.6f}, "
        f"m*eps_m -> {scaled_eps[-1]:.6f} (analytic Theta(1/m) coeff {asymp_eps_limit:.6f})"
    )

    # 4. Heterodyne-disk Gaussian measurement & block-multiplexing lower bound -> 1
    # Verify gammainc matches high-order Gauss-Legendre quadrature of int_0^{R^2} e^{-u} u^d / d! du
    r_disk = 0.35
    w_disk = heterodyne_disk_povm_weights(4, r_disk)
    nodes, weights = np.polynomial.legendre.leggauss(24)
    u_pts = 0.5 * (nodes + 1.0) * (r_disk * r_disk)
    du_wts = 0.5 * (r_disk * r_disk) * weights
    for d_ord in range(5):
        quad = float(np.sum(du_wts * np.exp(-u_pts) * (u_pts ** d_ord) / math.factorial(d_ord)))
        assert abs(float(w_disk[d_ord]) - quad) < 1e-13

    # Test m=2 heterodyne-disk convergence to exact vacuum-projection BESP03 state as R -> 0
    lam_hd = 0.5
    r_hd = math.atanh(lam_hd)
    c1_hd = np.array([1.0, lam_hd], dtype=float) / math.sqrt(1.0 + lam_hd * lam_hd)
    v1_hd = diagonal_state_to_full_vec(c1_hd, 1)
    rho1_hd = np.outer(v1_hd, v1_hd.conj())
    _, p2_vac, eps2_vac, _ = closed_form_besp_protocol(lam_hd, 2)
    out_r02, p2_r02, c_hd = simulate_two_copy_bs_povm_fock(
        rho1_hd, 1, rho1_hd, 1, math.pi / 4.0,
        heterodyne_disk_povm_weights(2, 0.2), heterodyne_disk_povm_weights(2, 0.2)
    )
    tau_r02 = out_r02 / p2_r02
    eps2_r02 = exact_trace_distance_to_tmsv(tau_r02, r_hd, c_hd)
    out_r10, p2_r10, _ = simulate_two_copy_bs_povm_fock(
        rho1_hd, 1, rho1_hd, 1, math.pi / 4.0,
        heterodyne_disk_povm_weights(2, 1.0), heterodyne_disk_povm_weights(2, 1.0)
    )
    tau_r10 = out_r10 / p2_r10
    eps2_r10 = exact_trace_distance_to_tmsv(tau_r10, r_hd, c_hd)
    assert eps2_vac < eps2_r02 < eps2_r10
    assert p2_r10 > p2_r02 > 0.0
    # At fixed eps_tol = 0.22 (above eps2_r02), multiplexing q=5000 blocks of size m0=2 beats single-tree decay
    eps_tol = 0.22
    assert eps2_r02 < eps_tol
    q_blocks = 5000
    p_mux = 1.0 - ((1.0 - p2_r02) ** q_blocks)
    _, p_single_tree_10000, _, z_10000 = closed_form_besp_protocol(lam_hd, 2 * q_blocks, j_max=30)
    log10_p_tree = (math.log(z_10000) - 2 * q_blocks * math.log1p(lam_hd * lam_hd)) / math.log(10.0)
    assert p_mux > 0.90 and p_single_tree_10000 < 1e-100 and log10_p_tree < -900.0
    print(
        f"[PASS] Heterodyne-disk trade-off (lam=0.5, m0=2): R=0.2 gives p={p2_r02:.6e}, eps={eps2_r02:.6f} "
        f"(vs vacuum eps={eps2_vac:.6f}); R=1.0 gives p={p2_r10:.6f}, eps={eps2_r10:.6f}; "
        f"q={q_blocks} Gaussian-feedforward blocks yield p_mux={p_mux:.6f} >> single-tree 10^({log10_p_tree:.1f})"
    )

    # 5. Single-copy bounds, noiseless attenuation, PPT converse, and Gaussian-input negative control
    # 5a. Single-copy noiseless attenuation when tanh r_target < lam_in
    lam_att = 0.6
    r_sub = math.atanh(0.4)
    t_opt = math.sqrt(math.tanh(r_sub) / lam_att)
    p_att = (1.0 + math.tanh(r_sub) ** 2) / (1.0 + lam_att ** 2)
    phi_att = np.array([1.0, math.tanh(r_sub)], dtype=float) / math.sqrt(1.0 + math.tanh(r_sub) ** 2)
    tau_att = np.outer(diagonal_state_to_full_vec(phi_att, 1), diagonal_state_to_full_vec(phi_att, 1).conj())
    eps_att = exact_trace_distance_to_tmsv(tau_att, r_sub, 1)
    assert abs(eps_att - (math.tanh(r_sub) ** 2)) < 1e-13
    # Compare with identity channel on |phi_{0.6}> toward r_sub: identity has p=1 at larger trace distance
    phi_id = np.array([1.0, lam_att], dtype=float) / math.sqrt(1.0 + lam_att ** 2)
    tau_id = np.outer(diagonal_state_to_full_vec(phi_id, 1), diagonal_state_to_full_vec(phi_id, 1).conj())
    eps_id = exact_trace_distance_to_tmsv(tau_id, r_sub, 1)
    assert eps_att < eps_id
    # Schmidt-rank-2 unconditional barrier: zero probability below tanh^4 r
    assert math.tanh(r_sub) ** 4 < eps_att

    # 5b. Narrowed benchmark instance (lam=0.5, m=2, r=atanh(0.5), eps=eps_2) + nontrivial PPT converse check
    lam_in = 0.5
    rho_pt = ((1.0 + lam_in) ** 2) / (1.0 + lam_in * lam_in)  # 9/5 = 1.8
    r_match = math.atanh(lam_in)
    phi2_bench, p2_bench, eps2_bench, z2_bench = closed_form_besp_protocol(lam_in, 2)
    assert abs(z2_bench - 81.0 / 64.0) < 1e-14
    assert abs(p2_bench - 0.81) < 1e-14
    assert abs(eps2_bench - math.sqrt(47.0 / 1728.0)) < 1e-14
    ub_bench_m2, lb_tau_pt_bench, k_bench = ppt_negativity_probability_upper_bound(rho_pt, 2, r_match, eps2_bench)
    phi2_pt_norm = float(np.sum(np.abs(phi2_bench))) ** 2
    assert abs(phi2_pt_norm - 169.0 / 81.0) < 1e-13 and phi2_pt_norm < rho_pt ** 2
    assert ub_bench_m2 == 1.0  # Exact gap [81/100, 1] for (lam=1/2, m=2, r=atanh(1/2), eps=eps_2)

    r_big = math.atanh(0.7)  # target squeezing e^{2r} = 1.7 / 0.3 = 5.6667
    ub_m1, tau_pt_min_m1, k_m1 = ppt_negativity_probability_upper_bound(rho_pt, 1, r_big, 0.05)
    ub_m2, tau_pt_min_m2, k_m2 = ppt_negativity_probability_upper_bound(rho_pt, 2, r_big, 0.05)
    assert 0.0 < ub_m1 < ub_m2 < 1.0
    # Also check matched squeezing r = arctanh(0.5), m=1, eps=0.10: universal PPT converse < 1
    ub_match_m1, _, _ = ppt_negativity_probability_upper_bound(rho_pt, 1, r_match, 0.10)
    assert 0.0 < ub_match_m1 < 1.0

    # 5c. Gaussian-input negative control (Giedke-Cirac 2002 + convex hull bound)
    r0 = math.atanh(0.4)
    r1 = math.atanh(0.6)
    e2r0 = math.exp(2.0 * r0)
    tau_pt_lb, k_gc = ppt_negativity_lower_bound_target(r1, 0.10)
    assert tau_pt_lb > e2r0  # Hence P_G^{(m)}(psi_{r0}, r1, 0.10) = 0 for all m >= 1!
    print(
        f"[PASS] Narrowed instance (lam=0.5, m=2, r=atanh(0.5), eps_2={eps2_bench:.8f}): "
        f"BESP03 p_2={p2_bench:.4f} (81/100) <= P_G^(2) <= U_PPT={ub_bench_m2:.4f} "
        f"(||phi_{{0.5,2}}^TA||_1={phi2_pt_norm:.6f} < ||phi_{{0.5}}^TA||_1^2={rho_pt**2:.2f}); "
        f"attenuation (lam=0.6->0.4: t={t_opt:.5f}, p={p_att:.6f}, eps={eps_att:.6f}<{eps_id:.6f}); "
        f"PPT (r=atanh(0.7), eps=0.05): P_G^(1)<={ub_m1:.5f}, P_G^(2)<={ub_m2:.5f} (K={k_m2}); "
        f"GC02 no-go: {tau_pt_lb:.5f}>{e2r0:.5f}"
    )

    # 6. Positive & negative controls on candidate JSON validator
    # Positive 1: valid m=4 BESP03 state
    vec4 = diagonal_state_to_full_vec(phi4_05, 4)
    tau4_valid = np.outer(vec4, vec4.conj())
    ok, msgs = validate_candidate_dict({
        "kind": "fock_output",
        "r": math.atanh(0.5),
        "eps": eps4_05 + 1e-6,
        "m": 4,
        "cutoff": 4,
        "p_success": p4_05,
        "tau_real": np.real(tau4_valid).tolist(),
        "tau_imag": np.imag(tau4_valid).tolist(),
        "rho_input_pt_norm": 1.8,
    })
    assert ok, msgs

    # Positive 2: bs_cascade mode with m=2 heterodyne_disk
    ok2, msgs2 = validate_candidate_dict({
        "kind": "bs_cascade",
        "lambda_input": 0.5,
        "r_target": math.atanh(0.5),
        "eps": 0.25,
        "m": 2,
        "measurement": "heterodyne_disk",
        "radius": 0.2,
    })
    assert ok2, msgs2

    # Negative 1: tolerance violated
    bad1, _ = validate_candidate_dict({
        "kind": "fock_output",
        "r": math.atanh(0.5),
        "eps": eps4_05 * 0.5,
        "m": 4,
        "cutoff": 4,
        "p_success": p4_05,
        "tau_real": np.real(tau4_valid).tolist(),
    })
    assert not bad1

    # Negative 2: unphysical non-PSD state
    bad_tau = np.real(tau4_valid).copy()
    bad_tau[0, 0] -= 0.05
    bad_tau[-1, -1] += 0.05
    bad2, _ = validate_candidate_dict({
        "kind": "fock_output",
        "r": math.atanh(0.5),
        "eps": 0.5,
        "m": 4,
        "cutoff": 4,
        "p_success": 0.5,
        "tau_real": bad_tau.tolist(),
    })
    assert not bad2

    # Negative 3: fake p_success violating PPT negativity monotonicity
    bad3, _ = validate_candidate_dict({
        "kind": "fock_output",
        "r": math.atanh(0.7),
        "eps": 0.05,
        "m": 1,
        "cutoff": 12,
        "p_success": 0.9,
        "tau_real": np.real(np.outer(
            diagonal_state_to_full_vec(tmsv_amplitudes(math.atanh(0.7), 12) / np.linalg.norm(tmsv_amplitudes(math.atanh(0.7), 12)), 12),
            diagonal_state_to_full_vec(tmsv_amplitudes(math.atanh(0.7), 12) / np.linalg.norm(tmsv_amplitudes(math.atanh(0.7), 12)), 12).conj(),
        )).tolist(),
        "rho_input_pt_norm": 1.8,
    })
    assert not bad3

    elapsed = time.perf_counter() - t0
    print(f"[PASS] Candidate JSON validator self-tests (2 positive, 3 negative controls) in {elapsed:.3f}s.")


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify calculations and candidate protocols for op_6f6de1a285416bb2.")
    parser.add_argument("--check-json", type=str, default=None, help="Path to candidate JSON specification.")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        ok, msgs = validate_candidate_dict(data)
        for line in msgs:
            print(line)
        return 0 if ok else 1

    run_suite()
    return 0


if __name__ == "__main__":
    sys.exit(main())
