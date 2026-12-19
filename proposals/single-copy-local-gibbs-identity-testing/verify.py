#!/usr/bin/env python3
"""Deterministic verification and calibration suite for QIQCOP op_b17234613637b07e:
Minimax copy complexity of single-copy identity testing for k-local Gibbs states.

Pure Python 3 standard library implementation (zero external dependencies).
Checks:
  1. Exact Pauli-string cardinality M_{n,k} = sum_{j=1}^k C(n,j) 3^j and upper-bound scaling
     from Bluhm-Caro-Escudero Gutierrez-Lee-Oufkir-Rouze-Shin (arXiv:2603.29809v1 Thm. 17).
  2. Exact matrix-exponential verification of Bluhm et al. Lemma 4 on noncommuting k-local
     Gibbs states (n = 2, 3; k = 2; beta in {0.25, 0.5, 1.0, 2.0}): exact symmetrized
     relative entropy D(rho||sigma) + D(sigma||rho) = beta Tr[(rho - sigma)(H' - H)],
     tight symmetrized Pinsker bound, Pauli-moment guarantee max_{|P|<=k} |Tr(P(rho-sigma))|
     >= ||rho - sigma||_1^2 / (2 beta M_{n,k}), and Footnote 4 small-beta feasibility ceiling.
  3. Exact single-qubit (n = 1) Le Cam / Uhlmann fidelity lower bound N = Omega(eps^{-2})
     and exact n-qubit commuting product-state (1-local subfamily) trace-norm and Paninski
     chi-squared baseline checks (n = 2, 4, 6, 8).
  4. Concrete close vs. far noncommuting 3-qubit 2-local Gibbs test pairs illustrating
     Bluhm et al. Algorithm 3's Pauli-expectation separation witness.
  5. --check-json candidate checker for arbitrary small-n k-local Hamiltonian pairs (H1, H2, beta).
"""

import argparse
import json
import math
import random
import sys
import time


# ---------------------------------------------------------------------------
# Pure Python complex linear algebra primitives
# ---------------------------------------------------------------------------

def zeros(n, m=None):
    if m is None:
        m = n
    return [[0j for _ in range(m)] for _ in range(n)]


def eye(n):
    M = zeros(n, n)
    for i in range(n):
        M[i][i] = 1.0 + 0j
    return M


def mat_add(A, B):
    n, m = len(A), len(A[0])
    return [[A[i][j] + B[i][j] for j in range(m)] for i in range(n)]


def mat_sub(A, B):
    n, m = len(A), len(A[0])
    return [[A[i][j] - B[i][j] for j in range(m)] for i in range(n)]


def mat_scale(c, A):
    return [[c * x for x in row] for row in A]


def mat_mul(A, B):
    n, k, m = len(A), len(A[0]), len(B[0])
    C = zeros(n, m)
    for i in range(n):
        row_i = A[i]
        for t in range(k):
            ait = row_i[t]
            if ait == 0j:
                continue
            bt = B[t]
            ci = C[i]
            for j in range(m):
                ci[j] += ait * bt[j]
    return C


def mat_dag(A):
    return [[A[j][i].conjugate() for j in range(len(A))] for i in range(len(A[0]))]


def mat_trace(A):
    return sum(A[i][i] for i in range(len(A)))


def kron(A, B):
    na, ma, nb, mb = len(A), len(A[0]), len(B), len(B[0])
    C = zeros(na * nb, ma * mb)
    for i in range(na):
        for j in range(ma):
            aij = A[i][j]
            if aij == 0j:
                continue
            for p in range(nb):
                for q in range(mb):
                    C[i * nb + p][j * mb + q] = aij * B[p][q]
    return C


def kron_list(mats):
    res = mats[0]
    for m in mats[1:]:
        res = kron(res, m)
    return res


def hermitian_eigh(H, tol=1e-13, max_sweeps=80):
    """Ascending eigenvalues and eigenvector columns of a complex Hermitian matrix."""
    n = len(H)
    A = [[H[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        A[i][i] = complex(A[i][i].real, 0.0)
        for j in range(i + 1, n):
            avg = 0.5 * (A[i][j] + A[j][i].conjugate())
            A[i][j] = avg
            A[j][i] = avg.conjugate()
    V = eye(n)
    for _ in range(max_sweeps):
        off_sq = sum(abs(A[i][j]) ** 2 for i in range(n) for j in range(i + 1, n))
        if math.sqrt(2.0 * off_sq) <= tol:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                mag = abs(apq)
                if mag <= tol * 1e-2:
                    continue
                phase = apq / mag
                app, aqq = A[p][p].real, A[q][q].real
                tau = (aqq - app) / (2.0 * mag)
                t = 1.0 / (abs(tau) + math.sqrt(1.0 + tau * tau))
                if tau < 0.0:
                    t = -t
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                u_pp, u_qp = c, -s * phase.conjugate()
                u_pq, u_qq = s * phase, c
                for r in range(n):
                    arp, arq = A[r][p], A[r][q]
                    A[r][p] = arp * u_pp + arq * u_qp
                    A[r][q] = arp * u_pq + arq * u_qq
                u_pp_d, u_qp_d = u_pp.conjugate(), u_qp.conjugate()
                u_pq_d, u_qq_d = u_pq.conjugate(), u_qq.conjugate()
                for k in range(n):
                    apk, aqk = A[p][k], A[q][k]
                    A[p][k] = u_pp_d * apk + u_qp_d * aqk
                    A[q][k] = u_pq_d * apk + u_qq_d * aqk
                A[p][q] = 0j
                A[q][p] = 0j
                A[p][p] = complex(A[p][p].real, 0.0)
                A[q][q] = complex(A[q][q].real, 0.0)
                for r in range(n):
                    vrp, vrq = V[r][p], V[r][q]
                    V[r][p] = vrp * u_pp + vrq * u_qp
                    V[r][q] = vrp * u_pq + vrq * u_qq
    evals = [A[i][i].real for i in range(n)]
    order = sorted(range(n), key=lambda idx: evals[idx])
    return [evals[i] for i in order], [[V[r][i] for i in order] for r in range(n)]


def herm_func(H, fn):
    evals, V = hermitian_eigh(H)
    n = len(H)
    Vd = mat_dag(V)
    D_Vd = [[fn(evals[i]) * Vd[i][j] for j in range(n)] for i in range(n)]
    return mat_mul(V, D_Vd)


# ---------------------------------------------------------------------------
# Pauli strings, k-local Hamiltonians & Gibbs states
# ---------------------------------------------------------------------------

I2 = eye(2)
X2 = [[0j, 1.0 + 0j], [1.0 + 0j, 0j]]
Y2 = [[0j, -1j], [1j, 0j]]
Z2 = [[1.0 + 0j, 0j], [0j, -1.0 + 0j]]
PMAP = {"I": I2, "X": X2, "Y": Y2, "Z": Z2}


def pauli_cardinality(n, k):
    """Exact number of non-identity n-qubit Pauli strings of weight 1 <= |P| <= k."""
    return sum(math.comb(n, j) * (3 ** j) for j in range(1, min(n, k) + 1))


def enumerate_k_local_paulis(n, k):
    """Return list of (pauli_str, matrix) for all non-identity n-qubit Paulis with 1 <= |P| <= k."""
    out = []
    # Recursive generation of strings of length n with 1 <= weight <= k
    def rec(pos, wt, chars):
        if pos == n:
            if 1 <= wt <= k:
                s = "".join(chars)
                out.append((s, kron_list([PMAP[c] for c in s])))
            return
        chars.append("I")
        rec(pos + 1, wt, chars)
        chars.pop()
        if wt < k:
            for p in ("X", "Y", "Z"):
                chars.append(p)
                rec(pos + 1, wt + 1, chars)
                chars.pop()

    rec(0, 0, [])
    return out


def build_hamiltonian_from_coeffs(n, coeff_dict):
    dim = 1 << n
    H = zeros(dim, dim)
    for pstr, val in coeff_dict.items():
        if abs(val) == 0.0:
            continue
        P = kron_list([PMAP[c] for c in pstr])
        H = mat_add(H, mat_scale(float(val), P))
    return H


def gibbs_state(H, beta):
    """Return exact Gibbs state rho = exp(-beta H) / Tr(exp(-beta H)) and log(rho)."""
    evals, V = hermitian_eigh(H)
    e_min = min(evals)
    ws = [math.exp(-beta * (e - e_min)) for e in evals]
    Z = sum(ws)
    probs = [w / Z for w in ws]
    dim = len(H)
    Vd = mat_dag(V)
    rho = mat_mul(V, [[probs[i] * Vd[i][j] for j in range(dim)] for i in range(dim)])
    log_rho = mat_mul(V, [[math.log(max(probs[i], 1e-300)) * Vd[i][j] for j in range(dim)] for i in range(dim)])
    return rho, log_rho, probs


def trace_norm_herm(A):
    """Exact Schatten 1-norm ||A||_1 = sum_i |lambda_i(A)| for Hermitian A."""
    evals, _ = hermitian_eigh(A)
    return sum(abs(e) for e in evals)


def op_norm_herm(A):
    evals, _ = hermitian_eigh(A)
    return max(abs(e) for e in evals)


# ---------------------------------------------------------------------------
# Verification stages
# ---------------------------------------------------------------------------

def verify_pauli_cardinality_and_upper_bound():
    print("[1/5] Pauli Space Cardinality M_{n,k} & Bluhm et al. (arXiv:2603.29809v1) Scaling")
    for k in [2, 3]:
        vals = [(n, pauli_cardinality(n, k)) for n in [2, 3, 4, 10, 50] if n >= k]
        # Verify M_{n,k} <= 3^k n^k / k! + lower order, and 2 M_{n,k} <= 200 n^k (Bluhm Lemma 4 Eq. (6))
        for n, m_nk in vals:
            assert 2 * m_nk <= 200 * (n ** k)
        print(f"  k={k}: " + ", ".join(f"M_{{{n},{k}}}={m}" for n, m in vals))
    # Verify exact enumeration matches formula at (n=3, k=2)
    p32 = enumerate_k_local_paulis(3, 2)
    assert len(p32) == pauli_cardinality(3, 2) == 36
    print("  Exact enumeration at (n=3, k=2): 36 non-identity Paulis (9 weight-1 + 27 weight-2)")


def verify_bluhm_lemma4_and_pinsker():
    print("\n[2/5] Exact Bluhm et al. Lemma 4, Symmetrized Relative Entropy & Pauli-Moment Witness")
    rng = random.Random(260329809)
    max_sym_id_err = 0.0
    max_tight_ratio = 0.0
    max_pauli_ratio = 0.0
    max_op_ratio = 0.0

    for n in [2, 3]:
        paulis = enumerate_k_local_paulis(n, 2)
        M_n2 = len(paulis)
        for beta in [0.25, 0.5, 1.0, 2.0]:
            n_trials = 6 if n == 2 else 3
            for _ in range(n_trials):
                c1 = {ps: rng.uniform(-1.0, 1.0) for ps, _ in paulis}
                c2 = {ps: rng.uniform(-1.0, 1.0) for ps, _ in paulis}
                H1 = build_hamiltonian_from_coeffs(n, c1)
                H2 = build_hamiltonian_from_coeffs(n, c2)
                rho, log_rho, _ = gibbs_state(H1, beta)
                sig, log_sig, _ = gibbs_state(H2, beta)
                diff = mat_sub(rho, sig)
                dH = mat_sub(H2, H1)
                tr1 = trace_norm_herm(diff)

                # Exact symmetrized relative entropy D(rho||sig) + D(sig||rho) = beta Tr[(rho-sig)(H2-H1)]
                D_rs = mat_trace(mat_mul(rho, mat_sub(log_rho, log_sig))).real
                D_sr = mat_trace(mat_mul(sig, mat_sub(log_sig, log_rho))).real
                sym_rhs = beta * mat_trace(mat_mul(diff, dH)).real
                max_sym_id_err = max(max_sym_id_err, abs((D_rs + D_sr) - sym_rhs))

                # Pinsker & Bluhm Lemma 4 bounds:
                # Tight symmetrized Pinsker: ||rho-sig||_1 <= sqrt(D(rho||sig)+D(sig||rho)) = sqrt(sym_rhs)
                # Bluhm Eq. (5): ||rho-sig||_1 <= sqrt(2 * sym_rhs)
                assert tr1 <= math.sqrt(max(0.0, sym_rhs)) + 1e-12
                assert tr1 <= math.sqrt(max(0.0, 2.0 * sym_rhs)) + 1e-12
                if sym_rhs > 1e-14:
                    max_tight_ratio = max(max_tight_ratio, tr1 / math.sqrt(sym_rhs))

                # Pauli-moment bound: sym_rhs <= 2 beta M_{n,2} max_{|P|<=2} |Tr(P(rho-sig))|
                max_pgap = max(abs(mat_trace(mat_mul(P, diff)).real) for _, P in paulis)
                pauli_ub = math.sqrt(2.0 * beta * M_n2 * max_pgap)
                assert tr1 <= pauli_ub + 1e-12
                if pauli_ub > 1e-14:
                    max_pauli_ratio = max(max_pauli_ratio, tr1 / pauli_ub)

                # Footnote 4 small-beta operator-norm ceiling: ||rho-sig||_1 <= 2 beta ||H2-H1||_op
                op_ub = 2.0 * beta * op_norm_herm(dH)
                assert tr1 <= op_ub + 1e-12
                if op_ub > 1e-14:
                    max_op_ratio = max(max_op_ratio, tr1 / op_ub)

    assert max_sym_id_err < 1e-12
    print(f"  Symmetrized identity max |D(rho||sig)+D(sig||rho) - beta Tr[(rho-sig)(H'-H)]| = {max_sym_id_err:.2e}")
    print(f"  Tight symmetrized Pinsker max ratio ||rho-sig||_1 / sqrt(beta Tr[...]) = {max_tight_ratio:.6f} <= 1.000000")
    print(f"  Pauli-moment bound max ratio ||rho-sig||_1 / sqrt(2 beta M_{{n,2}} max|Delta P|) = {max_pauli_ratio:.6f} <= 1.000000")
    print(f"  Small-beta ceiling max ratio ||rho-sig||_1 / (2 beta ||H'-H||_op) = {max_op_ratio:.6f} <= 1.000000")


def verify_statistical_baselines():
    print("\n[3/5] One-Qubit Le Cam Fidelity Baseline & Commuting Product-State Baselines")
    # 3a. Single-qubit baseline: H0 = 0, H1 = h Z (|h| <= 1)
    # Exact trace norm ||rho0 - rho1||_1 = tanh(beta h), Uhlmann fidelity F = (1 + sqrt(1 - eps^2))/2.
    # For success probability >= 2/3, Helstrom requires 0.5 ||rho0^N - rho1^N||_1 >= 1/3 => F^N <= 8/9.
    beta = 1.0
    for eps in [0.05, 0.1, 0.2, 0.5]:
        h = math.atanh(eps) / beta
        assert h <= 1.0  # valid inside H_{1,k} since eps <= tanh(1.0) = 0.76159
        rho0, _, _ = gibbs_state(zeros(2, 2), beta)
        rho1, _, _ = gibbs_state(mat_scale(h, Z2), beta)
        tr_num = trace_norm_herm(mat_sub(rho0, rho1))
        assert abs(tr_num - eps) < 1e-14
        F_exact = 0.5 * (1.0 + math.sqrt(1.0 - eps * eps))
        # Direct diagonal check of F = (sum_i sqrt(p_i q_i))^2
        F_dir = (math.sqrt(0.5 * 0.5 * (1.0 + eps)) + math.sqrt(0.5 * 0.5 * (1.0 - eps))) ** 2
        assert abs(F_exact - F_dir) < 1e-15
        N_lb = math.log(9.0 / 8.0) / (-math.log(F_exact))
        # Asymptotically N_lb ~ 4 ln(9/8) / eps^2 = 0.4711 / eps^2
        assert N_lb >= 0.40 / (eps * eps)
        if eps in (0.05, 0.2):
            print(f"  1-qubit Le Cam (beta=1, eps={eps:.2f}, h={h:.4f}): ||rho0-rho1||_1={tr_num:.6f}, F={F_exact:.8f}, N >= {N_lb:.2f} (N*eps^2={N_lb*eps*eps:.4f})")

    # 3b. Single-qubit maximal trace norm in H_{1,k}: max |h_X|,|h_Y|,|h_Z| <= 1 => ||H||_op <= sqrt(3)
    H_plus = mat_add(X2, mat_add(Y2, Z2))
    H_minus = mat_scale(-1.0, H_plus)
    rp, _, _ = gibbs_state(H_plus, 0.5)
    rm, _, _ = gibbs_state(H_minus, 0.5)
    tr_max1 = trace_norm_herm(mat_sub(rp, rm))
    assert abs(tr_max1 - 2.0 * math.tanh(0.5 * math.sqrt(3.0))) < 1e-14
    print(f"  1-qubit extreme pair (beta=0.5, +/- (X+Y+Z)): ||rho+-rho-||_1 = {tr_max1:.6f} == 2 tanh(beta sqrt(3))")

    # 3c. Commuting product-state subfamily H_theta = eta sum_{i=1}^n theta_i Z_i (subset of H_{n,k}):
    # Exact trace norm ||rho_theta - (I/2)^n||_1 = sum_{j=0}^n C(n,j) |((1+t)/2)^j ((1-t)/2)^{n-j} - 2^{-n}|
    # where t = tanh(beta eta). Choosing t = c / sqrt(n) keeps ||rho_theta - rho_0||_1 = Theta(1) while
    # every single-site Pauli gap |Tr(Z_i (rho_theta - rho_0))| = t = O(1/sqrt(n)), and classical
    # diagonal-basis Paninski two-point chi^2 = ((1 + t^2)^N + (1 - t^2)^N)/2 ^ n <= e^{n N^2 t^4 / 2}.
    eps_target = 0.2
    for n in [4, 8, 16, 32]:
        # Choose t = eps_target / sqrt(n) (valid in H_{n,k} for beta=1 since atanh(t) <= 1)
        t = eps_target / math.sqrt(n)
        tr_prod = 0.0
        p_hi = 0.5 * (1.0 + t)
        p_lo = 0.5 * (1.0 - t)
        unif = 2.0 ** (-n)
        for j in range(n + 1):
            prob = (p_hi ** j) * (p_lo ** (n - j))
            tr_prod += math.comb(n, j) * abs(prob - unif)
        # Check tr_prod = Theta(eps_target) (~ sqrt(2/pi) * eps_target)
        assert 0.65 * eps_target <= tr_prod <= 0.90 * eps_target
        # Classical Paninski chi^2 at N = floor(sqrt(n) / eps_target^2):
        # E_{theta,theta'} [prod_i (1 + theta_i theta'_i t^2)^N] = [0.5((1+t^2)^N + (1-t^2)^N)]^n
        # Wait: for N independent samples from mixture of P_theta vs P_0:
        # chi^2(E_theta P_theta^{\otimes N} || P_0^{\otimes N}) = E_{theta,theta'} [prod_{i=1}^n (1 + theta_i theta'_i t^2)^N] - 1
        # = (0.5 * ((1 + t^2)^N + (1 - t^2)^N))^n - 1.
        N_test = int(0.5 * math.sqrt(n) / (eps_target * eps_target))
        chi2 = (0.5 * ((1.0 + t * t) ** N_test + (1.0 - t * t) ** N_test)) ** n - 1.0
        # By Ingster / Cauchy-Schwarz, TV <= 0.5 * sqrt(chi2) < 1/3 when chi2 < 4/9!
        assert chi2 < 0.40
        print(f"  Product subfamily (n={n:2d}, t=0.2/sqrt(n)={t:.4f}): ||rho_theta-I/2^n||_1={tr_prod:.5f}, Paninski chi^2(N={N_test:3d})={chi2:.4f} < 4/9")


def verify_algorithm3_witness():
    print("\n[4/5] Concrete 3-Qubit 2-Local Gibbs Pairs (Bluhm et al. Algorithm 3 Witness)")
    paulis = enumerate_k_local_paulis(3, 2)
    M32 = len(paulis)
    beta = 1.0
    H_ref = build_hamiltonian_from_coeffs(3, {"ZZI": 0.7, "IZZ": 0.7, "XII": 0.4, "IXI": 0.4, "IIX": 0.4})
    H_far = build_hamiltonian_from_coeffs(3, {"ZZI": 0.7, "IZZ": -0.5, "XII": 0.4, "IXI": 0.4, "IIX": 0.4, "YYI": 0.5})
    H_close = build_hamiltonian_from_coeffs(3, {"ZZI": 0.701, "IZZ": 0.7, "XII": 0.4, "IXI": 0.4, "IIX": 0.4})

    rho_ref, _, _ = gibbs_state(H_ref, beta)
    rho_far, _, _ = gibbs_state(H_far, beta)
    rho_close, _, _ = gibbs_state(H_close, beta)

    for label, rho_alt in [("identical (rho=sigma)", rho_ref), ("close perturbation", rho_close), ("far noncommuting", rho_far)]:
        diff = mat_sub(rho_ref, rho_alt)
        tr1 = trace_norm_herm(diff)
        best_p, best_gap = "", -1.0
        for pstr, P in paulis:
            gap = abs(mat_trace(mat_mul(P, diff)).real)
            if gap > best_gap:
                best_gap = gap
                best_p = pstr
        guaranteed_lb = (tr1 * tr1) / (2.0 * beta * M32)
        assert best_gap >= guaranteed_lb - 1e-14
        print(f"  {label:22s}: ||rho-sig||_1={tr1:.6f}, max|Delta P|={best_gap:.6f} (at {best_p}) >= Lemma 4 floor {guaranteed_lb:.3e}")


def check_candidate_dict(data):
    """Validate a candidate pair of n-qubit k-local Hamiltonians (H1, H2) at inverse temperature beta."""
    n = int(data["n"])
    k = int(data["k"])
    beta = float(data["beta"])
    if n < 1 or n > 4 or k < 1 or beta <= 0.0:
        raise ValueError("Candidate checker supports 1 <= n <= 4, k >= 1, beta > 0")
    H1_dict = data["H1"]
    H2_dict = data["H2"]
    in_class = True
    for hd in (H1_dict, H2_dict):
        for pstr, coeff in hd.items():
            if len(pstr) != n or any(ch not in "IXYZ" for ch in pstr):
                in_class = False
            wt = sum(1 for ch in pstr if ch != "I")
            if not (1 <= wt <= k) or abs(float(coeff)) > 1.0 + 1e-12:
                in_class = False
    H1 = build_hamiltonian_from_coeffs(n, H1_dict)
    H2 = build_hamiltonian_from_coeffs(n, H2_dict)
    rho, log_rho, _ = gibbs_state(H1, beta)
    sig, log_sig, _ = gibbs_state(H2, beta)
    diff = mat_sub(rho, sig)
    tr1 = trace_norm_herm(diff)
    sym_ent = beta * mat_trace(mat_mul(diff, mat_sub(H2, H1))).real
    paulis = enumerate_k_local_paulis(n, k)
    max_pgap = max(abs(mat_trace(mat_mul(P, diff)).real) for _, P in paulis)
    return {
        "n": n,
        "k": k,
        "beta": beta,
        "valid_in_H_nk": in_class,
        "M_nk": len(paulis),
        "trace_norm_L1": tr1,
        "symmetrized_rel_entropy": sym_ent,
        "max_k_local_pauli_gap": max_pgap,
        "bluhm_lemma4_floor": (tr1 * tr1) / (2.0 * beta * len(paulis)),
    }


def verify_candidate_checker():
    print("\n[5/5] In-Memory Candidate Checker (--check-json logic) Tests")
    r_ok = check_candidate_dict({
        "n": 2, "k": 2, "beta": 1.0,
        "H1": {"ZZ": 0.8, "XI": 0.3},
        "H2": {"ZZ": -0.8, "XI": 0.3},
    })
    assert r_ok["valid_in_H_nk"] and r_ok["trace_norm_L1"] > 0.5
    assert r_ok["max_k_local_pauli_gap"] >= r_ok["bluhm_lemma4_floor"]
    print(f"  Positive JSON check (2-qubit 2-local): valid={r_ok['valid_in_H_nk']}, ||rho-sig||_1={r_ok['trace_norm_L1']:.6f}, max|Delta P|={r_ok['max_k_local_pauli_gap']:.6f}")

    # Negative control: violates |h_P| <= 1 and k-locality (weight 3 when k=2)
    r_bad = check_candidate_dict({
        "n": 3, "k": 2, "beta": 1.0,
        "H1": {"ZZZ": 1.5},
        "H2": {"ZZI": 0.5},
    })
    assert r_bad["valid_in_H_nk"] is False
    print(f"  Negative JSON check (weight-3, |h|=1.5 when k=2): valid_in_H_nk={r_bad['valid_in_H_nk']}")


def main():
    parser = argparse.ArgumentParser(description="Verification suite for QIQCOP op_b17234613637b07e")
    parser.add_argument("--check-json", type=str, default=None, help="Path to JSON candidate with n, k, beta, H1, H2")
    args = parser.parse_args()

    if args.check_json is not None:
        with open(args.check_json, "r", encoding="utf-8") as f:
            data = json.load(f)
        print(json.dumps(check_candidate_dict(data), indent=2))
        return

    t0 = time.perf_counter()
    print("=== QIQCOP op_b17234613637b07e: Single-Copy Local Gibbs Identity Testing Calibration Suite ===")
    verify_pauli_cardinality_and_upper_bound()
    verify_bluhm_lemma4_and_pinsker()
    verify_statistical_baselines()
    verify_algorithm3_witness()
    verify_candidate_checker()
    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {dt:.4f} s")


if __name__ == "__main__":
    main()
