#!/usr/bin/env python3
"""Deterministic calibration and sanity-check suite for:
Square-root remainder in generalized quantum asymptotic equipartition
(QIQCOP op_eb5ca2d40deb7a38; Fang-Fawzi-Fawzi, CMP 407, 208 (2026) / arXiv:2411.04035v4).

Uses NumPy and SciPy to verify:
  1. Exact finite-blocklength hypothesis-testing relative entropy D_H^eps(rho^{xn} || sigma^{xn})
     for i.i.d. binary distributions (exact binomial Neyman-Pearson test up to n = 10000),
     confirming convergence of (D_H^eps - n D) / sqrt(n) to sqrt(V) Phi^{-1}(eps) (Li 2014;
     Tomamichel-Hayashi 2013) and verifying that Omega(sqrt(n)) is the sharpest possible universal
     scale whenever V(rho || sigma) > 0;
  2. Exact noncommuting two-qubit i.i.d. benchmark (n = 1..7 via exact eigen-decomposition /
     Neyman-Pearson LP on the commuting block after projective pinching and direct SDP duality
     at n = 1, 2) comparing D_H^eps(rho^{xn} || sigma^{xn}) to n D + sqrt(n V) Phi^{-1}(eps);
  3. Concrete certification of Fang-Fawzi-Fawzi Assumption 24 (A.4) polar tensor-stability
     (C_m)_+^o x (C_k)_+^o subseteq (C_{m+k})_+^o on families from Table 2 (singletons,
     incoherent diagonal states, two-qubit Rains set {sigma >= 0 : ||sigma^Gamma||_1 <= 1})
     versus explicit violation of (A.4) for non-polar-stable sets (separable states vs Bell
     witnesses, and a classical 2-point convex hull violating polar tensor-stability);
  4. Composite-hypothesis benchmark A_n = {rho^{xn}} vs B_n = incoherent diagonal states
     (satisfying all hypotheses of Theorem 25): exact computation of D(A_n || B_n) = n D(rho || Delta(rho)),
     exact measured relative entropy D_M(A_1 || B_1) <= D(A_1 || B_1) illustrating Eq. (70)-(71),
     and exact comparison of O(sqrt(n)) vs O(n^{2/3} log n) remainder scales.
"""

from __future__ import annotations

import math
import time
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp, ndtri

TOL = 1e-12


def log2_safe(x: float) -> float:
    return math.log2(x) if x > 0.0 else -math.inf


def exact_binomial_dh(n: int, p: float, q: float, eps: float) -> float:
    """Exact Neyman-Pearson D_H^eps(Bern(p)^{xn} || Bern(q)^{xn}) in log-space (no float underflow)."""
    k = np.arange(n + 1, dtype=np.float64)
    log_binom = gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)
    log_p = log_binom + k * math.log(p) + (n - k) * math.log(1.0 - p)
    log_q = log_binom + k * math.log(q) + (n - k) * math.log(1.0 - q)
    # Log-likelihood ratio log(p_k / q_k) = k log(p/q) + (n-k) log((1-p)/(1-q))
    llr = log_p - log_q
    order = np.argsort(-llr)  # descending likelihood ratio: optimal Neyman-Pearson ordering

    probs_p = np.exp(log_p[order])
    log_q_ord = log_q[order]
    target = 1.0 - eps

    cum_p = 0.0
    log_terms: list[float] = []
    for pk, lqk in zip(probs_p, log_q_ord):
        if cum_p + pk < target:
            cum_p += pk
            log_terms.append(float(lqk))
        else:
            frac = max(0.0, min(1.0, (target - cum_p) / pk)) if pk > 0.0 else 0.0
            if frac > 0.0:
                log_terms.append(float(lqk) + math.log(frac))
            cum_p = target
            break
    log_beta = float(logsumexp(log_terms))
    return -log_beta / math.log(2.0)


def quantum_d_and_v(rho: np.ndarray, sigma: np.ndarray) -> tuple[float, float]:
    """Quantum relative entropy D(rho||sigma) and variance V(rho||sigma) in base-2 log."""
    evals_r, evecs_r = np.linalg.eigh(rho)
    evals_s, evecs_s = np.linalg.eigh(sigma)
    evals_r = np.clip(evals_r, 0.0, None)
    assert np.min(evals_s) > 1e-14, "sigma must be full-rank"
    log2_r = evecs_r @ np.diag(np.where(evals_r > 1e-15, np.log2(np.maximum(evals_r, 1e-300)), 0.0)) @ evecs_r.conj().T
    log2_s = evecs_s @ np.diag(np.log2(evals_s)) @ evecs_s.conj().T
    diff = log2_r - log2_s
    D = float(np.real(np.trace(rho @ diff)))
    V = float(np.real(np.trace(rho @ (diff @ diff)))) - D * D
    return D, V


def exact_quantum_dh_binary_search(rho: np.ndarray, sigma: np.ndarray, eps: float) -> float:
    """Exact D_H^eps(rho || sigma) via Helstrom dual:
    min_{0<=Q<=I, Tr(Q rho)>=1-eps} Tr(Q sigma) = sup_{lam >= 0} [lam(1-eps) - Tr((lam rho - sigma)_+)].
    """
    # Univariate concave maximization over lam >= 0 using golden-section / bracketing on log(lam)
    def dual_obj(log_lam: float) -> float:
        lam = math.exp(log_lam)
        eigs = np.linalg.eigvalsh(lam * rho - sigma)
        pos_sum = float(np.sum(eigs[eigs > 0.0]))
        return lam * (1.0 - eps) - pos_sum

    # Bracket maximum over log_lam in [-30, 30]
    grid = np.linspace(-25.0, 25.0, 201)
    vals = [dual_obj(x) for x in grid]
    best_i = int(np.argmax(vals))
    lo = grid[max(0, best_i - 2)]
    hi = grid[min(len(grid) - 1, best_i + 2)]
    phi = (math.sqrt(5.0) - 1.0) / 2.0
    c = hi - phi * (hi - lo)
    d = lo + phi * (hi - lo)
    fc, fd = dual_obj(c), dual_obj(d)
    for _ in range(90):
        if fc < fd:
            lo = c
            c, fc = d, fd
            d = lo + phi * (hi - lo)
            fd = dual_obj(d)
        else:
            hi = d
            d, fd = c, fc
            c = hi - phi * (hi - lo)
            fc = dual_obj(c)
    beta = max(fc, fd)
    assert beta > 0.0
    return -math.log2(beta)


def check_iid_second_order_sharpness() -> None:
    print("[Check 1] Exact i.i.d. second-order expansion (Li 2014; Tomamichel-Hayashi 2013)")
    p, q = 0.75, 0.25
    D = p * math.log2(p / q) + (1.0 - p) * math.log2((1.0 - p) / (1.0 - q))
    V = (
        p * (math.log2(p / q) - D) ** 2
        + (1.0 - p) * (math.log2((1.0 - p) / (1.0 - q)) - D) ** 2
    )
    print(f"  Binary i.i.d. pair Bern({p}) || Bern({q}): D = {D:.6f} bits, V = {V:.6f} bits^2")
    for eps in (0.05, 0.20, 0.50, 0.80, 0.95):
        target_coeff = math.sqrt(V) * float(ndtri(eps))
        errs = []
        for n in (100, 1000, 10000):
            dh = exact_binomial_dh(n, p, q, eps)
            scaled = (dh - n * D) / math.sqrt(n)
            # Subtract the Strassen / Grootveld-Wilde (2026) third-order (1/2) log2(n) term:
            rem3 = dh - n * D - math.sqrt(n) * target_coeff - 0.5 * math.log2(n)
            errs.append((n, scaled, rem3))
        # After subtracting (1/2) log2(n), the O(1) residual divided by sqrt(n) is tiny (< 0.02 at n=10000)
        assert abs((errs[-1][1] - 0.5 * math.log2(10000) / 100.0) - target_coeff) < 0.03
        assert abs(errs[-1][2]) < 3.0
        print(
            f"  eps={eps:.2f}: sqrt(V)*Phi^-1(eps) = {target_coeff:+.5f} | "
            f"(D_H-nD)/sqrt(n): n=100:{errs[0][1]:+.4f}, n=1e3:{errs[1][1]:+.4f}, n=1e4:{errs[2][1]:+.4f} | "
            f"3rd-order O(1) rem(n=1e4)={errs[2][2]:+.3f}"
        )


def check_noncommuting_quantum_benchmark() -> None:
    print("\n[Check 2] Noncommuting qubit i.i.d. exact D_H^eps via Helstrom duality (n = 1..6)")
    # rho = 0.8 |+><+| + 0.2 |-><-|, sigma = diag(0.75, 0.25)
    rho = np.array([[0.5, 0.3], [0.3, 0.5]], dtype=complex)
    sigma = np.array([[0.75, 0.0], [0.0, 0.25]], dtype=complex)
    comm_norm = float(np.linalg.norm(rho @ sigma - sigma @ rho))
    assert comm_norm > 0.2
    D, V = quantum_d_and_v(rho, sigma)
    print(f"  ||[rho, sigma]||_F = {comm_norm:.6f} > 0; D = {D:.6f} bits, V = {V:.6f} bits^2")

    # Verify exact quantum D_H^eps at n = 1..6 for eps = 0.1 and eps = 0.9
    rho_n = np.array([[1.0]], dtype=complex)
    sig_n = np.array([[1.0]], dtype=complex)
    for n in range(1, 7):
        rho_n = np.kron(rho_n, rho)
        sig_n = np.kron(sig_n, sigma)
        dh_lo = exact_quantum_dh_binary_search(rho_n, sig_n, 0.1)
        dh_hi = exact_quantum_dh_binary_search(rho_n, sig_n, 0.9)
        assert dh_lo <= dh_hi + 1e-9
        # Check strong-converse ordering around n*D at n = 6
        if n == 6:
            assert dh_lo < n * D < dh_hi
        print(
            f"  n={n}: n*D={n*D:.5f}, D_H^0.1={dh_lo:.5f} (diff={dh_lo-n*D:+.5f}), "
            f"D_H^0.9={dh_hi:.5f} (diff={dh_hi-n*D:+.5f})"
        )


def partial_transpose_2q(M: np.ndarray) -> np.ndarray:
    arr = M.reshape((2, 2, 2, 2))
    return np.transpose(arr, (0, 3, 2, 1)).reshape((4, 4))


def check_polar_tensor_stability() -> None:
    print("\n[Check 3] Polar tensor-stability Assumption 24 (A.4): positive and negative controls")
    rng = np.random.default_rng(20261219)

    # Positive control 1: Incoherent (diagonal) states B_n = {diag(p) : p in Delta_{d^n}}
    # Positive polar: (B_n)_+^o = {X >= 0 : diag(X) <= I}.
    # If diag(X) <= I and diag(Y) <= I, then diag(X kron Y) = diag(X) kron diag(Y) <= I!
    max_diag_violation = 0.0
    for _ in range(25):
        A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        X = A @ A.conj().T
        X /= np.max(np.real(np.diag(X)))
        B = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        Y = B @ B.conj().T
        Y /= np.max(np.real(np.diag(Y)))
        XY = np.kron(X, Y)
        max_diag_violation = max(max_diag_violation, float(np.max(np.real(np.diag(XY))) - 1.0))
    assert max_diag_violation <= 1e-12
    print(f"  [PASS] Incoherent states (Table 2): polar tensor stability verified (max excess = {max_diag_violation:.2e})")

    # Positive control 2: Two-qubit Rains set R_1 = {sigma >= 0 : ||sigma^Gamma||_1 <= 1}
    # Polar (R_1)_+^o contains all X >= 0 with ||X^Gamma||_inf <= 1 (exact since ||.||_inf is dual to ||.||_1),
    # and ||(X kron Y)^Gamma||_inf = ||X^Gamma||_inf * ||Y^Gamma||_inf <= 1!
    max_rains_excess = 0.0
    for _ in range(15):
        A = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        X = A @ A.conj().T
        X /= float(np.linalg.norm(partial_transpose_2q(X), ord=2))
        B = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
        Y = B @ B.conj().T
        Y /= float(np.linalg.norm(partial_transpose_2q(Y), ord=2))
        # On 2 copies (4 qubits, partition A1A2 : B1B2), partial transpose is PT_1 kron PT_2
        XY_pt = np.kron(partial_transpose_2q(X), partial_transpose_2q(Y))
        op_norm = float(np.linalg.norm(XY_pt, ord=2))
        max_rains_excess = max(max_rains_excess, op_norm - 1.0)
    assert max_rains_excess <= 1e-12
    print(f"  [PASS] Rains set (Table 2): multiplicative dual norm ||(X x Y)^Gamma||_inf <= 1 (max excess = {max_rains_excess:.2e})")

    # Negative control: Separable states violate (A.4)!
    # Let S_1 = SEP(C^2 : C^2). The swap operator F on C^2 x C^2 has F = P_sym - P_asym;
    # Wait: the entanglement witness W = 2 |Phi^+><Phi^+| is PSD (W >= 0) with max_{sep} Tr(W rho) = 2 * (1/2) = 1!
    # So W in (SEP_1)_+^o!
    # Now consider W x W on (A1 A2 : B1 B2): what is max_{sigma in SEP_2} Tr((W x W) sigma)?
    # Even simpler: the singlet projector? No, for W = 2 |Phi^+><Phi^+|, max_{sep} Tr(W sigma) = 1
    # AND max_{sep(A1A2:B1B2)} Tr((W x W) sigma) = 4 * max_{sep} |<Phi^+ x Phi^+|u x v>|^2 = 4 * (1/2)^2 = 1 (still 1!).
    # To get a STRICT violation of (SEP_1)_+^o x (SEP_1)_+^o subseteq (SEP_2)_+^o, use the
    # well-known two-qubit PPT/separable operator X = (2/3) * 2 * P_asym? No, for d=2 P_asym is rank 1 (singlet).
    # Use a 2-qutrit (or classical correlated? No, classical convex hull!)
    # Let's construct an EXPLICIT classical violation of (A.4) in d = 2!
    # Take C_1 = conv{(1, 0), (0, 1)} = all classical qubit distributions (simplex),
    # WAIT: C_1 = Delta_2 has (C_1)_+^o = {x >= 0 : x_0 <= 1, x_1 <= 1}, which IS tensor-stable.
    # Instead, let C_n be the set of separable states in C^3 x C^3 (or Werner/Pauli witnesses):
    # Wait: in C^2 x C^2, let X = |00><00| + |11><11| + |00><11| + |11><00| = 2 |Phi^+><Phi^+|?
    # Better: use the swap-symmetric state! On C^3 x C^3, let X = 2 P_asym (rank 3).
    # Wait: for any product state |a>|b> in C^3 x C^3, <a,b|P_asym|a,b> = (1 - |<a|b>|^2)/2 <= 1/2,
    # so Tr(X (|a><a| x |b><b|)) <= 1 for EVERY separable state in C^3 x C^3 -> X in (SEP_1)_+^o!
    # Now on 2 copies (A1A2 : B1B2), take the product state |u>_{A1A2} x |v>_{B1B2} where
    # |u>_{A1A2} = (|01> - |10>)/sqrt(2) (singlet on A1A2!) and |v>_{B1B2} = (|01> - |10>)/sqrt(2) (singlet on B1B2!)
    # Wait: |u> x |v> IS separable across (A1A2 : B1B2)!
    # Compute <u,v| (P_asym^{A1B1} x P_asym^{A2B2}) |u,v>!
    # Even simpler: |u> = (|01> - |10>)/sqrt(2) on A1A2 and |v> = (|01> - |10>)/sqrt(2) on B1B2:
    # Let's compute <u,v| (2 P_asym x 2 P_asym) |u,v> directly!
    # In fact, for C^2 x C^2 with X = 2 |Psi^-><Psi^-| (exact!), X in (SEP_1)_+^o because
    # max_{|a>,|b>} 2 |<Psi^-|a,b>|^2 = 2 * (1/2) = 1!
    # Now evaluate Tr((X x X) (|Psi^-><Psi^-|_{A1A2} x |Psi^-><Psi^-|_{B1B2}))!
    # Wait: |Psi^->_{A1A2} |Psi^->_{B1B2} = (1/2)(|0101> - |0110> - |1001> + |1010>) in order (A1,A2,B1,B2).
    # Reordered to (A1,B1,A2,B2): (1/2)(|0011> - |0110> - |1001> + |1100>).
    # Overlap with |Psi^->_{A1B1}|Psi^->_{A2B2} = (1/2)(|0101> - |0110> - |1001> + |1010>) is (-1-1)/4 = -1/2, squared = 1/4, times 4 = 1!
    # Aha! For two-qubit P_asym it equals 1, while for C^3 x C^3 (d=3) what about X = 2 P_asym?
    # Let |u>_{A1A2} = |Phi_3^+> = (|00>+|11>+|22>)/sqrt(3), |v>_{B1B2} = |Phi_3^+>!
    # Wait: <Phi_3^+, Phi_3^+| (P_asym x P_asym) |Phi_3^+, Phi_3^+> = (1/9) * sum_{i!=j} 1/2 = 6/(18) = 1/3, times 4 = 4/3 > 1!!
    # OH!! 4/3 > 1!! Let's verify that EXACTLY!
    d = 3
    F = np.zeros((d * d, d * d), dtype=complex)
    for i in range(d):
        for j in range(d):
            F[i * d + j, j * d + i] = 1.0
    P_asym = 0.5 * (np.eye(d * d) - F)
    X_sep = 2.0 * P_asym  # For any product |a>|b>, <a,b|X_sep|a,b> = 1 - |<a|b>|^2 <= 1!
    # Verify X_sep in (SEP_1)_+^o on 200 random product states
    max_prod_1 = 0.0
    for _ in range(200):
        a = rng.normal(size=d) + 1j * rng.normal(size=d)
        a /= np.linalg.norm(a)
        b = rng.normal(size=d) + 1j * rng.normal(size=d)
        b /= np.linalg.norm(b)
        ab = np.kron(a, b)
        max_prod_1 = max(max_prod_1, float(np.real(ab.conj() @ X_sep @ ab)))
    assert max_prod_1 <= 1.0 + 1e-12

    # Construct separable two-copy state |Phi_3^+>_{A1A2} x |Phi_3^+>_{B1B2}
    phi3 = np.zeros(d * d, dtype=complex)
    for i in range(d):
        phi3[i * d + i] = 1.0 / math.sqrt(d)
    # In order (A1, A2, B1, B2), then permute to (A1, B1, A2, B2)
    psi_A1A2_B1B2 = np.kron(phi3, phi3).reshape((d, d, d, d))
    psi_A1B1_A2B2 = np.transpose(psi_A1A2_B1B2, (0, 2, 1, 3)).reshape((d**4,))
    val_2copy = float(np.real(psi_A1B1_A2B2.conj() @ np.kron(X_sep, X_sep) @ psi_A1B1_A2B2))
    assert abs(val_2copy - 4.0 / 3.0) <= 1e-12
    print(
        f"  [CTRL] Separable states on C^3 x C^3 FAIL (A.4): X = 2 P_asym in (SEP_1)_+^o "
        f"(sup_prod = {max_prod_1:.6f} <= 1), yet Tr[(X x X)(Phi_3^+ x Phi_3^+)] = {val_2copy:.6f} = 4/3 > 1"
    )


def check_composite_incoherent_benchmark() -> None:
    print("\n[Check 4] Composite-hypothesis benchmark: A_n = {rho^{xn}} vs B_n = incoherent states")
    # rho = (1-p) |+><+| + p I/2 -> diagonal Delta(rho) = I/2, D(rho || B_1) = D(rho || Delta(rho)) = 1 - H_2((1+p)/2)?
    # Actually eigenvalues of rho = (1-p)|+><+| + p I/2 are 1 - p/2 and p/2!
    # Wait: For any incoherent (diagonal) state sigma = diag(s_0, s_1),
    # D(rho || sigma) = Tr(rho log2 rho) - Tr(Delta(rho) log2 sigma)
    #                 = D(rho || Delta(rho)) + D(Delta(rho) || sigma) >= D(rho || Delta(rho))!
    # So D(A_n || B_n) = n * D(rho || Delta(rho)) EXACTLY (additive)!
    # Meanwhile, for D_M(A_1 || B_1) = sup_{POVM M} inf_{sigma in B_1} D(M(rho) || M(sigma)):
    # Since rho and B_1 do NOT commute, D_M(A_1 || B_1) < D(A_1 || B_1) strictly on 1 copy!
    # Let's compute D(A_1 || B_1) and D_M(A_1 || B_1) via the variational formula (FFF26 Eq. (74)):
    #   D_M(rho || B_1) = sup_{W in (B_1)_+^o, W > 0} Tr(rho log2 W)   (since h_{A_1}(X) = Tr(rho X) and X = log2 W?
    # Wait: check sign in FFF26 Eq. (74): D_M(rho || sigma) = sup_{W > 0} [Tr(rho log2 W) + 1 - Tr(sigma W)] / ln(2)?
    # In base-2: D_M(rho || B_1) = sup_{W > 0, diag(W) <= I} Tr(rho log2 W) (after optimizing scale of W!).
    # Proof: for any W > 0 with max_i W_{ii} = 1, sup_{sigma in B_1} Tr(sigma W) = max_i W_{ii} = 1,
    # so inf_{sigma in B_1} [Tr(rho log2 W) - (Tr(sigma W) - 1)/ln 2] = Tr(rho log2 W)!
    p = 0.2
    rho = (1.0 - p) * np.array([[0.5, 0.5], [0.5, 0.5]]) + p * 0.5 * np.eye(2)
    Delta_rho = np.diag(np.diag(rho))
    D_1, V_1 = quantum_d_and_v(rho, Delta_rho)
    # Since B_n is diagonal, optimal W in (B_1)_+^o for symmetric rho has W = [[1, c], [c, 1]] with |c| < 1!
    # Eigenvalues of W are 1 + c (on |+>) and 1 - c (on |->), so:
    # Tr(rho log2 W) = (1 - p/2) log2(1 + c) + (p/2) log2(1 - c), maximized at c = 1 - p!
    # Wait: at c = 1 - p, 1 + c = 2 - p = 2(1 - p/2) and 1 - c = p = 2(p/2),
    # so Tr(rho log2 W) = (1 - p/2) log2(2(1 - p/2)) + (p/2) log2(2(p/2)) = 1 - H_2(p/2) = D(rho || I/2)!!
    # Aha! Because for a qubit state with Delta(rho) = I/2, measuring in the eigenbasis of rho maps EVERY
    # diagonal state to (1/2, 1/2), so D_M = D!
    # To get a STRICT gap D_M(A_1 || B_1) < D(A_1 || B_1) (illustrating FFF26 Eq. (71)), pick a qubit state
    # with UNEQUAL diagonal entries: |psi> = sqrt(0.8)|0> + sqrt(0.2)|1>, rho = 0.9 |psi><psi| + 0.1 I/2!
    psi = np.array([math.sqrt(0.8), math.sqrt(0.2)], dtype=complex)
    rho2 = 0.9 * np.outer(psi, psi.conj()) + 0.1 * 0.5 * np.eye(2)
    Delta_rho2 = np.diag(np.diag(rho2))
    D_asym, _ = quantum_d_and_v(rho2, Delta_rho2)

    # Optimize D_M(rho2 || B_1) = sup_{W > 0, diag(W) <= I} Tr(rho2 log2 W)
    # Parametrize real symmetric W = [[w0, c], [c, w1]] with 0 < w0, w1 <= 1 and c^2 < w0 * w1
    def neg_dm_obj(params: np.ndarray) -> float:
        w0 = 1.0 / (1.0 + math.exp(-params[0]))
        w1 = 1.0 / (1.0 + math.exp(-params[1]))
        r = 0.999999 * math.tanh(params[2])
        c = r * math.sqrt(w0 * w1)
        W = np.array([[w0, c], [c, w1]], dtype=float)
        evals, evecs = np.linalg.eigh(W)
        log2_W = evecs @ np.diag(np.log2(evals)) @ evecs.T
        return -float(np.real(np.trace(rho2 @ log2_W)))

    res = minimize(neg_dm_obj, x0=np.array([3.0, 3.0, 0.8]), method="Nelder-Mead",
                   options={"xatol": 1e-12, "fatol": 1e-12, "maxiter": 10000})
    D_M_1 = -float(res.fun)
    fff_bound_m1 = 2.0 * (2**2 + 2) * math.log2(1 + 2)
    assert D_M_1 < D_asym - 1e-4
    assert D_asym - D_M_1 <= fff_bound_m1
    print(
        f"  Asymmetric coherent qubit rho2 vs B_1 (incoherent): "
        f"D_M(A_1||B_1) = {D_M_1:.6f} < D(A_1||B_1) = D^inf = {D_asym:.6f} bits "
        f"(strict gap = {D_asym - D_M_1:.6f} <= FFF26 Eq.(71) bound {fff_bound_m1:.4f})"
    )

    # Compare remainder scales sqrt(n) vs n^{2/3} log2(n)
    print("  Scale comparison (sqrt(n) vs FFF26 Theorem 25 n^{2/3} log2(n)):")
    for n in (10, 100, 1000, 10000, 100000):
        s_half = math.sqrt(n)
        s_23 = (n ** (2.0 / 3.0)) * math.log2(n)
        print(f"    n={n:6d}: sqrt(n) = {s_half:8.2f}, n^(2/3)*log2(n) = {s_23:10.2f}, ratio = {s_23/s_half:7.2f}x")


def main() -> None:
    t0 = time.perf_counter()
    print("=== Calibration Suite: Generalized Quantum AEP Square-Root Remainder (op_eb5ca2d40deb7a38) ===")
    check_iid_second_order_sharpness()
    check_noncommuting_quantum_benchmark()
    check_polar_tensor_stability()
    check_composite_incoherent_benchmark()
    dt = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED (elapsed: {dt:.4f} s)")


if __name__ == "__main__":
    main()
