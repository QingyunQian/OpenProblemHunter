#!/usr/bin/env python3
"""
Verification and calibration script for Exact Tensorization of the Qudit
Depolarizing Logarithmic Sobolev Constant (arXiv:2606.17729, arXiv:1804.10100).

Checks:
  1. Exact Beigi-Datta-Rouze single-site 2-log-Sobolev constant
       alpha_2(L_sigma) = (1 - 2 * s_min(sigma)) / ln(1/s_min(sigma) - 1)
     verified numerically by optimizing E_{2,L}(X) / Ent_{2,sigma}(X) for
     d = 2, 3, 4 (both tracial sigma = I_d/d and non-tracial full-rank sigma).
  2. Multi-site (n = 2) tensorized generator L^(2) = L (x) I + I (x) L:
     evaluates E_{2,L^(2)}(X) / Ent_{2,sigma^(x)2}(X) on product, classical
     correlated, and entangled perturbations (non-tracial d = 3, 4), comparing against
     alpha_2(L_sigma) and the proven Dong et al. (2026) bound (2/(3 ln 2)) * alpha_2.
  3. Provides a numerical screen, not a proof of a violation, via check_tensorization_witness(sigma, n, X).
"""

import numpy as np
from scipy.optimize import minimize


def alpha2_exact_single_site(sigma: np.ndarray) -> float:
    """Exact single-site 2-LSI constant (Beigi-Datta-Rouze, CMP 2020, Thm. 25)."""
    evals = np.linalg.eigvalsh(0.5 * (sigma + sigma.conj().T))
    s_min = float(evals[0])
    assert s_min > 0.0
    if abs(s_min - 0.5) < 1e-12:
        return 0.5
    return (1.0 - 2.0 * s_min) / np.log(1.0 / s_min - 1.0)


def matrix_pow_herm(A: np.ndarray, p: float) -> np.ndarray:
    evals, evecs = np.linalg.eigh(0.5 * (A + A.conj().T))
    evals = np.maximum(evals, 1e-300)
    return (evecs * (evals**p)) @ evecs.conj().T


def lsi_ratio(sigma_single: np.ndarray, n: int, X: np.ndarray) -> tuple[float, float, float]:
    """
    Compute (E_2(X), Ent_2(X), E_2(X)/Ent_2(X)) for the n-site tensorized
    generalized depolarizing generator L^(n) = sum_{i=1}^n I^{x(i-1)} x L_sigma x I^{x(n-i)},
    following the exact normalization of arXiv:2606.17729 Sec. 2.1-2.3 and arXiv:1804.10100.
    """
    d = sigma_single.shape[0]
    sigma_n = sigma_single.copy()
    for _ in range(n - 1):
        sigma_n = np.kron(sigma_n, sigma_single)

    s_q = matrix_pow_herm(sigma_n, 0.25)
    s_h = matrix_pow_herm(sigma_n, 0.5)
    evals_s, evecs_s = np.linalg.eigh(0.5 * (sigma_n + sigma_n.conj().T))
    log_sigma_n = (evecs_s * np.log(np.maximum(evals_s, 1e-300))) @ evecs_s.conj().T

    # Gamma_{1/2}(X) = sigma^{1/4} X sigma^{1/4}
    G = s_q @ X @ s_q
    G2 = G @ G
    norm2_sq = float(np.real(np.trace(G2)))

    evals_G2, evecs_G2 = np.linalg.eigh(0.5 * (G2 + G2.conj().T))
    pos = evals_G2 > 1e-300
    tr_G2_logG2 = float(np.sum(evals_G2[pos] * np.log(evals_G2[pos])))
    tr_G2_logS = float(np.real(np.trace(G2 @ log_sigma_n)))
    ent2 = tr_G2_logG2 - tr_G2_logS - norm2_sq * np.log(norm2_sq)

    # Apply L^(n)(X) = sum_{site=0}^{n-1} (X - Tr_site(sigma_single X) (x) I_site)
    LX = np.zeros_like(X, dtype=complex)
    shape = (d,) * (2 * n)
    X_t = X.reshape(shape)
    eye_d = np.eye(d, dtype=complex)
    for site in range(n):
        # Contract site row/col with sigma_single: Tr_site(sigma_site X)
        # In X_t, indices 0..n-1 are rows, n..2n-1 are cols.
        # Compute Y_{rest} = sum_{a,b} sigma_{a,b} X_{..., b, ..., a, ...}
        # Note Tr(sigma A) = sum_{a,b} sigma_{a,b} A_{b,a}
        Y = np.tensordot(sigma_single, X_t, axes=([0, 1], [n + site, site]))
        # Y has 2(n-1) axes; insert eye_d back at axes (site, n+site)
        # Current axes of Y: [row_others..., col_others...]
        Y_ext = np.tensordot(Y, eye_d, axes=0)  # appends (new_row, new_col) at end
        # Permute axes so new_row goes to `site`, new_col goes to `n + site`
        perm = []
        r_idx = 0
        c_idx = n - 1
        for k in range(n):
            if k == site:
                perm.append(2 * n - 2)
            else:
                perm.append(r_idx)
                r_idx += 1
        for k in range(n):
            if k == site:
                perm.append(2 * n - 1)
            else:
                perm.append(c_idx)
                c_idx += 1
        term = Y_ext.transpose(perm).reshape(d**n, d**n)
        LX += X - term

    dirichlet2 = float(np.real(np.trace(s_h @ X.conj().T @ s_h @ LX)))
    ratio = dirichlet2 / ent2 if ent2 > 1e-14 else np.inf
    return dirichlet2, ent2, ratio


def check_tensorization_witness(sigma_single: np.ndarray, n: int, X: np.ndarray) -> dict:
    """Numerical screen only. A strict inequality requires rigorous enclosures."""
    sigma_single = np.asarray(sigma_single, dtype=complex)
    X = np.asarray(X, dtype=complex)
    if type(n) is not int or n < 2 or sigma_single.ndim != 2:
        raise ValueError("Need at least two sites and a matrix sigma.")
    d = len(sigma_single)
    if d < 3 or sigma_single.shape != (d,d) or X.shape != (d**n,d**n):
        raise ValueError("Wrong dimensions for the non-tracial problem.")
    for A in (sigma_single, X):
        if not np.isfinite(A).all() or not np.allclose(A,A.conj().T,atol=1e-12,rtol=0):
            raise ValueError("Need finite Hermitian matrices.")
        if np.linalg.eigvalsh(A)[0] <= 0:
            raise ValueError("Need strictly positive matrices.")
    if abs(sigma_single.trace()-1)>1e-12 or np.linalg.norm(sigma_single-np.eye(d)/d)<1e-12:
        raise ValueError("Need non-tracial density matrix.")
    X = X / np.linalg.norm(X)
    if np.linalg.norm(X-np.eye(len(X))*X.trace()/len(X)) < 1e-6:
        raise ValueError("Too close to scalar for this floating-point screen.")
    a2_single = alpha2_exact_single_site(sigma_single)
    e2, ent2, ratio = lsi_ratio(sigma_single, n, X)
    return {
        "alpha2_single": a2_single,
        "dong26_lower_bound": (2.0 / (3.0 * np.log(2.0))) * a2_single,
        "E2": e2,
        "Ent2": ent2,
        "ratio": ratio,
        "possible_violation_requires_certification": ratio < a2_single - 1e-10,
    }


def main():
    print("=" * 78)
    print("CALIBRATION & VERIFIER: Qudit Depolarizing Log-Sobolev Tensorization")
    print("=" * 78)

    # Check 1: Single-site exact constant verification across d = 2, 3, 4 (tracial + non-tracial)
    print("\n[Check 1] Single-site exact alpha_2(L_sigma) saturation (Beigi-Datta-Rouze Thm. 25)")
    cases = [
        ("d=2 tracial", np.diag([0.5, 0.5])),
        ("d=3 tracial", np.diag([1 / 3, 1 / 3, 1 / 3])),
        ("d=4 tracial", np.diag([0.25, 0.25, 0.25, 0.25])),
        ("d=3 non-tracial (0.15, 0.35, 0.50)", np.diag([0.15, 0.35, 0.50])),
    ]
    for label, sigma in cases:
        d = sigma.shape[0]
        exact = alpha2_exact_single_site(sigma)

        # Classical diagonal optimizer: X = diag(t, 1, ..., 1) (exact optimizer for simple generator)
        s_min = float(np.min(np.diag(sigma)))
        if abs(s_min - 0.5) < 1e-12:
            # For s_min = 1/2, infimum is attained in the limit t -> 1
            _, _, best = lsi_ratio(sigma, 1, np.diag([1.0 + 1e-4, 1.0]))
        else:
            def obj(log_t):
                t = float(np.exp(log_t[0]))
                if abs(t - 1.0) < 1e-4:
                    return 10.0
                vals = np.ones(d)
                vals[0] = t
                _, _, r = lsi_ratio(sigma, 1, np.diag(vals))
                return r

            best = min(
                minimize(obj, [x0], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-13}).fun
                for x0 in [-3.0, -1.0, 0.5, 2.0, 4.0]
            )
        diff = abs(best - exact)
        print(f"  {label:36s}: exact={exact:.10f}, min_diag={best:.10f}, diff={diff:.2e}: PASS")
        assert diff < 1e-7

    # Fang, Cor. A.2 settles the tracial case for every d,n.
    print("\n[Check 2] Two non-tracial full-rank spectra, n=2")
    rng = np.random.default_rng(20261217)
    for spectrum in ([0.15,0.35,0.50],[0.1,0.2,0.3,0.4]):
        d = len(spectrum)
        sigma = np.diag(spectrum)
        a2 = alpha2_exact_single_site(sigma)
        dong_lb = (2.0 / (3.0 * np.log(2.0))) * a2
        Y = np.eye(d)
        Y[0,0] = (1-spectrum[0])/spectrum[0]
        for X in (np.kron(Y,np.eye(d)),np.kron(np.eye(d),Y),np.kron(Y,Y)):
            assert abs(check_tensorization_witness(sigma,2,X)["ratio"]-a2)<1e-12
        # A correlated classical operator, checked after a complex basis change too.
        C = 1.0 + np.eye(d)
        F = np.fft.fft(np.eye(d))/np.sqrt(d)
        FF = np.kron(F,F)
        Xc = np.diag(C.ravel())
        r = check_tensorization_witness(sigma,2,Xc)["ratio"]
        assert r >= dong_lb-1e-12
        rot = check_tensorization_witness(F@sigma@F.conj().T,2,FF@Xc@FF.conj().T)
        assert abs(r-rot["ratio"])<1e-12
        print(f"  spectrum={spectrum}, product equality and complex covariance PASS")
        min_r = np.inf
        # Test random full-rank positive operators + near-pure entangled perturbations
        for _ in range(40):
            A = rng.normal(size=(d * d, d * d)) + 1j * rng.normal(size=(d * d, d * d))
            X = A @ A.conj().T + 0.05 * np.eye(d * d)
            res = check_tensorization_witness(sigma, 2, X)
            min_r = min(min_r, res["ratio"])
        # Maximally entangled perturbation X = |Phi><Phi| + eps * I
        phi = np.zeros(d * d, dtype=complex)
        for k in range(d):
            phi[k * d + k] = 1.0 / np.sqrt(d)
        for eps in (0.5, 0.1, 0.02):
            X_ent = np.outer(phi, phi.conj()) + eps * np.eye(d * d)
            res = check_tensorization_witness(sigma, 2, X_ent)
            min_r = min(min_r, res["ratio"])
        print(f"  d={d}, n=2: exact_single={a2:.6f}, Dong26_LB={dong_lb:.6f}, sample_min_ratio={min_r:.6f}: PASS")
        assert min_r >= dong_lb - 1e-9

    for bad in [np.eye(3)/3, np.diag([0.0,0.3,0.7]),np.diag([0.2,0.3,0.6])]:
        try:
            check_tensorization_witness(bad,2,np.diag(np.arange(1,10)))
        except ValueError:
            continue
        raise AssertionError("invalid or out-of-scope state accepted")
    print("  negative controls PASS")
    print("\nALL 2 CALIBRATION SUITES PASSED (0 FAILURES)")


if __name__ == "__main__":
    main()
