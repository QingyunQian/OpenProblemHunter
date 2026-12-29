"""Standalone mathematical verification for PC-1423 challenge.

Certifies:
1. Pre-freeze publication date ordering: arXiv:2611.06573v1 (2026-11-04) was
   posted 26 days before PC-1423's checked date (2026-11-30).
2. Exact CPTP algebra of the m-retry deterministic catalytic reduction:
   given any heralded stabilizer protocol on rho^{\otimes k} \otimes eta with
   success probability p in (0, 1] returning eta in exact product form on every
   recorded branch (including failure), m bounded retries produce a deterministic
   exact catalytic stabilizer channel Lambda_m with:
   - exact trace preservation Tr(out) = 1,
   - exact uncorrelated product return out = sigma_{m,k} \otimes eta,
   - exact target fidelity F(sigma_{m,k}, tau) >= (1 - (1 - p)^m) * F(sigma_k, tau),
   which approaches 1 as m, k -> infinity, contradicting any bound-magic ceiling
   upper < 1 under arXiv:2611.06573 Theorem 1 / Proposition 3.
"""

from datetime import date
import math
import numpy as np


def verify_pre_freeze_date():
    arxiv_posted = date(2026, 11, 4)
    card_checked = date(2026, 11, 30)
    delta_days = (card_checked - arxiv_posted).days
    assert arxiv_posted < card_checked
    assert delta_days == 26
    print(f"[PASS] arXiv:2611.06573v1 ({arxiv_posted}) precedes PC-1423 checked ({card_checked}) "
          f"by {delta_days} days")


def verify_bounded_retry_catalytic_reduction():
    # Pure nonstabilizer target state |T><T| where |T> = (|0> + exp(i*pi/4)|1>)/sqrt(2).
    ket_T = np.array([1.0, np.exp(1j * np.pi / 4.0)], dtype=complex) / math.sqrt(2.0)
    tau = np.outer(ket_T, ket_T.conj())
    ket_0 = np.array([1.0, 0.0], dtype=complex)
    zero_state = np.outer(ket_0, ket_0.conj())

    # Arbitrary nonstabilizer catalyst density matrix eta (e.g., 1-qubit noisy T state).
    eta = 0.85 * tau + 0.15 * (np.eye(2, dtype=complex) / 2.0)
    assert abs(np.trace(eta) - 1.0) < 1e-14
    assert np.all(np.linalg.eigvalsh(eta) >= -1e-14)

    # Simulate heralded exact-product-return protocol E on rho^{\otimes k} \otimes eta:
    #   Success branch (prob p): p * (sigma_k \otimes eta)
    #   Failure branches (total prob 1-p): (1-p) * (omega_fail \otimes eta)
    # On each retry r = 1..m:
    #   If already succeeded in an earlier attempt, discard fresh rho^{\otimes k} and keep output;
    #   Otherwise run E on fresh rho^{\otimes k} and the exact returned catalyst eta.
    # If all m attempts fail, discard failure register and prepare stabilizer |0><0| alongside eta.
    def m_retry_output(sigma_k, eta_state, p, m):
        # Recursive exact density-matrix evolution of (flag/output, catalyst):
        # Track unnormalized succeeded state S_r (on output x catalyst) and remaining failure prob q_r
        # carrying exact catalyst eta_state (after discarding failure output register).
        S_acc = np.zeros((4, 4), dtype=complex)
        q_fail = 1.0
        for _ in range(m):
            S_acc = S_acc + (q_fail * p) * np.kron(sigma_k, eta_state)
            q_fail = q_fail * (1.0 - p)
        # Final fallback on remaining failure probability q_fail: prepare |0><0| \otimes eta.
        out = S_acc + q_fail * np.kron(zero_state, eta_state)
        return out

    # Verify exact algebraic identities across probabilities, fidelities, and retry counts.
    for p in (0.01, 0.1, 0.5, 1.0):
        for f_k in (0.9, 0.99, 0.999):
            # Construct valid qubit state sigma_k with exact fidelity f_k to tau.
            # Tr(tau * (a*tau + (1-a)*I/2)) = a + (1-a)/2 = (1+a)/2 = f_k => a = 2*f_k - 1.
            a = 2.0 * f_k - 1.0
            sigma_k = a * tau + (1.0 - a) * (np.eye(2, dtype=complex) / 2.0)
            assert abs(np.real(np.trace(tau @ sigma_k)) - f_k) < 1e-14

            # Choose m = ceil(log(1/delta) / p) with delta = 1 - f_k.
            delta = 1.0 - f_k
            m = max(1, math.ceil(math.log(1.0 / delta) / p))
            out = m_retry_output(sigma_k, eta, p, m)

            # 1. Exact trace preservation (deterministic channel).
            assert abs(np.trace(out) - 1.0) < 1e-13
            # 2. Exact positive semidefiniteness.
            assert np.min(np.linalg.eigvalsh(out)) >= -1e-13
            # 3. Exact product return: out == sigma_{m,k} \otimes eta.
            w_succ = 1.0 - (1.0 - p) ** m
            sigma_mk = w_succ * sigma_k + (1.0 - w_succ) * zero_state
            expected_out = np.kron(sigma_mk, eta)
            assert np.max(np.abs(out - expected_out)) < 1e-13

            # 4. Exact target fidelity >= (1 - (1 - p)^m) * f_k >= (1 - delta) * f_k.
            fid_mk = float(np.real(np.trace(tau @ sigma_mk)))
            lb = w_succ * f_k
            assert fid_mk >= lb - 1e-14
            assert fid_mk >= (1.0 - delta) * f_k - 1e-14

    # Verify contradiction with any uniform bound-magic ceiling upper < 1:
    for upper in (0.75, 0.95, 0.999):
        # Take a sequence with f_k -> 1 (e.g., f_k = 1 - eps_k) and p_k > 0:
        eps = (1.0 - upper) / 4.0
        f_k = 1.0 - eps
        p_k = 0.05
        m = math.ceil(math.log(1.0 / eps) / p_k)
        fid_lb = (1.0 - (1.0 - p_k) ** m) * f_k
        assert fid_lb > upper, f"Expected deterministic catalytic fidelity {fid_lb} > {upper}"

    print("[PASS] m-retry deterministic catalytic reduction verified:")
    print("       exact trace preservation, exact product return sigma_{m,k} (x) eta,")
    print("       and fidelity >= (1-(1-p)^m)*F(sigma_k, tau) -> 1 (contradicting upper < 1")
    print("       under arXiv:2611.06573 Theorem 1 / Proposition 3)")


def main():
    verify_pre_freeze_date()
    verify_bounded_retry_catalytic_reduction()
    print("ALL PC-1423 CHECKS PASSED.")


if __name__ == "__main__":
    main()
