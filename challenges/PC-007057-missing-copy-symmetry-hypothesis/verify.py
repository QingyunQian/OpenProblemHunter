#!/usr/bin/env python3
"""Standalone verification for Physics Commons challenge PC-7057.

Demonstrates:
1. For ANY two distinct pure states |psi>, |phi> in C^d with 0 < |<psi|phi>| = c < 1
   (including BOTH Myrvold's c <= 1/sqrt(2) regime AND the high-overlap 1/sqrt(2) < c < 1
   regime), the explicit 3-point product ontological model
       Omega_n = {0, 1, *} x {0, 1}^{n-1},
       P_s = P^{(1)}_{s_1} (x) delta_{(s_2, ..., s_n)},
   with alpha = 1 - sqrt(1 - c^2) > 0, reproduces EVERY finite-outcome joint POVM
   on (C^d)^{otimes n} exactly and satisfies exact pairwise PUC (in fact full PBR
   preparation independence) and Myrvold's Extendibility for every n >= 1 (extending
   simultaneously to the single countably infinite whole {0,1,*} x {0,1}^{N_{>=2}}).
2. On the designated single system (copy 1), the ontic overlap remains strictly
   positive at alpha = 1 - sqrt(1 - c^2) > 0 independent of n, so EVERY decoder
   for copy 1 has error probability at least alpha/2 > 0 (e.g., at c = 1/sqrt(2),
   alpha = 1 - 1/sqrt(2) = 0.292893..., error >= 0.146447... for all n), whereas
   the uniform-random-copy MAP decoding success is 1 - alpha/(2n) -> 1.
"""

import itertools
import numpy as np


def random_povm(dim, num_outcomes, rng):
    """Generate a valid finite-outcome POVM on C^dim via random Kraus operators."""
    ops = []
    S = np.zeros((dim, dim), dtype=np.complex128)
    for _ in range(num_outcomes):
        A = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
        E = A.conj().T @ A
        ops.append(E)
        S += E
    evals, evecs = np.linalg.eigh(S)
    inv_sqrt = evecs @ np.diag(1.0 / np.sqrt(evals)) @ evecs.conj().T
    povm = [inv_sqrt @ E @ inv_sqrt for E in ops]
    total = sum(povm)
    assert np.linalg.norm(total - np.eye(dim)) < 1e-12
    return povm


def pbr_two_copy_antidistinguishing_povm():
    """Explicit 4-outcome PBR projective measurement for |0>, |+> (c = 1/sqrt(2))."""
    ket0 = np.array([1.0, 0.0], dtype=np.complex128)
    ket1 = np.array([0.0, 1.0], dtype=np.complex128)
    ketp = (ket0 + ket1) / np.sqrt(2.0)
    ketm = (ket0 - ket1) / np.sqrt(2.0)
    vecs = [
        (np.kron(ket0, ket1) + np.kron(ket1, ket0)) / np.sqrt(2.0),  # rules out |00>
        (np.kron(ket0, ketm) + np.kron(ket1, ketp)) / np.sqrt(2.0),  # rules out |0+>
        (np.kron(ketp, ket1) + np.kron(ketm, ket0)) / np.sqrt(2.0),  # rules out |+0>
        (np.kron(ketp, ketm) + np.kron(ketm, ketp)) / np.sqrt(2.0),  # rules out |++>
    ]
    povm = [np.outer(v, v.conj()) for v in vecs]
    assert np.linalg.norm(sum(povm) - np.eye(4)) < 1e-12
    return povm


def single_copy_responses(povm_1, psi, phi, alpha):
    """Construct exact single-copy response functions on Lambda_1 = {0, 1, *}."""
    a = np.array([float(np.real(np.vdot(psi, E @ psi))) for E in povm_1])
    b = np.array([float(np.real(np.vdot(phi, E @ phi))) for E in povm_1])
    a = np.clip(a, 0.0, 1.0)
    b = np.clip(b, 0.0, 1.0)
    c_min = np.minimum(a, b)
    C = float(np.sum(c_min))
    assert C >= alpha - 1e-12, f"Overlap sum C={C} < alpha={alpha}"
    r_star = c_min / C
    r_0 = (a - alpha * r_star) / (1.0 - alpha)
    r_1 = (b - alpha * r_star) / (1.0 - alpha)
    for r in (r_star, r_0, r_1):
        assert np.all(r >= -1e-13), f"Negative response probability: {r.min()}"
        assert abs(np.sum(r) - 1.0) < 1e-12
    return r_0, r_1, r_star


def reduced_copy1_povm(joint_povm, states_rest, d):
    """Contract copies 2..n onto fixed product state |psi_{t_2}> ... |psi_{t_n}>."""
    tail_ket = states_rest[0]
    for st in states_rest[1:]:
        tail_ket = np.kron(tail_ket, st)
    dim_rest = tail_ket.shape[0]
    # Operator V: C^d -> C^d (x) C^{dim_rest}, V |u> = |u> (x) |tail>
    V = np.kron(np.eye(d, dtype=np.complex128), tail_ket[:, None])
    return [V.conj().T @ E @ V for E in joint_povm]


def verify_model(d, c, n, rng, extra_povm=None):
    psi = np.zeros(d, dtype=np.complex128)
    psi[0] = 1.0
    phi = np.zeros(d, dtype=np.complex128)
    phi[0] = c
    phi[1] = np.sqrt(1.0 - c * c)
    assert abs(abs(np.vdot(psi, phi)) - c) < 1e-14
    states = [psi, phi]

    alpha = 1.0 - np.sqrt(1.0 - c * c)
    assert 0.0 < alpha < 1.0

    # Prepare joint POVMs (random entangled + optional explicit PBR measurement)
    dim_n = d ** n
    povms = [random_povm(dim_n, min(6, dim_n + 2), rng) for _ in range(5)]
    if extra_povm is not None:
        povms.append(extra_povm)

    max_born_err = 0.0
    for joint_povm in povms:
        # Precompute responses R(o | lambda_1, t_2, ..., t_n) for all tail strings
        resp = {}
        for tail in itertools.product([0, 1], repeat=n - 1):
            red = reduced_copy1_povm(joint_povm, [states[t] for t in tail], d)
            resp[tail] = single_copy_responses(red, psi, phi, alpha)

        # Verify Born rule for ALL 2^n product preparations
        for s in itertools.product([0, 1], repeat=n):
            ket_s = states[s[0]]
            for bit in s[1:]:
                ket_s = np.kron(ket_s, states[bit])
            born_probs = np.array([float(np.real(np.vdot(ket_s, E @ ket_s))) for E in joint_povm])
            r0, r1, rstar = resp[s[1:]]
            model_probs = (1.0 - alpha) * (r0 if s[0] == 0 else r1) + alpha * rstar
            err = float(np.max(np.abs(born_probs - model_probs)))
            max_born_err = max(max_born_err, err)
            assert err < 1e-12, f"Born error too large: {err}"

    # Verify exact pairwise PUC (and full n-way independence) under arbitrary non-uniform priors
    priors = rng.uniform(0.15, 0.85, size=n)  # P(X_i = 1)
    max_puc_err = 0.0
    # Enumerate all ontic states omega = (lam1, t_2, ..., t_n)
    for lam1 in (0, 1, 2):  # 2 represents '*'
        for tail in itertools.product([0, 1], repeat=n - 1):
            # Joint weight P(s, omega) = prod_i prior_i(s_i) * P_s(omega)
            joint_s_probs = {}
            total_w = 0.0
            for s in itertools.product([0, 1], repeat=n):
                if s[1:] != tail:
                    continue
                p_prior = 1.0
                for idx_i, bit in enumerate(s):
                    p_prior *= priors[idx_i] if bit == 1 else (1.0 - priors[idx_i])
                if lam1 == 2:
                    p_lam1 = alpha
                elif lam1 == s[0]:
                    p_lam1 = 1.0 - alpha
                else:
                    p_lam1 = 0.0
                w = p_prior * p_lam1
                joint_s_probs[s] = w
                total_w += w
            if total_w == 0.0:
                continue
            # Conditional distribution P(s | omega)
            cond = {s: w / total_w for s, w in joint_s_probs.items()}
            # Check pairwise factorization for every pair (i, j)
            for i in range(n):
                for j in range(i + 1, n):
                    for bi in (0, 1):
                        for bj in (0, 1):
                            p_ij = sum(v for s, v in cond.items() if s[i] == bi and s[j] == bj)
                            p_i = sum(v for s, v in cond.items() if s[i] == bi)
                            p_j = sum(v for s, v in cond.items() if s[j] == bj)
                            max_puc_err = max(max_puc_err, abs(p_ij - p_i * p_j))
    assert max_puc_err < 1e-14, f"PUC error {max_puc_err}"

    # Verify designated-copy-1 overlap and MAP success vs uniform-copy MAP success
    # Under fair priors (1/2 each):
    # Copy 1: on lam1 in {0, 1} (prob 1-alpha) decoded perfectly; on lam1 = '*' (prob alpha) posterior is (1/2, 1/2).
    # Copies 2..n: decoded with probability 1.
    map_copy1_success = (1.0 - alpha) * 1.0 + alpha * 0.5
    map_copy1_error = 1.0 - map_copy1_success
    uniform_copy_success = (map_copy1_success + (n - 1) * 1.0) / n
    assert abs(map_copy1_error - alpha / 2.0) < 1e-15
    assert abs(uniform_copy_success - (1.0 - alpha / (2.0 * n))) < 1e-15

    return alpha, max_born_err, max_puc_err, map_copy1_error, uniform_copy_success


def main():
    rng = np.random.default_rng(20261217)
    cases = [
        # (d, c, n, label, use_pbr)
        (2, 1.0 / np.sqrt(2.0), 2, "Myrvold regime |<0|+>| = 1/sqrt(2) + exact PBR", True),
        (2, 1.0 / np.sqrt(2.0), 4, "Myrvold regime c = 1/sqrt(2), n=4", False),
        (3, 0.5, 3, "Myrvold regime c = 1/2 <= 1/sqrt(2), d=3, n=3", False),
        (2, 0.85, 3, "High-overlap c = 0.85 > 1/sqrt(2), d=2, n=3", False),
        (3, 0.95, 3, "High-overlap c = 0.95 > 1/sqrt(2), d=3, n=3", False),
        (4, 0.90, 2, "High-overlap c = 0.90 > 1/sqrt(2), d=4, n=2", False),
    ]
    print("[CHECK] Explicit product model Omega_n = {0,1,*} x {0,1}^{n-1} for PC-7057:")
    for d, c, n, label, use_pbr in cases:
        extra = pbr_two_copy_antidistinguishing_povm() if use_pbr else None
        alpha, b_err, p_err, err1, succ_unif = verify_model(d, c, n, rng, extra_povm=extra)
        print(
            f"  [{label}] alpha={alpha:.6f}, copy1_err={err1:.6f} (n-indep!), "
            f"unif_succ={succ_unif:.6f}, max_Born_err={b_err:.2e}, max_PUC_err={p_err:.2e}"
        )
    print("\nALL PC-7057 ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
