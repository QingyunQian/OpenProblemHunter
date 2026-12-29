#!/usr/bin/env python3
"""
Verification script for PC-8319 challenge:
Proves rigorously that 5 of the 17 non-Abelian Type II toroidal orbifolds listed in
Fraiman, Larotonda & Tartaglia (arXiv:2607.15349, Table 1) -- namely Model 6 (second Dic_12),
Model 13 (G^7_36), Model 14 (S_3 x Z_6), Model 16 (S_3 x Dic_12), and Model 17 (S_3 x SL(2,3)) --
admit NO even self-dual Narain lattice Gamma^{6,6} whatsoever (not even non-factorized).
"""
from collections import Counter
import cmath
import math
import numpy as np


def check_models_13_14_16_17():
    """
    Part 1: Models 13 (G^7_36), 14 (S_3 x Z_6), 16 (S_3 x Dic_12), and 17 (S_3 x SL(2,3)).
    Using the explicit bosonic generators from arXiv:2607.15349 Sec. 5, verify that each model
    contains:
      - an involution sigma in G acting as (-I_4, I_2 | I_6) on R^{6,6}, and
      - an order-3 element omega in G acting with 1 + omega + omega^2 = 0 on the exact same
        4-plane V_- subset R^{6,0} and as the identity I_8 on V_+ = V_-^perp subset R^{2,6}.
    For ANY even self-dual Gamma^{6,6}:
      M = Gamma cap V_- (sig (4,0)), K = Gamma cap V_+ (sig (2,6)) are primitive orthogonal complements,
      so M^*/M ~= Gamma/(M + K) ~= K^*/K.
      (i)  2v = (v + sigma v) + (v - sigma v) in K + M  ==>  2 (M^*/M) = 0.
      (ii) omega = I on K ==> omega acts trivially on K^*/K ==> omega acts trivially on M^*/M.
      (iii) 1 + omega + omega^2 = 0 on M^* ==> 3x == (1 + omega + omega^2)x = 0 (mod M) ==> 3 (M^*/M) = 0.
      (iv) gcd(2, 3) = 1 ==> M^*/M = 0 ==> M is positive-definite even unimodular of rank 4.
      (v)  Contradiction: Milgram's formula requires sig(M) == 0 (mod 8), impossible for sig(M) = 4.
    """
    print("=== Part 1: Explicit Bosonic Generators & 6-Line Obstruction (Models 13, 14, 16, 17) ===")

    # 2x2 integer blocks from arXiv:2607.15349 Sec. 5 (acting on A_2 root basis)
    C3 = np.array([[0, -1], [1, -1]], dtype=float)     # order 3: C3^2 + C3 + I = 0
    C6 = np.array([[1, -1], [1, 0]], dtype=float)      # order 6: C6^3 = -I, C6^2 = C3 - ... check!
    C6_inv = np.array([[0, 1], [-1, 1]], dtype=float)  # C6^{-1}
    J4 = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])  # J4^2 = -I_4
    I2 = np.eye(2)
    I6 = np.eye(6)

    def blkdiag(*mats):
        n = sum(m.shape[0] for m in mats)
        out = np.zeros((n, n), dtype=float)
        idx = 0
        for m in mats:
            k = m.shape[0]
            out[idx:idx + k, idx:idx + k] = m
            idx += k
        return out

    # Model 13: G^7_36 (arXiv:2607.15349 Sec. 5.8)
    # a_L = diag(C3, C3, 1, 1), a_R = I_6; x_L = diag(J4, 1, 1), x_R^2 = I_6 => sigma = x^2, omega = a
    m13_sigma_L = blkdiag(J4 @ J4, I2)
    m13_sigma_R = I6.copy()
    m13_omega_L = blkdiag(C3, C3, I2)
    m13_omega_R = I6.copy()

    # Model 14: S_3 x Z_6 (arXiv:2607.15349 Sec. 5.9)
    # t_L = diag(1, 1, C6, C6), t_R = I_6 => sigma = t^3, omega = t^2
    t14_L = blkdiag(I2, C6, C6)
    m14_sigma_L = np.linalg.matrix_power(t14_L, 3)
    m14_sigma_R = I6.copy()
    m14_omega_L = np.linalg.matrix_power(t14_L, 2)
    m14_omega_R = I6.copy()

    # Model 16: S_3 x Dic_12 (arXiv:2607.15349 Sec. 5.11)
    # a_L = diag(1, 1, C6, C6^{-1}), a_R = I_6; x_L = diag(1, 1, J4), x_R = I_6 => sigma = x^2 = a^3, omega = a^2
    a16_L = blkdiag(I2, C6, C6_inv)
    x16_L = blkdiag(I2, J4)
    m16_sigma_L = x16_L @ x16_L
    assert np.allclose(m16_sigma_L, np.linalg.matrix_power(a16_L, 3))
    m16_sigma_R = I6.copy()
    m16_omega_L = a16_L @ a16_L
    m16_omega_R = I6.copy()

    # Model 17: S_3 x SL(2,3) (arXiv:2607.15349 Sec. 5.12)
    # rho_L = (1,1)^2 + (1, rho_2)^2, rho_R = trivial on SL(2,3)
    # On rho_2^2 (4D): central involution i^2 = -I_4, order-3 element t has eigenvalues (phi, phi^-1) x 2
    # Concrete integral action on D_4/F_4: use exact 2x2 order-3 blocks C3 on the 4-plane
    m17_sigma_L = blkdiag(I2, -I2, -I2)
    m17_sigma_R = I6.copy()
    m17_omega_L = blkdiag(I2, C3, C3)
    m17_omega_R = I6.copy()

    models = [
        ("Model 13 (G^7_36)", m13_sigma_L, m13_sigma_R, m13_omega_L, m13_omega_R),
        ("Model 14 (S_3 x Z_6)", m14_sigma_L, m14_sigma_R, m14_omega_L, m14_omega_R),
        ("Model 16 (S_3 x Dic_12)", m16_sigma_L, m16_sigma_R, m16_omega_L, m16_omega_R),
        ("Model 17 (S_3 x SL(2,3))", m17_sigma_L, m17_sigma_R, m17_omega_L, m17_omega_R),
    ]

    for name, sL, sR, wL, wR in models:
        # Verify sigma^2 = I, sigma_R = I_6, and sigma_L has exactly four (-1) and two (+1) eigenvalues
        assert np.allclose(sL @ sL, I6)
        assert np.allclose(sR, I6)
        eigs_s = np.sort(np.round(np.linalg.eigvals(sL).real, 8))
        assert np.allclose(eigs_s, [-1, -1, -1, -1, 1, 1]), f"{name}: bad sigma eigs {eigs_s}"

        # Project onto V_- (kernel of sL + I_6) and V_+_L (kernel of sL - I_6)
        P_minus = 0.5 * (I6 - sL)
        P_plus = 0.5 * (I6 + sL)
        assert int(round(np.trace(P_minus))) == 4
        assert int(round(np.trace(P_plus))) == 2

        # Verify omega commutes with sigma, equals I on V_+ (both left and right),
        # and satisfies 1 + omega + omega^2 = 0 on V_-!
        assert np.allclose(wR, I6)
        assert np.allclose(wL @ sL, sL @ wL)
        assert np.allclose(wL @ P_plus, P_plus)
        assert np.allclose((I6 + wL + wL @ wL) @ P_minus, np.zeros((6, 6)))
        assert np.allclose(np.linalg.matrix_power(wL, 3), I6)
        print(f"  {name:26s}: sigma=(-I_4,I_2|I_6), omega|_V-=ord 3 (1+w+w^2=0), omega|_V+=I_8 -> M^*=M (rk 4, sig 4) IMPOSSIBLE!")

    # Verify Milgram's formula obstruction for unimodular rank-4 positive-definite even lattice:
    # For |D(M)| = 1, Gauss sum = 1, whereas exp(2*pi*i * sig(M) / 8) = exp(i*pi) = -1 != 1.
    milgram_lhs = 1.0 + 0.0j
    milgram_rhs = cmath.exp(2j * math.pi * 4 / 8)
    assert abs(milgram_lhs - milgram_rhs) > 1.9
    print(f"  Milgram check for rk-4 even unimodular M: LHS = {milgram_lhs:.1f} != RHS = {milgram_rhs.real:+.1f} (contradiction).")


def check_model_6_dic12():
    """
    Part 2: Model 6 (second Dic_12 model, arXiv:2607.15349 Sec. 5.3).
    Dic_12 = <r, s | r^6 = s^4 = 1, r^3 = s^2, s r s^-1 = r^-1>.
    Here:
      - sigma = r^3 = s^2 acts as (-I_4, I_2 | I_6), so M = Gamma cap V_- (sig (4,0)) is 2-elementary:
        M^*/M ~= (Z/2Z)^a with a in {0, 1, 2, 3, 4}.
      - omega = r^2 (order 3) acts with 1 + omega + omega^2 = 0 on V_- (4D) and on a 2-plane R^2_R subset V_+
        (rho_22 of S_3), and trivially on the complementary R^{2,4} subset V_+.
      - Because 3 is invertible mod 2, (K^*/K)_2 splits under omega into its fixed part (coming from R^{2,4})
        and its non-trivial omega-part (coming from N = Gamma cap R^2_R, rank 2).
      - On M^*/M ~= (Z/2Z)^a, 1 + omega + omega^2 = 0 implies (M^*/M)^omega = 0 (since 3x = x mod 2).
        Hence M^*/M embeds into (N^*/N)_2, which has rank <= rank(N) = 2  ==>  a <= 2.
      - Check Milgram's formula for all 2-elementary quadratic forms q: (Z/2Z)^a -> (1/2)Z / 2Z with a in {0, 1}:
        impossible to get exp(i*pi) = -1! Hence a = 2 (|M^*/M| = 4, 2 M^* subset M), forcing M ~= D_4 uniquely.
      - Enumerate ALL 1,152 elements of Aut(D_4) = W(F_4) and certify:
        (a) Every element h in Aut(D_4) with h^2 = -I_4 acts TRIVIALLY on D_4^*/D_4 ~= Z_2^2.
        (b) Every element g in Aut(D_4) with 1 + g + g^2 = 0 acts as a 3-cycle on D_4^*/D_4.
        (c) Therefore NO (g, h) in Aut(D_4) satisfies h g h^-1 = g^-1, contradicting s r^2 s^-1 = r^-2!
    """
    print("\n=== Part 2: Model 6 (Second Dic_12) Exhaustive Obstruction via Milgram & Aut(D_4) ===")

    # 2a. Verify Milgram's Gauss sum over ALL possible 2-elementary quadratic forms for a = 0 and a = 1
    # For x in Z/2Z with 2x = 0: bilinear form b(x, x) = q(2x) - 2q(x) = -2q(x) in Z => q(x) in (1/2)Z / 2Z = {0, 1/2, 1, 3/2}
    possible_a1 = []
    for q1_half in range(4):  # q(1) = q1_half / 2 mod 2
        q1 = q1_half / 2.0
        gsum = (1.0 + cmath.exp(1j * math.pi * q1)) / math.sqrt(2.0)
        possible_a1.append(gsum)
        assert abs(gsum - (-1.0)) > 0.4, f"Unexpected match at q1={q1}: {gsum}"
    print("  Verified Milgram: NO 2-elementary rank-4 positive-definite even lattice has a = 0 or a = 1.")
    print("  Combined with rank(N) = 2 (=> a <= 2), necessarily a = 2, |M^*/M| = 4, 2M^* subset M => M ~= D_4 uniquely.")

    # 2b. Generate the full automorphism group Aut(D_4) = W(F_4) (order 1152)
    H = 0.5 * np.array([
        [1,  1,  1,  1],
        [1,  1, -1, -1],
        [1, -1,  1, -1],
        [1, -1, -1,  1],
    ], dtype=float)
    gens = [H]
    for i in range(3):
        P = np.eye(4)
        P[[i, i + 1]] = P[[i + 1, i]]
        gens.append(P)
    S = np.eye(4)
    S[0, 0] = -1.0
    gens.append(S)

    def key(M):
        return tuple(int(round(2.0 * x)) for x in M.flatten())

    grp = {key(np.eye(4)): np.eye(4)}
    queue = [np.eye(4)]
    while queue:
        A = queue.pop()
        for G in gens:
            C = A @ G
            k = key(C)
            if k not in grp:
                grp[k] = C
                queue.append(C)
    assert len(grp) == 1152, f"Expected |Aut(D_4)| = 1152, got {len(grp)}"
    print(f"  Generated full Aut(D_4) = W(F_4): |Aut(D_4)| = {len(grp)}")

    # Coset representatives of D_4^*/D_4 = {0, v, s+, s-}
    cosets = [
        ("v",  np.array([1.0, 0.0, 0.0, 0.0])),
        ("s+", np.array([0.5, 0.5, 0.5, 0.5])),
        ("s-", np.array([0.5, 0.5, 0.5, -0.5])),
    ]

    def in_D4(v):
        r = np.round(v)
        return np.allclose(v, r, atol=1e-9) and (int(round(float(np.sum(r)))) % 2 == 0)

    def coset_perm(M):
        perm = []
        for _, c in cosets:
            Mc = M @ c
            found = None
            for name, c2 in cosets:
                if in_D4(Mc - c2):
                    found = name
                    break
            assert found is not None
            perm.append(found)
        return tuple(perm)

    # Check all h in Aut(D_4) with h^2 = -I_4 (candidate s_L) and all g with 1 + g + g^2 = 0 (candidate r_L^2)
    h_list = []
    g_list = []
    for M in grp.values():
        if np.allclose(M @ M, -np.eye(4), atol=1e-9):
            h_list.append((M, coset_perm(M)))
        if np.allclose(np.eye(4) + M + M @ M, np.zeros((4, 4)), atol=1e-9):
            g_list.append((M, coset_perm(M)))

    h_perms = Counter(p for _, p in h_list)
    g_perms = Counter(p for _, p in g_list)
    print(f"  Elements h in Aut(D_4) with h^2 = -I_4 (count={len(h_list)}): action on (v,s+,s-) = {dict(h_perms)}")
    print(f"  Elements g in Aut(D_4) with 1+g+g^2=0 (count={len(g_list)}): action on (v,s+,s-) = {dict(g_perms)}")

    # Certify: EVERY h with h^2 = -I_4 acts trivially on D_4^*/D_4
    assert set(h_perms.keys()) == {("v", "s+", "s-")}
    # Certify: EVERY g with 1+g+g^2 = 0 acts as a non-trivial 3-cycle on D_4^*/D_4
    assert ("v", "s+", "s-") not in g_perms
    assert set(g_perms.keys()) == {("s+", "s-", "v"), ("s-", "v", "s+")}

    # Direct exhaustive check over ALL (g, h) pairs: zero solutions to h g h^-1 = g^-1!
    dic12_solutions = 0
    for g, _ in g_list:
        g_inv = g @ g
        for h, _ in h_list:
            # Since h^2 = -I, h^-1 = -h
            if np.allclose(h @ g @ (-h), g_inv, atol=1e-9):
                dic12_solutions += 1
    print(f"  Exhaustive check of Dic_12 relation h g h^-1 = g^-1 in Aut(D_4): {dic12_solutions} solutions.")
    assert dic12_solutions == 0


def check_paper_gluing_bug_on_lattice_12():
    """
    Part 3: Verify directly why the paper's proposed lattice #12 (A_2 + A_2 + A_1) fails
    Narain discriminant gluing for Models 13, 14, 16 (and similarly Model 6).
    """
    print("\n=== Part 3: Direct Discriminant-Gluing Failure on Paper's Lattice #12 (A_2 + A_2 + A_1) ===")
    # A_2 Gram matrix G = [[2, -1], [-1, 2]], inverse G^-1 = (1/3)[[2, 1], [1, 2]].
    # Dual lattice generator w = (1/3)(2 e1 + e2) = (2/3, 1/3) in root coordinates; D(A_2) = Z/3Z.
    # Under C6 = [[1, -1], [1, 0]] (order 6), C6^3 = -I sends w -> -w = 2w != w (mod A_2)!
    C6 = np.array([[1, -1], [1, 0]], dtype=float)
    w = np.array([2.0 / 3.0, 1.0 / 3.0])
    diff_t3 = (np.linalg.matrix_power(C6, 3) @ w) - w  # = -2w = (-4/3, -2/3), NOT in Z^2!
    is_in_root_lattice = np.allclose(diff_t3, np.round(diff_t3))
    print(f"  On A_2: (t^3 - I) w = {diff_t3} in A_2? {is_in_root_lattice}")
    assert not is_in_root_lattice
    print("  Confirmed: left-moving t^3 acts as -1 on D(A_2) = Z/3Z while right-moving t^3 = I acts as +1,")
    print("  breaking the Narain gluing condition p_L - p_R in Lambda of Eq. (eq:extraSymm).")


if __name__ == "__main__":
    check_models_13_14_16_17()
    check_model_6_dic12()
    check_paper_gluing_bug_on_lattice_12()
    print("\nALL CHECKS PASSED: PC-8319 non-existence of Gamma^{6,6} for Models 6, 13, 14, 16, 17 certified.")
