#!/usr/bin/env python3
"""
Independent verification suite for PC-15993:
"Bias amplification with reused registers for matrix-valued labels".

Checks:
  1. Exhaustive double-conflict-freeness (DCF) on all intervals of w_{2r-1} (Lemma 7).
  2. Exact rational arithmetic check of the Theorem 8 inductive inequality.
  3. Margulis-Gabber-Galil 8-regular graphs G_m (Fact 11): symmetry, involution, spectrum <= 5*sqrt(2)/8.
  4. AGHP powering Cayley expanders Cay(F_2^M, C) (Lemma 12): exact spectrum via FWHT <= (M-1)/2^q.
  5. Exact brute-force walk expectation identity (Proposition 2) on noncommuting non-Hermitian matrices.
  6. Lifted operator lemmas (Lemmas 3, 4, 5, 6), exact telescoping decomposition, and exact M_{a,b}
     factorization (Theorem 8) on Margulis G_3 (nontrivial omega_G > 0) with noncommuting complex matrices.
  7. Direct spectral-norm verification of Theorem 8 (||W_hat|| <= 4*(2*omega_H)^(|w|-2)) under exact
     hypothesis 2*omega_G + eps <= omega_H^5 on w_3 (s=3, len 4, d=3) and w_5 (s=5, len 10, d=4).
  8. Stage-1 operator expander walk amplification (Lemma 9) on Margulis G_4 with noncommuting matrices.
  9. End-to-end parameter inequalities of Section 5 across K = log2(1/lambda) in [2^24, 2^48].
"""

import math
import time
from collections import Counter
from fractions import Fraction
import numpy as np
from scipy.sparse.linalg import LinearOperator, svds

T_START = time.time()


def fwht(arr, axis=-1):
    """Unnormalized Fast Walsh-Hadamard Transform along `axis`."""
    res = np.moveaxis(arr.copy(), axis, -1)
    orig_shape = res.shape
    n = orig_shape[-1]
    res = res.reshape(-1, n)
    h = 1
    while h < n:
        res = res.reshape(-1, n // (2 * h), 2, h)
        u = res[:, :, 0, :].copy()
        v = res[:, :, 1, :].copy()
        res[:, :, 0, :] = u + v
        res[:, :, 1, :] = u - v
        res = res.reshape(-1, n)
        h *= 2
    return np.moveaxis(res.reshape(orig_shape), -1, axis)


def dcf_word(r):
    if r == 1:
        return [1]
    prev = dcf_word(r - 1)
    return prev + [2 * r - 2, 2 * r - 1] + prev


def is_dcf(sub):
    if len(sub) < 2:
        return True
    cnt = Counter(sub)
    for i in range(len(sub) - 1):
        if cnt[sub[i]] == 1 and cnt[sub[i + 1]] == 1:
            return True
    return False


def check_1_dcf_words():
    print("=== [1] Exhaustive DCF-on-Intervals Verification (Lemma 7) ===")
    total_intervals = 0
    for r in range(1, 8):
        w = dcf_word(r)
        expected_len = 3 * (2 ** (r - 1)) - 2
        assert len(w) == expected_len, f"Length mismatch at r={r}"
        assert set(w) == set(range(1, 2 * r)), f"Alphabet mismatch at r={r}"
        n_int = 0
        for i in range(len(w)):
            for j in range(i + 2, len(w) + 1):
                assert is_dcf(w[i:j]), f"DCF failed at r={r}, slice [{i}:{j}]"
                n_int += 1
        total_intervals += n_int
    print(f"PASS: Verified w_{{2r-1}} for r=1..7 (max len 190, {total_intervals} contiguous intervals checked).")


def check_2_theorem8_rational():
    print("=== [2] Exact Rational Arithmetic Check of Theorem 8 Induction ===")
    wH = Fraction(1, 2)
    max_ratio = Fraction(0, 1)
    for L in range(3, 201):
        term1 = (wH * wH + L * wH + (L - 1)) / Fraction(4 * (2 ** (L - 2)), 1)
        term2 = Fraction(1, 4) * sum(Fraction(j, 2 ** j) for j in range(1, L - 1))
        total = term1 + term2
        assert total < 1, f"Induction ratio >= 1 at L={L}: {total}"
        if total > max_ratio:
            max_ratio = total
    # Exact check of upper bound 31/32
    assert max_ratio < Fraction(31, 32), f"Expected < 31/32, got {max_ratio}"
    print(f"PASS: Exact rational ratio < 31/32 for all L=3..200 (max ratio = {float(max_ratio):.8f} < {31/32:.8f}).")


def margulis_maps(m):
    """Return the 8 bijections and involution phi_1 on Z_m^2 (Fact 11)."""
    N = m * m
    perms = np.zeros((8, N), dtype=int)
    for x in range(m):
        for y in range(m):
            u = x * m + y
            nbrs = [
                ((x + 2 * y) % m, y),
                ((x - 2 * y) % m, y),
                ((x + 2 * y + 1) % m, y),
                ((x - 2 * y - 1) % m, y),
                (x, (y + 2 * x) % m),
                (x, (y - 2 * x) % m),
                (x, (y + 2 * x + 1) % m),
                (x, (y - 2 * x - 1) % m),
            ]
            for j, (nx, ny) in enumerate(nbrs):
                perms[j, u] = nx * m + ny
    phi1 = np.array([1, 0, 3, 2, 5, 4, 7, 6], dtype=int)
    return perms, phi1


def check_3_margulis():
    print("=== [3] Margulis-Gabber-Galil 8-Regular Expanders G_m (Fact 11) ===")
    mu0 = 5.0 * math.sqrt(2.0) / 8.0
    max_lam = 0.0
    for m in range(1, 21):
        N = m * m
        perms, phi1 = margulis_maps(m)
        # Verify each pi_j is a bijection and pi_{phi1[j]} = pi_j^{-1}
        ident = np.arange(N)
        for j in range(8):
            assert np.array_equal(perms[phi1[j]][perms[j]], ident), f"Not inverse at m={m}, j={j}"
        # Build normalized adjacency matrix
        A = np.zeros((N, N), dtype=float)
        for j in range(8):
            for u in range(N):
                A[perms[j, u], u] += 1.0 / 8.0
        assert np.allclose(A, A.T, atol=1e-14), f"Not symmetric at m={m}"
        if N > 1:
            evals = np.sort(np.linalg.eigvalsh(A))
            assert abs(evals[-1] - 1.0) < 1e-12
            lam = max(abs(evals[0]), abs(evals[-2]))
            assert lam <= mu0 + 1e-12, f"Bound violated at m={m}: {lam} > {mu0}"
            max_lam = max(max_lam, lam)
    # Check Rot_2 involution on m=4
    perms, phi1 = margulis_maps(4)
    N = 16
    for u in range(N):
        for j1 in range(8):
            for j2 in range(8):
                v1 = perms[j2, perms[j1, u]]
                k1, k2 = phi1[j2], phi1[j1]
                v2 = perms[k2, perms[k1, v1]]
                assert v2 == u and phi1[k2] == j1 and phi1[k1] == j2
    print(f"PASS: Verified G_m for m=1..20 (max lambda = {max_lam:.6f} <= 5*sqrt(2)/8 = {mu0:.6f}) and Rot_2 involution.")


def build_aghp(M, q, poly):
    """Exact AGHP powering Cayley graph eigenvalues on F_2^M over F_{2^q} = F_2[x]/(poly)."""
    def mul(a, b):
        res = 0
        for _ in range(q):
            if b & 1:
                res ^= a
            a <<= 1
            if a & (1 << q):
                a ^= poly
            b >>= 1
        return res

    nH = 1 << M
    fq = 1 << q
    counts = np.zeros(nH, dtype=float)
    for x in range(fq):
        pows = [1]
        for _ in range(M - 1):
            pows.append(mul(pows[-1], x))
        for y in range(fq):
            vec = 0
            for j in range(M):
                if (pows[j] & y).bit_count() & 1:
                    vec |= (1 << j)
            counts[vec] += 1.0
    counts /= float(fq * fq)
    eigs = fwht(counts)
    return counts, eigs


def check_4_aghp():
    print("=== [4] AGHP Powering Cayley Expanders (Lemma 12) ===")
    cases = [
        (5, 4, 0b10011),    # x^4 + x + 1
        (6, 4, 0b10011),
        (9, 5, 0b100101),   # x^5 + x^2 + 1
        (10, 5, 0b100101),
    ]
    for M, q, poly in cases:
        _, eigs = build_aghp(M, q, poly)
        assert abs(eigs[0] - 1.0) < 1e-12
        lam = float(np.max(np.abs(eigs[1:])))
        min_eig = float(np.min(eigs[1:]))
        bound = (M - 1) / float(1 << q)
        assert min_eig >= -1e-12, f"Unexpected negative eigenvalue {min_eig}"
        assert lam <= bound + 1e-12, f"AGHP bound failed: {lam} > {bound}"
        print(f"  M={M:2d}, q={q}, c={1<<(2*q):4d}: lambda(H) = {lam:.6f} <= (M-1)/2^q = {bound:.6f}, min_eig = {min_eig:.6f}")
    print("PASS: All AGHP Cayley expanders match Lemma 12 spectral bound.")


def make_noncommuting_matrices(rng, nG, d, target_eps):
    """Generate noncommuting, non-Hermitian, non-unitary complex d x d matrices with ||A_g|| <= 1 and bias = target_eps."""
    mats = np.array([rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)) for _ in range(nG)])
    mats = mats - np.mean(mats, axis=0, keepdims=True)
    max_n = max(np.linalg.norm(m, 2) for m in mats)
    scale = min(0.85, 0.99 - target_eps)
    mats = mats * (scale / max_n)
    B = np.zeros((d, d), dtype=complex)
    B[0, -1] = 1.0 + 0.0j  # non-Hermitian nilpotent bias
    mats = mats + target_eps * B
    max_after = max(np.linalg.norm(m, 2) for m in mats)
    if max_after > 1.0:
        mats /= max_after
    eps = float(np.linalg.norm(np.mean(mats, axis=0), 2))
    assert max(np.linalg.norm(m, 2) for m in mats) <= 1.0 + 1e-12
    assert np.linalg.norm(mats[0] @ mats[1] - mats[1] @ mats[0]) > 1e-3, "Matrices unexpectedly commute"
    assert np.linalg.norm(mats[0] - mats[0].conj().T) > 1e-3, "Matrix unexpectedly Hermitian"
    assert np.linalg.norm(mats[0] @ mats[0].conj().T - np.eye(d)) > 1e-2, "Matrix unexpectedly unitary"
    return mats, eps


def check_5_direct_walk_identity(rng):
    print("=== [5] Exact Brute-Force Walk Expectation Identity (Proposition 2) ===")
    s, r_D, D, M, nH, nG, d = 3, 1, 2, 3, 8, 4, 3
    gens_G = [1, 3]
    phi = [1, 0]
    word = [1, 2, 3, 1]
    C = [0b001, 0b010, 0b100, 0b111]
    mats, eps = make_noncommuting_matrices(rng, nG, d, 0.08)

    # Brute-force over all nG * nH * |C|^4 = 8192 walks
    avg_direct = np.zeros((d, d), dtype=complex)
    cnt = 0
    for g0 in range(nG):
        for x0 in range(nH):
            for c1 in C:
                x1t = x0 ^ c1
                b1 = (x1t >> (word[0] - 1)) & 1
                g1 = (g0 + gens_G[b1]) % nG
                x1 = x1t ^ ((b1 ^ phi[b1]) << (word[0] - 1))
                M1 = mats[g1]
                for c2 in C:
                    x2t = x1 ^ c2
                    b2 = (x2t >> (word[1] - 1)) & 1
                    g2 = (g1 + gens_G[b2]) % nG
                    x2 = x2t ^ ((b2 ^ phi[b2]) << (word[1] - 1))
                    M2 = mats[g2] @ M1
                    for c3 in C:
                        x3t = x2 ^ c3
                        b3 = (x3t >> (word[2] - 1)) & 1
                        g3 = (g2 + gens_G[b3]) % nG
                        x3 = x3t ^ ((b3 ^ phi[b3]) << (word[2] - 1))
                        M3 = mats[g3] @ M2
                        for c4 in C:
                            x4t = x3 ^ c4
                            b4 = (x4t >> (word[3] - 1)) & 1
                            g4 = (g3 + gens_G[b4]) % nG
                            avg_direct += mats[g4] @ M3
                            cnt += 1
    avg_direct /= cnt

    # Operator computation
    counts_H = np.zeros(nH)
    for c in C:
        counts_H[c] += 1.0 / len(C)
    eigs_H = fwht(counts_H)
    x_idx = np.arange(nH)
    g_idx = np.arange(nG)
    gens_arr = np.array(gens_G)
    phi_arr = np.array(phi)

    def apply_H(Z):
        return fwht(fwht(Z, axis=1) * eigs_H[None, :, None], axis=1) / nH

    def apply_Pi(Z):
        return np.einsum("gij,jhg->ihg", mats, Z)

    def apply_G(i, Z):
        xi = (x_idx >> i) & 1
        nx = (x_idx & ~(1 << i)) | (phi_arr[xi] << i)
        ng = (g_idx[None, :] + gens_arr[xi][:, None]) % nG
        return Z[:, nx[:, None], ng]

    one_HG = np.ones((nH, nG), dtype=complex) / math.sqrt(nH * nG)
    M_op = np.zeros((d, d), dtype=complex)
    for b in range(d):
        Z = np.zeros((d, nH, nG), dtype=complex)
        Z[b] = one_HG
        for sig in word:
            Z = apply_Pi(apply_G(sig - 1, apply_H(Z)))
        for a in range(d):
            M_op[a, b] = np.vdot(one_HG, Z[a])

    err = float(np.linalg.norm(avg_direct - M_op, 2))
    assert err < 1e-13, f"Walk identity error too large: {err}"
    print(f"PASS: Brute-force average over all {cnt} walks matches <1_HG, W_hat 1_HG> (error = {err:.3e}).")


def check_6_margulis_telescoping_and_lemmas(rng):
    print("=== [6] Lifted Lemmas 3-6 & Exact Telescoping/Factorization on Margulis G_3 (omega_G > 0) ===")
    # Outer graph G = G_3 (m=3, nG=9, D=8, r_D=3, omega_G = 0.57569 > 0)
    # Inner graph H = Cay(F_2^9, C_AGHP) with s=3, M=9, q=5 (poly x^5 + x^2 + 1)
    # Matrix dimension d=2 -> dim = 2 * 512 * 9 = 9216 (fast matrix-free!)
    m_g = 3
    nG = m_g * m_g
    s, r_D, D = 3, 3, 8
    M = s * r_D
    nH = 1 << M
    d = 2
    perms_G, phi_G = margulis_maps(m_g)
    A_G = np.zeros((nG, nG))
    for j in range(D):
        for u in range(nG):
            A_G[perms_G[j, u], u] += 1.0 / D
    evals_G = np.sort(np.linalg.eigvalsh(A_G))
    omega_G = float(max(abs(evals_G[0]), abs(evals_G[-2])))

    _, eigs_H = build_aghp(M, 5, 0b100101)
    omega_H = float(np.max(np.abs(eigs_H[1:])))
    mats, eps = make_noncommuting_matrices(rng, nG, d, 0.05)

    mask = (1 << r_D) - 1
    x_idx = np.arange(nH)
    G_perm_x = []
    G_perm_g = []
    for i in range(s):
        xi = (x_idx >> (r_D * i)) & mask
        nx = (x_idx & ~(mask << (r_D * i))) | (phi_G[xi] << (r_D * i))
        # G_dot_i maps (x, g) -> (nx[x], perms_G[xi[x], g]); since it is an involution, pullback = pushforward!
        ng = perms_G[xi, :]  # shape (nH, nG)
        G_perm_x.append(nx)
        G_perm_g.append(ng)

    def apply_H(Z):
        return fwht(fwht(Z, axis=1) * eigs_H[None, :, None], axis=1) / nH

    def apply_Pi(Z):
        return np.einsum("gij,jhg->ihg", mats, Z)

    def apply_Pi_adj(Z):
        return np.einsum("gji,jhg->ihg", mats.conj(), Z)

    def apply_G(i, Z):
        return Z[:, G_perm_x[i][:, None], G_perm_g[i]]

    def apply_P0(Z):
        mean = np.mean(Z, axis=1, keepdims=True)
        return np.broadcast_to(mean, Z.shape).copy()

    def apply_Q0(Z):
        return Z - apply_P0(Z)

    def apply_P_parG(Z):
        mean = np.mean(Z, axis=2, keepdims=True)
        return np.broadcast_to(mean, Z.shape).copy()

    def apply_P_perpG(Z):
        return Z - apply_P_parG(Z)

    def apply_P_minus(coords, Z):
        # Reshape axis 1 into (D, D, D) with register 2 slowest, register 0 fastest
        Zr = Z.reshape(d, D, D, D, nG)
        axes = tuple(3 - c for c in coords)
        mean = np.mean(Zr, axis=axes, keepdims=True)
        return np.broadcast_to(mean, Zr.shape).reshape(d, nH, nG).copy()

    def apply_P_S(S_set, Z):
        # Project each register i onto V_i^perp if i in S_set else V_i^parallel
        Zr = Z.reshape(d, D, D, D, nG).copy()
        for i in range(3):
            ax = 3 - i
            mean = np.mean(Zr, axis=ax, keepdims=True)
            if i in S_set:
                Zr = Zr - mean
            else:
                Zr = np.broadcast_to(mean, Zr.shape).copy()
        return Zr.reshape(d, nH, nG)

    # Random unit test vector
    Z_rand = rng.normal(size=(d, nH, nG)) + 1j * rng.normal(size=(d, nH, nG))
    Z_rand /= np.linalg.norm(Z_rand)

    # Lemma 3: H commutes with Pi_f, preserves V_S, trivial on V_empty, contracts by <= omega_H on S != empty
    assert np.linalg.norm(apply_H(apply_Pi(Z_rand)) - apply_Pi(apply_H(Z_rand))) < 1e-13
    Z0 = apply_P0(Z_rand)
    assert np.linalg.norm(apply_H(Z0) - Z0) < 1e-13
    ZQ = apply_Q0(Z_rand)
    assert np.linalg.norm(apply_H(ZQ)) <= omega_H * np.linalg.norm(ZQ) + 1e-13

    # Lemma 4: P^par Pi_f P^par = avg(f) x I x P_{W^par}
    Z_par = apply_P_parG(Z_rand)
    lhs_L4 = apply_P_parG(apply_Pi(Z_par))
    avg_f = np.mean(mats, axis=0)
    rhs_L4 = np.einsum("ij,jhg->ihg", avg_f, Z_par)
    assert np.linalg.norm(lhs_L4 - rhs_L4) < 1e-13
    assert np.linalg.norm(lhs_L4) <= eps * np.linalg.norm(Z_par) + 1e-13

    # Lemma 5: G_dot_i preserves V_S^par, preserves V_{S +- i}^perp, and P_S^perp G_dot_i P_S^perp contracts by omega_G for i not in S
    for i in range(3):
        Z_Spar = apply_P_parG(apply_P_S({(i + 1) % 3}, Z_rand))
        G_Z = apply_G(i, Z_Spar)
        assert np.linalg.norm(G_Z - apply_P_parG(apply_P_S({(i + 1) % 3}, G_Z))) < 1e-13
        S_sub = {(i + 1) % 3}  # i not in S_sub
        Z_Sperp = apply_P_perpG(apply_P_S(S_sub, Z_rand))
        proj_G = apply_P_perpG(apply_P_S(S_sub, apply_G(i, Z_Sperp)))
        assert np.linalg.norm(proj_G) <= omega_G * np.linalg.norm(Z_Sperp) + 1e-13

    # Lemma 6 via Lanczos svds on sig=0, sig'=1
    dim = d * nH * nG
    def l6_mv(v):
        Z = v.reshape(d, nH, nG)
        return apply_P_minus({0, 1}, apply_G(0, apply_H(apply_Pi(apply_G(1, apply_P_minus({0, 1}, Z)))))).ravel()
    def l6_rmv(v):
        Z = v.reshape(d, nH, nG)
        return apply_P_minus({0, 1}, apply_G(1, apply_Pi_adj(apply_H(apply_G(0, apply_P_minus({0, 1}, Z)))))).ravel()
    l6_op = LinearOperator((dim, dim), matvec=l6_mv, rmatvec=l6_rmv, dtype=complex)
    l6_norm = float(svds(l6_op, k=1, return_singular_vectors=False, tol=1e-9)[0])
    l6_tight_bound = math.sqrt(omega_G**2 + (omega_G + eps)**2)
    assert l6_norm <= l6_tight_bound + 1e-9, f"Lemma 6 failed: {l6_norm} > {l6_tight_bound}"

    # Verify EXACT telescoping identity and EXACT M_{a,b} factorization on w_3 = [1, 2, 3, 1] (0-indexed [0, 1, 2, 0])!
    word = [0, 1, 2, 0]  # sigma_1=0, sigma_2=1, sigma_3=2, sigma_4=0
    def apply_sigma(sig, Z):
        return apply_Pi(apply_G(sig, apply_H(Z)))
    def apply_A(sig, Z):
        return apply_Pi(apply_G(sig, apply_H(apply_P0(Z))))
    def apply_B(sig, Z):
        return apply_Pi(apply_G(sig, apply_H(apply_Q0(Z))))
    def apply_subword(sub, Z):
        cur = Z
        for sig in sub:
            cur = apply_sigma(sig, cur)
        return cur
    def apply_B_seq(sub, Z):
        cur = Z
        for sig in sub:
            cur = apply_B(sig, cur)
        return cur

    lhs_tel = apply_subword(word, Z_rand)
    # Telescoping sum:
    rhs_tel = apply_B_seq(word, Z_rand)
    L = len(word)
    for a in range(L):
        t = apply_B_seq(word[a + 1:], apply_A(word[a], apply_B_seq(word[:a], Z_rand)))
        rhs_tel = rhs_tel + t
    for a in range(L):
        for b in range(a + 1, L):
            mid = apply_subword(word[a + 1:b], apply_A(word[a], apply_B_seq(word[:a], Z_rand)))
            t = apply_B_seq(word[b + 1:], apply_A(word[b], mid))
            rhs_tel = rhs_tel + t
    tel_err = float(np.linalg.norm(lhs_tel - rhs_tel))
    assert tel_err < 1e-13, f"Telescoping identity mismatch: {tel_err}"

    # Verify exact M_{a,b} factorization for (a=0, b=3): u = [0, 1, 2], unique pair (sig'=1, sig=2), u1=[0], u2=[]
    M_direct = apply_P0(apply_subword([0, 1, 2], apply_P0(Z_rand)))
    P_12 = lambda Z: apply_P_minus({1, 2}, Z)
    M_factored = apply_P0(apply_Pi(P_12(apply_G(2, apply_H(apply_Pi(apply_G(1, P_12(apply_H(apply_subword([0], apply_P0(Z_rand)))))))))))
    fac_err = float(np.linalg.norm(M_direct - M_factored))
    assert fac_err < 1e-13, f"M_{{a,b}} factorization mismatch: {fac_err}"

    print(f"  Margulis G_3: omega_G={omega_G:.5f}, AGHP H: omega_H={omega_H:.5f}, eps={eps:.5f}")
    print(f"  Lemma 6 norm = {l6_norm:.6f} <= sqrt(w_G^2 + (w_G+eps)^2) = {l6_tight_bound:.6f} <= 2*w_G+eps = {2*omega_G+eps:.6f}")
    print(f"  Exact telescoping error = {tel_err:.3e}, exact M_{{0,3}} factorization error = {fac_err:.3e}")
    print("PASS: All lifted lemmas and exact Theorem 8 algebraic identities verified on Margulis G_3.")


def check_7_theorem8_matrix_instances(rng):
    print("=== [7] Direct Spectral-Norm Verification of Theorem 8 under 2*omega_G + eps <= omega_H^5 ===")
    # Instance A: s=3, w_3 = [1, 2, 3, 1] (len 4), D=4 (r_D=2), M=6, q_H=4, G = K_4 with self-loops (omega_G = 0), d=3
    # Instance B: s=5, w_5 = [1, 2, 3, 1, 4, 5, 1, 2, 3, 1] (len 10), D=4 (r_D=2), M=10, q_H=5, G = K_4 with self-loops (omega_G = 0), d=4
    configs = [
        ("w_3 (s=3, len=4, d=3)", 3, dcf_word(2), 4, [0, 1, 2, 3], [0, 3, 2, 1], 2, 4, 0b10011, 3, 2e-4),
        ("w_5 (s=5, len=10, d=4)", 5, dcf_word(3), 4, [0, 1, 2, 3], [0, 3, 2, 1], 2, 5, 0b100101, 4, 5e-4),
    ]
    for label, s, word, nG, gens_G, phi, r_D, q_H, poly_H, d, target_eps in configs:
        D = 1 << r_D
        M = s * r_D
        nH = 1 << M
        _, eigs_H = build_aghp(M, q_H, poly_H)
        omega_H = float(np.max(np.abs(eigs_H[1:])))
        omega_G = 0.0  # K_4 with self-loops
        mats, eps = make_noncommuting_matrices(rng, nG, d, target_eps)
        assert omega_H <= 0.5 and 2 * omega_G + eps <= omega_H ** 5, (
            f"Hypothesis failed: omega_H={omega_H}, eps={eps}, omega_H^5={omega_H**5}"
        )

        mask = (1 << r_D) - 1
        x_idx = np.arange(nH)
        g_idx = np.arange(nG)
        gens_arr = np.array(gens_G)
        phi_arr = np.array(phi)
        G_perm_x = []
        G_perm_g = []
        for i in range(s):
            xi = (x_idx >> (r_D * i)) & mask
            nx = (x_idx & ~(mask << (r_D * i))) | (phi_arr[xi] << (r_D * i))
            ng = (g_idx[None, :] + gens_arr[xi][:, None]) % nG
            G_perm_x.append(nx)
            G_perm_g.append(ng)

        def apply_H(Z):
            return fwht(fwht(Z, axis=1) * eigs_H[None, :, None], axis=1) / nH

        def apply_Pi(Z):
            return np.einsum("gij,jhg->ihg", mats, Z)

        def apply_Pi_adj(Z):
            return np.einsum("gji,jhg->ihg", mats.conj(), Z)

        def apply_G(i, Z):
            return Z[:, G_perm_x[i][:, None], G_perm_g[i]]

        def apply_W(Z):
            cur = Z
            for sig in word:
                cur = apply_Pi(apply_G(sig - 1, apply_H(cur)))
            return cur

        def apply_W_adj(Z):
            cur = Z
            for sig in reversed(word):
                cur = apply_H(apply_G(sig - 1, apply_Pi_adj(cur)))
            return cur

        dim = d * nH * nG
        op = LinearOperator(
            (dim, dim),
            matvec=lambda v: apply_W(v.reshape(d, nH, nG)).ravel(),
            rmatvec=lambda v: apply_W_adj(v.reshape(d, nH, nG)).ravel(),
            dtype=complex,
        )
        w_norm = float(svds(op, k=1, return_singular_vectors=False, tol=1e-9)[0])

        one_HG = np.ones((nH, nG), dtype=complex) / math.sqrt(nH * nG)
        M_eff = np.zeros((d, d), dtype=complex)
        for b in range(d):
            Z0 = np.zeros((d, nH, nG), dtype=complex)
            Z0[b] = one_HG
            Z1 = apply_W(Z0)
            for a in range(d):
                M_eff[a, b] = np.vdot(one_HG, Z1[a])
        walk_bias = float(np.linalg.norm(M_eff, 2))
        bound = 4.0 * ((2.0 * omega_H) ** (len(word) - 2))
        assert walk_bias <= w_norm + 1e-10
        assert w_norm <= bound + 1e-10, f"Theorem 8 violated on {label}: {w_norm} > {bound}"
        print(f"  {label}: dim={dim}, omega_H={omega_H:.5f}, eps={eps:.2e} <= omega_H^5={omega_H**5:.2e}")
        print(f"    walk_bias = {walk_bias:.3e} <= ||W_hat|| = {w_norm:.3e} <= 4*(2*omega_H)^(|w|-2) = {bound:.3e}")
    print("PASS: Theorem 8 verified directly on noncommuting non-Hermitian matrix instances (lengths 4 and 10).")


def check_8_stage1_expander_walk(rng):
    print("=== [8] Stage-1 Operator Expander Walk Amplification (Lemma 9) on Margulis G_4^3 ===")
    m = 4
    N = m * m
    perms, _ = margulis_maps(m)
    A1 = np.zeros((N, N))
    for j in range(8):
        for u in range(N):
            A1[perms[j, u], u] += 1.0 / 8.0
    A_X = np.linalg.matrix_power(A1, 3)  # power 3 -> lambda(X) <= 0.60355^3 = 0.2199
    evals = np.sort(np.linalg.eigvalsh(A_X))
    lam_X = float(max(abs(evals[0]), abs(evals[-2])))
    d = 3
    mats, eps0 = make_noncommuting_matrices(rng, N, d, 0.25)
    assert 2 * lam_X + eps0 < 1.0

    # Build Pi_f (A_X Pi_f)^{t-1} directly on C^d x C^N (dim = 48)
    A_tilde = np.kron(np.eye(d, dtype=complex), A_X)
    Pi_f = np.zeros((d * N, d * N), dtype=complex)
    for x in range(N):
        Ex = np.zeros((N, N), dtype=complex)
        Ex[x, x] = 1.0
        Pi_f += np.kron(mats[x], Ex)
    one_X = np.ones(N, dtype=complex) / math.sqrt(N)
    cur = Pi_f.copy()
    for t in range(1, 10):
        M_t = np.zeros((d, d), dtype=complex)
        for b in range(d):
            eb = np.zeros(d, dtype=complex); eb[b] = 1.0
            vec = cur @ np.kron(eb, one_X)
            for a in range(d):
                ea = np.zeros(d, dtype=complex); ea[a] = 1.0
                M_t[a, b] = np.vdot(np.kron(ea, one_X), vec)
        bias_t = float(np.linalg.norm(M_t, 2))
        bound_t = (2 * lam_X + eps0) ** ((t - 1) // 2)
        assert bias_t <= bound_t + 1e-12, f"Lemma 9 violated at t={t}: {bias_t} > {bound_t}"
        cur = Pi_f @ A_tilde @ cur
    print(f"  G_4^3: lambda(X)={lam_X:.5f}, eps0={eps0:.5f}, base=2*lam+eps0={2*lam_X+eps0:.5f}")
    print(f"  Final t=9: bias={bias_t:.6e} <= bound={bound_t:.6e}")
    print("PASS: Lemma 9 verified for t=1..9 on noncommuting non-Hermitian complex matrices.")


def check_9_parameters():
    print("=== [9] End-to-End Parameter Inequalities (Section 5, K in [2^24, 2^48]) ===")
    mu0 = 5.0 * math.sqrt(2.0) / 8.0
    ln_inv_mu0 = math.log(1.0 / mu0)
    assert mu0 ** 17 < 0.125
    assert 15.0 * math.log(2.0) / ln_inv_mu0 < 84.24
    assert 3.0 * math.log(4.0) / ln_inv_mu0 + 3.0 < 36.7

    max_alpha = 0.0
    max_C_alpha = 0.0
    max_t_ratio = 0.0
    for exp in range(24, 49):
        K = float(2 ** exp)
        # Smallest r >= 3 with 3*2^(r-1) - 2 >= sqrt(K)
        r = 3
        while 3 * (2 ** (r - 1)) - 2 < math.sqrt(K):
            r += 1
        ell = 3 * (2 ** (r - 1)) - 2
        s = 2 * r - 1
        assert math.sqrt(K) <= ell < 2.0 * math.sqrt(K) + 2.0
        assert ell >= 4096 and ell - 2 >= 0.999 * ell
        assert s < math.log2(K) + 1.0

        L_H = 1.0 + (K + 2.0) / (ell - 2.0)
        assert L_H > 2049.0 and L_H <= 1.002 * math.sqrt(K)

        t_b = 2 * math.ceil(2.0 + 5.0 * L_H) + 1
        assert 10.0 * L_H + 5.0 <= t_b <= 10.0 * L_H + 7.0
        # Automatic padding inequality N_1 > 144 * 2^(10*L_H)
        assert math.log2(576.0) + 51.0 * (t_b - 1) > math.log2(144.0) + 10.0 * L_H

        k_G = math.ceil((5.0 * L_H * math.log(2.0) + math.log(4.0)) / ln_inv_mu0)
        log2_D = 3 * k_G
        assert log2_D <= 85.0 * L_H

        M = s * log2_D
        assert M <= 86.0 * math.sqrt(K) * (math.log2(K) + 1.0)
        assert M < K and math.log2(M) < math.log2(K)

        q_H = math.ceil(L_H + math.log2(M))
        # Exact upper bound on log2(|W| / N_a):
        log2_W_over_Na = (math.log2(1250.0) + 51.0 * (t_b - 1)) + M + ell * 2.0 * q_H
        overhead = log2_W_over_Na - 2.0 * K
        alpha = overhead / K
        bound_alpha = 122.0 * math.log2(K) / math.sqrt(K)
        assert alpha < bound_alpha < 1.0, f"Alpha bound failed at 2^{exp}: {alpha} vs {bound_alpha}"
        max_alpha = max(max_alpha, alpha)
        max_C_alpha = max(max_C_alpha, alpha / (math.log2(K) / math.sqrt(K)))

        t_ratio = (t_b * ell) / K
        assert t_ratio <= 11.0, f"Walk length bound failed at 2^{exp}: {t_ratio}"
        max_t_ratio = max(max_t_ratio, t_ratio)

    print(f"  Max alpha on [2^24, 2^48] = {max_alpha:.6f} (< 1.0)")
    print(f"  Max alpha / (log2(K)/sqrt(K)) = {max_C_alpha:.2f} (<= 122.0 proved)")
    print(f"  Max (t_b * ell) / K = {max_t_ratio:.4f} (<= 11.0 proved)")
    print("PASS: All Section 5 parameter inequalities verified across K in [2^24, 2^48].")


def main():
    rng = np.random.default_rng(20261226)
    check_1_dcf_words()
    check_2_theorem8_rational()
    check_3_margulis()
    check_4_aghp()
    check_5_direct_walk_identity(rng)
    check_6_margulis_telescoping_and_lemmas(rng)
    check_7_theorem8_matrix_instances(rng)
    check_8_stage1_expander_walk(rng)
    check_9_parameters()
    elapsed = time.time() - T_START
    print(f"\nALL 9 VERIFICATION SUITES PASSED in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()
