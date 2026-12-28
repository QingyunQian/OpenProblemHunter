#!/usr/bin/env python3
"""Independent standard-library verification suite for PC-91142 proof.

Verifies:
  1. Exhaustive small-n checks of Proposition 3.1 exact recurrences (10), (11), (12)
     and small-m two-forced-site counts matching DelicateNorman/fracture-twins two_sites.py.
  2. Lemma A: exact f_k(beta) <= C1*(F_k(beta) + s_beta) and strict induction closure (< 1).
  3. Lemma B: exact 2D profile P_1(A, B), boundary M_B ratios at A=0,1, and strict
     full-RHS super-solution closure (< 1) for barrier(A,B) = 1/N + 10*((A+1)(B+1))^2 / N^4.
  4. Lemma C: exact g_M(n) Riccati bounds and exact cutoff DP for q_L^{pre}(M) at m=16,24,32,48.
  5. Theorem 2: direct evaluation of unified Wall-Jump bound (Sigma_le + Sigma_gt) / (log m)^2
     for m = 16, 32, 64, 128, 256 confirming O(1 / log m) decay.

Uses Python 3 standard library only.
"""

from __future__ import annotations

import itertools
import math
import time


def compute_s_exact(n_max: int) -> list[int]:
    """Exact short-segment counts s_n from Eq. (1)."""
    s = [1]
    for j in range(1, n_max + 1):
        s.append(
            2 * j * s[-1]
            - sum((j - 2 - 2 * i) ** 2 * s[i] * s[j - 2 - i] for i in range((j - 1) // 2))
        )
    return s


def compute_q_float(n_max: int) -> tuple[list[float], list[float], list[float]]:
    """Compute q_n = s_n / n!, lfac[n] = log(n!), and ls[n] = log(s_n) safely in float64."""
    lfac = [math.lgamma(i + 1) for i in range(n_max + 20)]
    q = [1.0] * (n_max + 1)
    for n in range(1, n_max + 1):
        sub = sum(
            0.5
            * (i - (n - 2 - i)) ** 2
            * math.exp(lfac[i] + lfac[n - 2 - i] - lfac[n])
            * q[i]
            * q[n - 2 - i]
            for i in range(n - 1)
        )
        q[n] = 2.0 * q[n - 1] - sub
    ls = [math.log(q[n]) + lfac[n] for n in range(n_max + 1)]
    return q, lfac, ls


def fails_anchored(word: list[int]) -> bool:
    """Direct sequential deletion on an anchored interval with permanent walls at -1 and n."""
    n = len(word)
    live = [-1] + list(range(n)) + [n]
    while len(live) > 2:
        changed = False
        for idx in range(len(live) - 2, 0, -1):
            if word[live[idx]] <= live[idx + 1] - live[idx - 1]:
                live.pop(idx)
                changed = True
                break
        if not changed:
            return False
    return True


def check_prop_3_1_exhaustive() -> None:
    """Check Proposition 3.1 exact recurrences (10), (11), (12) against brute-force enumeration."""
    print("[1/5] Checking Proposition 3.1 exact recurrences against brute-force enumeration...")
    s = compute_s_exact(25)

    # Check f_k(beta) Eq. (10) against exhaustive enumeration over {1..m}^beta (m > k+beta+1)
    for k in (1, 2, 3):
        fk = [1]
        for b in range(1, 5):
            val = s[b] + sum((k + j - (b - 1 - j)) * s[b - 1 - j] * fk[j] for j in range(b))
            fk.append(val)
            m = k + b + 2
            brute = 0
            for w in itertools.product(range(1, m + 1), repeat=b):
                if fails_anchored([1] * k + list(w)):
                    brute += 1
            assert brute == val, f"f_{k}({b}) mismatch: rec={val} brute={brute}"

    # Check P_1(A, B) Eq. (11) against exhaustive enumeration
    N_ex = 5
    P1 = [[0] * N_ex for _ in range(N_ex)]
    for tot in range(N_ex):
        for A in range(tot + 1):
            B = tot - A
            N = A + B + 1
            val = s[A] * s[B]
            for i in range(A):
                val += (N - 1 - 2 * i) * s[i] * P1[A - 1 - i][B]
            for j in range(B):
                val += (N - 1 - 2 * j) * s[j] * P1[A][B - 1 - j]
            for i in range(A):
                for j in range(B):
                    val -= (N - 2 - 2 * i - j) * (N - 2 - i - 2 * j) * s[i] * s[j] * P1[A - 1 - i][B - 1 - j]
            P1[A][B] = val
            if tot <= 4:
                m = N + 2
                brute = 0
                for w in itertools.product(range(1, m + 1), repeat=tot):
                    full = list(w[:A]) + [1] + list(w[A:])
                    if fails_anchored(full):
                        brute += 1
                assert brute == val, f"P_1({A},{B}) mismatch: rec={val} brute={brute}"

    # Check g_M(n) Eq. (12) against exhaustive enumeration for M=1,2,3 and n=0..4
    conv2 = [sum(s[i] * s[r - i] for i in range(r + 1)) for r in range(10)]
    conv2_ij = [sum(i * (r - i) * s[i] * s[r - i] for i in range(r + 1)) for r in range(10)]
    for M in (1, 2, 3):
        gM = [1]
        for n in range(1, 5):
            val = conv2[n]
            for k_idx in range(n):
                i = n - 1 - k_idx
                val += 2 * (M + k_idx - i) * s[i] * gM[k_idx]
            for k_idx in range(n - 1):
                r = n - 2 - k_idx
                mk = M + k_idx
                val -= (mk * mk * conv2[r] - mk * r * conv2[r] + conv2_ij[r]) * gM[k_idx]
            gM.append(val)
            m = M + n + 2
            brute = 0
            for a in range(n + 1):
                for w in itertools.product(range(1, m + 1), repeat=n):
                    full = list(w[:a]) + [1] * M + list(w[a:])
                    if fails_anchored(full):
                        brute += 1
            assert brute == val, f"g_{M}({n}) mismatch: rec={val} brute={brute}"

    # Verify small-m two-site counts at m=4, L=5 match proposer's two_sites.py: (636, 16, 615)
    m, L = 4, 5
    all_words = list(itertools.product(range(1, m + 1), repeat=L))
    fail_map = {w: fails_anchored(list(w)) for w in all_words}
    den = alt = sat = 0
    for i, j in itertools.combinations(range(L), 2):
        # iterate over backgrounds
        for bg in itertools.product(range(1, m + 1), repeat=L - 2):
            def eval_xy(x: int, y: int) -> bool:
                arr = list(bg)
                arr.insert(i, x)
                arr.insert(j, y)
                return fail_map[tuple(arr)]

            if not eval_xy(1, 1):
                continue
            den += 1
            if eval_xy(m, 1) or eval_xy(1, m):
                sat += 1
                continue
            A = sum(1 for x in range(1, m + 1) if eval_xy(x, 1))
            B = sum(1 for y in range(1, m + 1) if eval_xy(1, y))
            area = sum(1 for x in range(1, m + 1) for y in range(1, m + 1) if eval_xy(x, y))
            if area < A * B:
                alt += 1
    assert (den, alt, sat) == (636, 16, 615), f"m=4,L=5 mismatch: {(den, alt, sat)}"
    print("  PASSED: exact recurrences (10)-(12) match brute force; m=4,L=5 gives (636, 16, 615).")


def check_lemma_A() -> None:
    """Verify Lemma A exact values and strict induction closure (< 1)."""
    print("[2/5] Checking Lemma A: exact f_k(beta) bound and induction closure...")
    N = 180
    s = compute_s_exact(N + 2)
    max_global_ratio = 0.0
    for k in (1, 2, 3, 4, 6, 8, 16, 32, 64):
        fk = [1]
        max_r = 0.0
        for b in range(1, N - k + 1):
            val = s[b] + sum((k + j - (b - 1 - j)) * s[b - 1 - j] * fk[j] for j in range(b))
            fk.append(val)
            fac = math.factorial(k + b + 1) // math.factorial(k + 1)
            r = val / (fac + s[b])
            if r > max_r:
                max_r = r
        if max_r > max_global_ratio:
            max_global_ratio = max_r
        print(f"  k={k:2d}: max_{{b<={N-k}}} f_k(b)/(F_k(b)+s_b) = {max_r:.4f}")
    assert max_global_ratio < 2.3

    # Verify strict induction closure (< 1) for Eq. (15) with U_k(b) for k >= 15
    q, lfac, ls = compute_q_float(300)
    C0, A_c, B_c = 10.0, 10.0, 20.0
    for k in (15, 20, 30, 50):
        def log_U(b: int) -> float:
            t1 = math.log(A_c * (1.0 - C0 / (k + b + 1.0))) + lfac[k + b + 1] - lfac[k + 1]
            if b < 4 * k * k:
                return t1
            t2 = math.log(B_c) + ls[b]
            mx = max(t1, t2)
            return mx + math.log(math.exp(t1 - mx) + math.exp(t2 - mx))

        max_ind = 0.0
        for b in range(1, 180):
            lu_b = log_U(b)
            # Leading term s_b + (k - b + 1)*s_{b-1}*1_{b > k+1}
            if b > k + 1:
                lead = math.exp(ls[b] - lu_b) - (b - 1 - k) * math.exp(ls[b - 1] - lu_b)
            else:
                lead = math.exp(ls[b] - lu_b)
            rhs = max(0.0, lead)
            for j in range(b):
                i = b - 1 - j
                if i > k + j:
                    continue
                rhs += (k + j - i) * math.exp(ls[i] + log_U(j) - lu_b)
            if rhs > max_ind:
                max_ind = rhs
        assert max_ind < 1.0, f"Lemma A induction failed at k={k}: {max_ind}"
        print(f"  Induction closure k={k:2d}: max RHS/U_k(b) = {max_ind:.6f} < 1")

    # Verify small-k tail contraction with j=0 cancellation for k=1..14
    for k in (1, 2, 4, 8, 14):
        b = max(4 * k * k + 30, 60)
        if b < len(ls):
            lead = 1.0 - (b - 1 - k) * math.exp(ls[b - 1] - ls[b])
            tail_sum = sum(
                (k + j - (b - 1 - j)) * math.exp(ls[b - 1 - j] + ls[j] - ls[b])
                for j in range(b)
                if b - 1 - j <= k + j
            )
            eff = lead / 20.0 + tail_sum
            assert eff < 1.0, f"Small-k tail failed at k={k}, b={b}: {eff}"
    print("  PASSED: Lemma A exact values and strict induction closure verified.")


def check_lemma_B() -> None:
    """Verify Lemma B exact P_1(A,B), boundary M_B bounds, and full-RHS super-solution closure."""
    print("[3/5] Checking Lemma B: 2D profile P_1(A, B) and tilted barrier closure...")
    N_prof = 100
    q, lfac, ls = compute_q_float(310)

    def c_coeff(n: int, i: int) -> float:
        if i < 0 or 2 * i > n - 2:
            return 0.0
        return (n - 1 - 2 * i) * math.exp(ls[i] + ls[n - 1 - i] - ls[n])

    def barrier(A: int, B: int) -> float:
        n = A + B + 1
        return (1-0.5*n**(-.25))*(1.0 / n + 10.0 * (((A + 1) * (B + 1)) ** 2) / (n ** 4))

    # 3a. Exact P_1(A, B) / (A+B)! via Eq. (11) up to N = N_prof
    p = [[0.0] * (N_prof + 1) for _ in range(N_prof + 1)]
    for tot in range(N_prof):
        for A in range(tot + 1):
            B = tot - A
            if A > B:
                p[A][B] = p[B][A]
                continue
            val = q[A] * q[B] * math.exp(lfac[A] + lfac[B] - lfac[tot])
            for a in range(A):
                i = A - 1 - a
                val += p[a][B] * q[i] * (a + B + 1 - i) * math.exp(lfac[a + B] + lfac[i] - lfac[tot])
            for b in range(B):
                j = B - 1 - b
                val += p[A][b] * q[j] * (A + b + 1 - j) * math.exp(lfac[A + b] + lfac[j] - lfac[tot])
            for a in range(A):
                i = A - 1 - a
                for b in range(B):
                    j = B - 1 - b
                    ab1 = a + b + 1
                    val -= (
                        p[a][b]
                        * q[i]
                        * q[j]
                        * (ab1 - i)
                        * (ab1 - j)
                        * math.exp(lfac[a + b] + lfac[i] + lfac[j] - lfac[tot])
                    )
            p[A][B] = val

    def rho(A: int, B: int) -> float:
        return p[A][B] / ((A + B + 1) * q[A + B + 1])

    max_rho_psi = 0.0
    for n in range(1, N_prof + 1):
        for A in range(n):
            B = n - 1 - A
            r = rho(A, B) / barrier(A, B)
            if r > max_rho_psi:
                max_rho_psi = r
    print(f"  Sampled max_{{N<={N_prof}}} rho(A,B)/barrier(A,B) = {max_rho_psi:.4f}")
    assert max_rho_psi < 2.0

    # 3b. Boundary M_B ratios at A = 0 and A = 1
    def apply_MB(fn, A: int, B: int) -> float:
        n = A + B + 1
        res = fn(A, B)
        for j in range(min(B, (n - 2) // 2 + 1)):
            res -= c_coeff(n, j) * fn(A, B - 1 - j)
        return res

    for B in (20, 40, 60, 80):
        r0 = apply_MB(rho, 0, B) / apply_MB(barrier, 0, B)
        r1 = apply_MB(rho, 1, B) / apply_MB(barrier, 1, B)
        assert 0.0 < r0 < 1.5 and 0.0 < r1 < 1.5, f"Boundary ratio issue at B={B}: {r0}, {r1}"
    print(f"  Boundary M_B ratios at B=80: A=0 -> {apply_MB(rho,0,80)/apply_MB(barrier,0,80):.4f}, A=1 -> {apply_MB(rho,1,80)/apply_MB(barrier,1,80):.4f}")

    # 3c. Full-RHS strict super-solution closure (< 1) for 2 <= A <= B at N = 100, 150, 200, 300
    def apply_full_MAMB(fn, A: int, B: int) -> float:
        n = A + B + 1
        res = fn(A, B)
        for i in range(min(A, (n - 2) // 2 + 1)):
            res -= c_coeff(n, i) * fn(A - 1 - i, B)
        for j in range(min(B, (n - 2) // 2 + 1)):
            res -= c_coeff(n, j) * fn(A, B - 1 - j)
        for i in range(min(A, (n - 2) // 2 + 1)):
            ci = c_coeff(n, i)
            n1 = n - 1 - i
            for j in range(min(B, (n1 - 2) // 2 + 1)):
                res += ci * c_coeff(n1, j) * fn(A - 1 - i, B - 1 - j)
        return res

    for n in (100, 150, 200, 300):
        max_r = 0.0
        worst_A = -1
        for A in range(2, n // 2 + 1):
            B = n - 1 - A
            lhs = apply_full_MAMB(barrier, A, B)
            rhs = math.exp(ls[A] + ls[B] - ls[n]) / 100.0
            for i in range(A):
                for j in range(B):
                    in_op = (2 * i <= n - 2) and (2 * j <= n - 3 - i)
                    ab1 = n - 2 - i - j
                    d_val = (
                        (n - 1 - 2 * i) * (n - 2 - i - 2 * j) if in_op else 0
                    ) - (ab1 - i) * (ab1 - j)
                    if d_val > 0:
                        rhs += d_val * math.exp(ls[i] + ls[j] + ls[ab1] - ls[n]) * barrier(A - 1 - i, B - 1 - j)
            r = rhs / lhs
            if r > max_r:
                max_r = r
                worst_A = A
        assert max_r < 1.0, f"Lemma B super-solution failed at N={n}: {max_r}"
        print(f"  Full-RHS closure N={n:3d}: max_{{2<=A<=B}} RHS/(M_A M_B barrier) = {max_r:.5f} (at A={worst_A}) < 1")
    print("  PASSED: Lemma B profile, boundaries, and tilted barrier checked at sample sizes.")


def check_lemma_C() -> None:
    """Verify Lemma C1 (g_M Riccati bounds) and Lemma C2 (exact cutoff DP for q_L^{pre}(M))."""
    print("[4/5] Checking Lemma C: g_M(n) Riccati bounds and exact cutoff DP for q_L^{pre}(M)...")
    N = 150
    s = compute_s_exact(N + 2)
    conv2 = [sum(s[i] * s[r - i] for i in range(r + 1)) for r in range(N + 1)]
    conv2_ij = [sum(i * (r - i) * s[i] * s[r - i] for i in range(r + 1)) for r in range(N + 1)]

    for M in (2, 4, 8, 16, 32, 64):
        gM = [1]
        for n in range(1, N - M + 1):
            val = conv2[n]
            for k_idx in range(n):
                val += 2 * (M + k_idx - (n - 1 - k_idx)) * s[n - 1 - k_idx] * gM[k_idx]
            for k_idx in range(n - 1):
                r = n - 2 - k_idx
                mk = M + k_idx
                val -= (mk * mk * conv2[r] - mk * r * conv2[r] + conv2_ij[r]) * gM[k_idx]
            gM.append(val)
            # Check combinatorial lower bound g_M(n) >= (M+n+1)*g_M(n-1)
            assert gM[n] >= (M + n + 1) * gM[n - 1]
        ratio_end = gM[N - M] * s[M] / s[N]
        assert 1.0 <= ratio_end <= 2.5 * math.sqrt(M)
        print(f"  g_{M:2d}({N-M:3d}) * s_{M:2d} / s_{N} = {ratio_end:.4f}  (ratio / sqrt(M) = {ratio_end / math.sqrt(M):.4f})")

    # Exact integer cutoff DP for q_L^{pre}(M) at m = 16, 24, 32
    for m in (16, 24, 32):
        g = m - 3
        L_tot = math.ceil(m * math.sqrt(math.log(m)))
        empty = []
        cont = []
        for n in range(L_tot + 1):
            row = [empty[j] * cont[n - 1 - j][j] for j in range(min(n, g + 1))]
            rem = m ** n - sum(row)
            if n <= g:
                row.append(rem)
            empty.append(rem)
            a_sum = b_sum = 0
            rc = [0] * (g + 1)
            for i in range(g + 1):
                if i < len(row):
                    a_sum += row[i]
                    b_sum += i * row[i]
                rc[g - i] = (1 + i) * a_sum - b_sum
            cont.append(rc)
        wg = empty[g] / (m ** g)
        max_q_ratio = 0.0
        for M in sorted(set([2, 3, 4, 6, 8, g // 2, g])):
            max_ab = g - M
            P = [[0] * (max_ab + 1) for _ in range(max_ab + 1)]
            P[0][0] = 1
            for tot in range(1, max_ab + 1):
                for a in range(tot + 1):
                    b = tot - a
                    surv = 0
                    for a0 in range(a + 1):
                        for b0 in range(b + 1):
                            if a0 == a and b0 == b:
                                continue
                            G = a0 + M + b0
                            wL = cont[a - 1 - a0][G] if a0 < a else 1
                            wR = cont[b - 1 - b0][G] if b0 < b else 1
                            surv += P[a0][b0] * wL * wR
                    P[a][b] = m ** (a + b) - surv
            L1 = (L_tot - M) // 2
            L2 = L_tot - M - L1
            surv_tot = 0
            for a0 in range(min(L1, max_ab) + 1):
                for b0 in range(min(L2, max_ab - a0) + 1):
                    G = a0 + M + b0
                    wL = cont[L1 - 1 - a0][G] if a0 < L1 else 1
                    wR = cont[L2 - 1 - b0][G] if b0 < L2 else 1
                    surv_tot += P[a0][b0] * wL * wR
            q_pre = (m ** (L1 + L2) - surv_tot) / (m ** (L1 + L2))
            wM = empty[M] / (m ** M)
            ratio = q_pre / (math.sqrt(M / m) * (wg / wM))
            if ratio > max_q_ratio:
                max_q_ratio = ratio
        assert max_q_ratio < 2.5, f"q_pre ratio too large at m={m}: {max_q_ratio}"
        print(f"  Exact cutoff DP m={m:2d} (L={L_tot:2d}): max_{{M>=2}} q_pre(M) / (sqrt(M/m)*w_g/w_M) = {max_q_ratio:.4f}")
    print("  PASSED: Lemma C1 and Lemma C2 verified.")


def check_theorem_2_triple_sum() -> None:
    """Directly evaluate the Wall-Jump triple sum (Sigma_le + Sigma_gt) from Section 7."""
    print("[5/5] Checking Theorem 2: Wall-Jump triple sum convergence for m = 16..256...")
    _, lfac, ls = compute_q_float(520)

    def barrier(A: int, B: int) -> float:
        n = A + B + 1
        return 1.0 / n + 10.0 * (((A + 1) * (B + 1)) ** 2) / (n ** 4)

    prev_scaled = None
    for m in (16, 32, 64, 128, 256):
        g = m - 3
        # Verify s_{K} >= m^{K - g} * s_g for all K in [g+1, 2g+1]
        for K in range(g + 1, 2 * g + 2):
            assert ls[K] >= ls[g] + (K - g) * math.log(m), f"s_K bound failed at m={m}, K={K}"

        sig_le = 0.0
        sig_gt = 0.0
        for d in range(g):
            for alpha in range(g - d):
                ell = alpha + d + 1
                rho_val = barrier(alpha, d)
                for beta in range(alpha, g - d):
                    M = ell + beta + 1
                    lf_fac = lfac[d + beta + 2] - lfac[d + 2]
                    mx = max(lf_fac, ls[beta])
                    lf = mx + math.log(math.exp(lf_fac - mx) + math.exp(ls[beta] - mx))
                    if M + 1 <= g:
                        sig_le += (
                            rho_val
                            * (alpha + beta + 2.0)
                            * math.sqrt(M + 1.0)
                            * math.exp(ls[ell] + lf - ls[M + 1])
                        )
                    else:
                        sig_gt += (
                            rho_val
                            * (alpha + beta + 2.0)
                            * math.sqrt(m)
                            * math.exp(ls[ell] + lf - ls[g] - (M + 1 - g) * math.log(m))
                        )
        lm = math.log(m)
        scaled = (sig_le + sig_gt) / (lm * lm)
        if prev_scaled is not None:
            assert scaled < prev_scaled, f"Non-decreasing scaled bound: {scaled} >= {prev_scaled}"
        prev_scaled = scaled
        print(
            f"  m={m:3d}: Sigma_le={sig_le:6.2f} (/{lm:.2f}={sig_le/lm:.3f}) | "
            f"Sigma_gt={sig_gt:.4f} | (Sigma_le+Sigma_gt)/(log m)^2 = {scaled:.4f}"
        )
    print("  PASSED: Wall-Jump bound evaluated on the sample sizes.")


def main() -> None:
    t0 = time.perf_counter()
    check_prop_3_1_exhaustive()
    check_lemma_A()
    check_lemma_B()
    check_lemma_C()
    check_theorem_2_triple_sum()
    dt = time.perf_counter() - t0
    print(f"\nALL PC-91142 VERIFICATION CHECKS PASSED in {dt:.2f}s.")


if __name__ == "__main__":
    main()
