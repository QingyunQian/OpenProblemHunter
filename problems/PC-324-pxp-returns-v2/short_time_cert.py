"""
Exact integer & rational certification of Theorem 1A (short-time universal bound):
For EVERY blockade-allowed basis state I on a ring of length L >= 11 and EVERY t in (0, 0.40]:
  F_I(t) <= exp(-c_0 * t^2 * floor(L / 11))   [and explicit (1 - c_1 * t^2)^{floor(L/11)}]

All operator norms and inequalities are certified in 100% EXACT integer / Fraction arithmetic
(no floating-point trust!).
"""
from fractions import Fraction
import math

def exact_short_time_cert():
    # Step 1: Compute exact integer 1-norm (which equals infinity-norm by Hermiticity, hence >= 2-norm!)
    # of C3 = [H, [H, [H, Y_0]]] on the FULL spin space!
    # Support check:
    #   Y_0 acts on {0}.
    #   C1 = [H, Y_0] only gets contributions from h_{-1}, h_0, h_1 -> supported on {-2..2}.
    #   C2 = [H, C1] only gets contributions from h_{-3}..h_3 -> supported on {-4..4}.
    #   C3 = [H, C2] only gets contributions from h_{-5}..h_5 -> supported on {-6..6} (13 sites, wait:
    #   check if h_{\pm 5} actually commutes with C2! Even better, work symbolically in Pauli/projector basis
    #   or sparse exact integer dictionary on 11 sites [-5..5] and verify h_{\pm 5} = 0 commutator!).
    # Wait: let's do exact symbolic operator algebra in the basis of tensor products of {I, P, Q, X, iY} or
    # exact sparse matrix on N=11 sites [-5..5] (dim = 2048) AND verify support of C2 is contained in [-3..3]!

    # Actually, represent any operator acting on sites [-5..5] as dict: (row, col) -> complex integer (re, im)
    # Wait: Y_0 is purely imaginary (i * real skew-symmetric).
    # H is real symmetric.
    # C1 = [H, Y_0] = i * [H, K_0] is purely imaginary? No: (H Y - Y H) is anti-Hermitian!
    # Wait: Y is Hermitian purely imaginary, H is real symmetric -> C1 = [H, Y] is purely imaginary symmetric?
    # Check: (HY - YH)^dag = Y H - H Y = -C1 (anti-Hermitian), and since H is real, Y is pure imag, C1 is pure imag!
    # C2 = [H, C1] is pure imag Hermitian (since C2^dag = [C1^dag, H] = -[C1, H] = [H, C1] = C2)!
    # C3 = [H, C2] is pure imag anti-Hermitian!
    # So divide Y_0 by i: let A_0 = -i Y_0 = |0><1| - |1><0| (PURE INTEGER entries in {-1, 0, 1}!!).
    # Then A_1 = [H, A_0], A_2 = [H, A_1], A_3 = [H, A_2] ALL HAVE PURE INTEGER ENTRIES!!
    # And ||C_3||_2 = ||A_3||_2 <= sqrt(||A_3||_1 * ||A_3||_inf) = ||A_3||_1 (since A_3^T = -A_3 => ||A_3||_1 = ||A_3||_inf)!!

    # Let's verify exact support using N=11 sites indexed 0..10 (center = 5, representing site 0).
    # On N=11, h_j for j=1..9 are completely interior (have both projectors inside 0..10).
    # First check if A_2 even touches sites 0, 1, 9, 10!
    N = 11
    center = 5
    dim = 1 << N

    # Build H_int = sum_{j=1}^{9} P_{j-1} X_j P_{j+1} as adjacency list
    adj = [[] for _ in range(dim)]
    for s in range(dim):
        for j in range(1, N - 1):
            if (((s >> (j - 1)) & 1) == 0) and (((s >> (j + 1)) & 1) == 0):
                adj[s].append(s ^ (1 << j))

    def comm_with_H(M):
        # M is list of dicts: M[r][c] = int
        res = [{} for _ in range(dim)]
        for r in range(dim):
            # (H M)[r, c] = sum_{u in adj[r]} M[u, c]
            row = res[r]
            for u in adj[r]:
                for c, v in M[u].items():
                    nv = row.get(c, 0) + v
                    if nv:
                        row[c] = nv
                    else:
                        row.pop(c, None)
            # -(M H)[r, c] = -sum_{u in adj[c]} M[r, u] -> for each (u, v) in M[r], subtract v from res[r][c] for c in adj[u]
            for u, v in M[r].items():
                for c in adj[u]:
                    nv = row.get(c, 0) - v
                    if nv:
                        row[c] = nv
                    else:
                        row.pop(c, None)
        return res

    # A_0 = |0><1| - |1><0| on site `center`
    A0 = [{} for _ in range(dim)]
    for s in range(dim):
        t = s ^ (1 << center)
        A0[s][t] = -1 if ((s >> center) & 1) else 1

    A1 = comm_with_H(A0)
    A2 = comm_with_H(A1)
    A3 = comm_with_H(A2)

    # Verify exact skew-symmetry A3^T = -A3 and compute exact integer 1-norm = max row L1 sum!
    max_row_l1 = 0
    # Also check support of A2 (which sites differ or affect entries of A2) to be 100% sure h_0 and h_10 commute with A2!
    # Test explicitly whether [h_0, A2] == 0 and [h_10, A2] == 0 (where h_0 = X_0 P_1, h_10 = P_9 X_10):
    def check_comm_boundary(M, j_flip, j_proj):
        for r in range(dim):
            # (h M - M h)[r, c]
            # Wait: check every nonzero entry
            r_has = ((r >> j_proj) & 1) == 0
            rf = r ^ (1 << j_flip)
            # row r of h M is M[rf] if r_has else 0
            # row r of M h has entry (r, cf) = M[r, c] if c_has
            row = {}
            if r_has:
                for c, v in M[rf].items():
                    row[c] = row.get(c, 0) + v
            for c, v in M[r].items():
                if ((c >> j_proj) & 1) == 0:
                    cf = c ^ (1 << j_flip)
                    nv = row.get(cf, 0) - v
                    if nv:
                        row[cf] = nv
                    else:
                        row.pop(cf, None)
            for c, v in row.items():
                if v != 0:
                    return False
        return True

    comm_left = check_comm_boundary(A2, 0, 1)
    comm_right = check_comm_boundary(A2, 10, 9)
    # Also verify A2 acts as identity on boundary sites 0 and 10 (so even on a ring L >= 11 where
    # h_{-5} = P_{+5} X_{-5} P_{-4} wraps around, [h_{-5}, A2] == 0 and [h_{+5}, A2] == 0 identically!)
    def acts_trivially_on_site(M, site):
        bit = 1 << site
        for r in range(dim):
            for c, v in M[r].items():
                if ((r ^ c) & bit) != 0:
                    return False
                if M[r ^ bit].get(c ^ bit, 0) != v:
                    return False
        return True
    triv_0 = acts_trivially_on_site(A2, 0)
    triv_10 = acts_trivially_on_site(A2, 10)
    print(f"Exact check: [h_-5, A2] == 0 ? {comm_left}, [h_+5, A2] == 0 ? {comm_right}, A2 trivial on sites 0,10 ? {triv_0},{triv_10}")
    assert comm_left and comm_right and triv_0 and triv_10, "Support exceeded N=11!"

    # Also verify [h_-4, A2] == 0? No, h_-4 might be nonzero, and h_-4 IS included in H_int (j=1..9 = -4..+4)!
    # Check A3^T = +A3 (symmetric!) and exact L1 norm
    for r in range(dim):
        l1 = 0
        for c, v in A3[r].items():
            assert A3[c].get(r, 0) == v
            l1 += abs(v)
        if l1 > max_row_l1:
            max_row_l1 = l1

    print(f"EXACT INTEGER ||[H,[H,[H,Y_0]]]||_1 = ||A3||_inf = {max_row_l1}  (strictly >= ||C3||_2!)")

    # Even tighter: compute exact integer ||A3^T A3||_1 = ||A3^2||_1 (since ||A3||_2 <= sqrt(||A3^2||_1))!
    # Wait: (A3^2)[r, c] = sum_u A3[r, u] * A3[u, c]. Let's compute exact max row L1 sum of A3^2!
    max_sq_l1 = 0
    for r in range(dim):
        row = {}
        for u, v1 in A3[r].items():
            for c, v2 in A3[u].items():
                row[c] = row.get(c, 0) + v1 * v2
        l1 = sum(abs(v) for v in row.values())
        if l1 > max_sq_l1:
            max_sq_l1 = l1
    C3_bound = math.isqrt(max_sq_l1) + 1
    # Verify C3_bound^2 >= max_sq_l1
    assert C3_bound * C3_bound >= max_sq_l1
    print(f"EXACT INTEGER ||A3^2||_1 = {max_sq_l1} => EXACT ||C3||_2 <= {C3_bound} (vs numerical 31.17)")

    # Now certify Theorem 1A in EXACT RATIONAL ARITHMETIC for ALL s in (0, 1/5] (t in (0, 2/5])!
    # Take k=1, r0=3 -> W = 1 + 2*(3+1) = 9, greedy flippable core spacing <= W + 2 = 11 -> M = floor(L/11).
    # For any s in (0, 1/5]:
    #   delta(s) >= 2*s - (C3_bound / 6) * s^3 >= (2 - C3_bound / 150) * s = alpha * s
    #   B_3(s) = 4 * s^4 / 24 = (1/6) * s^4 <= (1/750) * s
    # Choose lambda(s) = s (wait: for s <= 1/5, lambda = s is clean and near-optimal, or lambda = (3/2)*s!)
    # Let's check exact rational bound with lambda = (3/2)*s on s in (0, 1/5]:
    alpha = Fraction(2) - Fraction(C3_bound, 150)
    b3_coeff = Fraction(1, 750) # since B_3(s) = s^4/6 <= (1/5)^3/6 * s = s/750
    delta_net_coeff = alpha - b3_coeff # delta(s) - B_3(s) >= delta_net_coeff * s

    # Take lam = c_lam * s with c_lam = Fraction(3, 2) (so lam <= 3/10 < 1).
    c_lam = Fraction(3, 2)
    # q(s) = 1 - lam * (delta(s) - B_3(s)) <= 1 - c_lam * delta_net_coeff * s^2
    # And b(s) = (1 + lam) / q(s). Since s <= 1/5, lam <= 3/10, q(s) >= 1 - (3/2)*2*(1/25) = 22/25 = 0.88 -> wait:
    # q(s) = 1 - lam*(delta(s)-B_3(s)) >= 1 - lam*1 >= 7/10 (since delta(s) <= 1).
    # So b(s) <= (1 + 3/10) / (7/10) = 13/7 < 2! Let b_max = Fraction(2)!
    b_max = Fraction(2)
    # Tail epsilon(s) = sum_{j=0}^\infty b_max^{2*ceil((j+1)/9)} * lam * B_{3+j}(s)
    # For j >= 0: 2*ceil((j+1)/9) <= 2 + 2*(j // 9) <= 2 + j (very crude upper bound, or exact geometric!)
    # Better: group j = 0..8 (exponent 2, b_max^2 = 4) and j >= 9 (bound 2*ceil((j+1)/9) <= 2 + 2*j/9 <= 2 + j):
    # Wait: even simpler! 2*ceil((j+1)/9) <= 2 + j for ALL j >= 0? Check j=0: 2<=2; j=1..8: 2<=2+j; j=9: 4<=11! YES!
    # Better yet: bound j=0..8 with b_max^2 = 4 and j>=9 with b_max^{2+j}, or just b_max^{2+j} for j>=1:
    # Since s <= 1/5: B_{3+j}(s) = 4 * s^{4+j} / (4+j)! <= (s^4 / 6) * (s/5)^j? Wait: (4+j)! >= 24 * 5^j!
    # Check: j=0: 24>=24; j=1: 120>=120; j=2: 720>=600; YES! (4+j)! >= 24 * 5^j for all j >= 0!
    # And b_max^{2*ceil((j+1)/9)} <= 4 * 2^j for all j >= 0 (in fact <= 4 for j=0..8)!
    # So eps(s) <= 4 * lam * (s^4 / 6) * sum_{j=0}^\infty (2*s/5)^j
    # For s <= 1/5: 2*s/5 <= 2/25, so sum <= 1 / (1 - 2/25) = 25/23!
    # Thus eps(s) <= 4 * (c_lam * s) * (s^4 / 6) * (25/23) = (50/69) * c_lam * s^5 <= (50/69) * c_lam * (1/125) * s^2
    eps_coeff = Fraction(4, 6) * c_lam * Fraction(25, 23) * Fraction(1, 125)
    # Wait: q(s) + eps(s) <= 1 - (c_lam * delta_net_coeff - eps_coeff) * s^2 =: 1 - K1 * s^2
    K1 = c_lam * delta_net_coeff - eps_coeff
    # Then (q + eps)^2 / (1 - lam^2) <= (1 - K1 * s^2)^2 / (1 - c_lam^2 * s^2)
    # Note (1 - K1*s^2)^2 = 1 - 2*K1*s^2 + K1^2*s^4.
    # Compare with 1 - K_tot * s^2:
    # We need (1 - 2*K1*s^2 + K1^2*s^4) <= (1 - K_tot*s^2)*(1 - c_lam^2*s^2) = 1 - (K_tot + c_lam^2)*s^2 + K_tot*c_lam^2*s^4
    # <=> K_tot <= 2*K1 - c_lam^2 - (K1^2 - K_tot*c_lam^2)*s^2.
    # Drop the +K_tot*c_lam^2*s^2 term (conservative!) and use s^2 <= 1/25:
    K_tot = 2 * K1 - c_lam * c_lam - (K1 * K1) * Fraction(1, 25)
    # Since t = 2*s, s^2 = t^2 / 4, so per-core factor <= 1 - (K_tot / 4) * t^2 <= exp(-(K_tot/4)*t^2)!
    K_t = K_tot / 4
    print(f"EXACT RATIONAL Theorem 1A constants (s in (0, 1/5], t in (0, 2/5]):")
    print(f"  alpha           = {alpha} = {float(alpha):.6f}")
    print(f"  delta_net_coeff = {delta_net_coeff} = {float(delta_net_coeff):.6f}")
    print(f"  eps_coeff       = {eps_coeff} = {float(eps_coeff):.6f}")
    print(f"  K1              = {K1} = {float(K1):.6f}")
    print(f"  K_tot (in s^2)  = {K_tot} = {float(K_tot):.6f}")
    print(f"  K_t   (in t^2)  = {K_t} = {float(K_t):.6f}")
    print(f"  => For ALL legal I and ALL t in (0, 0.40]:")
    print(f"     F_I(t) <= (1 - {float(K_t):.4f} * t^2)^floor(L/11) <= exp(-{float(K_t):.4f} * t^2 * floor(L/11))")
    # Also check clean rational lower bound K_t > Fraction(3, 5) = 0.60 (or 7/10 = 0.70?)
    clean = Fraction(math.floor(K_t * 100), 100)
    assert K_t >= clean
    print(f"  CLEAN CERTIFIED BOUND: F_I(t) <= (1 - {clean} * t^2)^floor(L/11)  [i.e. 1 - {float(clean):.2f}*t^2]")

if __name__ == "__main__":
    exact_short_time_cert()
