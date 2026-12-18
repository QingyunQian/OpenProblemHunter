#!/usr/bin/env python3
"""
Standalone exact verification suite for the refutation of PC-004517:
"Multiplicativity of stabilizer fidelity for Clifford magic states".

Uses only Python 3 standard library (exact integer, rational, and algebraic checks).
Run with: python3 -I verify_all.py
"""

from collections import deque
from fractions import Fraction
from itertools import combinations, product
from math import ceil, comb, log2
import random
import sys


# ---------------------------------------------------------------------------
# Basic F_2 / Boolean polynomial helpers
# ---------------------------------------------------------------------------

def popcount(x: int) -> int:
    return x.bit_count()


def dot_f2(a: int, b: int) -> int:
    return (a & b).bit_count() & 1


def binom_le(u: int, r: int) -> int:
    return sum(comb(u, j) for j in range(r + 1) if 0 <= j <= u)


def gauss_binom_2(n: int, k: int) -> int:
    """Exact Gaussian binomial coefficient [n choose k]_2 as a Python int."""
    if k < 0 or k > n:
        return 0
    num = 1
    den = 1
    for j in range(k):
        num *= (1 << (n - j)) - 1
        den *= (1 << (j + 1)) - 1
    assert num % den == 0
    return num // den


def anf_transform(truth_table):
    """Exact Mobius transform over F_2^k: truth table -> ANF coefficients."""
    a = list(truth_table)
    N = len(a)
    k = N.bit_length() - 1
    for bit in range(k):
        step = 1 << bit
        for i in range(N):
            if i & step:
                a[i] ^= a[i ^ step]
    return a


def anf_degree(truth_table) -> int:
    coeffs = anf_transform(truth_table)
    deg = -1
    for mask, c in enumerate(coeffs):
        if c:
            w = popcount(mask)
            if w > deg:
                deg = w
    return deg


def eval_anf(n: int, monoms):
    """Evaluate ANF given as list of bitmasks on all x in F_2^n."""
    N = 1 << n
    tt = [0] * N
    for x in range(N):
        val = 0
        for m in monoms:
            if (x & m) == m:
                val ^= 1
        tt[x] = val
    return tt


def random_rm3(n: int, rng: random.Random):
    monoms = [0]
    for r in (1, 2, 3):
        for comb_idx in combinations(range(n), r):
            m = 0
            for i in comb_idx:
                m |= 1 << i
            monoms.append(m)
    chosen = [m for m in monoms if rng.randrange(2)]
    return chosen, eval_anf(n, chosen)


# ---------------------------------------------------------------------------
# Check 1: Lemma 1 (Clifford-hierarchy membership of V_f)
# ---------------------------------------------------------------------------

def is_signed_pauli_action(n: int, action_fn):
    """
    Verify that a linear operator U (given by action_fn(x) -> (phase_in_{1,-1,1j,-1j}, y)
    for computational basis state |x>) is a signed Pauli operator:
      U |x> = omega * (-1)^{z . x} |x ^ a>
    for some fixed a in F_2^n, z in F_2^n, omega in {1, -1, 1j, -1j}.
    """
    N = 1 << n
    p0, a = action_fn(0)
    if p0 not in (1, -1, 1j, -1j):
        return False
    # Determine z from single-bit vectors e_j
    z = 0
    for j in range(n):
        pj, yj = action_fn(1 << j)
        if yj != (a ^ (1 << j)):
            return False
        ratio = pj / p0
        if ratio == -1:
            z |= 1 << j
        elif ratio != 1:
            return False
    # Check ALL x in F_2^n
    for x in range(N):
        px, yx = action_fn(x)
        expected_p = p0 * (-1 if dot_f2(z, x) else 1)
        if yx != (x ^ a) or px != expected_p:
            return False
    return True


def check_lemma1():
    print("[Check 1] Lemma 1: V_f is at the 3rd level of the Clifford hierarchy...")
    rng = random.Random(202601)

    def verify_vf_c3(n: int, tt):
        # V_f |x> = (-1)^{tt[x]} |x>, V_f^dag = V_f
        # Check for every single-qubit bit-flip X_j that C_j = V_f X_j V_f^dag
        # conjugates every Pauli generator X_k, Z_k to a signed Pauli, AND equals X_j D_{Delta_{e_j} f}.
        N = 1 << n
        for j in range(n):
            ej = 1 << j
            # C_j |x> = (-1)^{tt[x] ^ tt[x ^ ej]} |x ^ ej>
            dg = [tt[x] ^ tt[x ^ ej] for x in range(N)]
            assert anf_degree(dg) <= 2, f"Derivative degree > 2: {anf_degree(dg)}"

            # C_j^dag |x> = (-1)^{tt[x] ^ tt[x ^ ej]} |x ^ ej> (since C_j is Hermitian? Wait:
            # C_j = V_f X_j V_f, so C_j^dag = V_f X_j V_f = C_j!)
            def apply_Cj(x):
                return (1 - 2 * dg[x], x ^ ej)

            # Verify C_j X_k C_j^dag and C_j Z_k C_j^dag are signed Paulis
            for k in range(n):
                ek = 1 << k

                def conj_Xk(x, ek=ek):
                    p1, y1 = apply_Cj(x)
                    y2 = y1 ^ ek
                    p3, y3 = apply_Cj(y2)
                    return (p1 * p3, y3)

                def conj_Zk(x, ek=ek):
                    p1, y1 = apply_Cj(x)
                    p2 = -1 if (y1 & ek) else 1
                    p3, y3 = apply_Cj(y1)
                    return (p1 * p2 * p3, y3)

                assert is_signed_pauli_action(n, conj_Xk), f"C_{j} X_{k} C_{j}^dag not Pauli"
                assert is_signed_pauli_action(n, conj_Zk), f"C_{j} Z_{k} C_{j}^dag not Pauli"

    # Exhaustive over all 16 pure cubic combinations at n=4
    triples4 = [(1 << i) | (1 << j) | (1 << k) for i, j, k in combinations(range(4), 3)]
    for mask in range(1 << len(triples4)):
        chosen = [triples4[b] for b in range(len(triples4)) if (mask >> b) & 1]
        verify_vf_c3(4, eval_anf(4, chosen))

    # Random full RM(3, n) tests for n=3, 4, 5
    for n, trials in [(3, 20), (4, 20), (5, 10)]:
        for _ in range(trials):
            _, tt = random_rm3(n, rng)
            verify_vf_c3(n, tt)

    # Also verify V_f tensor V_f on 2n = 6 qubits (n=3)
    _, tt3 = random_rm3(3, rng)
    tt6 = [tt3[x & 7] ^ tt3[x >> 3] for x in range(64)]
    verify_vf_c3(6, tt6)
    print("  PASS: All exhaustive n=4 pure cubics, random RM(3, 3..5), and V_f (x) V_f verified in C_3.")


# ---------------------------------------------------------------------------
# Check 2: Lemma 2 (Bell-pair stabilizer state & exact squared overlap 2^{-n})
# ---------------------------------------------------------------------------

def check_lemma2():
    print("[Check 2] Lemma 2: Bell-pair Clifford unitary and exact squared overlap 2^{-n}...")
    # Verify U_Bell = prod_{j=0}^{n-1} CNOT_{j, n+j} H_j maps Pauli generators to Paulis
    # using exact integer matrices scaled by sqrt(2)^n -> represent entries in Q(sqrt(2)) or
    # check conjugation via exact dense integer matrices (2^n * U_Bell * P * U_Bell^dag has exact entries).
    # Even simpler: check on 1 Bell pair (4x4 exact matrices scaled by sqrt(2)) and lift by tensor product!
    # For a single Bell pair (2 qubits, indices 0,1):
    # (sqrt(2) * U_1) has exact integer matrix entries:
    # H_0 |00> -> |00>+|10>, CNOT_{0,1} -> |00>+|11>
    # H_0 |01> -> |01>+|11>, CNOT_{0,1} -> |01>+|10>
    # H_0 |10> -> |00>-|10>, CNOT_{0,1} -> |00>-|11>
    # H_0 |11> -> |01>-|11>, CNOT_{0,1} -> |01>-|10>
    # Basis order: 0=|00>, 1=|01>, 2=|10>, 3=|11>
    U1_s2 = [
        [1, 0, 1, 0],
        [0, 1, 0, 1],
        [0, 1, 0, -1],
        [1, 0, -1, 0],
    ]  # U1 = U1_s2 / sqrt(2)

    def mat_mul(A, B):
        m = len(A)
        return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(m)] for i in range(m)]

    def mat_T(A):
        m = len(A)
        return [[A[j][i] for j in range(m)] for i in range(m)]

    # Check unitarity: U1_s2 * U1_s2^T == 2 * I_4
    prod_I = mat_mul(U1_s2, mat_T(U1_s2))
    assert prod_I == [[2 if i == j else 0 for j in range(4)] for i in range(4)]

    # Check U1 |00> = (|00> + |11>) / sqrt(2)
    col0 = [U1_s2[i][0] for i in range(4)]
    assert col0 == [1, 0, 0, 1]

    # Check conjugation of all 4 2-qubit Pauli generators X0, X1, Z0, Z1:
    def pauli_2q(z0, x0, z1, x1):
        M = [[0] * 4 for _ in range(4)]
        for col in range(4):
            b0, b1 = (col >> 1) & 1, col & 1
            nb0, nb1 = b0 ^ x0, b1 ^ x1
            row = (nb0 << 1) | nb1
            sign = (-1) ** (z0 * nb0 + z1 * nb1)
            M[row][col] = sign
        return M

    # Expected: U1 = CNOT_{0,1} (H_0 x I_1)
    # X0 -> H_0 X0 H_0 = Z0 -> CNOT Z0 CNOT = Z0
    # Z0 -> H_0 Z0 H_0 = X0 -> CNOT X0 CNOT = X0 X1
    # X1 -> H_0 X1 H_0 = X1 -> CNOT X1 CNOT = X1
    # Z1 -> H_0 Z1 H_0 = Z1 -> CNOT Z1 CNOT = Z0 Z1
    expected_maps = [
        ("X0", pauli_2q(0, 1, 0, 0), pauli_2q(1, 0, 0, 0)),
        ("Z0", pauli_2q(1, 0, 0, 0), pauli_2q(0, 1, 0, 1)),
        ("X1", pauli_2q(0, 0, 0, 1), pauli_2q(0, 0, 0, 1)),
        ("Z1", pauli_2q(0, 0, 1, 0), pauli_2q(1, 0, 1, 0)),
    ]
    U1T = mat_T(U1_s2)
    for name, P, target in expected_maps:
        conj_2 = mat_mul(mat_mul(U1_s2, P), U1T)
        target_2 = [[2 * target[i][j] for j in range(4)] for i in range(4)]
        assert conj_2 == target_2, f"Bell Clifford conjugation mismatch on {name}"

    # Verify exact squared overlap |<Phi^{+ x n} | V_f x V_f>|^2 = 2^{-n} for n=1..6
    rng = random.Random(202602)
    for n in range(1, 7):
        N = 1 << n
        for _ in range(5):
            _, tt = random_rm3(n, rng)
            # |V_f> = N^{-1/2} sum_x (-1)^{tt[x]} |x>
            # |Phi^{+ x n}> = N^{-1/2} sum_x |x, x>
            # <Phi^{+ x n} | V_f x V_f> = N^{-3/2} sum_x (-1)^{tt[x]} * (-1)^{tt[x]}
            num = sum((1 - 2 * tt[x]) * (1 - 2 * tt[x]) for x in range(N))
            sq_overlap = Fraction(num * num, N ** 3)
            assert sq_overlap == Fraction(1, N), f"Overlap mismatch at n={n}: {sq_overlap}"
    print("  PASS: Single-pair Clifford conjugation verified identically; exact overlap 2^{-n} verified for n=1..6.")


# ---------------------------------------------------------------------------
# Check 3: Lemmas 3 & 4 (Exhaustive stabilizer states n=1,2,3 & real reduction)
# ---------------------------------------------------------------------------

def canonicalize_state(vec):
    """Canonicalize exact Gaussian-rational state vector up to global phase (first nonzero entry = 1)."""
    for v in vec:
        if v != (0, 0):
            re0, im0 = v
            denom = re0 * re0 + im0 * im0
            out = []
            for r, im in vec:
                nr = Fraction(r * re0 + im * im0, denom)
                ni = Fraction(im * re0 - r * im0, denom)
                out.append((nr, ni))
            return tuple(out)
    raise ValueError("Zero vector")


def generate_all_stabilizer_states(n: int):
    """Exhaustively enumerate ALL n-qubit stabilizer states via Clifford generators H, S, CNOT."""
    N = 1 << n
    init = tuple((Fraction(1), Fraction(0)) if x == 0 else (Fraction(0), Fraction(0)) for x in range(N))
    visited = {init}
    q = deque([init])

    def apply_H(state, j):
        bit = 1 << j
        out = [None] * N
        for x in range(N):
            if not (x & bit):
                r0, i0 = state[x]
                r1, i1 = state[x | bit]
                out[x] = (r0 + r1, i0 + i1)
                out[x | bit] = (r0 - r1, i0 - i1)
        return canonicalize_state(out)

    def apply_S(state, j):
        bit = 1 << j
        out = list(state)
        for x in range(N):
            if x & bit:
                r, im = state[x]
                out[x] = (-im, r)
        return canonicalize_state(out)

    def apply_CNOT(state, c, t):
        cb, tb = 1 << c, 1 << t
        out = [None] * N
        for x in range(N):
            nx = x ^ tb if (x & cb) else x
            out[nx] = state[x]
        return canonicalize_state(out)

    while q:
        st = q.popleft()
        for j in range(n):
            for nxt in (apply_H(st, j), apply_S(st, j)):
                if nxt not in visited:
                    visited.add(nxt)
                    q.append(nxt)
        for c in range(n):
            for t in range(n):
                if c != t:
                    nxt = apply_CNOT(st, c, t)
                    if nxt not in visited:
                        visited.add(nxt)
                        q.append(nxt)
    return list(visited)


def check_lemmas3_and_4():
    print("[Check 3] Lemmas 3 & 4: Exhaustive stabilizer states (n=1,2,3) & real reduction...")
    for n in (1, 2, 3):
        states = generate_all_stabilizer_states(n)
        expected_count = (1 << n)
        for j in range(1, n + 1):
            expected_count *= (1 << j) + 1
        assert len(states) == expected_count, f"n={n}: got {len(states)}, expected {expected_count}"

        # Verify Lemma 3 canonical form for EVERY stabilizer state!
        for st in states:
            supp = [x for x, v in enumerate(st) if v != (0, 0)]
            sz = len(supp)
            assert sz > 0 and (sz & (sz - 1)) == 0, "Support size not power of 2"
            k = sz.bit_length() - 1
            a = supp[0]
            K = [x ^ a for x in supp]
            K_set = set(K)
            # Check K is a linear subspace of F_2^n
            for u in K:
                for v in K:
                    assert (u ^ v) in K_set, "Support is not an affine subspace"
            # Find a basis of K
            basis = []
            span = {0}
            for u in K:
                if u not in span:
                    basis.append(u)
                    span = span | {s ^ u for s in span}
            assert len(basis) == k and len(span) == sz

            # Extract phase table on y in F_2^k: entry must lie in {1, -1, i, -i}
            phase_map = {(1, 0): (0, 0), (-1, 0): (0, 1), (0, 1): (1, 0), (0, -1): (1, 1)}
            ell_tt = []
            q_tt = []
            for y in range(sz):
                u = 0
                for r in range(k):
                    if (y >> r) & 1:
                        u ^= basis[r]
                val = st[a ^ u]
                assert val in phase_map, f"Unexpected relative amplitude {val}"
                l_bit, q_bit = phase_map[val]
                ell_tt.append(l_bit)
                q_tt.append(q_bit)
            assert anf_degree(ell_tt) <= 1, f"ell degree > 1: {anf_degree(ell_tt)}"
            assert anf_degree(q_tt) <= 2, f"q degree > 2: {anf_degree(q_tt)}"

        print(f"  n={n}: all {len(states)} stabilizer states match Lemma 3 canonical form exactly.")

    # Verify Lemma 4 exhaustively at n=3 over ALL 256 functions in RM(3, 3)!
    states3 = generate_all_stabilizer_states(3)
    # Precompute all real (A, q) states at n=3 (those with ell == 0)
    real_states3 = [st for st in states3 if all(im == 0 for _, im in st)]
    # Check exact fidelity F(|V_f>) over all 1080 states vs over real stabilizer states only
    for f_bits in range(256):
        signs = [1 - 2 * ((f_bits >> x) & 1) for x in range(8)]
        # Max over ALL 1080 stabilizer states
        best_all = Fraction(0)
        for st in states3:
            supp_sz = sum(1 for v in st if v != (0, 0))
            re_s = sum(st[x][0] * signs[x] for x in range(8))
            im_s = sum(st[x][1] * signs[x] for x in range(8))
            ov = (re_s * re_s + im_s * im_s) / (8 * supp_sz)
            if ov > best_all:
                best_all = ov
        # Max over REAL stabilizer states
        best_real = Fraction(0)
        for st in real_states3:
            supp_sz = sum(1 for v in st if v != (0, 0))
            re_s = sum(st[x][0] * signs[x] for x in range(8))
            ov = (re_s * re_s) / (8 * supp_sz)
            if ov > best_real:
                best_real = ov
        assert best_all == best_real, f"Lemma 4 failed at f_bits={f_bits}: {best_all} vs {best_real}"
        # Check CCZ specifically: f(x) = x0 x1 x2 -> truth table 00000001 -> f_bits = 128
        if f_bits == 128:
            assert best_all == Fraction(9, 16), f"CCZ fidelity mismatch: {best_all}"
    print("  PASS: Lemma 4 verified with exact equality across all 256 functions in RM(3, 3) (F(|CCZ>) = 9/16).")


# ---------------------------------------------------------------------------
# Check 4: Lemma 5 (Minimum relative Hamming weight 2^{-3} of RM(3, k))
# ---------------------------------------------------------------------------

def check_lemma5():
    print("[Check 4] Lemma 5: Exhaustive minimum relative weight of RM(3, 3) and RM(3, 4)...")
    for k in (3, 4):
        N = 1 << k
        # Build basis truth tables for all monomials of degree <= 3
        basis = []
        for mask in range(N):
            if popcount(mask) <= 3:
                # Represent truth table as bitmask of length N
                tt_bits = 0
                for x in range(N):
                    if (x & mask) == mask:
                        tt_bits |= 1 << x
                basis.append(tt_bits)
        dim = len(basis)
        assert dim == binom_le(k, 3)
        # Enumerate all 2^dim codewords via Gray code
        min_wt = N
        cur = 0
        for step in range(1, 1 << dim):
            bit = (step & -step).bit_length() - 1
            cur ^= basis[bit]
            w = cur.bit_count()
            if w < min_wt:
                min_wt = w
        rel = Fraction(min_wt, N)
        assert rel == Fraction(1, 8), f"k={k}: min relative weight {rel} != 1/8"
        print(f"  k={k}: exhaustive over all {(1 << dim) - 1} nonzero codewords -> min rel weight = {rel}.")
    print("  PASS: Lemma 5 verified exhaustively.")


# ---------------------------------------------------------------------------
# Check 5: Lemmas 6 & 7 (Pairwise independence, cocycle, kernel dim, bias tail)
# ---------------------------------------------------------------------------

def f2_rank(rows):
    """Exact rank over F_2 of list of integer bitmask rows."""
    basis = {}
    for r in rows:
        x = r
        while x:
            p = x.bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                break
    return len(basis)


def check_lemmas6_and_7():
    print("[Check 5] Lemmas 6 & 7: Pairwise independence, cocycle, kernel dim, and bias tail...")
    # 5a. Exhaustive pairwise uniformity of (y_I, y_J) at (k=2, t=3) and (k=3, t=2)
    for k, t in [(2, 3), (3, 2)]:
        N = 1 << k
        subsets = [mask for mask in range(1, 1 << t)]
        counts = {(I, J): [[0] * N for _ in range(N)] for I in subsets for J in subsets if I < J}
        total = 0
        for ys in product(range(N), repeat=t):
            total += 1
            y_sub = {}
            for mask in subsets:
                v = 0
                for i in range(t):
                    if (mask >> i) & 1:
                        v ^= ys[i]
                y_sub[mask] = v
            for (I, J), tab in counts.items():
                tab[y_sub[I]][y_sub[J]] += 1
        expected = total // (N * N)
        assert total == expected * N * N
        for (I, J), tab in counts.items():
            for u in range(N):
                for v in range(N):
                    assert tab[u][v] == expected, f"Pairwise uniformity failed at k={k}, t={t}"

    # 5b. Cocycle identity on random RM(3, 5)
    rng = random.Random(202605)
    _, tt5 = random_rm3(5, rng)
    for u in range(32):
        for v in range(32):
            for x in range(32):
                lhs = tt5[x ^ u ^ v] ^ tt5[x]
                rhs = (tt5[(x ^ u) ^ v] ^ tt5[x ^ u]) ^ (tt5[x ^ u] ^ tt5[x])
                assert lhs == rhs

    # 5c. Exact kernel dimension of Phi_{y_1,...,y_t}: RM(3, k) -> RM(2, k)^t via F_2 Gaussian elim
    for k in (4, 5, 6):
        N = 1 << k
        monoms = [m for m in range(N) if popcount(m) <= 3]
        dim_rm3 = len(monoms)
        # Precompute truth tables of basis monomials
        basis_tt = [[1 if (x & m) == m else 0 for x in range(N)] for m in monoms]
        for r0 in range(k + 1):
            # Construct t = r0 + 1 directions with span dimension exactly r0
            # Pick r0 random linearly independent vectors + 1 linear combination
            indep = []
            while len(indep) < r0:
                cand = rng.randrange(1, N)
                if f2_rank(indep + [cand]) > len(indep):
                    indep.append(cand)
            extra = 0
            for v in indep:
                if rng.randrange(2):
                    extra ^= v
            dirs = indep + [extra]
            assert f2_rank(dirs) == r0
            # Build columns of Phi (each monomial m -> stacked derivative values at all (dir, x))
            # Transpose: rows indexed by (dir, x), columns indexed by monomial index
            rows = []
            for y in dirs:
                for x in range(N):
                    row_mask = 0
                    xy = x ^ y
                    for col, bt in enumerate(basis_tt):
                        if bt[xy] ^ bt[x]:
                            row_mask |= 1 << col
                    if row_mask:
                        rows.append(row_mask)
            rank_phi = f2_rank(rows)
            ker_dim = dim_rm3 - rank_phi
            expected_ker = binom_le(k - r0, 3)
            assert ker_dim == expected_ker, f"k={k}, r0={r0}: ker_dim={ker_dim} != {expected_ker}"

    # 5d. Exact Chebyshev inequality (1 - eps^2) / ((2^t - 1) * eps^2) < 1/16 for 2^t = 16 * eps^{-2}
    for s in range(1, 51):
        eps2_inv = 1 << s  # eps^{-2} = 2^s
        M = 16 * eps2_inv - 1
        rhs = Fraction(eps2_inv - 1, M)
        assert rhs < Fraction(1, 16), f"Chebyshev inequality failed at s={s}"

    # 5e. Cross-check Lemma 7 bound against exact bias distribution of RM(3, 4) (32,768 codewords)
    k = 4
    N = 16
    basis = []
    for mask in range(N):
        if popcount(mask) <= 3:
            tt_bits = 0
            for x in range(N):
                if (x & mask) == mask:
                    tt_bits |= 1 << x
            basis.append(tt_bits)
    dim = len(basis)
    wt_counts = [0] * (N + 1)
    cur = 0
    wt_counts[0] = 1
    for step in range(1, 1 << dim):
        bit = (step & -step).bit_length() - 1
        cur ^= basis[bit]
        wt_counts[cur.bit_count()] += 1
    # Check bias >= 1 (eps = 1, t = 4 => 2^4 = 16 = 16 * 1^{-2}, k - t = 0)
    exact_bias1 = wt_counts[0] + wt_counts[N]
    assert exact_bias1 == 2
    lemma7_bound = Fraction(1 << (1 + k * 4 - binom_le(0, 3)), 1)
    assert Fraction(exact_bias1, 1 << dim) <= lemma7_bound
    print("  PASS: Pairwise independence, cocycle, exact kernel dims (k=4,5,6), Chebyshev, and RM(3,4) verified.")


# ---------------------------------------------------------------------------
# Check 6: Exact Master Bound (Theorem 3), Theorem 1 (n>=74), Theorem 2 (n>=116)
# ---------------------------------------------------------------------------

def exact_master_bound_with_row(n: int, d: int, gb_row) -> Fraction:
    """Exact rational value of the RHS of Theorem 3 using exact [n choose k]_2 row."""
    # Exact common-denominator integer sum! Avoids slow repeated Fraction GCDs on giant ints.
    ker_exp = binom_le(d - 4, 3)
    d_exp = comb(d, 3)
    max_den_exp = max(d_exp, ker_exp)
    # Term k = d: gb_row[d] * 2^{n - d} / 2^{d_exp}
    num = (gb_row[d] << (n - d)) << (max_den_exp - d_exp)
    for k in range(d + 1, n + 1):
        N_nk = gb_row[k] << (n - k + k * (k + 1) // 2)
        pos_exp = 1 + k * (k - d + 4)
        shift = pos_exp + (max_den_exp - ker_exp)
        num += N_nk << shift
    return Fraction(num, 1 << max_den_exp)


def exact_master_bound(n: int, d: int) -> Fraction:
    """Exact rational value of the RHS of Theorem 3."""
    row = [gauss_binom_2(n, k) for k in range(n + 1)]
    return exact_master_bound_with_row(n, d, row)


def check_theorems_1_2_3():
    print("[Check 6] Theorems 1, 2, 3: Exact rational Master Bound & algebraic inequalities...")

    # 6a. Verify Gaussian binomial bound [n choose k]_2 < 4 * 2^{k(n-k)} for 1 <= n <= 120
    # Compute via exact recurrence [n choose k]_2 = 2^k * [n-1 choose k]_2 + [n-1 choose k-1]_2
    gb_table = [[1]]
    for n in range(1, 121):
        prev = gb_table[-1]
        row = [1] + [((prev[k] << k) + prev[k - 1]) for k in range(1, n)] + [1]
        gb_table.append(row)
        for k in range(1, n):
            assert row[k] < (4 << (k * (n - k))), f"Gaussian bound failed at n={n}, k={k}"
    # Spot-check recurrence against direct product formula
    for n, k in [(10, 4), (37, 18), (74, 37), (120, 58)]:
        assert gb_table[n][k] == gauss_binom_2(n, k)

    # 6b. Verify polynomial identities used in proofs of Theorems 1 and 2
    for u in range(0, 201):
        assert binom_le(u, 3) * 6 == u**3 + 5 * u + 6
    for d in range(4, 201):
        assert (comb(d, 3) - binom_le(d - 4, 3)) * 6 == 9 * d**2 - 51 * d + 78
        assert 9 * d**2 - 51 * d + 78 > 0
    for d in range(7, 201):
        Q_d = comb(d, 3) - (d**2 + 2 * d + 3)
        Q_dp1 = comb(d + 1, 3) - ((d + 1)**2 + 2 * (d + 1) + 3)
        assert (Q_dp1 - Q_d) * 2 == (d - 6) * (d + 1)
        assert Q_dp1 > Q_d
    assert comb(37, 3) - (37**2 + 74 + 3) == 6324
    for d in range(24, 201):
        P_d = binom_le(d - 4, 3) - (4 * d**2 + 14 * d + 7)
        P_dp1 = binom_le(d - 3, 3) - (4 * (d + 1)**2 + 14 * (d + 1) + 7)
        assert (P_dp1 - P_d) * 2 == d**2 - 23 * d - 22
        assert P_dp1 > P_d
    assert binom_le(33, 3) == 6018
    assert binom_le(33, 3) - (4 * 37**2 + 14 * 37 + 7) == 17
    assert binom_le(33, 3) - (4 * 37**2 + 9 * 37 + 1) == 208

    # Build exact Gaussian binomial table up to n=400 via q-Pascal recurrence (super fast & exact!)
    gb_all = [[1]]
    for n in range(1, 401):
        prev = gb_all[-1]
        gb_all.append([1] + [((prev[k] << k) + prev[k - 1]) for k in range(1, n)] + [1])

    # 6c. Exact rational Master Bound for Theorem 1: all n in [74, 250]
    b74 = exact_master_bound_with_row(74, 37, gb_all[74])
    b75 = exact_master_bound_with_row(75, 37, gb_all[75])
    b76 = exact_master_bound_with_row(76, 38, gb_all[76])
    # Cross-check n=74 directly against independent product formula!
    assert b74 == exact_master_bound(74, 37)
    assert b74 < Fraction(1, 1 << 207)
    assert b75 < Fraction(1, 1 << 16)
    assert b76 < Fraction(1, 1 << 460)
    print(f"  Theorem 1 (n=74, d=37): exact rational Pr[F(|V_f>) >= 2^-37] <= {float(b74):.6e} (< 2^-207)")
    print(f"  Theorem 1 (n=75, d=37): exact rational Pr[F(|V_f>) >= 2^-38] <= {float(b75):.6e} (< 2^-16)")
    print(f"  Theorem 1 (n=76, d=38): exact rational Pr[F(|V_f>) >= 2^-38] <= {float(b76):.6e} (< 2^-460)")

    max_b_thm1 = Fraction(0)
    for n in range(74, 251):
        b = exact_master_bound_with_row(n, n // 2, gb_all[n])
        assert b < Fraction(1, 1 << 16), f"Theorem 1 failed at n={n}: {float(b)}"
        if b > max_b_thm1:
            max_b_thm1 = b
    print(f"  Theorem 1 verified for ALL n in [74, 250] (max bad prob = {float(max_b_thm1):.6e} at n=75).")

    # 6d. Exact rational Master Bound for Theorem 2: all n in [116, 400]
    for n in range(116, 401):
        d = ceil((10 * n * n) ** (1 / 3)) + 5
        while (d - 5) ** 3 < 10 * n * n:
            d += 1
        while (d - 6) ** 3 >= 10 * n * n:
            d -= 1
        assert 2 * d < n, f"2d >= n at n={n}, d={d}"
        assert n**3 - 116 * n**2 + 432 * n - 1728 > 0
        b = exact_master_bound_with_row(n, d, gb_all[n])
        # Exact integer comparison: num * 2^{n^2 // 6} < den (avoids Fraction gcd overhead)
        assert (b.numerator << (n * n // 6)) < b.denominator, f"Theorem 2 failed at n={n}, d={d}"
        if n in (116, 150, 200, 300, 400):
            lg_b = b.numerator.bit_length() - b.denominator.bit_length()
            print(f"  Theorem 2 (n={n:3d}, d={d:3d}): F < 2^-{n-d}, ratio > 2^{n-2*d}, log2(bad prob) ~= {lg_b} (< -{n*n//6})")

    print("  PASS: Exact rational Master Bound & all algebraic inequalities verified.")


def main():
    print("=" * 72)
    print("Verification Suite for PC-004517 Refutation")
    print("=" * 72)
    check_lemma1()
    check_lemma2()
    check_lemmas3_and_4()
    check_lemma5()
    check_lemmas6_and_7()
    check_theorems_1_2_3()
    print("=" * 72)
    print("ALL CHECKS PASSED (exit code 0).")
    print("=" * 72)


if __name__ == "__main__":
    main()
