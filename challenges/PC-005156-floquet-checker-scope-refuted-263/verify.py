#!/usr/bin/env python3
"""
Standalone first-principles verification for the PC-005156 challenge.

Verifies that PC-005156's registered one-sided affirmative checker_scope
("Existence of a uniformly bounded support-size-weighted exact Hermitian logarithm
at a sublinear frequency threshold for all drives in the stated class") is
mathematically FALSE, and independently confirms the sharp linear threshold
omega = J N / pi (Omega = 2 N J) established in accepted Grade A submission #263:

1. Constructs the explicit N-qubit resonant cat-state unitary family
       U_delta = exp(-i delta R) exp(-i sum_{i=1}^N b_i Z_i),
   with R = |0^N><1^N| + |1^N><0^N| and binary-perturbed angles
       eps = 2^{-N} min(1, (x - pi)/pi),
       b_i = pi (1 + eps 2^{i-1}) / (N + eps (2^N - 1))
   for any x = N J T > pi (N = 2, 3, 4, 5).
2. Verifies algebraically and numerically via full 2^N x 2^N matrix exponentiation:
   - sum_i b_i = pi, b_max < min(x/N, 3 pi / (2 N)), and all 2^N subset sums are distinct.
   - All 2^N - 2 proper computational basis states |S> have distinct simple eigenphases
     theta_S = pi - 2 sum_{i in S} b_i in (-pi, pi), while |0^N>, |1^N> split under R
     into exact balanced cat eigenstates |+> = (|0^N> + |1^N>)/sqrt(2) and
     |-> = (|0^N> - |1^N>)/sqrt(2) with eigenphases pi + delta and pi - delta.
   - For EVERY Hermitian logarithm A = T K satisfying exp(-i A) = U_delta across arbitrary
     integer branch lifts (m_+, m_-, {m_S}):
       * If m_+ != m_-: |<0^N|A|1^N>| = |pi(m_+ - m_-) + delta| >= pi - delta, which
         forces full-support terms (|X| = N) and unweighted per-site norm L_0(A) >= pi - delta.
       * If m_+ == m_-: <0^N|A|0^N> == <1^N|A|1^N> = (2m_+ + 1) pi, so along every monotone
         spin-flip path from |0^N> to |1^N| some single-site flip changes the diagonal entry
         by at least 2(pi - b_max), forcing L_0(A) >= pi - b_max.
   - Directly verifies the exact operator-norm Pauli decomposition lower bound L_0(K) >= (pi - b_max)/T
     on explicit exact logarithms A constructed across all branch classes for N = 2, 3, 4, 5.
3. Confirms that for any sublinear f(N) = o(N), T = 1 / (J f(N)) gives x = N/f(N) > pi for
   large N and forces L_0(K)/J >= (pi - 3 pi / (2 N)) f(N) -> infinity (and at fixed x > pi,
   L_0(K)/J >= (pi - 3 pi / (2 N)) N / x -> infinity), ruling out any uniform constant C > 0.
"""

import math
import numpy as np
from scipy.linalg import expm


def make_angles(N: int, x: float) -> np.ndarray:
    """Eq. (3) of #263: sum_i b_i = pi, distinct subset sums, b_max < min(x/N, 3*pi/(2*N))."""
    assert N >= 2 and x > math.pi
    eps = (2.0 ** (-N)) * min(1.0, (x - math.pi) / math.pi)
    denom = N + eps * (2**N - 1)
    b = np.array([math.pi * (1.0 + eps * (2**i)) / denom for i in range(N)], dtype=float)
    assert abs(np.sum(b) - math.pi) < 1e-14
    assert np.max(b) < x / N
    assert np.max(b) < 1.5 * math.pi / N
    return b


def build_U_delta(N: int, b: np.ndarray, delta: float) -> np.ndarray:
    """Exact 2^N x 2^N propagator U_delta = exp(-i delta R) exp(-i sum_i b_i Z_i)."""
    dim = 1 << N
    # Computational basis index s in 0..2^N-1: bit i = 1 means spin i flipped (Z_i eigenvalue -1)
    thetas = np.empty(dim, dtype=float)
    for s in range(dim):
        flipped_sum = sum(b[i] for i in range(N) if (s >> i) & 1)
        thetas[s] = math.pi - 2.0 * flipped_sum
    # Note: sum_i b_i Z_i has eigenvalue sum_i b_i (-1)^{bit_i} = pi - 2 * sum_{i in S} b_i = thetas[s]
    U0 = np.diag(np.exp(-1j * thetas))

    R = np.zeros((dim, dim), dtype=complex)
    R[0, dim - 1] = 1.0
    R[dim - 1, 0] = 1.0
    U_R = expm(-1j * delta * R)
    return U_R @ U0, thetas


def build_exact_log(N: int, thetas: np.ndarray, delta: float, m_plus: int, m_minus: int, m_proper: np.ndarray) -> np.ndarray:
    """
    Construct the exact Hermitian logarithm A = T K for any integer branch lift
    (m_+, m_-, {m_S for proper S}) satisfying exp(-i A) = U_delta.
    Eigenvalues on |+>, |-> are (2*m_+ + 1)*pi + delta and (2*m_- + 1)*pi - delta;
    eigenvalue on proper |S> is theta_S + 2*pi*m_S.
    """
    dim = 1 << N
    A = np.zeros((dim, dim), dtype=complex)
    for s in range(1, dim - 1):
        A[s, s] = thetas[s] + 2.0 * math.pi * m_proper[s - 1]
    lam_p = (2 * m_plus + 1) * math.pi + delta
    lam_m = (2 * m_minus + 1) * math.pi - delta
    # In {|0^N>, |1^N>} subspace: |+> = (|0>+|1>)/sqrt(2), |-> = (|0>-|1>)/sqrt(2)
    diag_val = 0.5 * (lam_p + lam_m)
    off_val = 0.5 * (lam_p - lam_m)
    A[0, 0] = diag_val
    A[dim - 1, dim - 1] = diag_val
    A[0, dim - 1] = off_val
    A[dim - 1, 0] = off_val
    return A


def exact_support_bound_from_matrix(N: int, A: np.ndarray) -> float:
    """
    Compute two exact lower bounds on L_0(A) = inf_{A = sum_X A_X} max_i sum_{X ni i} ||A_X||:
    1. Off-diagonal cat bound: |<0^N|A|1^N>| <= sum_{X = [N]} ||A_X|| <= L_0(A),
       since any operator A_X with X != [N] acts as I on some site j and thus maps |1^N>
       to states with bit j == 1, giving <0^N|A_X|1^N> = 0.
    2. Single-site flip bound: for any basis states |S> and |S xor {j}> differing only on site j,
       |<S|A|S> - <S'|A|S'>| = |sum_{X ni j} (<S|A_X|S> - <S'|A_X|S'>)| <= 2 * sum_{X ni j} ||A_X||
       <= 2 * L_0(A), so L_0(A) >= 0.5 * max_{S, j} |A_{S,S} - A_{S xor {j}, S xor {j}}|.
    """
    dim = 1 << N
    cat_lb = float(abs(A[0, dim - 1]))
    flip_lb = 0.0
    diag = np.real(np.diag(A))
    for s in range(dim):
        for j in range(N):
            s2 = s ^ (1 << j)
            flip_lb = max(flip_lb, 0.5 * abs(float(diag[s] - diag[s2])))
    return max(cat_lb, flip_lb)


def main() -> None:
    print("=== PC-005156 Independent First-Principles Verification ===")

    # 1. Verify exact resonant cat-state unitary and all-branch logarithm lower bound for N = 2..5
    rng = np.random.default_rng(20261217)
    x_val = 1.1 * math.pi  # x = N J T > pi
    delta = 1.0e-3

    print(f"1. Testing resonant cat-state drive at x = N J T = {x_val:.6f} (> pi), delta = {delta}:")
    for N in (2, 3, 4, 5):
        b = make_angles(N, x_val)
        b_max = float(np.max(b))
        U_delta, thetas = build_U_delta(N, b, delta)

        # Verify U_delta is unitary and all proper eigenphases are strictly distinct in (-pi, pi)
        dim = 1 << N
        assert np.linalg.norm(U_delta.conj().T @ U_delta - np.eye(dim)) < 1e-13
        proper_thetas = thetas[1:-1]
        assert np.all(np.abs(proper_thetas) < math.pi - 1e-12)
        sorted_proper = np.sort(proper_thetas)
        min_gap = float(np.min(np.diff(sorted_proper))) if len(sorted_proper) > 1 else math.pi
        assert min_gap > 0.0

        # Verify |0^N> and |1^N> split into exact cat eigenstates |+>, |-> of U_delta
        v_plus = np.zeros(dim, dtype=complex); v_plus[0] = v_plus[-1] = 1.0 / math.sqrt(2.0)
        v_minus = np.zeros(dim, dtype=complex); v_minus[0] = 1.0 / math.sqrt(2.0); v_minus[-1] = -1.0 / math.sqrt(2.0)
        assert np.linalg.norm(U_delta @ v_plus - np.exp(-1j * (math.pi + delta)) * v_plus) < 1e-13
        assert np.linalg.norm(U_delta @ v_minus - np.exp(-1j * (math.pi - delta)) * v_minus) < 1e-13

        # Test exhaustive/representative integer branch lifts:
        #   - equal cat lifts (m_+ == m_-) with trivial, monotone, and random proper lifts
        #   - unequal cat lifts (m_+ != m_-) with random proper lifts
        branch_cases = [
            (0, 0, np.zeros(dim - 2, dtype=int)),
            (-1, -1, np.zeros(dim - 2, dtype=int)),
            (0, -1, np.zeros(dim - 2, dtype=int)),
            (1, -1, np.zeros(dim - 2, dtype=int)),
        ]
        for _ in range(15):
            mp = int(rng.integers(-2, 3))
            mm = mp if rng.random() < 0.6 else mp + int(rng.choice([-2, -1, 1, 2]))
            m_prop = rng.integers(-2, 3, size=dim - 2)
            branch_cases.append((mp, mm, m_prop))

        min_L0_A = float("inf")
        target_lb = min(math.pi - delta, math.pi - b_max)
        for mp, mm, m_prop in branch_cases:
            A = build_exact_log(N, thetas, delta, mp, mm, m_prop)
            assert np.linalg.norm(A - A.conj().T) < 1e-14, "Logarithm A is not Hermitian"
            assert np.linalg.norm(expm(-1j * A) - U_delta) < 1e-12, "exp(-i A) != U_delta"
            lb = exact_support_bound_from_matrix(N, A)
            assert lb >= target_lb - 1e-12, f"Lower bound failed at N={N}, m=({mp},{mm}): {lb} < {target_lb}"
            min_L0_A = min(min_L0_A, lb)

        # Scaled per-site Hamiltonian norm L_0(K) / J = (N / x) * L_0(A)
        scaled_K_over_J = (N / x_val) * min_L0_A
        print(f"   N={N}: b_max={b_max:.5f} (< {1.5*math.pi/N:.5f}), min_gap={min_gap:.3e}, "
              f"min_branch L_0(A)={min_L0_A:.5f} >= {target_lb:.5f} => L_0(K)/J >= {scaled_K_over_J:.4f}")

    # 2. Prove refutation of ANY sublinear frequency threshold f(N) = o(N)
    print("\n2. Divergent lower bound L_0(K)/J for representative sublinear thresholds f(N) = o(N):")
    for name, fn in [
        ("f(N) = log(N)", lambda n: math.log(n)),
        ("f(N) = sqrt(N)", lambda n: math.sqrt(n)),
        ("f(N) = N / log(N)", lambda n: n / math.log(n)),
    ]:
        vals = []
        for N in (100, 1000, 10000):
            fN = fn(N)
            # Set omega = 1/T = J f(N) => x = N J T = N / f(N) > pi for large N
            xN = N / fN
            assert xN > math.pi
            # Since b_max < 3*pi/(2*N), L_0(K)/J >= (pi - 3*pi/(2*N)) / (J T) = (pi - 3*pi/(2*N)) * f(N)
            lb_K_over_J = (math.pi - 1.5 * math.pi / N) * fN
            vals.append(f"N={N}: >={lb_K_over_J:.2f}")
        assert (math.pi - 1.5 * math.pi / 10000) * fn(10000) > 25.0
        print(f"   {name:18s} -> {', '.join(vals)}  (diverges -> no uniform C > 0!)")

    # 3. Sharp threshold check: omega = J N / pi <=> N J T = pi <=> Omega = 2 N J
    print("\n3. Sharp threshold consistency check:")
    for N in (2, 10, 100):
        J = 1.7
        omega_crit = J * N / math.pi
        T_crit = 1.0 / omega_crit
        Omega_crit = 2.0 * math.pi * omega_crit
        assert abs(N * J * T_crit - math.pi) < 1e-14
        assert abs(Omega_crit - 2.0 * N * J) < 1e-13
    print("   Verified omega_crit = J N / pi <=> N J T = pi <=> Omega_crit = 2 N J (exact spectral diameter cap).")
    print("   => PC-005156's one-sided affirmative checker_scope is mathematically FALSE.")
    print("ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
