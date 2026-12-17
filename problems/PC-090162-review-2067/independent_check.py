"""Independent from-scratch verification for PC-90162 solution (#2067)."""
from fractions import Fraction
import math
import random
import time
import numpy as np
from scipy.optimize import minimize


def target_dk(k: int) -> int:
    return (5**k + 3**k) // 2 - (k % 2)


def target_sk(k: int) -> int:
    if k % 2 == 1:
        return (3 * 5**k + 3**k - 6) // 4
    return (3 * 5**k - 3**k + 2) // 4


def f_star_sign(t: int) -> int:
    w = t.bit_count()
    return -1 if ((w * (w - 1)) // 2) % 2 else 1


# ---------------------------------------------------------------------------
# 1. Direct 2^k x 2^k Hilbert-space matrix trace check (definition in #1833)
# ---------------------------------------------------------------------------

def pauli_matrix_from_bits(k: int, x: int, z: int) -> np.ndarray:
    """Construct Hermitian Pauli P(x, z) = bigotimes_i (i^{x_i z_i} X^{x_i} Z^{z_i})."""
    # Qubit 0 is MSB or LSB; consistency across P and Q is all that matters.
    I2 = np.array([[1, 0], [0, 1]], dtype=complex)
    X2 = np.array([[0, 1], [1, 0]], dtype=complex)
    Z2 = np.array([[1, 0], [0, -1]], dtype=complex)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    mat = np.array([[1.0 + 0j]])
    for q in range(k):
        xb = (x >> q) & 1
        zb = (z >> q) & 1
        if xb == 0 and zb == 0:
            op = I2
        elif xb == 1 and zb == 0:
            op = X2
        elif xb == 0 and zb == 1:
            op = Z2
        else:
            op = Y2
        mat = np.kron(op, mat)
    return mat


def direct_matrix_score(k: int, U: np.ndarray) -> float:
    """Evaluate S_k(U) literally from Tr(Q U P U^dag) / 2^k for k <= 5."""
    n = 1 << k
    U_dag = U.conj().T
    Q_mats = []
    Q_weights = []
    P_mats = []
    for qx in range(n):
        for qz in range(n):
            wt = (qx | qz).bit_count()
            mat = pauli_matrix_from_bits(k, qx, qz)
            Q_mats.append(mat)
            Q_weights.append(3.0 ** (k - wt))
            if (qx | qz) == (n - 1):
                P_mats.append(mat)

    Q_stack = np.stack(Q_mats, axis=0)          # (4^k, n, n)
    W_q = np.array(Q_weights, dtype=np.float64) # (4^k,)
    P_stack = np.stack(P_mats, axis=0)          # (3^k, n, n)
    UPU_stack = U[None, :, :] @ P_stack @ U_dag[None, :, :]
    R = np.einsum("qij,pji->pq", Q_stack, UPU_stack) / float(n)
    assert np.max(np.abs(R.imag)) < 1e-10
    return float(np.sum((R.real ** 2) * W_q[None, :]))


def build_C_theta(k: int, theta: float) -> np.ndarray:
    n = 1 << k
    X_all = pauli_matrix_from_bits(k, n - 1, 0)
    return math.cos(theta / 2.0) * np.eye(n, dtype=complex) + 1j * math.sin(theta / 2.0) * X_all


def build_Pi_L(k: int) -> np.ndarray:
    n = 1 << k
    mask = n - 1
    P = np.zeros((n, n), dtype=complex)
    for t in range(n):
        lt = t ^ mask if (t.bit_count() % 2 == 1) else t
        P[lt, t] = 1.0
    return P


def run_direct_matrix_checks():
    print("=== 1. Direct 2^k x 2^k Matrix Trace Checks ===")
    rng = np.random.default_rng(2026)
    for k in (3, 4, 5):
        n = 1 << k
        f_star = np.array([f_star_sign(t) for t in range(n)], dtype=complex)
        D_star = np.diag(f_star)
        f_rand = np.exp(1j * rng.uniform(0, 2 * np.pi, size=n))
        D_rand = np.diag(f_rand)

        # Check theta = 0, 0.73, pi/2
        s_star_0 = direct_matrix_score(k, D_star)
        s_star_pi2 = direct_matrix_score(k, build_C_theta(k, math.pi / 2) @ D_star)
        assert abs(s_star_0 - target_dk(k)) < 1e-9
        assert abs(s_star_pi2 - target_sk(k)) < 1e-9

        s_rand_0 = direct_matrix_score(k, D_rand)
        s_rand_pi2 = direct_matrix_score(k, build_C_theta(k, math.pi / 2) @ D_rand)
        assert s_rand_0 < target_dk(k) - 1e-6
        assert s_rand_pi2 < target_sk(k) - 1e-6

        for theta in (0.37, math.pi / 4, 1.91):
            C_th = build_C_theta(k, theta)
            s_star_th = direct_matrix_score(k, C_th @ D_star)
            expected_star = (math.cos(theta) ** 2) * target_dk(k) + (math.sin(theta) ** 2) * target_sk(k)
            assert abs(s_star_th - expected_star) < 1e-9

            s_rand_th = direct_matrix_score(k, C_th @ D_rand)
            expected_rand = (math.cos(theta) ** 2) * s_rand_0 + (math.sin(theta) ** 2) * s_rand_pi2
            assert abs(s_rand_th - expected_rand) < 1e-9
            assert s_rand_th < expected_star - 1e-6

        if k == 4:
            PiL = build_Pi_L(k)
            s_par_star = direct_matrix_score(k, PiL @ D_star)
            s_par_rand = direct_matrix_score(k, PiL @ D_rand)
            assert abs(s_par_star - target_sk(k)) < 1e-9
            assert s_par_rand < target_sk(k) - 1e-6
            # General Haar-random unitary at k=4 stays <= s_4
            Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
            Q_mat, R_mat = np.linalg.qr(Z)
            d_diag = np.diag(R_mat)
            U_haar = Q_mat * (d_diag / np.abs(d_diag))
            s_haar = direct_matrix_score(k, U_haar)
            assert s_haar < target_sk(k)
            print(f"  k={k}: matrix trace verified (dk={s_star_0:.1f}, sk={s_star_pi2:.1f}, "
                  f"Pi_L={s_par_star:.1f}, Haar={s_haar:.2f} < {target_sk(k)})")
        else:
            print(f"  k={k}: matrix trace verified (dk={s_star_0:.1f}, sk={s_star_pi2:.1f}, "
                  f"rand_0={s_rand_0:.2f}, rand_pi2={s_rand_pi2:.2f})")


# ---------------------------------------------------------------------------
# 2. Exact integer/Fraction Walsh Pauli-propagation checks (k=3..8)
# ---------------------------------------------------------------------------

def c_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def c_conj_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    # conj(a) * b
    return (a[0] * b[0] + a[1] * b[1], a[0] * b[1] - a[1] * b[0])


def c_norm2(a: tuple[int, int]) -> int:
    return a[0] * a[0] + a[1] * a[1]


def int_fwht(vec: list[tuple[int, int]]) -> list[tuple[int, int]]:
    out = list(vec)
    n = len(out)
    h = 1
    while h < n:
        for i in range(0, n, 2 * h):
            for j in range(i, i + h):
                ur, ui = out[j]
                vr, vi = out[j + h]
                out[j] = (ur + vr, ui + vi)
                out[j + h] = (ur - vr, ui - vi)
        h *= 2
    return out


def exact_pauli_scores(k: int, f_gauss: list[tuple[int, int]], c_a: int = 1, c_b: int = 0):
    """
    Exact score of C_theta D_f and (if even k) Pi_L D_f using arbitrary-precision integers & Fraction.
    f_gauss[t] are exact integer pairs (re, im) of constant norm^2.
    C_theta = (c_a I + i c_b X^k) / sqrt(c_a^2 + c_b^2), so
    cos(theta) = (c_a^2 - c_b^2)/(c_a^2 + c_b^2), sin(theta) = 2 c_a c_b / (c_a^2 + c_b^2).
    """
    n = 1 << k
    mask = n - 1
    norm2 = c_norm2(f_gauss[0])
    assert norm2 > 0 and all(c_norm2(z) == norm2 for z in f_gauss)
    denom_f = (norm2 ** 2) * (n ** 2)

    rot_norm = c_a * c_a + c_b * c_b
    cos2 = Fraction((c_a * c_a - c_b * c_b) ** 2, rot_norm * rot_norm)
    sin2 = Fraction(4 * c_a * c_a * c_b * c_b, rot_norm * rot_norm)
    assert cos2 + sin2 == 1

    sum_diag = 0
    sum_pi2 = 0
    sum_par = 0

    for x in range(n):
        hx = [c_conj_mul(f_gauss[t], f_gauss[t ^ x]) for t in range(n)]
        wh = int_fwht(hx)
        probs = [(r, c_norm2(v)) for r, v in enumerate(wh) if v != (0, 0)]
        assert sum(p for _, p in probs) == denom_f

        not_x = mask ^ x
        v_list = []
        sub = x
        while True:
            v_list.append(sub)
            if sub == 0:
                break
            sub = (sub - 1) & x

        for v in v_list:
            z = not_x | v
            for r, p in probs:
                y = z ^ r
                sum_diag += p * (3 ** (k - (x | y).bit_count()))
                x_out = x if (y.bit_count() % 2 == 0) else not_x
                sum_pi2 += p * (3 ** (k - (x_out | y).bit_count()))
                if k % 2 == 0:
                    lx = x if (x.bit_count() % 2 == 0) else not_x
                    ly = y if (y.bit_count() % 2 == 0) else (mask ^ y)
                    sum_par += p * (3 ** (k - (lx | ly).bit_count()))

    s_diag = Fraction(sum_diag, denom_f)
    s_pi2 = Fraction(sum_pi2, denom_f)
    s_theta = cos2 * s_diag + sin2 * s_pi2
    s_par = Fraction(sum_par, denom_f) if k % 2 == 0 else None
    return s_diag, s_pi2, s_theta, s_par


def run_exact_rational_checks():
    print("\n=== 2. Exact Integer/Fraction Pauli-Propagation Checks ===")
    rng = random.Random(90162)
    for k in range(3, 9):
        n = 1 << k
        mask = n - 1
        f_star = [(f_star_sign(t), 0) for t in range(n)]
        sd, sp2, sth, spar = exact_pauli_scores(k, f_star, c_a=2, c_b=1)
        assert sd == target_dk(k)
        assert sp2 == target_sk(k)
        assert sth == Fraction(9, 25) * target_dk(k) + Fraction(16, 25) * target_sk(k)
        if k % 2 == 0:
            assert spar == target_sk(k)

        # Non-Clifford local input phases a_i proportional to (3+4i), (4-3i), etc. (norm^2 = 25)
        alphas = [(3, 4), (4, -3), (0, 5), (-3, 4),
                  (3, -4), (-4, -3), (5, 0), (4, 3)]
        f_loc = []
        for t in range(n):
            val = f_star[t]
            for i in range(k):
                val = c_mul(val, alphas[i % len(alphas)] if ((t >> i) & 1) else (5, 0))
            f_loc.append(val)
        sd_l, sp2_l, sth_l, spar_l = exact_pauli_scores(k, f_loc, c_a=2, c_b=1)
        assert sd_l == target_dk(k) and sp2_l == target_sk(k) and sth_l == sth
        if k % 2 == 0:
            assert spar_l == target_sk(k)

        # Negative control 1: drop one CZ gate (flip sign if (t & 3) == 3)
        f_drop_cz = [(f_star[t][0] * (-1 if (t & 3) == 3 else 1), 0) for t in range(n)]
        sd_d, sp2_d, _, spar_d = exact_pauli_scores(k, f_drop_cz)
        assert sd_d < target_dk(k)
        if k == 4:
            # At k=4, the charging price equals 1/4, so dropping one CZ still attains s_4=449
            # for C_{pi/2} D_f (sharp boundary for k>=5 rigidity!), though not for D_f or Pi_L D_f.
            assert sp2_d == target_sk(k)
        else:
            assert sp2_d < target_sk(k)
        if k % 2 == 0:
            assert spar_d < target_sk(k)

        # Negative control 2: add a CCZ gate (flip sign if (t & 7) == 7)
        f_ccz = [(f_star[t][0] * (-1 if (t & 7) == 7 else 1), 0) for t in range(n)]
        sd_c, sp2_c, _, spar_c = exact_pauli_scores(k, f_ccz)
        assert sd_c < target_dk(k) and sp2_c < target_sk(k)
        if k % 2 == 0:
            assert spar_c < target_sk(k)

        # Even k >= 6: add output local phases b_i^{(Lt)_i}
        if k >= 6 and k % 2 == 0:
            betas = [(4, 3), (-3, 4), (0, -5), (3, 4),
                     (-4, 3), (5, 0), (3, -4), (-3, -4)]
            f_inout = []
            for t in range(n):
                lt = t ^ mask if (t.bit_count() % 2 == 1) else t
                val = f_loc[t]
                for i in range(k):
                    val = c_mul(val, betas[i % len(betas)] if ((lt >> i) & 1) else (5, 0))
                f_inout.append(val)
            sd_io, sp2_io, _, spar_io = exact_pauli_scores(k, f_inout)
            assert sd_io < target_dk(k) and sp2_io < target_sk(k)
            assert spar_io == target_sk(k)

        # Irregular Gaussian-integer phases
        choices = [(1, 2), (2, -1), (-1, 2), (-2, 1)]
        f_irreg = [rng.choice(choices) for _ in range(n)]
        sd_r, sp2_r, sth_r, spar_r = exact_pauli_scores(k, f_irreg, c_a=3, c_b=4)
        assert sd_r < target_dk(k) and sp2_r < target_sk(k)
        assert sth_r == Fraction(49, 625) * sd_r + Fraction(576, 625) * sp2_r
        if k % 2 == 0:
            assert spar_r < target_sk(k)

        print(f"  k={k}: exact checks passed (dk={sd}, sk={sp2}, dropCZ={sp2_d}, CCZ={sp2_c}, irreg={sp2_r})")


# ---------------------------------------------------------------------------
# 3. Fast Analytic-Gradient Adversarial Optimization (k=4, 5, 6, 7)
# ---------------------------------------------------------------------------

def fwht_last(a: np.ndarray) -> np.ndarray:
    h = 1
    n = a.shape[-1]
    res = a.copy()
    while h < n:
        res = res.reshape(-1, n // (2 * h), 2, h)
        u = res[..., 0, :]
        v = res[..., 1, :]
        res = np.concatenate([u + v, u - v], axis=-1)
        h *= 2
    return res.reshape(a.shape)


def build_weight_tables(k: int):
    """Precompute W_diag[x, r], W_pi2[x, r], W_par[x, r] independent of f."""
    n = 1 << k
    mask = n - 1
    idx = np.arange(n)
    pop = np.array([i.bit_count() for i in range(n)], dtype=np.int32)
    par = pop & 1

    W_diag = np.zeros((n, n), dtype=np.float64)
    W_pi2 = np.zeros((n, n), dtype=np.float64)
    W_par = np.zeros((n, n), dtype=np.float64) if k % 2 == 0 else None

    for x in range(n):
        not_x = mask ^ x
        v_arr = np.array([v for v in range(n) if (v & not_x) == 0], dtype=np.int32)
        z_arr = not_x | v_arr
        y = z_arr[:, None] ^ idx[None, :]  # (2^|x|, n)
        W_diag[x] = np.sum(3.0 ** (k - pop[x | y]), axis=0)

        y_odd = par[y]
        x_pi2 = np.where(y_odd, not_x, x)
        W_pi2[x] = np.sum(3.0 ** (k - pop[x_pi2 | y]), axis=0)

        if k % 2 == 0:
            lx = x if par[x] == 0 else not_x
            ly = np.where(y_odd, mask ^ y, y)
            W_par[x] = np.sum(3.0 ** (k - pop[lx | ly]), axis=0)

    return W_diag, W_pi2, W_par


def score_and_grad(k: int, phi: np.ndarray, W: np.ndarray):
    """Return (score, d_score / d_phi) via vectorized FWHT."""
    n = 1 << k
    idx = np.arange(n)
    f = np.exp(1j * phi)
    x_grid = idx[:, None]
    t_grid = idx[None, :]
    tx = t_grid ^ x_grid  # tx[x, t] = t ^ x

    h = np.conj(f[t_grid]) * f[tx]  # shape (n, n)
    A = fwht_last(h) / n
    Pr = A.real ** 2 + A.imag ** 2
    val = float(np.sum(W * Pr))

    # Gradient: d/d_phi_u = -2 * sum_x Im( h[x, u^x] * b[x, u^x] - h[x, u] * b[x, u] )
    b = fwht_last(W * np.conj(A)) / n
    hb = h * b  # shape (n, n)
    # Gather hb[x, u^x] for each x, u:
    hb_shifted = np.take_along_axis(hb, tx, axis=1)
    grad = -2.0 * np.sum(hb_shifted.imag - hb.imag, axis=0)
    return val, grad


def check_linear_residual(k: int, phi: np.ndarray) -> float:
    n = 1 << k
    f_star_phi = np.array([math.pi * ((i.bit_count() // 2) % 2) for i in range(n)])
    g = np.exp(1j * (phi - f_star_phi))
    g = g / g[0]
    singles = [g[1 << i] for i in range(k)]
    max_r = 0.0
    for t in range(n):
        pred = 1.0 + 0j
        for i in range(k):
            if (t >> i) & 1:
                pred *= singles[i]
        max_r = max(max_r, abs(g[t] - pred))
    return max_r


def check_par_residual(k: int, phi: np.ndarray) -> float:
    n = 1 << k
    mask = n - 1
    f_star_phi = np.array([math.pi * ((i.bit_count() // 2) % 2) for i in range(n)])
    g = np.exp(1j * (phi - f_star_phi))
    par = [i.bit_count() % 2 for i in range(n)]
    max_r = 0.0
    prod_val = g[0] * g[mask]
    for t in range(n):
        max_r = max(max_r, abs(g[t] * g[t ^ mask] - prod_val))
    for i in range(k):
        for j in range(i + 1, k):
            vals = {0: [], 1: []}
            for t in range(n):
                if ((t >> i) & 1) == 0 and ((t >> j) & 1) == 1:
                    vals[par[t]].append(g[t ^ (1 << i) ^ (1 << j)] / g[t])
            for b in (0, 1):
                for v in vals[b]:
                    max_r = max(max_r, abs(v - vals[b][0]))
    return max_r


def run_adversarial_optimization():
    print("\n=== 3. Analytic-Gradient Adversarial Optimization (All 2^k Phases) ===")
    rng = np.random.default_rng(777)

    # First verify analytic gradient against central finite differences at k=4
    W_d4, W_p4, _ = build_weight_tables(4)
    phi_test = rng.uniform(0, 2 * np.pi, size=16)
    _, grad_an = score_and_grad(4, phi_test, W_p4)
    eps = 1e-6
    grad_fd = np.zeros(16)
    for j in range(16):
        dp = np.zeros(16)
        dp[j] = eps
        v_plus, _ = score_and_grad(4, phi_test + dp, W_p4)
        v_minus, _ = score_and_grad(4, phi_test - dp, W_p4)
        grad_fd[j] = (v_plus - v_minus) / (2 * eps)
    max_grad_err = float(np.max(np.abs(grad_an - grad_fd)))
    assert max_grad_err < 1e-6
    print(f"  Analytic gradient verified against finite differences (max err = {max_grad_err:.2e})")

    for k in (4, 5, 6, 7):
        W_diag, W_pi2, W_par = build_weight_tables(k)
        theta = 0.7
        W_theta = (math.cos(theta) ** 2) * W_diag + (math.sin(theta) ** 2) * W_pi2
        target_th = (math.cos(theta) ** 2) * target_dk(k) + (math.sin(theta) ** 2) * target_sk(k)

        tasks = [
            ("diag", W_diag, target_dk(k), "linear"),
            ("pi/2", W_pi2, target_sk(k), "linear"),
            ("theta=0.7", W_theta, target_th, "linear"),
        ]
        if k % 2 == 0:
            tasks.append(("Pi_L", W_par, target_sk(k), "par"))

        n_starts = 12 if k <= 5 else (8 if k == 6 else 5)
        for name, W, targ, fam in tasks:
            best_val = -1e100
            hits = 0
            extra = 0
            for _ in range(n_starts):
                phi0 = rng.uniform(0, 2 * np.pi, size=1 << k)
                res = minimize(
                    lambda p: tuple(-x for x in score_and_grad(k, p, W)),
                    phi0,
                    jac=True,
                    method="L-BFGS-B",
                    options={"ftol": 1e-13, "gtol": 1e-8, "maxiter": 600},
                )
                val = -res.fun
                best_val = max(best_val, val)
                # Strict global bound check: never exceed target!
                assert val <= targ + 1e-7, f"VIOLATION at k={k} {name}: {val} > {targ}"
                if abs(val - targ) < 1e-4:
                    hits += 1
                    r = check_par_residual(k, res.x) if fam == "par" else check_linear_residual(k, res.x)
                    if r > 1e-3:
                        extra += 1
            if k == 4 and name == "pi/2":
                # Sharpness boundary: k=4 MUST have extra non-family maximizers for pi/2
                assert extra > 0
            elif k >= 5:
                # For k >= 5, no converged optimum may fall outside the classified family
                assert extra == 0, f"Unexpected non-family optimum at k={k} {name}!"
            print(f"  k={k} {name:9s}: best={best_val:.8f} (target={targ:.8f}), "
                  f"hits={hits}/{n_starts}, non_family={extra}")


# ---------------------------------------------------------------------------
# 4. Proof Lemma, Charging Inequality, and Large-k Combinatorial Checks
# ---------------------------------------------------------------------------

def run_lemma_and_boundary_checks():
    print("\n=== 4. Proof Lemmas, Charging Inequality & Large-k Identities ===")

    # 4a. Non-disjoint failure negative control for quadratic phase rule
    k = 5
    n = 1 << k
    f_star = [f_star_sign(t) for t in range(n)]
    # Pick non-disjoint x, s: x = 0b00011 (pair {0,1}), s = 0b00110 (pair {1,2})
    x, s = 3, 6
    H_nondisj = sum(f_star[t] * f_star[t ^ x] * f_star[t ^ s] * f_star[t ^ x ^ s] for t in range(n)) / n
    # For overlapping pairs (|x|=2, |s|=2, |x & s|=1), second difference is (-1)^{|x||s| - |x&s|} = -1,
    # whereas the disjoint-only formula (-1)^{|x||s|} gives +1.
    assert H_nondisj == -1.0 and ((-1) ** (x.bit_count() * s.bit_count())) == 1
    print("  Negative control: quadratic sign rule (-1)^{|x||s|} verified to require x & s == 0")

    # 4b. Verify f_*(t) == i^{|t|} (-i)^{|t| mod 2}
    for w in range(25):
        lhs = -1 if ((w * (w - 1)) // 2) % 2 else 1
        rhs = (1j ** w) * ((-1j) ** (w % 2))
        assert rhs.imag == 0 and int(round(rhs.real)) == lhs
    print("  Identity (-1)^C(|t|,2) == i^{|t|} (-i)^{|t| mod 2} verified for |t|=0..24")

    # 4c. Verify charging inequality 2^{-|s|}/(d-1) < 1/4 for all k=5..60
    assert Fraction(1, 2 * (3 - 1)) == Fraction(1, 4)  # k=4, |s|=1, d=3 tightness
    for k_val in range(5, 61):
        if k_val % 2 == 0:
            for s_sz in range(1, k_val - 2, 2):
                d = k_val - s_sz
                assert d % 2 == 1 and d >= 3
                assert Fraction(1, (1 << s_sz) * (d - 1)) < Fraction(1, 4)
    print("  Charging price < 1/4 verified for all 5 <= k <= 60 (and equality 1/4 at k=4)")

    # 4d. Verify Eq. (5) combinatorial sum == s_k for even k=2..20
    for k_val in range(2, 22, 2):
        total = 0
        for i in range(k_val + 1):
            li = i if i % 2 == 0 else k_val - i
            for j in range(k_val - i + 1):
                if i > 0 and j > 0:
                    if (i % 2 == 1 and j % 2 == 0) or (i % 2 == 0 and j % 2 == 1):
                        continue
                    if i % 2 == 1 and j % 2 == 1 and i + j != k_val:
                        continue
                lj = j if j % 2 == 0 else k_val - j
                sgn = -1 if (i == 0 and j % 2 == 1) else 1
                total += math.comb(k_val, i) * math.comb(k_val - i, j) * (2 ** (k_val + i - li - lj)) * sgn
        assert total == target_sk(k_val)
    print("  Eq. (5) combinatorial sum == s_k verified for all even k=2..20")


if __name__ == "__main__":
    t0 = time.time()
    run_direct_matrix_checks()
    run_exact_rational_checks()
    run_adversarial_optimization()
    run_lemma_and_boundary_checks()
    print(f"\nALL INDEPENDENT CHECKS PASSED in {time.time() - t0:.2f}s")
