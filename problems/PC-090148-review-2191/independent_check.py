"""Independent from-scratch verification for PC-90148 (#2191) review."""
import hashlib
import json
import math
import time
from itertools import combinations, permutations, product
from pathlib import Path

import sympy as sp


def assert_zero(expr, msg=""):
    if isinstance(expr, sp.MatrixBase):
        for entry in expr:
            assert_zero(entry, msg)
    else:
        val = sp.simplify(sp.expand(expr))
        if val != 0:
            raise AssertionError(f"Nonzero residual ({msg}): {val}")


def schmidt_rank_one(M):
    """Check that 4x4 matrix M = U (x) V by verifying 2x2 block SVD / rank-1 reshape."""
    # Reshape M_{ab, cd} -> R_{(a,c), (b,d)} of size 4x4; M = U (x) V iff rank(R) == 1.
    R = sp.zeros(4, 4)
    for a in range(2):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    R[2 * a + c, 2 * b + d] = sp.simplify(M[2 * a + b, 2 * c + d])
    # Rank 1 iff all 2x2 minors vanish and R != 0.
    if R.is_zero_matrix:
        return False
    for r1, r2 in combinations(range(4), 2):
        for c1, c2 in combinations(range(4), 2):
            minor = R[r1, c1] * R[r2, c2] - R[r1, c2] * R[r2, c1]
            if sp.simplify(minor) != 0:
                return False
    return True


def check_d4_positive_control():
    """Positive control: d=4 (two qubits) 5 iso-entangled MUBs and transitive A_5."""
    print("[1/4] Positive control at d=4 (Czartowski et al., Appendix A)...", flush=True)
    I = sp.I
    s5 = sp.sqrt(5)

    # Standard 2-qubit MUBs (Eqs. A1-A5 of Czartowski et al.)
    raw_bases = [
        [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
        [[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]],
        [[1, I, I, -1], [1, -I, I, 1], [1, I, -I, 1], [1, -I, -I, -1]],
        [[1, I, -1, I], [1, -I, -1, -I], [1, -I, 1, I], [1, I, 1, -I]],
        [[1, 1, -I, I], [1, 1, I, -I], [1, -1, -I, -I], [1, -1, I, I]],
    ]
    bases_std = []
    for b in raw_bases:
        vecs = []
        for v in b:
            vec = sp.Matrix(v)
            norm = sp.sqrt((vec.H * vec)[0])
            vecs.append(vec / norm)
        bases_std.append(vecs)

    # Verify standard MUBs
    for b1 in range(5):
        for b2 in range(b1, 5):
            for i in range(4):
                for j in range(4):
                    ov = sp.expand(abs((bases_std[b1][i].H * bases_std[b2][j])[0]) ** 2)
                    expected = (1 if i == j else 0) if b1 == b2 else sp.Rational(1, 4)
                    assert ov == expected, f"MUB check failed at ({b1},{b2},{i},{j}): {ov}"

    # Generators of H_sym ~ A_5 (Eq. A7)
    h1 = sp.Matrix([
        [-1, 1, -I, -I],
        [1, -1, -I, -I],
        [I, I, 1, -1],
        [I, I, -1, 1],
    ]) / 2
    h2 = sp.Matrix([
        [I, I, I, I],
        [-1, 1, -1, 1],
        [-1, -1, 1, 1],
        [-I, I, I, -I],
    ]) / 2
    assert_zero(h1.H * h1 - sp.eye(4), "h1 unitary")
    assert_zero(h2.H * h2 - sp.eye(4), "h2 unitary")

    # Generate projective group H_proj <= PU(4)
    import numpy as np

    h1_np = np.array(h1.tolist(), dtype=complex)
    h2_np = np.array(h2.tolist(), dtype=complex)
    proj_elems = [np.eye(4, dtype=complex)]
    queue = [0]

    def find_elem(M_np):
        for idx, E in enumerate(proj_elems):
            if abs(np.trace(M_np.conj().T @ E)) > 4.0 - 1e-7:
                return idx
        return -1

    while queue:
        cur = queue.pop(0)
        for gen_np in (h1_np, h2_np):
            nxt_np = proj_elems[cur] @ gen_np
            if find_elem(nxt_np) == -1:
                proj_elems.append(nxt_np)
                queue.append(len(proj_elems) - 1)
                if len(proj_elems) > 100:
                    raise RuntimeError("H_proj exceeded expected size 60")

    assert len(proj_elems) == 60, f"Expected |A_5|=60, got {len(proj_elems)}"

    # Verify Eq. (1) and Eq. (2) on all 60 elements of A_5 acting on the 20 MUB rays
    rays_std_np = [np.array(v.tolist(), dtype=complex).flatten() for b in bases_std for v in b]

    def ray_index(v_np):
        overlaps = [abs(np.vdot(v_np, r)) ** 2 for r in rays_std_np]
        idx = int(np.argmax(overlaps))
        assert abs(overlaps[idx] - 1.0) < 1e-9, f"Not a MUB ray: max ov {overlaps[idx]}"
        return idx

    sum_tr2 = 0.0
    perms = []
    order5_count = 0
    for E_np in proj_elems:
        # Normalize E_np to unitary
        U = E_np / np.linalg.det(E_np) ** (1 / 4)
        p = [ray_index(U @ r) for r in rays_std_np]
        assert len(set(p)) == 20
        perms.append(p)
        f = sum(1 for i in range(20) if p[i] == i)
        # Basis permutation: basis b is {4b, 4b+1, 4b+2, 4b+3}
        b_perm = [p[4 * b] // 4 for b in range(5)]
        assert len(set(b_perm)) == 5
        b_fix = sum(1 for b in range(5) if b_perm[b] == b)
        tr2 = abs(np.trace(U)) ** 2
        assert abs(tr2 - (1 + f - b_fix)) < 1e-8, f"Eq(1) mismatch: {tr2} vs {1+f-b_fix}"
        sum_tr2 += tr2
        # Check order-5 elements
        p5 = p
        for _ in range(4):
            p5 = [p[x] for x in p5]
        if p != list(range(20)) and p5 == list(range(20)):
            order5_count += 1
            assert f == 0 and b_fix == 0 and abs(tr2 - 1.0) < 1e-8

    assert order5_count == 24  # A_5 has 24 five-cycles
    assert abs(sum_tr2 / 60.0 - 1.0) < 1e-8  # Irreducible: dim End_G(C^4) = 1
    # Transitivity on 20 rays
    orbit = {p[0] for p in perms}
    assert len(orbit) == 20

    # Global unitary T from Czartowski et al. Eq. (A9)
    T = sp.Matrix([
        [-(s5 + 1) * I - 3 * s5 + 7, (s5 - 1) * I + 3 * s5 + 7, (s5 - 1) * I + 3 * s5 + 7, (-3 * s5 + 7) * I + s5 + 1],
        [10 * I, 10, -10, 10],
        [-8 * I + 6, 6 * I + 8, -6 * I - 8, -6 * I - 8],
        [(s5 - 1) * I + 3 * s5 + 7, -(s5 + 1) * I - 3 * s5 + 7, -(s5 + 1) * I - 3 * s5 + 7, (3 * s5 + 7) * I - s5 + 1],
    ]) / 20
    assert_zero(T.H * T - sp.eye(4), "T unitary")

    # Verify T H_sym T^dagger consists of exact tensor products U (x) V
    assert schmidt_rank_one(T * h1 * T.H), "T h1 T^H must be local U (x) V"
    assert schmidt_rank_one(T * h2 * T.H), "T h2 T^H must be local U (x) V"

    # Verify transformed 20 MUB vectors are iso-entangled with purity 4/5 = (2+2)/(4+1)
    purities = set()
    for b in bases_std:
        for v in b:
            w = T * v
            M = sp.Matrix([[w[0], w[1]], [w[2], w[3]]])
            R = M * M.H
            purities.add(sp.expand((R * R).trace()))
    assert purities == {sp.Rational(4, 5)}, f"Unexpected d=4 purities: {purities}"
    print("    d=4 positive control passed: |A_5|=60 transitive, local U(x)V, purity=4/5, Eq(1)&(2) exact.", flush=True)


def check_five_cycles_and_a6():
    """Part 2: Five-cycle trace-norm arithmetic and A_6 permutation structure."""
    print("[2/4] Auditing five-cycle trace-squared norms and A_6 structure...", flush=True)
    zeta = sp.exp(2 * sp.I * sp.pi / 5)
    vals = set()
    for a, b, c in product(range(5), repeat=3):
        tr2 = sp.simplify(abs(zeta ** a + zeta ** b + zeta ** c) ** 2)
        vals.add(sp.nsimplify(tr2))
    expected_vals = {
        sp.Integer(9),
        4 + sp.sqrt(5),
        4 - sp.sqrt(5),
        (3 + sp.sqrt(5)) / 2,
        (3 - sp.sqrt(5)) / 2,
    }
    assert vals == expected_vals, f"Unexpected 5-cycle |tr|^2 set: {vals}"

    int_products = set()
    for x, y in product(vals, repeat=2):
        if x == 9 and y == 9:
            continue
        prod_xy = sp.simplify(x * y)
        if prod_xy.is_rational:
            int_products.add(prod_xy)
    assert int_products == {sp.Integer(1), sp.Integer(11)}, f"Unexpected rational products: {int_products}"

    # Verify A_6 combinatorics independently using permutation composition (right-to-left)
    def compose(p, q):
        return tuple(p[q[i]] for i in range(6))

    def power(p, k):
        res = tuple(range(6))
        for _ in range(k):
            res = compose(res, p)
        return res

    def inv(p):
        res = [0] * 6
        for i, v in enumerate(p):
            res[v] = i
        return tuple(res)

    def is_even(p):
        return sum(1 for i in range(6) for j in range(i + 1, 6) if p[i] > p[j]) % 2 == 0

    A6 = {p for p in permutations(range(6)) if is_even(p)}
    assert len(A6) == 360

    def from_cycles(*cycles):
        arr = list(range(6))
        for cyc in cycles:
            for k in range(len(cyc)):
                arr[cyc[k]] = cyc[(k + 1) % len(cyc)]
        return tuple(arr)

    X = from_cycles((0, 1, 2))
    Z = from_cycles((3, 4, 5))
    R = from_cycles((0, 3), (1, 4, 2, 5))
    W = from_cycles((0, 3), (1, 2))
    ID = tuple(range(6))

    assert {X, Z, R, W} <= A6
    assert compose(R, compose(X, inv(R))) == Z
    assert compose(R, compose(Z, inv(R))) == inv(X)
    assert power(R, 2) != ID and power(R, 4) == ID
    assert power(W, 2) == ID
    assert compose(W, compose(R, inv(W))) == inv(R)
    assert power(compose(W, X), 3) == ID and compose(W, X) != ID
    assert power(compose(W, compose(X, Z)), 5) == ID and compose(W, compose(X, Z)) != ID

    P = {compose(power(X, i), power(Z, j)) for i in range(3) for j in range(3)}
    assert len(P) == 9
    # All order-3 elements in A6 are conjugate into P
    order3 = {g for g in A6 if g != ID and power(g, 3) == ID}
    assert len(order3) == 80
    conj_P = {compose(g, compose(p, inv(g))) for g in A6 for p in P if p != ID}
    assert order3 == conj_P

    # Partition stabilizer N_A6(P)
    def part(p):
        return frozenset({frozenset(p[:3]), frozenset(p[3:])})

    base_part = part(ID)
    all_parts = {part(g) for g in A6}
    assert len(all_parts) == 10
    N_P = {g for g in A6 if all(compose(g, compose(p, inv(g))) in P for p in P)}
    PR = {compose(p, power(R, k)) for p in P for k in range(4)}
    assert N_P == PR and len(N_P) == 36
    assert N_P == {g for g in A6 if part(g) == base_part}
    assert W not in N_P
    # P acts regularly on the 9 non-base partitions
    for pt in all_parts - {base_part}:
        orb = {frozenset({frozenset(p[x] for x in blk) for blk in pt}) for p in P}
        assert len(orb) == 9
    print("    5-cycle norms & A_6 combinatorics verified (360 elems, 80 order-3 elems in conj(P), N(P)=36).", flush=True)


def check_valentiner_and_compressions():
    """Part 3: Realize 3.A_6 <= SU(3) with |proj|=360, verify eigenspace E, H, and compressions."""
    print("[3/4] Checking 3.A_6 <= SU(3) closure, eigenspace E, reflection H, and compressions...", flush=True)
    import numpy as np

    I = sp.I
    s3 = sp.sqrt(3)
    s5 = sp.sqrt(5)
    s6 = sp.sqrt(6)
    omega = (-1 + I * s3) / 2

    X = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    Z_plus = sp.diag(1, omega, omega ** 2)

    def make_F(s):
        return sp.Matrix(3, 3, lambda j, k: omega ** (s * j * k) / s3)

    C = sp.sqrt((3 + s3) / 6)
    S = C * (s3 - 1) / sp.sqrt(2)
    # Basis (+, -, o)
    U_basis = sp.Matrix([
        [C, -S, 0],
        [S / sp.sqrt(2), C / sp.sqrt(2), 1 / sp.sqrt(2)],
        [S / sp.sqrt(2), C / sp.sqrt(2), -1 / sp.sqrt(2)],
    ])
    assert_zero(U_basis.H * U_basis - sp.eye(3), "U_basis unitary")

    for s in (1, -1):
        Z_s = Z_plus if s == 1 else Z_plus.conjugate()
        F_s = make_F(s)
        R_s = F_s / (s * I)
        assert_zero(R_s.trace() - 1, f"tr(R_{s}) = 1")
        assert_zero(R_s * X * R_s.H - Z_s, f"R X R^-1 = Z (s={s})")
        assert_zero(R_s * Z_s * R_s.H - X.H, f"R Z R^-1 = X^-1 (s={s})")
        assert_zero(Z_s * X - (omega ** s) * X * Z_s, f"ZX = w^s XZ (s={s})")
        assert_zero(U_basis.H * F_s * U_basis - sp.diag(1, -1, s * I), f"F_{s} diag")

        # Express X, Z_s, R_s in (+,-,o) basis (expand without slow nested-radical simplify)
        X_e = (U_basis.H * X * U_basis).applyfunc(sp.expand)
        Z_e = (U_basis.H * Z_s * U_basis).applyfunc(sp.expand)
        R_e = (U_basis.H * R_s * U_basis).applyfunc(sp.expand)
        assert_zero(X_e[2, 2] + sp.Rational(1, 2), "X_oo = -1/2")
        assert_zero(X_e[0, 1] - s6 / 4, "X_{+-} = sqrt(6)/4")
        assert_zero(X_e[1, 0] - s6 / 4, "X_{-+} = sqrt(6)/4")

        for j in (1, -1):
            alpha = (1 + I * j * s5) / s6
            W_j = sp.Matrix([[0, alpha, 0], [alpha.conjugate(), 0, 0], [0, 0, 1]])
            assert_zero(W_j * W_j - sp.eye(3), "W_j^2 = I")
            assert_zero(W_j * R_e * W_j.H - R_e.H, "W R W^-1 = R^-1")
            assert_zero((W_j * X_e).trace(), "tr(W_j X) = 0")
            tr_wxz = (W_j * X_e * Z_e).trace()
            assert_zero(sp.simplify(tr_wxz * tr_wxz.conjugate()) - (3 - s * j * s5) / 2, "|tr(WXZ)|^2")

            # Verify projective closure of <X_e, Z_e, R_e, W_j> has size exactly 360 (= |A_6|)
            gens_np = [np.array(M.tolist(), dtype=complex) for M in (X_e, Z_e, R_e, W_j)]
            grp = [np.eye(3, dtype=complex)]
            q = [0]
            while q:
                idx = q.pop(0)
                for g in gens_np:
                    cand = grp[idx] @ g
                    if not any(abs(np.trace(cand.conj().T @ e)) > 3.0 - 1e-7 for e in grp):
                        grp.append(cand)
                        q.append(len(grp) - 1)
                        if len(grp) > 400:
                            raise RuntimeError("Valentiner closure exceeded 360")
            assert len(grp) == 360, f"Expected |3.A_6/Z| = 360, got {len(grp)} for (s={s}, j={j})"

    # Now check 9D eigenspace E, reflection H, and compressions for e in (+1, -1)
    R_plus_eig = sp.diag(-I, I, 1)
    X_e = (U_basis.H * X * U_basis).applyfunc(sp.expand)
    Z1_e = (U_basis.H * Z_plus * U_basis).applyfunc(sp.expand)
    for e in (1, -1):
        Re_eig = sp.diag(-e * I, e * I, 1)
        R9 = sp.kronecker_product(R_plus_eig, Re_eig)
        # Find 1-eigenspace vectors of R9 automatically from diagonal entries == 1
        indices = [idx for idx in range(9) if sp.simplify(R9[idx, idx] - 1) == 0]
        expected_idx = [1, 3, 8] if e == 1 else [0, 4, 8]
        assert indices == expected_idx, f"1-eigenspace indices {indices} vs {expected_idx}"
        E_proj = sp.eye(9)[:, indices]
        assert_zero(E_proj.H * R9 * E_proj - sp.eye(3), "R9|_E = I_3")

        for j in (1, -1):
            a1 = (1 + I * j * s5) / s6
            a2 = (1 - I * e * j * s5) / s6
            W1 = sp.Matrix([[0, a1, 0], [a1.conjugate(), 0, 0], [0, 0, 1]])
            W2 = sp.Matrix([[0, a2, 0], [a2.conjugate(), 0, 0], [0, 0, 1]])
            H_comp = E_proj.H * sp.kronecker_product(W1, W2) * E_proj
            h = (-2 + I * j * s5) / 3
            H_exp = sp.Matrix([[0, h, 0], [h.conjugate(), 0, 0], [0, 0, 1]])
            assert_zero(H_comp - H_exp, f"H compression (e={e}, j={j})")

        Ze_e = Z1_e if e == 1 else Z1_e.conjugate()
        T1_comp = E_proj.H * sp.kronecker_product(X_e, X_e) * E_proj
        T2_comp = E_proj.H * sp.kronecker_product(X_e * Z1_e, X_e * Ze_e) * E_proj
        if e == 1:
            A = sp.Matrix([[-1, 3, 0], [3, -1, 0], [0, 0, 2]])
            B = sp.Matrix([[0, 0, -1], [0, 0, -1], [-1, -1, 0]])
            ell, eta = s6, omega ** 2
        else:
            A = sp.Matrix([[2, 3, 3], [3, 2, 3], [3, 3, 2]])
            B = sp.Matrix([[1, 0, -1], [0, -1, 1], [-1, 1, 0]])
            ell, eta = s3, sp.Integer(1)
        assert_zero(8 * T1_comp - (A + ell * B), f"T1 compression (e={e})")
        assert_zero(8 * T2_comp - eta * (A - ell * B), f"T2 compression (e={e})")
    print("    All 3.A_6 closures (=360), eigenspaces, H, and compressions verified.", flush=True)


def check_certificates_symbolically():
    """Part 4: Independently verify all 8 Nullstellensatz identities via SymPy Poly expansion."""
    print("[4/4] Symbolically expanding all 8 Nullstellensatz identities in Q[vars]...", flush=True)
    cert_path = Path("cert.json")
    raw = cert_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    assert sha == "661ff2b7ed8924845dd8821a91a5644b305555db44294ef7740e912f14234e0d", f"SHA mismatch: {sha}"
    rows = json.loads(raw.decode())
    assert len(rows) == 8
    seen = set()

    x, y, u, v = sp.symbols("x y u v", real=True)
    r5 = sp.I * sp.sqrt(5)
    h = (-2 + r5) / 3

    for row in rows:
        e, delta, zero, C, terms = row
        assert (e, delta, zero) not in seen
        seen.add((e, delta, zero))
        assert abs(e) == 1 and abs(delta) == 1 and zero in (0, 1) and C > 0 and terms

        if e == 1:
            ell = sp.sqrt(6)
            k = ell
            A = sp.Matrix([[-1, 3, 0], [3, -1, 0], [0, 0, 2]])
            B = sp.Matrix([[0, 0, -1], [0, 0, -1], [-1, -1, 0]])
        else:
            ell = sp.sqrt(3)
            k = sp.Integer(1)
            A = sp.Matrix([[2, 3, 3], [3, 2, 3], [3, 3, 2]])
            B = sp.Matrix([[1, 0, -1], [0, -1, 1], [-1, 1, 0]])

        H = sp.Matrix([[0, h, 0], [h.conjugate(), 0, 0], [0, 0, 1]])
        if zero:
            z = sp.Matrix([1, u + r5 * v, 0])
            vars_tuple = (u, v)
        else:
            z = sp.Matrix([x + r5 * y, u + r5 * v, k])
            vars_tuple = (x, y, u, v)

        def sq(w):
            return sp.expand(w * w.conjugate())

        N = (z.H * z)[0]
        g = (z.H * A * H * z)[0]
        t = (z.H * B * H * z)[0]
        F_exprs = [
            (z.H * A * z)[0],
            (z.H * B * z)[0] / k,
            3 * (z.H * H * z)[0] - delta * N,
            5 * sum(sq(zi) ** 2 for zi in z) - 3 * N ** 2,
            9 * (sq(g) + (ell ** 2) * sq(t)) - 64 * N ** 2,
            9 * (g * t.conjugate() + t * g.conjugate()) / k,
        ]
        F_polys = [sp.Poly(sp.expand(expr), *vars_tuple, domain=sp.QQ) for expr in F_exprs]

        # Accumulate sum M_j F_j directly in exact polynomial ring QQ[vars]
        acc = sp.Poly(0, *vars_tuple, domain=sp.QQ)
        max_deg = 0
        for term in terms:
            j, *exps, coeff = term
            assert len(exps) == len(vars_tuple)
            assert 0 <= j < 6 and min(exps) >= 0 and coeff != 0
            mon = sp.Integer(coeff)
            for var, ex in zip(vars_tuple, exps):
                mon *= var ** ex
            term_poly = sp.Poly(mon, *vars_tuple, domain=sp.QQ) * F_polys[j]
            if term_poly != 0:
                max_deg = max(max_deg, term_poly.total_degree())
            acc += term_poly

        residual = acc - sp.Poly(C, *vars_tuple, domain=sp.QQ)
        assert residual.is_zero, f"Identity failed for {(e, delta, zero)}: residual={residual}"
        print(f"    Case (e={e:+d}, delta={delta:+d}, zero={zero}): exact Poly residual == 0 (deg <= {max_deg}, C={C})")

    assert seen == set(product((1, -1), (1, -1), (0, 1)))

    # Independently verify binomial unisolvence matrix determinant == 1 for (n=2, D=5) and (n=4, D=7)
    def simplex_pts(n, d):
        if n == 0:
            return [()]
        pts = []
        for a in range(d + 1):
            for tail in simplex_pts(n - 1, d - a):
                pts.append((a, *tail))
        return pts

    for n, D in [(2, 5), (4, 7)]:
        pts = sorted(simplex_pts(n, D), key=lambda p: (sum(p), p))
        M_rows = []
        for p in pts:
            row_vals = []
            for m in pts:
                val = 1
                for pi, mi in zip(p, m):
                    val *= math.comb(pi, mi)
                row_vals.append(val)
            M_rows.append(row_vals)
        # Check unit lower triangularity
        for i in range(len(pts)):
            assert M_rows[i][i] == 1
            for j in range(i + 1, len(pts)):
                assert M_rows[i][j] == 0
        print(f"    Simplex unisolvence verified for (n={n}, D={D}): {len(pts)}x{len(pts)} unit lower triangular.")


def main():
    t0 = time.time()
    check_d4_positive_control()
    check_five_cycles_and_a6()
    check_valentiner_and_compressions()
    check_certificates_symbolically()
    dt = time.time() - t0
    print(f"ALL INDEPENDENT CHECKS PASSED in {dt:.2f}s.")


if __name__ == "__main__":
    main()
