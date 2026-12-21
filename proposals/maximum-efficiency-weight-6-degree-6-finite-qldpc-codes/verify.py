"""Finite CSS structure, logical witnesses and exact integer relaxations."""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
import time
import numpy as np


def build_bb_code(l: int, m: int, a_terms: list[tuple[int, int]], b_terms: list[tuple[int, int]]):
    N = l * m

    def poly_mat(terms):
        M = np.zeros((N, N), dtype=np.uint8)
        for i in range(l):
            for j in range(m):
                r = i * m + j
                for dx, dy in terms:
                    c = ((i + dx) % l) * m + ((j + dy) % m)
                    M[r, c] ^= 1
        return M

    A = poly_mat(a_terms)
    B = poly_mat(b_terms)
    HX = np.hstack([A, B])
    HZ = np.hstack([B.T, A.T])
    return HX, HZ


def gf2_rref(M: np.ndarray) -> tuple[np.ndarray, list[int]]:
    A = M.copy().astype(np.uint8)
    rows, cols = A.shape
    pivots: list[int] = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        mask = A[:, c] == 1
        mask[r] = False
        A[mask] ^= A[r]
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return A[:r], pivots


def in_rowspace_rref(rref: np.ndarray, pivots: list[int], vec: np.ndarray) -> bool:
    v = vec.copy().astype(np.uint8)
    for r, p in enumerate(pivots):
        if v[p]:
            v ^= rref[r]
    return not np.any(v)


def find_low_weight_x_logical(
    HX: np.ndarray,
    HZ: np.ndarray,
    hx_rref: np.ndarray,
    hx_pivs: list[int],
    target_w: int,
    max_trials: int = 80,
    seed: int = 42,
) -> list[int] | None:
    """Randomized information-set search over GF(2) to exhibit an explicit logical X witness."""
    n = HX.shape[1]
    rng = np.random.default_rng(seed)
    best: list[int] | None = None
    for _ in range(max_trials):
        perm = rng.permutation(n)
        inv_perm = np.empty(n, dtype=int)
        inv_perm[perm] = np.arange(n)
        HZp = HZ[:, perm]
        rref, pivs = gf2_rref(HZp)
        piv_set = set(pivs)
        free_cols = [c for c in range(n) if c not in piv_set]
        # Each free column yields a sparse nullspace vector of HZ
        for fc in free_cols:
            v_p = np.zeros(n, dtype=np.uint8)
            v_p[fc] = 1
            for r, pc in enumerate(pivs):
                if rref[r, fc]:
                    v_p[pc] = 1
            w = int(v_p.sum())
            if best is not None and w >= len(best):
                continue
            v = v_p[inv_perm]
            if not in_rowspace_rref(hx_rref, hx_pivs, v):
                best = sorted(np.nonzero(v)[0].tolist())
                if len(best) <= target_w:
                    return best
    return best


def verify_css_json(path: str):
    """Verify structural weight<=6, degree<=6, CSS orthogonality, k, and logical operator."""
    with open(path) as f:
        obj = json.load(f)
    n = int(obj["n"])
    hx_rows = obj["HX"]
    hz_rows = obj["HZ"]
    d = int(obj["d"])
    assert type(obj["n"]) is int and type(obj["d"]) is int and 1<=d<=n<=512
    assert all(type(i) is int and 0<=i<n for row in hx_rows+hz_rows for i in row)
    HX = np.zeros((len(hx_rows), n), dtype=np.uint8)
    HZ = np.zeros((len(hz_rows), n), dtype=np.uint8)
    for i, r in enumerate(hx_rows):
        assert 1 <= len(r) <= 6 and len(r) == len(set(r))
        HX[i, r] = 1
    for i, r in enumerate(hz_rows):
        assert 1 <= len(r) <= 6 and len(r) == len(set(r))
        HZ[i, r] = 1
    tot_deg = HX.sum(axis=0) + HZ.sum(axis=0)
    assert int(tot_deg.max()) <= 6, f"Max qubit degree {int(tot_deg.max())} > 6"
    assert np.all(((HX.astype(int) @ HZ.T.astype(int)) % 2) == 0), "CSS orthogonality failed"
    hx_rref, hx_pivs = gf2_rref(HX)
    hz_rref, hz_pivs = gf2_rref(HZ)
    k = n - len(hx_pivs) - len(hz_pivs)
    assert k >= 1
    supp = obj["logical"]["support"]
    ltype = obj["logical"]["type"]
    assert ltype in ("X","Z") and all(type(i) is int and 0<=i<n for i in supp)
    assert len(supp) == d and len(set(supp)) == d
    v = np.zeros(n, dtype=np.uint8)
    v[supp] = 1
    if ltype == "X":
        assert np.all(((HZ.astype(int) @ v.astype(int)) % 2) == 0)
        assert not in_rowspace_rref(hx_rref, hx_pivs, v)
    else:
        assert np.all(((HX.astype(int) @ v.astype(int)) % 2) == 0)
        assert not in_rowspace_rref(hz_rref, hz_pivs, v)
    eff = Fraction(k * d * d, n)
    print(f"[Candidate JSON] [[{n}, {k}, <= {d}]], maxdeg={int(tot_deg.max())}, witness only, kd^2/n <= {eff} ({float(eff):.4f})")


def quantum_singleton_max_eff(N: int) -> tuple[Fraction, int, int, int]:
    """Max kd^2/n over all 1 <= n <= N and k + 2(d - 1) <= n, k >= 1, d >= 1."""
    best = Fraction(0, 1)
    best_params = (1, 1, 1)
    for n in range(1, N + 1):
        for d in range(1, (n + 1) // 2 + 1):
            k = n - 2 * (d - 1)
            if k >= 1:
                eff = Fraction(k * d * d, n)
                if eff > best:
                    best = eff
                    best_params = (n, k, d)
    return best, *best_params


def quantum_hamming_nondeg_max_eff(N: int) -> tuple[Fraction, int, int, int]:
    """
    Nondegenerate quantum Hamming bound: 2^k * sum_{j=0}^{t} C(n, j) 3^j <= 2^n,
    where t = floor((d - 1) / 2). (Reference bound for pure/nondegenerate codes.)
    """
    best = Fraction(0, 1)
    best_params = (1, 1, 1)
    for n in range(1, N + 1):
        vol = 0
        for t in range(0, n // 2 + 1):
            vol += math.comb(n, t) * (3**t)
            if vol > (1 << n):
                break
            # Max k with 2^k * vol <= 2^n
            k = n - (vol - 1).bit_length()
            if k < 1:
                break
            # At fixed radius and k take the larger available distance.
            d = min(n,2*t+2)
            eff=Fraction(k*d*d,n)
            if eff>best: best,best_params=eff,(n,k,d)
    return best,*best_params

def locality(N):
    best=(Fraction(1),1,1,1)
    for n in range(1,N+1):
        for d in range(2,(n+1)//2+1):
            b=n-2*(d-1)-(n-d+1)//10
            k=b-b//10
            if k>0: best=max(best,(Fraction(k*d*d,n),n,k,d))
    return best

def css_ceiling(N):
    # Optimize d once for each classical length m and dimension k.
    from math import comb
    best=(Fraction(0),)
    for m in range(1,N+1):
        caps=[]
        V=0
        for w in range(m//2+1):
            V+=comb(m,w)
            caps.append((V,2*w*(m-w)))
        for k in range(max(1,2*m-N),m+1):
            n=2*m-k
            bound=m-k+1
            for V,B in caps:
                if V>1<<(m-k):
                    bound=min(bound,(B*V)//(m*(V-(1<<(m-k)))))
            best=max(best,(Fraction(k*bound**2,n),n,k,bound))
    return best

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-json", type=str, default=None)
    args = parser.parse_args()

    t0 = time.perf_counter()
    if args.check_json:
        verify_css_json(args.check_json)

    # 1. Verify Bravyi et al. (Nature 2024, Table 3) BB codes
    bb_specs = [
        ("[[72,12,6]]", 6, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], 12, 6),
        ("[[108,8,10]]", 9, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], 8, 10),
        ("[[144,12,12]] gross", 12, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], 12, 12),
        ("[[288,12,18]] two-gross", 12, 12, [(3, 0), (0, 2), (0, 7)], [(0, 3), (1, 0), (2, 0)], 12, 18),
    ]
    print("=== Bravyi et al. (Nature 2024) Weight-6, Degree-6 Bivariate Bicycle Codes ===")
    for name, l, m, a_t, b_t, exp_k, exp_d in bb_specs:
        HX, HZ = build_bb_code(l, m, a_t, b_t)
        n = 2 * l * m
        assert set(HX.sum(axis=1).tolist()) == {6}
        assert set(HZ.sum(axis=1).tolist()) == {6}
        tot_deg = HX.sum(axis=0) + HZ.sum(axis=0)
        assert set(tot_deg.tolist()) == {6}
        assert np.all(((HX.astype(int) @ HZ.T.astype(int)) % 2) == 0)
        hx_rref, hx_pivs = gf2_rref(HX)
        hz_rref, hz_pivs = gf2_rref(HZ)
        k = n - len(hx_pivs) - len(hz_pivs)
        assert k == exp_k, f"{name}: expected k={exp_k}, got {k}"
        eff = Fraction(k * exp_d * exp_d, n)
        extra = ""
        if n in (72, 144):
            wit = find_low_weight_x_logical(HX, HZ, hx_rref, hx_pivs, exp_d, max_trials=60, seed=7)
            assert wit is not None and len(wit) == exp_d, f"{name}: did not hit witness of weight {exp_d} (got {len(wit) if wit else None})"
            extra = f" | explicit X-logical witness wt={len(wit)} verified"
        print(f"  {name:24s}: n={n:3d}, k={k:2d}, d={exp_d:2d}, w_check=6, deg_q=6, kd^2/n = {str(eff):>6s} ({float(eff):.4f}){extra}")

    # 2. Verify 2D toric code baseline [[2 L^2, 2, L]] for L = 4, 6, 12
    print("\n=== 2D Toric Code Baseline (BPT Local Scaling kd^2/n = 1) ===")
    for L_val in (4, 6, 12):
        n_tc, k_tc, d_tc = 2 * L_val * L_val, 2, L_val
        eff_tc = Fraction(k_tc * d_tc * d_tc, n_tc)
        assert eff_tc == 1
        print(f"  Toric L={L_val:2d}: [[{n_tc:3d}, {k_tc}, {d_tc:2d}]], w_check=4, deg_q=4, kd^2/n = {eff_tc}")

    print("Reference distances for published examples are inputs, logical witnesses only certify upper bounds.")
    for N,params,expect_h,expect_l in [
        (144,(120,24,8),Fraction(3610,9),Fraction(21689,36)),
        (288,(252,36,12),Fraction(17797,12),Fraction(74529,32)),
        (512,(512,64,16),Fraction(575505,128),Fraction(461563,64))]:
        n,k,d=params
        low=Fraction(k*d*d,n)
        u=css_ceiling(N)
        assert u=={144:(Fraction(1539,8),144,38,27),288:(Fraction(31213,48),288,78,49),512:(Fraction(120185,64),512,130,86)}[N]
        print('CSS ceiling',u,'ratio',u[0]/low,float(u[0]/low))
        h=quantum_hamming_nondeg_max_eff(N)
        l=locality(N)
        s=quantum_singleton_max_eff(N)
        assert h[0]==expect_h and l[0]==expect_l and h[3]%2==0
        print("cap",N,"benchmark",params,low)
        for name,t in [("pure Hamming",h),("locality",l),("Singleton",s)]:
            print(name,t,"ratio",t[0]/low,round(float(t[0]/low),4))

    dt = time.perf_counter() - t0
    print(f"\nElapsed: {dt:.3f} s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
