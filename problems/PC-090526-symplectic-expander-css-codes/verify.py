#!/usr/bin/env python3
"""
Self-contained independent verifier for PC-090526 (weight-6, degree-6 CSS quantum LDPC codes).

Verifies all five constructed codes across N = 144, 288, 512:
  1. Primary N=144 record: [[140, 20, 10]], kd^2/n = 100/7  (~14.2857 vs 64/5  = 12.8000, +11.61%)
  2. Primary N=288 record: [[288, 32, 14]], kd^2/n = 196/9  (~21.7778 vs 144/7 = 20.5714, +5.86%)
  3. Primary N=512 record: [[506, 46, 19]], kd^2/n = 361/11 (~32.8182 vs 32    = 32.0000, +2.56%)
  4. N=512 ladder step #2: [[500, 50, 18]], kd^2/n = 162/5  (= 32.4000 vs 32   = 32.0000, +1.25%)
  5. N=512 ladder step #1: [[504, 56, 17]], kd^2/n = 289/9  (~32.1111 vs 32    = 32.0000, +0.35%)

Checks performed:
  - Exact structural validity: n <= N_cap, check weights <= 6, total qubit degree deg_X + deg_Z <= 6,
    CSS orthogonality H_X H_Z^T = 0 (mod 2), exact F_2 ranks and k = n - rank(H_X) - rank(H_Z).
  - Exact symplectic self-duality check: verifies an explicit qubit permutation mapping H_X <-> H_Z.
  - Exact witness verification: verifies stored minimal X- and Z-logical witnesses and PC-90526 schema.
  - Exact zero-symmetry C++20 distance certification (certify_distance.cpp) over all n roots for
    both d_X and d_Z.
  - Independent pure check-graph exhaustion (--no-stab-prune) disabling stabilizer half-weight pruning
    on all three primary record codes ([[140,20,10]], [[288,32,14]], [[506,46,19]]).
  - Independent pure-Python exact connected-component distance certifier (zero C++, zero stabilizer
    pruning, zero packing heuristic, trivial max-degree lower bound ceil(|unsat|/max_deg)) on [[140,20,10]].
  - Planted weight-(d-1) negative controls on all three primary record codes.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

BASELINES = {
    144: Fraction(64, 5),     # [[120, 24, 8]]
    288: Fraction(144, 7),    # [[252, 36, 12]]
    512: Fraction(32, 1),     # [[512, 64, 16]]
}

CODE_SPECS = [
    ("code_N144_n140_k20_d10.json", 144, 140, 20, 10, True),
    ("code_N288_n288_k32_d14.json", 288, 288, 32, 14, True),
    ("code_N512_n506_k46_d19.json", 512, 506, 46, 19, True),
    ("code_N512_n500_k50_d18.json", 512, 500, 50, 18, False),
    ("code_N512_n504_k56_d17.json", 512, 504, 56, 17, False),
]


def gf2_rref(rows_int: list[int], n: int) -> tuple[list[int], list[int]]:
    """Exact bit-integer F_2 RREF. Returns (basis_rows, pivot_cols)."""
    A = [r for r in rows_int if r != 0]
    pivs: list[int] = []
    cur = 0
    for col in range(n):
        bit = 1 << col
        piv = -1
        for i in range(cur, len(A)):
            if A[i] & bit:
                piv = i
                break
        if piv < 0:
            continue
        A[cur], A[piv] = A[piv], A[cur]
        pv = A[cur]
        for i in range(len(A)):
            if i != cur and (A[i] & bit):
                A[i] ^= pv
        pivs.append(col)
        cur += 1
    return A[:cur], pivs


def in_rowspace(vec_int: int, basis: list[int], pivs: list[int]) -> bool:
    v = vec_int
    for row, col in zip(basis, pivs):
        if (v >> col) & 1:
            v ^= row
    return v == 0


def gf2_nullspace(rows_int: list[int], n: int) -> list[int]:
    """Return a basis of ker(M) over F_2 as bitmasks."""
    basis, pivs = gf2_rref(rows_int, n)
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    null_basis: list[int] = []
    for fc in free_cols:
        v = 1 << fc
        for row, pc in zip(basis, pivs):
            if (row >> fc) & 1:
                v |= (1 << pc)
        null_basis.append(v)
    return null_basis


def rows_to_masks(rows: list[list[int]], n: int) -> list[int]:
    masks: list[int] = []
    for r in rows:
        assert len(set(r)) == len(r), "Duplicate qubit index in check row"
        m = 0
        for q in r:
            assert isinstance(q, int) and 0 <= q < n, f"Invalid qubit index {q}"
            m |= 1 << q
        masks.append(m)
    return masks


def verify_structure_and_witnesses(path: Path, cap_N: int, exp_n: int, exp_k: int, exp_d: int) -> dict:
    obj = json.loads(path.read_text(encoding="utf-8"))
    n = obj["n"]
    HX = obj["HX"]
    HZ = obj["HZ"]
    assert n == exp_n <= cap_N, f"Expected n={exp_n} <= {cap_N}, got {n}"
    assert obj["k"] == exp_k and obj["d"] == exp_d

    max_wX = max(len(r) for r in HX)
    max_wZ = max(len(r) for r in HZ)
    assert max_wX <= 6 and max_wZ <= 6, f"Check weight > 6: {max_wX}, {max_wZ}"

    degX = [0] * n
    degZ = [0] * n
    for r in HX:
        for q in r:
            degX[q] += 1
    for r in HZ:
        for q in r:
            degZ[q] += 1
    tot_deg = [degX[q] + degZ[q] for q in range(n)]
    assert max(tot_deg) <= 6, f"Qubit degree > 6: {max(tot_deg)}"

    hx_masks = rows_to_masks(HX, n)
    hz_masks = rows_to_masks(HZ, n)

    # Exact CSS orthogonality H_X H_Z^T = 0 (mod 2)
    for i, mx in enumerate(hx_masks):
        for j, mz in enumerate(hz_masks):
            assert ((mx & mz).bit_count() & 1) == 0, f"CSS orthogonality failed at ({i}, {j})"

    # Exact F_2 ranks and k
    bx, px = gf2_rref(hx_masks, n)
    bz, pz = gf2_rref(hz_masks, n)
    rkX, rkZ = len(px), len(pz)
    k = n - rkX - rkZ
    assert k == exp_k, f"Expected k={exp_k}, got {k}"

    # Verify stored logical witnesses (both X and Z) and PC-90526 logical field
    for side_name, wit, chk_masks, stab_b, stab_p in [
        ("X", obj["witness_X"], hz_masks, bx, px),
        ("Z", obj["witness_Z"], hx_masks, bz, pz),
    ]:
        assert len(wit) == exp_d and len(set(wit)) == exp_d
        wm = 0
        for q in wit:
            assert 0 <= q < n
            wm |= 1 << q
        for cm in chk_masks:
            assert ((cm & wm).bit_count() & 1) == 0, f"Witness {side_name} fails check"
        assert not in_rowspace(wm, stab_b, stab_p), f"Witness {side_name} is a trivial stabilizer!"

    assert obj["logical"]["type"] == "X" and obj["logical"]["support"] == obj["witness_X"]

    # Verify exact symplectic self-duality isomorphism H_Z = P_row H_X P_col
    # Under our construction: qubit (u, g) -> (u ^ 1, -g in G) maps HX to HZ!
    meta = obj["metadata"]
    P_factors = meta["group_factors"]
    P_tot = 1
    for p in P_factors:
        P_tot *= p
    assert n == meta["protograph_cols"] * P_tot

    def inv_g(g: int) -> int:
        if len(P_factors) == 1:
            p0 = P_factors[0]
            return (-g) % p0
        assert len(P_factors) == 2
        p0, p1 = P_factors
        g0, g1 = g // p1, g % p1
        return ((-g0) % p0) * p1 + ((-g1) % p1)

    def symp_map(q: int) -> int:
        u, g = q // P_tot, q % P_tot
        return (u ^ 1) * P_tot + inv_g(g)

    hx_mapped = {frozenset(symp_map(q) for q in r) for r in HX}
    hz_set = {frozenset(r) for r in HZ}
    assert hx_mapped == hz_set, "Symplectic self-duality map failed!"

    eff = Fraction(k * exp_d * exp_d, n)
    base = BASELINES[cap_N]
    assert eff > base, f"Efficiency {eff} does not beat baseline {base}"
    gain_pct = float((eff - base) / base * 100)
    print(
        f"[STRUCT OK] {path.name}: [[{n}, {k}, {exp_d}]] (cap N={cap_N}), "
        f"max_w=({max_wX},{max_wZ}), max_deg={max(tot_deg)}, "
        f"rk=({rkX},{rkZ}), self-dual=YES, "
        f"kd^2/n = {eff} ({float(eff):.6f}) vs {base} ({float(base):.6f}) [+{gain_pct:.2f}%]"
    )
    return obj


def compile_certifier(src: Path, out_bin: Path) -> None:
    cmd = ["g++", "-O3", "-fopenmp", "-std=c++20", str(src), "-o", str(out_bin)]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        cmd_no_omp = ["g++", "-O3", "-std=c++20", str(src), "-o", str(out_bin)]
        res2 = subprocess.run(cmd_no_omp, capture_output=True, text=True)
        if res2.returncode != 0:
            raise RuntimeError(f"Compilation failed:\n{res.stderr}\n{res2.stderr}")
        print("[BUILD] Compiled certify_distance.cpp (single-threaded fallback)")
    else:
        print("[BUILD] Compiled certify_distance.cpp (C++20 + OpenMP)")


def run_certifier(bin_path: Path, json_path: Path, w_ub: int, threads: int, stab_prune: bool) -> tuple[int, int, str]:
    cmd = [str(bin_path), str(json_path), "--w-ub", str(w_ub), "--threads", str(threads)]
    if not stab_prune:
        cmd.append("--no-stab-prune")
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    m = re.search(r"SUMMARY \[\[(\d+),(\d+),(\d+)\]\] d_X=(\d+) d_Z=(\d+)", res.stdout)
    assert m is not None, f"Could not parse certifier output:\n{res.stdout}"
    return int(m.group(4)), int(m.group(5)), res.stdout.strip()


def _py_exact_root(args_tuple):
    """
    Completely independent minimal pure-Python exact search from root q0 with w_limit = d - 1.
    Uses ONLY:
      - connected-component completeness (branch only on qubits of an unsatisfied check),
      - trivial check-degree lower bound ceil(|unsat| / max_chk_deg),
      - exact bit-integer F_2 RREF nontriviality check.
    Zero C++, zero stabilizer pruning, zero greedy-packing heuristic.
    """
    q0, n, chk_rows, q_to_chk, max_chk_deg, stab_b, stab_p, w_limit = args_tuple
    m = len(chk_rows)
    state = [0] * n  # 0=free, 1=selected, 2=forbidden
    par = [0] * m
    rem = [len(r) for r in chk_rows]
    unsat: set[int] = set()
    trail: list[int] = []

    def assign(q: int, val: int, cur_w: int) -> tuple[bool, int]:
        if state[q] != 0:
            return (state[q] == val), cur_w
        state[q] = val
        trail.append(q)
        if val == 1:
            cur_w += 1
            for c in q_to_chk[q]:
                rem[c] -= 1
                par[c] ^= 1
                if par[c]:
                    unsat.add(c)
                else:
                    unsat.discard(c)
            return (cur_w <= w_limit), cur_w
        for c in q_to_chk[q]:
            rem[c] -= 1
        return True, cur_w

    def prop_assign(q_start: int, val_start: int, cur_w: int) -> tuple[bool, int]:
        head = len(trail)
        ok, cur_w = assign(q_start, val_start, cur_w)
        if not ok:
            return False, cur_w
        while head < len(trail):
            q = trail[head]
            head += 1
            for c in q_to_chk[q]:
                r = rem[c]
                if r == 0:
                    if par[c]:
                        return False, cur_w
                elif r == 1:
                    for x in chk_rows[c]:
                        if state[x] == 0:
                            ok, cur_w = assign(x, 1 if par[c] else 2, cur_w)
                            if not ok:
                                return False, cur_w
                            break
        return True, cur_w

    def undo(mark: int) -> None:
        while len(trail) > mark:
            q = trail.pop()
            v = state[q]
            state[q] = 0
            if v == 1:
                for c in q_to_chk[q]:
                    rem[c] += 1
                    par[c] ^= 1
                    if par[c]:
                        unsat.add(c)
                    else:
                        unsat.discard(c)
            else:
                for c in q_to_chk[q]:
                    rem[c] += 1

    nodes = 0
    found_wit: list[int] | None = None

    def dfs(cur_w: int, cur_mask: int) -> None:
        nonlocal nodes, found_wit
        if found_wit is not None:
            return
        nodes += 1
        if not unsat:
            if not in_rowspace(cur_mask, stab_b, stab_p):
                found_wit = [q for q in range(n) if (cur_mask >> q) & 1]
            return
        # Trivial admissible bound: each new selected qubit flips at most max_chk_deg checks
        if cur_w + (len(unsat) + max_chk_deg - 1) // max_chk_deg > w_limit:
            return
        best_c = min(unsat, key=lambda c: rem[c])
        cands = [x for x in chk_rows[best_c] if state[x] == 0]
        outer_mark = len(trail)
        for q in cands:
            if found_wit is not None:
                break
            if state[q] != 0:
                if state[q] == 1:
                    dfs(cur_w, cur_mask)
                    break
                continue
            m1 = len(trail)
            ok, nw = prop_assign(q, 1, cur_w)
            if ok:
                nmask = cur_mask
                for tq in trail[m1:]:
                    if state[tq] == 1:
                        nmask |= 1 << tq
                dfs(nw, nmask)
            undo(m1)
            if found_wit is not None:
                break
            ok0, nw0 = prop_assign(q, 2, cur_w)
            if not ok0:
                break
            cur_w = nw0
            for tq in trail[m1:]:
                if state[tq] == 1:
                    cur_mask |= 1 << tq
        undo(outer_mark)

    cur_w = 0
    for q in range(q0):
        ok, cur_w = prop_assign(q, 2, cur_w)
        if not ok:
            return nodes, None
    ok, cur_w = prop_assign(q0, 1, cur_w)
    if ok:
        init_mask = 0
        for tq in trail:
            if state[tq] == 1:
                init_mask |= 1 << tq
        dfs(cur_w, init_mask)
    return nodes, found_wit


def run_independent_pure_python_check(obj: dict, threads: int) -> None:
    """
    Completely independent pure-Python exact exclusion of all weight <= d-1 logicals
    on [[140, 20, 10]], with zero C++, zero stabilizer pruning, and trivial ceil(|unsat|/max_deg) bound.
    """
    n, d = obj["n"], obj["d"]
    HX, HZ = obj["HX"], obj["HZ"]
    bx, px = gf2_rref(rows_to_masks(HX, n), n)
    bz, pz = gf2_rref(rows_to_masks(HZ, n), n)

    for label, H_chk, stab_b, stab_p in [("d_X", HZ, bx, px), ("d_Z", HX, bz, pz)]:
        t0 = time.perf_counter()
        q_to_chk: list[list[int]] = [[] for _ in range(n)]
        for c, row in enumerate(H_chk):
            for q in row:
                q_to_chk[q].append(c)
        max_chk_deg = max(len(x) for x in q_to_chk)
        workers = max(1, min(threads, n))
        tasks = [(q0, n, H_chk, q_to_chk, max_chk_deg, stab_b, stab_p, d - 1) for q0 in range(n)]
        if workers == 1:
            results = [_py_exact_root(t) for t in tasks]
        else:
            with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
                results = list(ex.map(_py_exact_root, tasks))
        tot_nodes = sum(r[0] for r in results)
        wits = [r[1] for r in results if r[1] is not None]
        assert not wits, f"Pure-Python verifier unexpectedly found wt<={d-1} witness: {wits[0]}"
        dt = time.perf_counter() - t0
        print(
            f"  [PURE-PYTHON EXACT] {label}: CERTIFIED ZERO logicals of weight <= {d - 1} "
            f"across all {n} roots (max_chk_deg={max_chk_deg}, nodes={tot_nodes}, {dt:.3f}s)",
            flush=True,
        )


def run_published_bb_calibration(bin_path: Path, threads: int, tmpdir: Path) -> None:
    """
    Independent benchmark calibration on Bravyi et al. (Nature 2024) bivariate bicycle codes:
      [[72, 12, 6]]  (L=6, M=6, A = x^3 + y + y^2, B = y^3 + x + x^2)
      [[144, 12, 12]] gross code (L=12, M=6, A = x^3 + y + y^2, B = y^3 + x + x^2)
    Confirms certify_distance reproduces exact published distances d_X = d_Z = 6 and 12.
    """
    def build_bb(L: int, M: int, A_terms, B_terms):
        N = L * M
        def idx(x, y): return (x % L) * M + (y % M)
        HX, HZ = [], []
        for x in range(L):
            for y in range(M):
                rx = [idx(x + dx, y + dy) for dx, dy in A_terms] + [N + idx(x + dx, y + dy) for dx, dy in B_terms]
                rz = [idx(x - dx, y - dy) for dx, dy in B_terms] + [N + idx(x - dx, y - dy) for dx, dy in A_terms]
                HX.append(sorted(rx))
                HZ.append(sorted(rz))
        return {"n": 2 * N, "HX": HX, "HZ": HZ}

    A_t = [(3, 0), (0, 1), (0, 2)]
    B_t = [(0, 3), (1, 0), (2, 0)]
    for name, L, M, exp_k, exp_d in [("BB [[72,12,6]]", 6, 6, 12, 6), ("Gross [[144,12,12]]", 12, 6, 12, 12)]:
        p = tmpdir / f"bb_{2*L*M}.json"
        p.write_text(json.dumps(build_bb(L, M, A_t, B_t)), encoding="utf-8")
        dX, dZ, _ = run_certifier(bin_path, p, w_ub=exp_d + 1, threads=threads, stab_prune=True)
        assert dX == exp_d and dZ == exp_d, f"{name}: expected {exp_d}, got ({dX},{dZ})"
        print(f"  [CALIBRATION OK] {name}: exact zero-symmetry d_X = {dX}, d_Z = {dZ}", flush=True)


def run_negative_control(bin_path: Path, obj: dict, threads: int, tmpdir: Path) -> None:
    """
    Construct a valid CSS code by taking the certified weight-d X-logical witness w_X,
    dropping one qubit q_drop to form w' of weight d-1, and deleting only the (<=3) Z-checks
    incident to q_drop that have odd overlap with w'.
    This preserves H_X H_Z'^T = 0, weight <= 6, degree <= 6, and plants a verified
    nontrivial X-logical of weight d-1. Assert that certify_distance detects d_X <= d-1.
    """
    n, d = obj["n"], obj["d"]
    HX, HZ = obj["HX"], obj["HZ"]
    w_drop = obj["witness_X"][:-1]
    assert len(w_drop) == d - 1
    w_set = set(w_drop)

    HZ_pert = [row for row in HZ if (sum(1 for q in row if q in w_set) & 1) == 0]
    removed = len(HZ) - len(HZ_pert)
    assert 1 <= removed <= 3

    # Confirm w_drop is genuinely not in row(H_X)
    bx, px = gf2_rref(rows_to_masks(HX, n), n)
    wm = 0
    for q in w_drop:
        wm |= 1 << q
    assert not in_rowspace(wm, bx, px), "Planted vector unexpectedly in row(H_X)"

    pert_path = tmpdir / f"negctrl_n{n}_d{d-1}.json"
    pert_path.write_text(json.dumps({"n": n, "HX": HX, "HZ": HZ_pert}), encoding="utf-8")
    dX_found, _, _ = run_certifier(bin_path, pert_path, w_ub=d, threads=threads, stab_prune=True)
    assert dX_found <= d - 1, f"Negative control FAILED: expected d_X <= {d-1}, got {dX_found}"
    print(
        f"  [NEG-CTRL OK] n={n} (dropped {removed} Z-checks to plant wt-{d-1} X-logical): "
        f"certifier detected exact d_X = {dX_found} <= {d-1}"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Verify PC-090526 weight-6 degree-6 CSS record codes.")
    ap.add_argument("--threads", type=int, default=min(16, os.cpu_count() or 4))
    ap.add_argument("--skip-n512-no-stab", action="store_true", help="Skip --no-stab-prune on N=512 primary record")
    args = ap.parse_args()

    sys.stdout.reconfigure(line_buffering=True)
    root = Path(__file__).resolve().parent
    codes_dir = root / "codes"
    src = root / "certify_distance.cpp"
    t_all = time.perf_counter()

    print("=== PC-090526 Independent Verification Suite ===")
    print(f"Threads: {args.threads}")

    with tempfile.TemporaryDirectory() as td:
        tmpdir = Path(td)
        cert_bin = tmpdir / "certify_distance"
        compile_certifier(src, cert_bin)

        loaded: dict[str, dict] = {}
        print("\n--- 1. Structural, Algebraic, Witness & Self-Duality Checks ---")
        for fname, cap_N, exp_n, exp_k, exp_d, _ in CODE_SPECS:
            loaded[fname] = verify_structure_and_witnesses(codes_dir / fname, cap_N, exp_n, exp_k, exp_d)

        print("\n--- 2. Zero-Symmetry Exact C++20 Distance Certification (all n roots, both d_X and d_Z) ---")
        for fname, cap_N, exp_n, exp_k, exp_d, is_primary in CODE_SPECS:
            p = codes_dir / fname
            dX, dZ, out = run_certifier(cert_bin, p, w_ub=exp_d + 1, threads=args.threads, stab_prune=True)
            assert dX == exp_d and dZ == exp_d, f"{fname}: expected ({exp_d},{exp_d}), got ({dX},{dZ})"
            tag = "PRIMARY RECORD" if is_primary else "LADDER MILESTONE"
            print(f"[{tag}] {fname}:")
            for line in out.splitlines():
                print("  " + line)

        print("\n--- 3. Independent Cross-Check #1: Pure Check-Graph Exhaustion (--no-stab-prune, All 3 Primary Records) ---")
        for fname, cap_N, exp_n, exp_k, exp_d, is_primary in CODE_SPECS:
            if not is_primary:
                continue
            if cap_N == 512 and args.skip_n512_no_stab:
                continue
            p = codes_dir / fname
            dX, dZ, out = run_certifier(cert_bin, p, w_ub=exp_d + 1, threads=args.threads, stab_prune=False)
            assert dX == exp_d and dZ == exp_d
            print(f"[NO-STAB-PRUNE OK] {fname}:")
            for line in out.splitlines():
                print("  " + line)

        print("\n--- 4. Independent Cross-Check #2: Pure-Python Exact Certifier (Zero C++, Zero Stab-Prune, Trivial Bound) on [[140,20,10]] ---")
        run_independent_pure_python_check(loaded["code_N144_n140_k20_d10.json"], args.threads)

        print("\n--- 5. Published Benchmark Calibration & Planted Negative Controls ---")
        run_published_bb_calibration(cert_bin, args.threads, tmpdir)
        for fname, cap_N, exp_n, exp_k, exp_d, is_primary in CODE_SPECS:
            if is_primary:
                run_negative_control(cert_bin, loaded[fname], args.threads, tmpdir)

    dt_all = time.perf_counter() - t_all
    print(f"\nElapsed total: {dt_all:.2f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
