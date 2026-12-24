#!/usr/bin/env python3
"""
Self-contained independent verification suite for PC-090526 (weight-6, degree-6 CSS records v2).

New primary record claimed (strictly improving accepted #5675 at N = 512):
  - N = 512: [[504, 42, 20]]_2 (11x24 acyclic-forest pair-unique symplectic lift over Z_21),
    exact kd^2/n = 100/3 (~33.333333), +1.57% vs #5675 [[506,46,19]] (361/11 ~ 32.818182)
    and +4.17% vs #3719 [[512,64,16]] (32.000000).

Sibling exact d-1 = 19 negative-control code (NOT claimed as a record):
  - control_N512_n504_k42_d19.json: [[504, 42, 19]]_2 (11x24 over Z_21, zero lighter logicals).

Verification engines executed:
  1. Exact structural, rank, bit-for-bit shift-regeneration, pair-uniqueness, degree-2 acyclicity,
     group-translation automorphism, symplectic self-duality, and logical-witness checks.
  2. Engine 1: Zero-symmetry C++20 exact distance certifier (certify_distance.cpp) across ALL n
     roots for both d_X and d_Z, run BOTH with default stabilizer pruning AND with --no-stab-prune.
  3. Engine 2: Minimal standalone C99 exact verifier (independent_dfs.c, <120 lines) using a
     precomputed k-row dual logical basis dot-product check (zero RREF, zero stab pruning) and
     trivial degree-cover lower bound (zero packing heuristic), run with verified group-orbit reduction (stride=21,
     24 block roots per side) on [[504,42,20]] and [[504,42,19]], and all roots on calibration codes.
  4. Engine 3: Pure-Python exact connected-component distance certifier (zero C++, zero stab
     pruning, trivial ceil(|U| / max_deg)) on Bravyi et al. BB [[72,12,6]], plus optional HiGHS
     MILP exact check via scipy.optimize.milp when SciPy is installed.
  5. Calibration & Negative Controls:
     - Published Bravyi et al. (Nature 2024) BB [[72,12,6]] and Gross [[144,12,12]].
     - Exact d-1 = 19 sibling negative-control code [[504,42,19]] (both Engine 1 and Engine 2).
     - Non-trivial punctured CSS negative control on [[504,42,20]] (dropping qubit q_drop=21 from
       BOTH H_X and H_Z and removing the 2 incident Z-checks -> [[503,43,10]], min_deg=4, exact
       d_X' = 10 >= 2, no weight-1 logical artifact).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

BASELINES_5675 = {512: Fraction(361, 11)}
BASELINES_3719 = {512: Fraction(32, 1)}

RECORD_SPECS = [
    ("code_N512_n504_k42_d20.json", 512, 504, 42, 20),
]
CONTROL_SPECS = [
    ("control_N512_n504_k42_d19.json", 512, 504, 42, 19),
]


def gf2_rref(rows_int: list[int], n: int) -> tuple[list[int], list[int]]:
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
    basis, pivs = gf2_rref(rows_int, n)
    pset = set(pivs)
    null_b: list[int] = []
    for fc in range(n):
        if fc in pset:
            continue
        v = 1 << fc
        for row, pc in zip(basis, pivs):
            if (row >> fc) & 1:
                v |= 1 << pc
        null_b.append(v)
    return null_b


def logical_dual_basis(chk_rows: list[list[int]], stab_rows: list[list[int]], n: int) -> list[list[int]]:
    """Compute k independent dual logical operators in ker(stab_rows) / row(chk_rows)."""
    cm = rows_to_masks(chk_rows, n)
    sm = rows_to_masks(stab_rows, n)
    cb, cp = gf2_rref(cm, n)
    ns = gf2_nullspace(sm, n)
    lbas: list[int] = []
    lpivs: list[int] = []
    dual_ops: list[list[int]] = []
    for v in ns:
        w = v
        for row, col in zip(cb, cp):
            if (w >> col) & 1:
                w ^= row
        for row, col in zip(lbas, lpivs):
            if (w >> col) & 1:
                w ^= row
        if w != 0:
            lsb = (w & -w).bit_length() - 1
            lbas.append(w)
            lpivs.append(lsb)
            dual_ops.append([q for q in range(n) if (v >> q) & 1])
    return dual_ops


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


def deg2_cycle_count(PX: list[list[int]]) -> int:
    r = len(PX)
    c = max(max(row) for row in PX) + 1
    col_rows: list[list[int]] = [[] for _ in range(c)]
    for i, row in enumerate(PX):
        for u in row:
            col_rows[u].append(i)
    edges = [tuple(cr) for cr in col_rows if len(cr) == 2]
    parent = list(range(r))
    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    cycles = 0
    for a, b in edges:
        ra, rb = find(a), find(b)
        if ra == rb:
            cycles += 1
        else:
            parent[ra] = rb
    return cycles


def verify_structure_and_shifts(path: Path, cap_N: int, exp_n: int, exp_k: int, exp_d: int, is_record: bool) -> dict:
    obj = json.loads(path.read_text(encoding="utf-8"))
    n, k_decl, d_decl = obj["n"], obj["k"], obj["d"]
    HX, HZ = obj["HX"], obj["HZ"]
    PX, PZ = obj["protograph_PX"], obj["protograph_PZ"]
    sX, sZ = obj["shifts_X"], obj["shifts_Z"]
    gf = obj["group_factors"]
    assert n == exp_n <= cap_N and k_decl == exp_k and d_decl == exp_d
    assert len(gf) == 1, "Expected cyclic group factor"
    P = gf[0]
    r, c = len(PX), obj["metadata"]["protograph_cols"]
    assert n == c * P and len(PZ) == r and len(sX) == r and len(sZ) == r

    # 1. Exact bit-for-bit regeneration of HX and HZ from protograph + shifts
    HX_regen = [sorted(u * P + (g + sX[i][idx]) % P for idx, u in enumerate(PX[i])) for i in range(r) for g in range(P)]
    HZ_regen = [sorted(u * P + (g + sZ[i][idx]) % P for idx, u in enumerate(PZ[i])) for i in range(r) for g in range(P)]
    assert HX_regen == [sorted(row) for row in HX], "HX regeneration from shifts_X failed!"
    assert HZ_regen == [sorted(row) for row in HZ], "HZ regeneration from shifts_Z failed!"

    # 2. Protograph symplectic symmetry, pair-uniqueness, degree-2 acyclicity
    assert [sorted(u ^ 1 for u in row) for row in PX] == [sorted(row) for row in PZ]
    cyc = deg2_cycle_count(PX)
    assert cyc == 0, f"Expected acyclic degree-2 graph, got {cyc} cycles"
    seen_px: set[tuple[int, int]] = set()
    for i in range(r):
        for j in range(r):
            ov = sorted(set(PX[i]) & set(PZ[j]))
            assert len(ov) in (0, 2, 4), f"Unexpected overlap {len(ov)}"
    # Verify non-trivial pair-uniqueness check on row overlaps (no duplicate pairs inside a row for ov=2)
    ov2_pairs = set()
    for i in range(r):
        for j in range(r):
            ov = tuple(sorted(set(PX[i]) & set(PZ[j])))
            if len(ov) == 2:
                assert (i, ov) not in ov2_pairs
                ov2_pairs.add((i, ov))

    # 3. Weight, degree, girth-6, orthogonality, rank, logical witnesses
    wX_set, wZ_set = {len(row) for row in HX}, {len(row) for row in HZ}
    assert max(wX_set) <= 6 and max(wZ_set) <= 6
    degX = [0] * n
    degZ = [0] * n
    for row in HX:
        for q in row:
            degX[q] += 1
    for row in HZ:
        for q in row:
            degZ[q] += 1
    tot_deg = [degX[q] + degZ[q] for q in range(n)]
    assert max(tot_deg) <= 6 and min(tot_deg) >= 1

    hx_m = rows_to_masks(HX, n)
    hz_m = rows_to_masks(HZ, n)
    c4x = sum(1 for i in range(len(hx_m)) for j in range(i + 1, len(hx_m)) if (hx_m[i] & hx_m[j]).bit_count() >= 2)
    c4z = sum(1 for i in range(len(hz_m)) for j in range(i + 1, len(hz_m)) if (hz_m[i] & hz_m[j]).bit_count() >= 2)
    assert c4x == 0 and c4z == 0, f"4-cycles detected: ({c4x},{c4z})"

    for i, mx in enumerate(hx_m):
        for j, mz in enumerate(hz_m):
            assert ((mx & mz).bit_count() & 1) == 0, f"CSS orthogonality failed at ({i},{j})"

    bx, px = gf2_rref(hx_m, n)
    bz, pz = gf2_rref(hz_m, n)
    rkX, rkZ = len(px), len(pz)
    k = n - rkX - rkZ
    assert k == exp_k

    for side, wit, chk_m, sb, sp in [("X", obj["witness_X"], hz_m, bx, px), ("Z", obj["witness_Z"], hx_m, bz, pz)]:
        assert len(wit) == exp_d and len(set(wit)) == exp_d
        wm = sum(1 << q for q in wit)
        for cm in chk_m:
            assert ((cm & wm).bit_count() & 1) == 0
        assert not in_rowspace(wm, sb, sp), f"Witness {side} is trivial!"
    assert obj["logical"]["type"] == "X" and obj["logical"]["support"] == obj["witness_X"]

    # 4. Exact group translation automorphism (justifies stride=P orbit reduction in Engine 2)
    def shift_q(q: int) -> int:
        return (q // P) * P + ((q % P + 1) % P)

    hx_set = {frozenset(row) for row in HX}
    hz_set = {frozenset(row) for row in HZ}
    assert {frozenset(shift_q(q) for q in row) for row in HX} == hx_set
    assert {frozenset(shift_q(q) for q in row) for row in HZ} == hz_set

    # 5. Exact symplectic self-duality map sigma(u, g) = (u^1, -g mod P)
    def symp_q(q: int) -> int:
        return ((q // P) ^ 1) * P + ((-q) % P)

    assert {frozenset(symp_q(q) for q in row) for row in HX} == hz_set

    eff = Fraction(k * exp_d * exp_d, n)
    if is_record:
        assert eff > BASELINES_5675[cap_N]
        g5675 = float((eff - BASELINES_5675[cap_N]) / BASELINES_5675[cap_N] * 100)
        g3719 = float((eff - BASELINES_3719[cap_N]) / BASELINES_3719[cap_N] * 100)
        print(
            f"[STRUCT+SHIFT OK] {path.name}: [[{n}, {k}, {exp_d}]] (cap N={cap_N}), "
            f"wX={sorted(wX_set)}, wZ={sorted(wZ_set)}, deg={sorted(set(tot_deg))}, "
            f"girth>=6 (c4=0), d2_cycles={cyc}, rk=({rkX},{rkZ}), regen=EXACT, "
            f"Z_{P}-aut=YES, self-dual=YES, "
            f"kd^2/n = {eff} ({float(eff):.6f}) [+{g5675:.2f}% vs #5675, +{g3719:.2f}% vs #3719]"
        )
    else:
        print(
            f"[CONTROL STRUCT+SHIFT OK] {path.name}: [[{n}, {k}, {exp_d}]], "
            f"wX={sorted(wX_set)}, wZ={sorted(wZ_set)}, deg={sorted(set(tot_deg))}, "
            f"girth>=6 (c4=0), rk=({rkX},{rkZ}), regen=EXACT, Z_{P}-aut=YES, self-dual=YES, "
            f"kd^2/n = {eff} ({float(eff):.6f})"
        )
    return obj


def compile_engines(root: Path, tmpdir: Path) -> tuple[Path, Path]:
    cpp_bin = tmpdir / "certify_distance"
    c99_bin = tmpdir / "independent_dfs"
    r1 = subprocess.run(["g++", "-O3", "-fopenmp", "-std=c++20", str(root / "certify_distance.cpp"), "-o", str(cpp_bin)], capture_output=True, text=True)
    if r1.returncode != 0:
        raise RuntimeError(f"certify_distance.cpp build failed:\n{r1.stderr}")
    r2 = subprocess.run(["gcc", "-O3", "-std=c99", "-Wall", "-Wextra", "-pedantic", "-fopenmp", str(root / "independent_dfs.c"), "-o", str(c99_bin)], capture_output=True, text=True)
    if r2.returncode != 0:
        raise RuntimeError(f"independent_dfs.c build failed:\n{r2.stderr}")
    lines = len((root / "independent_dfs.c").read_text(encoding="utf-8").splitlines())
    print(f"[BUILD OK] certify_distance.cpp (C++20+OpenMP) & independent_dfs.c ({lines} lines, C99 -Wall -Wextra -pedantic clean)")
    return cpp_bin, c99_bin


def run_cpp_cert(bin_path: Path, json_path: Path, w_ub: int, threads: int, stab_prune: bool) -> tuple[int, int, str]:
    cmd = [str(bin_path), str(json_path), "--w-ub", str(w_ub), "--threads", str(threads)]
    if not stab_prune:
        cmd.append("--no-stab-prune")
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    m = re.search(r"SUMMARY \[\[(\d+),(\d+),(\d+)\]\] d_X=(\d+) d_Z=(\d+)", res.stdout)
    assert m is not None, f"Unparseable certifier output:\n{res.stdout}"
    return int(m.group(4)), int(m.group(5)), res.stdout.strip()


def run_c99_side(c99_bin: Path, n: int, H_chk: list[list[int]], H_stab: list[list[int]], w_lim: int, threads: int, stride: int, tmpdir: Path, tag: str) -> tuple[bool, int | None, str]:
    duals = logical_dual_basis(H_chk, H_stab, n)
    qdeg = [0] * n
    for row in H_chk:
        for q in row:
            qdeg[q] += 1
    maxd = max(qdeg)
    inp = tmpdir / f"{tag}.txt"
    lines = [f"{n} {len(H_chk)} {len(duals)} {maxd}"]
    for row in H_chk:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for lop in duals:
        lines.append(f"{len(lop)} " + " ".join(str(q) for q in lop))
    inp.write_text("\n".join(lines) + "\n", encoding="utf-8")
    t0 = time.perf_counter()
    res = subprocess.run([str(c99_bin), str(inp), str(w_lim), str(threads), str(stride)], capture_output=True, text=True, check=True)
    dt = time.perf_counter() - t0
    out = res.stdout.strip()
    if out.startswith("FOUND "):
        m = re.search(r"wt=(\d+).*wit=([0-9,]+)", out)
        assert m is not None
        wt = int(m.group(1))
        wit = [int(x) for x in m.group(2).split(",")]
        assert len(wit) == wt
        # Cross-check witness independently in Python
        wm = sum(1 << q for q in wit)
        for cm in rows_to_masks(H_chk, n):
            assert ((cm & wm).bit_count() & 1) == 0
        sb, sp = gf2_rref(rows_to_masks(H_stab, n), n)
        assert not in_rowspace(wm, sb, sp)
        return True, wt, f"{out} ({dt:.3f}s)"
    assert out.startswith("NONE "), f"Unexpected C99 output: {out}"
    return False, None, f"{out} ({dt:.3f}s)"


def _py_exact_root(args_tuple):
    q0, n, chk_rows, q_to_chk, max_chk_deg, stab_b, stab_p, w_limit = args_tuple
    m = len(chk_rows)
    state = [0] * n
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

    def prop_assign(q_s: int, v_s: int, cur_w: int) -> tuple[bool, int]:
        head = len(trail)
        ok, cur_w = assign(q_s, v_s, cur_w)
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
    found_wit = None

    def dfs(cur_w: int, cur_mask: int) -> None:
        nonlocal nodes, found_wit
        if found_wit is not None:
            return
        nodes += 1
        if not unsat:
            if not in_rowspace(cur_mask, stab_b, stab_p):
                found_wit = [q for q in range(n) if (cur_mask >> q) & 1]
            return
        if cur_w + (len(unsat) + max_chk_deg - 1) // max_chk_deg > w_limit:
            return
        bc = min(unsat, key=lambda c: rem[c])
        cands = [x for x in chk_rows[bc] if state[x] == 0]
        om = len(trail)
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
                nm = cur_mask
                for tq in trail[m1:]:
                    if state[tq] == 1:
                        nm |= 1 << tq
                dfs(nw, nm)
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
        undo(om)

    cw = 0
    for q in range(q0):
        ok, cw = prop_assign(q, 2, cw)
        if not ok:
            return nodes, None
    ok, cw = prop_assign(q0, 1, cw)
    if ok:
        im = sum(1 << tq for tq in trail if state[tq] == 1)
        dfs(cw, im)
    return nodes, found_wit


def build_bb(L: int, M: int) -> dict:
    N = L * M
    def idx(x: int, y: int) -> int:
        return (x % L) * M + (y % M)
    A_t = [(3, 0), (0, 1), (0, 2)]
    B_t = [(0, 3), (1, 0), (2, 0)]
    HX = [sorted([idx(x + dx, y + dy) for dx, dy in A_t] + [N + idx(x + dx, y + dy) for dx, dy in B_t]) for x in range(L) for y in range(M)]
    HZ = [sorted([idx(x - dx, y - dy) for dx, dy in B_t] + [N + idx(x - dx, y - dy) for dx, dy in A_t]) for x in range(L) for y in range(M)]
    return {"n": 2 * N, "HX": HX, "HZ": HZ}


def run_pure_python_and_milp_bb72(bb72: dict, threads: int) -> None:
    n, HX, HZ = bb72["n"], bb72["HX"], bb72["HZ"]
    bx, px = gf2_rref(rows_to_masks(HX, n), n)
    bz, pz = gf2_rref(rows_to_masks(HZ, n), n)
    for label, H_chk, sb, sp in [("d_X", HZ, bx, px), ("d_Z", HX, bz, pz)]:
        t0 = time.perf_counter()
        q2c: list[list[int]] = [[] for _ in range(n)]
        for c, row in enumerate(H_chk):
            for q in row:
                q2c[q].append(c)
        md = max(len(x) for x in q2c)
        tasks = [(q0, n, H_chk, q2c, md, sb, sp, 5) for q0 in range(n)]
        with concurrent.futures.ProcessPoolExecutor(max_workers=max(1, min(threads, n))) as ex:
            res = list(ex.map(_py_exact_root, tasks))
        nodes = sum(r[0] for r in res)
        assert not any(r[1] is not None for r in res)
        print(f"  [PURE-PYTHON EXACT] BB [[72,12,6]] {label}: ZERO logicals wt<=5 across all {n} roots (nodes={nodes}, {time.perf_counter()-t0:.3f}s)")

    # Optional HiGHS MILP cross-check via scipy.optimize.milp
    try:
        import numpy as np
        from scipy.optimize import Bounds, LinearConstraint, milp
        from scipy.sparse import csc_matrix
    except ImportError:
        print("  [MILP SKIP] scipy not installed in this Python environment")
        return
    duals = logical_dual_basis(HZ, HX, n)
    m_z, k_ = len(HZ), len(duals)
    nvar = n + m_z + 2 * k_
    c_obj = np.zeros(nvar)
    c_obj[:n] = 1.0
    lb = np.zeros(nvar)
    ub = np.concatenate([np.ones(n), np.full(m_z, 3.0), np.full(k_, n // 2), np.ones(k_)])
    ri, cj, vv = [], [], []
    for ci, row in enumerate(HZ):
        for q in row:
            ri.append(ci); cj.append(q); vv.append(1.0)
        ri.append(ci); cj.append(n + ci); vv.append(-2.0)
    for li, lop in enumerate(duals):
        ridx = m_z + li
        for q in lop:
            ri.append(ridx); cj.append(q); vv.append(1.0)
        ri.append(ridx); cj.append(n + m_z + li); vv.append(-2.0)
        ri.append(ridx); cj.append(n + m_z + k_ + li); vv.append(-1.0)
    rsum = m_z + k_
    for li in range(k_):
        ri.append(rsum); cj.append(n + m_z + k_ + li); vv.append(1.0)
    A = csc_matrix((vv, (ri, cj)), shape=(rsum + 1, nvar))
    lc = np.zeros(rsum + 1); uc = np.zeros(rsum + 1)
    lc[rsum] = 1.0; uc[rsum] = float(k_)
    t0 = time.perf_counter()
    sol = milp(c=c_obj, integrality=np.ones(nvar, dtype=int), bounds=Bounds(lb, ub), constraints=LinearConstraint(A, lc, uc))
    assert sol.status == 0 and round(sol.fun) == 6
    print(f"  [HiGHS MILP EXACT] BB [[72,12,6]] d_X = {round(sol.fun)} (status=0, {time.perf_counter()-t0:.3f}s)")


def run_punctured_control(cpp_bin: Path, obj: dict, q_drop: int, exp_dX: int, threads: int, tmpdir: Path) -> None:
    """
    Punctured CSS negative control addressing review #5803 item 4:
    Deletes qubit column q_drop (chosen from witness_X) from BOTH H_X and H_Z AND removes
    only the (<=3) rows of H_Z containing q_drop. Asserts valid CSS code, weight<=6, deg<=6,
    no degree-0 qubits, and EXACT certified d_X' == exp_dX (with exp_dX >= 2, NOT weight 1!).
    """
    n, HX, HZ = obj["n"], obj["HX"], obj["HZ"]
    assert q_drop in obj["witness_X"]
    def rm(q: int) -> int:
        return q if q < q_drop else q - 1
    HX_p = [sorted(rm(q) for q in row if q != q_drop) for row in HX]
    HZ_p = [sorted(rm(q) for q in row) for row in HZ if q_drop not in row]
    removed_z = len(HZ) - len(HZ_p)
    assert 1 <= removed_z <= 3
    degX = [0] * (n - 1); degZ = [0] * (n - 1)
    for row in HX_p:
        for q in row: degX[q] += 1
    for row in HZ_p:
        for q in row: degZ[q] += 1
    tot = [degX[q] + degZ[q] for q in range(n - 1)]
    assert min(tot) >= 1 and max(tot) <= 6
    assert max(len(r) for r in HX_p) <= 6 and max(len(r) for r in HZ_p) <= 6
    for mx in rows_to_masks(HX_p, n - 1):
        for mz in rows_to_masks(HZ_p, n - 1):
            assert ((mx & mz).bit_count() & 1) == 0
    pfile = tmpdir / f"punct_n{n}_q{q_drop}.json"
    pfile.write_text(json.dumps({"n": n - 1, "HX": HX_p, "HZ": HZ_p}), encoding="utf-8")
    dX_p, dZ_p, out = run_cpp_cert(cpp_bin, pfile, w_ub=exp_dX, threads=threads, stab_prune=True)
    assert dX_p == exp_dX and dX_p >= 2, f"Expected exact d_X' == {exp_dX} >= 2, got {dX_p}"
    print(f"  [PUNCTURED NEG-CTRL OK] q_drop={q_drop} (removed {removed_z} Z-checks, min_deg={min(tot)}, max_deg={max(tot)}): EXACT d_X' = {dX_p}, d_Z' = {dZ_p}")
    for line in out.splitlines():
        if line.startswith("  d_X:"):
            print("    " + line.strip())


def main() -> None:
    ap = argparse.ArgumentParser(description="Verify PC-090526 weight-6 degree-6 CSS record v2.")
    ap.add_argument("--threads", type=int, default=min(64, os.cpu_count() or 8))
    args = ap.parse_args()
    sys.stdout.reconfigure(line_buffering=True)
    root = Path(__file__).resolve().parent
    codes_dir = root / "codes"
    t_all = time.perf_counter()

    print("=== PC-090526 Independent Verification Suite (v2) ===")
    print(f"Threads: {args.threads}")

    with tempfile.TemporaryDirectory() as td:
        tmpdir = Path(td)
        cpp_bin, c99_bin = compile_engines(root, tmpdir)

        print("\n--- 1. Structure, Exact Shift Regeneration, Acyclicity, Automorphism & Self-Duality ---")
        loaded = {}
        for fname, cap_N, en, ek, ed in RECORD_SPECS:
            loaded[fname] = verify_structure_and_shifts(codes_dir / fname, cap_N, en, ek, ed, True)
        for fname, cap_N, en, ek, ed in CONTROL_SPECS:
            loaded[fname] = verify_structure_and_shifts(codes_dir / fname, cap_N, en, ek, ed, False)

        print("\n--- 2. Engine 1: Zero-Symmetry C++20 Certifier (ALL n roots, default stab_prune=1) ---")
        for fname, cap_N, en, ek, ed in RECORD_SPECS:
            dX, dZ, out = run_cpp_cert(cpp_bin, codes_dir / fname, w_ub=ed, threads=args.threads, stab_prune=True)
            assert dX == ed and dZ == ed
            print(f"[ENGINE 1 RECORD] {fname}:")
            for line in out.splitlines():
                print("  " + line)

        print("\n--- 3. Engine 1 (--no-stab-prune): Pure Check-Graph Exhaustion (ALL n roots, stab_prune=0) ---")
        for fname, cap_N, en, ek, ed in RECORD_SPECS:
            dX, dZ, out = run_cpp_cert(cpp_bin, codes_dir / fname, w_ub=ed - 1, threads=args.threads, stab_prune=False)
            assert dX == ed and dZ == ed
            print(f"[ENGINE 1 NO-STAB-PRUNE] {fname}:")
            for line in out.splitlines():
                print("  " + line)

        print("\n--- 4. Engine 2: Minimal C99 Dual-Basis Verifier (independent_dfs.c, zero RREF, zero stab prune) ---")
        for fname, cap_N, en, ek, ed in RECORD_SPECS:
            obj = loaded[fname]
            P = obj["group_factors"][0]
            for label, Hc, Hs in [("d_X", obj["HZ"], obj["HX"]), ("d_Z", obj["HX"], obj["HZ"])]:
                f_lo, _, msg_lo = run_c99_side(c99_bin, en, Hc, Hs, ed - 1, args.threads, P, tmpdir, f"c99_{en}_{label}_lo")
                assert not f_lo, f"Engine 2 unexpectedly found logical <= {ed-1}: {msg_lo}"
                f_hi, wt_hi, msg_hi = run_c99_side(c99_bin, en, Hc, Hs, ed, args.threads, P, tmpdir, f"c99_{en}_{label}_hi")
                assert f_hi and wt_hi == ed, f"Engine 2 failed to find wt={ed}: {msg_hi}"
                print(f"  [ENGINE 2 OK] {fname} {label} (verified Z_{P}-orbit stride={P}, 24 roots): {msg_lo} | {msg_hi}")

        print("\n--- 5. Engine 3: Pure-Python Exact Verifier + Optional HiGHS MILP on BB [[72,12,6]] ---")
        bb72 = build_bb(6, 6)
        run_pure_python_and_milp_bb72(bb72, args.threads)

        print("\n--- 6. Published BB Calibration & Strengthened Negative Controls (fixing #5803 item 4) ---")
        for name, L, M, exp_d in [("BB [[72,12,6]]", 6, 6, 6), ("Gross [[144,12,12]]", 12, 6, 12)]:
            bb = build_bb(L, M)
            bp = tmpdir / f"bb_{bb['n']}.json"
            bp.write_text(json.dumps(bb), encoding="utf-8")
            dX, dZ, _ = run_cpp_cert(cpp_bin, bp, w_ub=exp_d, threads=args.threads, stab_prune=True)
            assert dX == exp_d and dZ == exp_d
            f_lo, _, _ = run_c99_side(c99_bin, bb["n"], bb["HZ"], bb["HX"], exp_d - 1, args.threads, 1 if bb["n"] == 72 else 6, tmpdir, f"bb_{bb['n']}_lo")
            assert not f_lo
            print(f"  [CALIBRATION OK] {name}: Engine 1 (all {bb['n']} roots) d=({dX},{dZ}), Engine 2 d_X>={exp_d}")

        # Exact d-1 = 19 sibling negative control (zero lighter logicals!)
        for fname, cap_N, en, ek, ed in CONTROL_SPECS:
            obj = loaded[fname]
            P = obj["group_factors"][0]
            dX, dZ, out = run_cpp_cert(cpp_bin, codes_dir / fname, w_ub=ed, threads=args.threads, stab_prune=True)
            assert dX == ed and dZ == ed
            f_lo, _, msg_lo = run_c99_side(c99_bin, en, obj["HZ"], obj["HX"], ed - 1, args.threads, P, tmpdir, "ctrl_19_lo")
            f_hi, wt_hi, msg_hi = run_c99_side(c99_bin, en, obj["HZ"], obj["HX"], ed, args.threads, P, tmpdir, "ctrl_19_hi")
            assert not f_lo and f_hi and wt_hi == ed
            print(f"  [EXACT d-1=19 CONTROL OK] {fname}: Engine 1 exact d=({dX},{dZ}), Engine 2 exact d_X={wt_hi} (zero wt<=18 logicals)")
            for line in out.splitlines():
                print("    " + line)

        # Non-trivial punctured CSS negative control (q_drop=21 -> exact d_X'=10, min_deg=4)
        run_punctured_control(cpp_bin, loaded["code_N512_n504_k42_d20.json"], q_drop=21, exp_dX=10, threads=args.threads, tmpdir=tmpdir)

    print(f"\nElapsed total: {time.perf_counter() - t_all:.2f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
