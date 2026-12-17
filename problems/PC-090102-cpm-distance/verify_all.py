#!/usr/bin/env python3
"""Independent verification and replay suite for PC-090102 (PP37J5L20).

Pure Python 3 standard library. Verifies:
1. Byte-level integrity of the frozen CPM file PP37J5L20_n740_k378_d16to20.cpm.
2. Exact binary check matrices H_X, H_Z (185 x 740) under C(s)_{ab} = 1 iff
   b == a - s (mod 37), CSS orthogonality H_X H_Z^T = 0, exact F_2 ranks
   rank(H_X) = rank(H_Z) = 181, k = 378, row weight 20, column weight 5,
   and even-weight kernel parity (1_740 in row(H_X) cap row(H_Z)).
3. Pair-partition difference structure and exact girth >= 6 (zero 4-cycles in
   both H_X and H_Z, implying d >= 6 and F_2-linearity of row-pair hit masks).
4. Exact MDS block-support theorem over F_{2^36} = F_2[x]/(Phi_37(x)):
   verifies 2 is a primitive root mod 37 and every one of the C(20, 5) = 15,504
   five-by-five submatrices of E and D has nonzero determinant over F_{2^36},
   proving every nonzero kernel vector of weight < 37 occupies at least 6
   circulant blocks (so min occupied block j_0 satisfies 0 <= j_0 <= 14).
5. Exact upper-bound logical witnesses in both CSS sectors (X-logical in
   ker(H_Z) \\ row(H_X) and Z-logical in ker(H_X) \\ row(H_Z)) verified via
   syndrome check and binary rank increase 181 -> 182.
6. Independent reconstruction of the exact 180-group, 36,000-task depth-4
   search partition for both H_X and H_Z, and full validation of all stored
   transcripts under transcripts/.
7. Optional offline C++20/OpenMP compilation, UBSan/ASan verification, and
   bit-exact transcript replay (--replay-quick, --replay-w16, --replay-full,
   --ubsan).
"""

import argparse
import hashlib
import os
import random
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CPM_FILE = ROOT / "PP37J5L20_n740_k378_d16to20.cpm"
TRANSCRIPT_DIR = ROOT / "transcripts"
CPP_SOURCE = ROOT / "solve_pc90102.cpp"

EXPECTED_CPM_SHA256 = (
    "88f76bb4b0580c04d14df3c591edb2f2d342c8ed310d56881c75438347c7c288"
)
P = 37
L = 20
J = 5
N = L * P  # 740
PHI = (1 << P) - 1  # Phi_37(x) = 1 + x + ... + x^36

SECTORS = ("Hx", "Hz")
WEIGHTS = (6, 8, 10, 12, 14, 16, 18)

# Explicit weight-20 logical operator witnesses in (block j, shift b) format,
# corresponding to zero-based physical qubit index q = 37 * j + b.
WITNESS_X_PRIMARY = [
    (0, 9), (1, 8), (2, 19), (3, 22), (4, 29),
    (5, 7), (6, 20), (7, 35), (8, 15), (9, 24),
    (10, 4), (11, 22), (12, 11), (13, 6), (14, 5),
    (15, 14), (16, 1), (17, 24), (18, 18), (19, 31),
]

WITNESS_X_ALT = [
    (0, 5), (1, 34), (2, 3), (3, 26), (4, 27),
    (5, 10), (6, 17), (7, 15), (8, 27), (9, 29),
    (10, 33), (11, 32), (12, 4), (13, 17), (14, 12),
    (15, 8), (16, 28), (17, 32), (18, 9), (19, 3),
]

WITNESS_Z_PRIMARY = [
    (0, 4), (1, 30), (2, 13), (3, 27), (4, 12),
    (5, 22), (6, 12), (7, 17), (8, 18), (9, 13),
    (10, 35), (11, 27), (12, 26), (13, 1), (14, 8),
    (15, 36), (16, 27), (17, 7), (18, 10), (19, 13),
]


def load_cpm(path: Path = CPM_FILE):
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == EXPECTED_CPM_SHA256, (
        f"CPM SHA-256 mismatch: got {digest}, expected {EXPECTED_CPM_SHA256}"
    )
    lines = [ln.strip() for ln in raw.decode("ascii").splitlines() if ln.strip()]
    assert lines[0] == "CPM_CSS_V1", f"Unexpected header: {lines[0]}"
    hdr = lines[1].split()
    assert len(hdr) == 5, f"Unexpected metadata line: {lines[1]}"
    code_id, p_val, l_val, jx_val, jz_val = (
        hdr[0], int(hdr[1]), int(hdr[2]), int(hdr[3]), int(hdr[4])
    )
    assert (p_val, l_val, jx_val, jz_val) == (P, L, J, J)
    assert len(lines) == 2 + 2 * J
    E = [[int(x) for x in lines[2 + i].split()] for i in range(J)]
    D = [[int(x) for x in lines[2 + J + i].split()] for i in range(J)]
    for M in (E, D):
        assert all(len(row) == L for row in M)
        assert all(0 <= s < P for row in M for s in row)
    return code_id, digest, E, D


def build_binary_H(M):
    """Build H as 185 bitmask rows of length 740, column q = j * 37 + b.

    C(s)_{ab} = 1 iff b == a - s (mod 37).
    """
    rows = []
    for i in range(J):
        for a in range(P):
            mask = 0
            for j in range(L):
                b = (a - M[i][j]) % P
                mask |= 1 << (j * P + b)
            rows.append(mask)
    return rows


def rank_f2(rows):
    basis = {}
    for r in rows:
        x = r
        while x:
            msb = x.bit_length() - 1
            if msb in basis:
                x ^= basis[msb]
            else:
                basis[msb] = x
                break
    return len(basis)


def support_to_mask(pairs):
    mask = 0
    qs = []
    for j, b in pairs:
        assert 0 <= j < L and 0 <= b < P
        q = j * P + b
        assert not ((mask >> q) & 1), f"Duplicate qubit ({j},{b})"
        mask |= 1 << q
        qs.append(q)
    return mask, sorted(qs)


def verify_css_and_parity(E, D):
    Hx = build_binary_H(E)
    Hz = build_binary_H(D)
    assert len(Hx) == J * P and len(Hz) == J * P

    # Row weights = 20, column weights = 5
    assert all(r.bit_count() == L for r in Hx)
    assert all(r.bit_count() == L for r in Hz)
    for q in range(N):
        assert sum((r >> q) & 1 for r in Hx) == J
        assert sum((r >> q) & 1 for r in Hz) == J

    # Orthogonality Hx * Hz^T = 0 mod 2
    for r1 in Hx:
        for r2 in Hz:
            assert ((r1 & r2).bit_count() & 1) == 0

    # Ranks and logical dimension
    rx = rank_f2(Hx)
    rz = rank_f2(Hz)
    assert rx == 181 and rz == 181, f"Unexpected ranks: rx={rx}, rz={rz}"
    k = N - rx - rz
    assert k == 378

    # Even-weight parity proof: sum of all 37 rows in block-row 0 is all-ones
    all_ones = (1 << N) - 1
    for H in (Hx, Hz):
        for i in range(J):
            s = 0
            for a in range(P):
                s ^= H[i * P + a]
            assert s == all_ones

    # Pair-partition property: all 25 (E_i - D_k mod 37) multisets have 10 pairs
    for i in range(J):
        for k2 in range(J):
            cnt = Counter((E[i][j] - D[k2][j]) % P for j in range(L))
            assert sorted(cnt.values()) == [2] * (L // 2)

    return Hx, Hz, rx, rz, k


def verify_girth_and_mds(E, D):
    # 1. Zero 4-cycles (girth >= 6) in both Hx and Hz
    for name, M in (("E (Hx)", E), ("D (Hz)", D)):
        for r1, r2 in combinations(range(J), 2):
            diffs = [(M[r2][j] - M[r1][j]) % P for j in range(L)]
            assert len(set(diffs)) == L, f"4-cycle detected in {name} rows {r1},{r2}"

    # 2. Verify P = 37 is prime and 2 is a primitive root mod 37
    assert all(P % d != 0 for d in range(2, int(P**0.5) + 1))
    seen = set()
    x = 1
    for _ in range(P - 1):
        seen.add(x)
        x = (x * 2) % P
    assert len(seen) == P - 1 and x == 1, "2 is not a primitive root mod 37"

    # 3. Fast exact multiplication in F_{2^36} = F_2[x]/(Phi_37(x))
    # Multiply in R = F_2[x]/(x^37 - 1) and reduce mod Phi_37(x) = (1<<37)-1.
    def fmul(a, b):
        if a == 0 or b == 0:
            return 0
        res = 0
        while b:
            lsb = b & -b
            sh = lsb.bit_length() - 1
            res ^= ((a << sh) | (a >> (P - sh))) & PHI
            b ^= lsb
        if (res >> 36) & 1:
            res ^= PHI
        return res

    def to_field(M):
        F = []
        for row in M:
            frow = []
            for s in row:
                v = 1 << (s % P)
                if (v >> 36) & 1:
                    v ^= PHI
                frow.append(v)
            F.append(frow)
        return F

    # Exact 5x5 determinant via 2x2 (rows 0,1) x 3x3 (rows 2,3,4) Laplace expansion
    # over F_{2^36} (characteristic 2 -> all signs are +1).
    def check_all_5x5_mds(name, M):
        F = to_field(M)
        # Precompute all C(20, 2) = 190 2x2 minors on rows (0, 1)
        m2 = {}
        for c1, c2 in combinations(range(L), 2):
            m2[(c1, c2)] = fmul(F[0][c1], F[1][c2]) ^ fmul(F[0][c2], F[1][c1])
        # Precompute all C(20, 3) = 1140 3x3 minors on rows (2, 3, 4)
        m3 = {}
        for c1, c2, c3 in combinations(range(L), 3):
            d23_1 = fmul(F[3][c2], F[4][c3]) ^ fmul(F[3][c3], F[4][c2])
            d23_2 = fmul(F[3][c1], F[4][c3]) ^ fmul(F[3][c3], F[4][c1])
            d23_3 = fmul(F[3][c1], F[4][c2]) ^ fmul(F[3][c2], F[4][c1])
            m3[(c1, c2, c3)] = (
                fmul(F[2][c1], d23_1)
                ^ fmul(F[2][c2], d23_2)
                ^ fmul(F[2][c3], d23_3)
            )
        nonzero = 0
        total = 0
        for cols in combinations(range(L), 5):
            total += 1
            det = 0
            c0, c1, c2, c3, c4 = cols
            det ^= fmul(m2[(c0, c1)], m3[(c2, c3, c4)])
            det ^= fmul(m2[(c0, c2)], m3[(c1, c3, c4)])
            det ^= fmul(m2[(c0, c3)], m3[(c1, c2, c4)])
            det ^= fmul(m2[(c0, c4)], m3[(c1, c2, c3)])
            det ^= fmul(m2[(c1, c2)], m3[(c0, c3, c4)])
            det ^= fmul(m2[(c1, c3)], m3[(c0, c2, c4)])
            det ^= fmul(m2[(c1, c4)], m3[(c0, c2, c3)])
            det ^= fmul(m2[(c2, c3)], m3[(c0, c1, c4)])
            det ^= fmul(m2[(c2, c4)], m3[(c0, c1, c3)])
            det ^= fmul(m2[(c3, c4)], m3[(c0, c1, c2)])
            assert det != 0, f"Singular 5x5 submatrix in {name}: {cols}"
            nonzero += 1
        assert total == 15504 and nonzero == 15504
        return nonzero

    nx = check_all_5x5_mds("E (Hx)", E)
    nz = check_all_5x5_mds("D (Hz)", D)
    return nx, nz


def verify_witnesses(Hx, Hz, rx, rz):
    results = []
    checks = [
        ("X (primary)", WITNESS_X_PRIMARY, Hz, Hx, rx),
        ("X (alternate)", WITNESS_X_ALT, Hz, Hx, rx),
        ("Z (primary)", WITNESS_Z_PRIMARY, Hx, Hz, rz),
    ]
    for label, pairs, H_chk, H_stab, r_stab in checks:
        mask, qs = support_to_mask(pairs)
        w = len(qs)
        assert w == 20
        # Check syndrome H_chk * v^T = 0
        for row in H_chk:
            assert ((row & mask).bit_count() & 1) == 0, f"{label} failed syndrome!"
        # Check v not in row(H_stab) via rank increase
        aug_rank = rank_f2(H_stab + [mask])
        assert aug_rank == r_stab + 1, (
            f"{label} is a stabilizer! aug_rank={aug_rank}, r_stab={r_stab}"
        )
        results.append((label, w, aug_rank, qs))
    return results


def expected_group_tasks(M):
    """Independently compute the exact depth-4 task count per (j0, j1) group."""
    chk_q = [[[0] * L for _ in range(P)] for _ in range(J)]
    q_chk = [[0] * J for _ in range(N)]
    q_bit = [[0] * J for _ in range(N)]
    for j in range(L):
        for b in range(P):
            q = j * P + b
            for i in range(J):
                a = (b + M[i][j]) % P
                q_chk[q][i] = a
                q_bit[q][i] = 1 << a
                chk_q[i][a][j] = q

    counts = {}
    grp = 0
    for j0 in range(15):  # 0..14 by MDS bound
        q0 = j0 * P
        a0, a1 = q_chk[q0][0], q_chk[q0][1]
        for j1 in range(j0 + 1, L):
            q1 = chk_q[0][a0][j1]
            ntasks = 0
            for j2 in range(j0 + 1, L):
                q2 = chk_q[1][a1][j2]
                U3 = [q_bit[q0][k] ^ q_bit[q1][k] ^ q_bit[q2][k] for k in range(J)]
                forb = set()
                for jj in range(j0):
                    for bb in range(P):
                        forb.add(jj * P + bb)
                forb.add(q0)
                for jj in range(j0 + 1, j1 + 1):
                    forb.add(chk_q[0][a0][jj])
                for jj in range(j0 + 1, j2 + 1):
                    forb.add(chk_q[1][a1][jj])
                brow = min(
                    (i for i in range(J) if U3[i] != 0),
                    key=lambda i: (U3[i].bit_count(), i),
                )
                ab = (U3[brow] & -U3[brow]).bit_length() - 1
                for j3 in range(j0, L):
                    q3 = chk_q[brow][ab][j3]
                    if q3 in forb:
                        continue
                    forb.add(q3)
                    ntasks += 1
            counts[(grp, j0, j1)] = ntasks
            grp += 1
    assert grp == 180
    assert sum(counts.values()) == 36000
    return counts


def validate_transcript(sector: str, W: int, text: str, exp_counts: dict, expect_zero_hits: bool = True):
    """Strictly validate a 180-record transcript; raises AssertionError on any defect."""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    assert len(lines) == 182, f"Expected 182 non-empty lines, got {len(lines)}"
    h1, h2 = lines[0], lines[1]
    assert h1.startswith(f"# PC-090102 exact transcript sector={sector} W={W} "), (
        f"Bad header 1: {h1}"
    )
    assert h2 == "# grp j0 j1 tasks nodes pk sub_nodes hits", f"Bad header 2: {h2}"

    # Parse header summary fields
    kv = {}
    for tok in h1.split()[4:]:
        assert "=" in tok
        k, v = tok.split("=", 1)
        kv[k] = v
    assert kv["sector"] == sector
    assert int(kv["W"]) == W
    hdr_tasks = int(kv["total_tasks"])
    hdr_nodes = int(kv["total_nodes"])
    hdr_pk = int(kv["total_pk"])
    hdr_sub = int(kv["total_sub"])
    hdr_hits = int(kv["total_hits"])

    seen_grps = set()
    sum_tasks = sum_nodes = sum_pk = sum_sub = sum_hits = 0
    for idx, ln in enumerate(lines[2:]):
        parts = ln.split()
        assert len(parts) == 8, f"Row {idx} has {len(parts)} fields"
        grp, j0, j1, tasks, nodes, pk, sub_nodes, hits = (int(x) for x in parts)
        assert grp == idx, f"Expected grp={idx}, got {grp}"
        key = (grp, j0, j1)
        assert key in exp_counts, f"Unexpected group key {key}"
        assert grp not in seen_grps, f"Duplicate group {grp}"
        seen_grps.add(grp)
        assert tasks == exp_counts[key], (
            f"Task count mismatch at {key}: got {tasks}, expected {exp_counts[key]}"
        )
        assert nodes >= tasks, f"Row {grp}: nodes={nodes} < tasks={tasks}"
        assert pk >= 0 and sub_nodes >= 0 and hits >= 0
        if expect_zero_hits:
            assert hits == 0, f"Unexpected nonzero hit at {sector} W={W} grp={grp}"
        sum_tasks += tasks
        sum_nodes += nodes
        sum_pk += pk
        sum_sub += sub_nodes
        sum_hits += hits

    assert len(seen_grps) == 180
    assert sum_tasks == hdr_tasks == 36000
    assert sum_nodes == hdr_nodes
    assert sum_pk == hdr_pk
    assert sum_sub == hdr_sub
    assert sum_hits == hdr_hits
    if expect_zero_hits:
        assert hdr_hits == 0

    return {
        "sector": sector,
        "W": W,
        "tasks": sum_tasks,
        "nodes": sum_nodes,
        "pk": sum_pk,
        "sub": sum_sub,
        "hits": sum_hits,
    }


def replay_cpp(max_W: int, ubsan: bool = False):
    assert CPP_SOURCE.exists(), f"Missing {CPP_SOURCE}"
    with tempfile.TemporaryDirectory(prefix="pc90102_replay_") as tmpdir:
        tmp = Path(tmpdir)
        exe = tmp / ("solve_ubsan" if ubsan else "solve_pc90102")
        if ubsan:
            cmd = [
                "g++", "-O2", "-g", "-fsanitize=undefined,address",
                "-fopenmp", "-std=c++20", str(CPP_SOURCE), "-o", str(exe),
            ]
        else:
            cmd = [
                "g++", "-O3", "-march=native",
                "-fopenmp", "-std=c++20", str(CPP_SOURCE), "-o", str(exe),
            ]
        print(
            "[compile]",
            "g++",
            "-O2 -g -fsanitize=undefined,address" if ubsan else "-O3 -march=native",
            "-fopenmp -std=c++20",
            CPP_SOURCE.name,
            "-o",
            exe.name,
            flush=True,
        )
        subprocess.run(cmd, check=True)

        env = os.environ.copy()
        if ubsan and "OMP_NUM_THREADS" not in env:
            env["OMP_NUM_THREADS"] = "8"

        weights_to_run = (12,) if ubsan else tuple(w for w in WEIGHTS if w <= max_W)
        for W in weights_to_run:
            for sector in SECTORS:
                out_tr = tmp / f"tr_{sector}_W{W}.txt"
                run_cmd = [
                    str(exe), "--cpm", str(CPM_FILE),
                    "--mode", sector, "--W", str(W), "--out", str(out_tr),
                ]
                print(f"[replay{' UBSan' if ubsan else ''}] {sector} W={W}", flush=True)
                subprocess.run(run_cmd, check=True, env=env)
                ref_tr = TRANSCRIPT_DIR / f"tr_{sector}_W{W}.txt"
                assert ref_tr.exists(), f"Missing reference transcript {ref_tr}"
                got_text = out_tr.read_text(encoding="ascii")
                ref_text = ref_tr.read_text(encoding="ascii")
                assert got_text == ref_text, (
                    f"BIT-EXACT REPLAY MISMATCH for {sector} W={W}!"
                )
                print(f"  -> BIT-EXACT MATCH with {ref_tr.name}", flush=True)


def main():
    parser = argparse.ArgumentParser(description="PC-090102 independent verifier")
    parser.add_argument("--quick", action="store_true", help="Algebraic + transcript audit only (default)")
    parser.add_argument("--replay-quick", action="store_true", help="Compile & bit-exact replay W<=14")
    parser.add_argument("--replay-w16", action="store_true", help="Compile & bit-exact replay W<=16")
    parser.add_argument("--replay-full", action="store_true", help="Compile & bit-exact replay W<=18")
    parser.add_argument("--ubsan", action="store_true", help="Compile with UBSan+ASan and replay W=12")
    args = parser.parse_args()

    print("=== PC-090102 Independent Verification Suite ===")
    code_id, digest, E, D = load_cpm()
    print(f"[1] Frozen CPM verified: {code_id}, SHA-256={digest}")

    Hx, Hz, rx, rz, k = verify_css_and_parity(E, D)
    print(f"[2] CSS verified: n={N}, rank(Hx)={rx}, rank(Hz)={rz}, k={k}, "
          f"row_wt={L}, col_wt={J}, 1_740 in row(Hx) cap row(Hz) => all kernel weights EVEN")

    nx, nz = verify_girth_and_mds(E, D)
    print(f"[3] Girth >= 6 verified (0 four-cycles in Hx and Hz); "
          f"ord_37(2)=36 => Phi_37 irreducible; "
          f"MDS over F_{{2^36}} verified for all {nx} (E) and {nz} (D) 5x5 submatrices => min block j_0 <= 14")

    wres = verify_witnesses(Hx, Hz, rx, rz)
    print("[4] Upper-bound weight-20 logical witnesses verified:")
    for label, w, aug_rank, qs in wres:
        print(f"    {label}: weight={w}, syndrome=0, augmented_rank={aug_rank} (181+1)")
        print(f"      zero-based support (q=37*j+b): {' '.join(map(str, qs))}")

    exp_Hx = expected_group_tasks(E)
    exp_Hz = expected_group_tasks(D)
    print(f"[5] Independent depth-4 partition verified: 180 groups, 36,000 tasks in both Hx and Hz")

    print("[6] Validating all 14 exact deterministic transcripts (W = 6..18, Hx and Hz):")
    exp_map = {"Hx": exp_Hx, "Hz": exp_Hz}
    for W in WEIGHTS:
        for sector in SECTORS:
            tr_path = TRANSCRIPT_DIR / f"tr_{sector}_W{W}.txt"
            assert tr_path.exists(), f"Missing transcript {tr_path}"
            info = validate_transcript(sector, W, tr_path.read_text(encoding="ascii"), exp_map[sector])
            print(
                f"    {sector} W={W:2d}: tasks={info['tasks']:,}, nodes={info['nodes']:,}, "
                f"pk={info['pk']:,}, sub={info['sub']:,}, hits={info['hits']}"
            )

    if args.ubsan:
        print("[7] Running UBSan + ASan replay at W=12...")
        replay_cpp(12, ubsan=True)
    if args.replay_quick:
        print("[7] Running C++20/OpenMP bit-exact replay through W=14...")
        replay_cpp(14, ubsan=False)
    if args.replay_w16:
        print("[7] Running C++20/OpenMP bit-exact replay through W=16...")
        replay_cpp(16, ubsan=False)
    if args.replay_full:
        print("[7] Running full C++20/OpenMP bit-exact replay through W=18...")
        replay_cpp(18, ubsan=False)

    print("ALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
