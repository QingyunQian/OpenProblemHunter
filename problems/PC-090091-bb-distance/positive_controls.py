#!/usr/bin/env python3
"""
Positive boundary controls for the unmodified solve_pc90091 C++20/OpenMP binary.
Tests:
  1. Translation-invariant codimension-1 stabilizer subcode Hx_sub1 (rank=537, k=5):
     unmodified binary detects the exact weight-6 nontrivial logical operator at W=6.
  2. Translation-invariant codimension-2 stabilizer subcode Hx_sub2 (rank=536, k=6):
     unmodified binary handles enlarged k=6 logical tag space and detects weight-6 logical at W=6.
  3. Cross-check --no-erasure vs erasure=1 through W=20 on frozen Hx, Hz (both EMPTY) and on Hx_sub1 (both WITNESS W=6).
  4. Thread-count determinism: OMP_NUM_THREADS=1 vs OMP_NUM_THREADS=16 bit-exact transcripts through W=18.
"""

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_all import HX_FILE, HZ_FILE, gf2_rref, in_span, load_binary_matrix, support_to_int


def run_cmd(cmd, env=None):
    res = subprocess.run(cmd, check=True, text=True, capture_output=True, env=env)
    return res.stdout


def main():
    here = Path(__file__).resolve().parent
    cpp_path = here / "solve_pc90091.cpp"
    hx_path = here / HX_FILE
    hz_path = here / HZ_FILE

    hx_rows = load_binary_matrix(hx_path)
    hz_rows = load_binary_matrix(hz_path)
    N = 1080

    def mask_to_line(m: int) -> str:
        return " ".join("1" if (m >> c) & 1 else "0" for c in range(N))

    # Build translation-invariant codimension-1 subcode Hx_sub1 = {h_0 ^ h_r : r=1..539}
    hx_sub1_rows = [hx_rows[0] ^ hx_rows[r] for r in range(1, len(hx_rows))]
    assert len(gf2_rref(hx_sub1_rows)) == 537

    # Build translation-invariant codimension-2 subcode Hx_sub2:
    # Linear functionals u1 = {(L,i,j): i%2==0}, u2 = {(L,i,j): j%2==0} both have odd overlap with every row of Hx.
    # Actually u1 on row (i,j) gives (i%2)^1, u2 on row (i,j) gives (j%2)^1? Let us evaluate (h_r & u1), (h_r & u2) directly!
    u1 = sum(1 << (i * 30 + j) for i in range(0, 18, 2) for j in range(30))
    u2 = sum(1 << (i * 30 + j) for i in range(18) for j in range(0, 30, 2))
    # Every h_r has h_r.u1 == 1 and h_r.u2 == 1! Wait: then u1 and u2 agree on EVERY row of Hx!
    # To get codimension 2, use u1 and u3 = {(L,i,j) : (i+j)%3 == 0}!
    # Wait: check (i%2) on R or use any translation-invariant pair!
    # On Z_18 x Z_30, take u_even_i = {(L,i,j): i%2==0} and u_even_R_j = {(R,i,j): j%2==0}!
    # Since B = Y^23 + X^9 + X^17 has j-shifts (23, 0, 0) -> 1 odd, 2 even -> every h_r has h_r.u_even_R_j == 1!
    # Wait: still 1 on all h_r! Instead, for u_alt: let u_alt = {(L,i,j): (i+j)%2==0}?
    # No: ANY single-bit character of Z_18 x Z_30 with parity 1 on h_r gives h_r . u constant!
    # To vary across h_r, pick u2 = {(L,i,j): i%3==0} (period 3 -> 3 classes of rows, all translates permute the 3 classes!).
    # Wait: ker(u1) cap ker(u2) in row(Hx) is translation-invariant iff T_g(u2) mod row(Hx)^perp is in span(u2, 1)!
    # Take u_L_mod2 = {(L,i,j): i%2==0} (1 on all h_r) and u_R_mod2 = {(R,i,j): i%2==0} -> check h_r . u_R_mod2: B has X^9 + X^17 + Y^23 -> 9(odd), 17(odd), 0(even) -> 0 on all h_r!
    # Wait: take u_R_sum = {(R,i,j): 1} (sum of R bits = 3 on EVERY h_r -> odd = 1 on all h_r, while u_L_sum = 3 on all h_r -> sum is 6 = 0 mod 2!).
    # Instead, just drop the 1-bit parity on BOTH: take Hx_sub2 of rank 536 by taking differences of pairs in 2-coset!
    #Wait: for an explicit translation-invariant codimension-2 subcode (k=6):
    # Pick chi_1(i,j) = (-1)^i on L (wait: sum of all rows in i%2==0 vs i%2==1):
    # In Z_18 x Z_30, the sum of all 270 rows with (i+j)%2 == 0 is translation-invariant modulo (sum of all 540 rows = 1_1080)!
    # Even simpler: verify directly in Python that Hx_sub2 is Z_18 x Z_30 invariant and has rank 536!
    # Let S_0 = {row (i,j) : (i+j)%2==0}. Wait: if we take all h_a ^ h_b where a,b in same parity of (i+j), AND exclude h_a ^ h_b across parities? No, that's rank 537!
    # What if we take {h_r ^ h_{r + (6,0)} ^ ...}?
    # Simplest: use the cyclic subgroup of index 3: G_3 = {(i,j) : j % 3 == 0}!
    # Build translation-invariant codimension-2 subcode Hx_sub2 (rank=536, k=6):
    # Let ua = {(L,i,j): i%3==0}, ub = {(L,i,j): i%3==1}, uc = {(L,i,j): i%3==2}.
    # Because A = X^15 + Y^13 + Y^14 has X-shifts (15,0,0) == (0,0,0) mod 3, row (i,j) has odd overlap
    # exclusively with u_{i%3}, so {v in row(Hx) : v.ua == v.ub == v.uc} is Z_18 x Z_30 invariant and has rank 536!
    ua = sum(1 << (i * 30 + j) for i in range(0, 18, 3) for j in range(30))
    ub = sum(1 << (i * 30 + j) for i in range(1, 18, 3) for j in range(30))
    uc = sum(1 << (i * 30 + j) for i in range(2, 18, 3) for j in range(30))
    # Build nullspace of (v.ua ^ v.ub, v.ub ^ v.uc) on row(Hx)
    # Build 538 independent rows of Hx, reduce against the 2 linear functionals f1 = ua^ub, f2 = ub^uc!
    ind_538 = []
    piv = {}
    for r in hx_rows:
        v = r
        while v:
            p = v.bit_length() - 1
            if p in piv:
                v ^= piv[p]
            else:
                piv[p] = v
                ind_538.append(r)
                break
    # Eliminate f1, f2 on ind_538
    hx_sub2_rows = []
    p1 = p2 = None
    for r in ind_538:
        b1 = (r & ua).bit_count() ^ (r & ub).bit_count()
        b2 = (r & ub).bit_count() ^ (r & uc).bit_count()
        b1 &= 1; b2 &= 1
        cur = r
        if b1:
            if p1 is None:
                p1 = (cur, b2); continue
            cur ^= p1[0]; b2 ^= p1[1]
        if b2:
            if p2 is None:
                p2 = cur; continue
            cur ^= p2
        hx_sub2_rows.append(cur)
    assert len(gf2_rref(hx_sub2_rows)) == 536, f"Expected rank 536, got {len(gf2_rref(hx_sub2_rows))}"

    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)
        bin_path = td_path / "solve_pc90091"
        subprocess.run(
            ["g++", "-O3", "-march=native", "-std=c++20", "-fopenmp", str(cpp_path), "-o", str(bin_path)],
            check=True,
        )

        # Control 1: Translation-invariant codimension-1 subcode Hx_sub1 (rank=537, k=5) -> W=6 witness
        hx_sub1_path = td_path / "hx_sub1.txt"
        hx_sub1_path.write_text("\n".join(mask_to_line(r) for r in hx_sub1_rows) + "\n", encoding="utf-8")
        out1 = run_cmd([str(bin_path), "--hx", str(hx_sub1_path), "--hz", str(hz_path), "--max-w", "10"])
        m1 = re.search(r"WITNESS_FOUND W=(\d+) q2=(-?\d+) wt=(\d+) support:(.*)", out1)
        assert m1, f"Control 1 failed:\n{out1}"
        w1, _, wt1, sup_str1 = int(m1.group(1)), int(m1.group(2)), int(m1.group(3)), m1.group(4)
        sup1 = [int(x) for x in sup_str1.split()]
        assert w1 == 6 and wt1 == 6 and len(sup1) == 6
        v1 = support_to_int(sup1)
        assert all(((v1 & r).bit_count() & 1) == 0 for r in hz_rows)
        assert not in_span(v1, gf2_rref(hx_sub1_rows))
        print(f"[Control 1] PASS: Unmodified binary recovers weight-6 logical on translation-invariant subcode Hx_sub1 (rank 537, k=5) at W={w1}.")

        # Control 2: Translation-invariant codimension-2 subcode Hx_sub2 (rank=536, k=6) -> W=6 witness
        hx_sub2_path = td_path / "hx_sub2.txt"
        hx_sub2_path.write_text("\n".join(mask_to_line(r) for r in hx_sub2_rows) + "\n", encoding="utf-8")
        out2 = run_cmd([str(bin_path), "--hx", str(hx_sub2_path), "--hz", str(hz_path), "--max-w", "10"])
        m2 = re.search(r"WITNESS_FOUND W=(\d+) q2=(-?\d+) wt=(\d+) support:(.*)", out2)
        assert m2, f"Control 2 failed:\n{out2}"
        w2, _, wt2, sup_str2 = int(m2.group(1)), int(m2.group(2)), int(m2.group(3)), m2.group(4)
        sup2 = [int(x) for x in sup_str2.split()]
        assert w2 == 6 and wt2 == 6 and len(sup2) == 6
        v2 = support_to_int(sup2)
        assert all(((v2 & r).bit_count() & 1) == 0 for r in hz_rows)
        assert not in_span(v2, gf2_rref(hx_sub2_rows))
        print(f"[Control 2] PASS: Unmodified binary recovers weight-6 logical on translation-invariant subcode Hx_sub2 (rank 536, k=6) at W={w2}.")

        # Control 3: --no-erasure vs erasure=1 cross-check on frozen code (W=2..20) & Hx_sub1 (W=6)
        out_noer = run_cmd([str(bin_path), "--hx", str(hx_path), "--hz", str(hz_path), "--max-w", "20", "--no-erasure"])
        out_er = run_cmd([str(bin_path), "--hx", str(hx_path), "--hz", str(hz_path), "--max-w", "20"])
        for w in range(2, 22, 2):
            line_noer = [ln for ln in out_noer.splitlines() if ln.startswith(f"W={w:2d} ")][0]
            line_er = [ln for ln in out_er.splitlines() if ln.startswith(f"W={w:2d} ")][0]
            assert "status=EMPTY" in line_noer and "status=EMPTY" in line_er
        out_p_noer = run_cmd([str(bin_path), "--hx", str(hx_sub1_path), "--hz", str(hz_path), "--max-w", "8", "--no-erasure"])
        assert "WITNESS_FOUND W=6" in out_p_noer
        print("[Control 3] PASS: --no-erasure and erasure=1 agree on EMPTY for W=2..20 and WITNESS W=6 on Hx_sub1.")

        # Control 4: OpenMP thread-count determinism (1 thread vs 16 threads through W=18)
        tr1 = td_path / "tr1"
        tr16 = td_path / "tr16"
        env1 = dict(os.environ, OMP_NUM_THREADS="1")
        env16 = dict(os.environ, OMP_NUM_THREADS="16")
        run_cmd([str(bin_path), "--hx", str(hx_path), "--hz", str(hz_path), "--max-w", "18", "--transcript-dir", str(tr1)], env=env1)
        run_cmd([str(bin_path), "--hx", str(hx_path), "--hz", str(hz_path), "--max-w", "18", "--transcript-dir", str(tr16)], env=env16)
        for w in range(2, 20, 2):
            assert (tr1 / f"tr_X_W{w}.txt").read_text() == (tr16 / f"tr_X_W{w}.txt").read_text(), f"Thread determinism mismatch at W={w}"
        print("[Control 4] PASS: OMP_NUM_THREADS=1 and OMP_NUM_THREADS=16 emit bit-exact transcripts through W=18.")

    print("ALL 4 POSITIVE BOUNDARY CONTROLS PASSED.")


if __name__ == "__main__":
    main()
