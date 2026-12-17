#!/usr/bin/env python3
"""Positive boundary control suite for solve_pc90102.cpp.

Constructs deterministic girth-6 (no 4-cycles) 5 x 20, P = 37 shift matrices
with planted kernel codewords covering:
1. W = 12, max check degree 2, min occupied block j_0 = 2.
2. W = 14, max check degree 4 (row 2), min occupied block j_0 = 1.
3. W = 14, multi-bit-per-block (2 bits in block 1, 2 bits in block 4), tested
   at both W <= 14 and W <= 16 (verifying smaller-weight detection inside a
   larger-weight search).
4. W = 16, max check degree 2, min occupied block j_0 = 0.
5. W = 16, max check degree 4 (row 0, the ping-pong start row), j_0 = 3.

Compiles the unmodified solve_pc90102.cpp into a temporary binary and asserts
exact recovery of every planted codeword and its exact canonical multiplicity.
"""

import os
import random
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CPP_SOURCE = ROOT / "solve_pc90102.cpp"
P, L, J = 37, 20, 5


def has_4cycle(M):
    for r1 in range(J):
        for r2 in range(r1 + 1, J):
            diffs = {(M[r2][j] - M[r1][j]) % P for j in range(L)}
            if len(diffs) < L:
                return True
    return False


def verify_codeword(M, support):
    for i in range(J):
        counts = {}
        for j, b in support:
            a = (b + M[i][j]) % P
            counts[a] = counts.get(a, 0) + 1
        if any(v % 2 != 0 for v in counts.values()):
            return False
    return True


def make_planted_matrix(seed, active_cols, deg4_row=None):
    rng = random.Random(seed)
    other_cols = [c for c in range(L) if c not in active_cols]
    for _ in range(200):
        M = [[None] * L for _ in range(J)]
        ok_all = True
        for i in range(J):
            row_ok = False
            for _ in range(500):
                cols = list(active_cols)
                rng.shuffle(cols)
                groups = []
                if i == deg4_row:
                    groups.append(cols[:4])
                    rest = cols[4:]
                else:
                    rest = cols
                for t in range(0, len(rest), 2):
                    groups.append(rest[t : t + 2])
                for c in other_cols:
                    groups.append([c])

                bad_pair = False
                for g in groups:
                    if len(g) >= 2:
                        for a_idx in range(len(g)):
                            for b_idx in range(a_idx + 1, len(g)):
                                c1, c2 = g[a_idx], g[b_idx]
                                for r1 in range(i):
                                    if M[r1][c1] == M[r1][c2]:
                                        bad_pair = True
                                        break
                                if bad_pair:
                                    break
                            if bad_pair:
                                break
                    if bad_pair:
                        break
                if bad_pair:
                    continue

                used_diffs = [set() for _ in range(i)]
                row_vals = [None] * L
                placed = True
                for g in groups:
                    cands = list(range(P))
                    rng.shuffle(cands)
                    found = False
                    for v in cands:
                        good = True
                        for r1 in range(i):
                            new_ds = set()
                            for c in g:
                                d = (v - M[r1][c]) % P
                                if d in used_diffs[r1] or d in new_ds:
                                    good = False
                                    break
                                new_ds.add(d)
                            if not good:
                                break
                        if good:
                            for c in g:
                                row_vals[c] = v
                            for r1 in range(i):
                                for c in g:
                                    used_diffs[r1].add((v - M[r1][c]) % P)
                            found = True
                            break
                    if not found:
                        placed = False
                        break
                if placed:
                    M[i] = row_vals
                    row_ok = True
                    break
            if not row_ok:
                ok_all = False
                break
        if ok_all and not has_4cycle(M):
            support = [(j, 0) for j in active_cols]
            assert verify_codeword(M, support)
            return M, support
    raise RuntimeError("Failed to construct planted girth-6 matrix")


def make_planted_multibit(seed):
    support = [(1, 0), (1, 7), (4, 0), (4, 11)] + [(j, 0) for j in range(5, 15)]
    rng = random.Random(seed)
    for _ in range(200):
        M = [[None] * L for _ in range(J)]
        ok_all = True
        for i in range(J):
            row_ok = False
            for _ in range(1000):
                singles = list(range(5, 15))
                rng.shuffle(singles)
                components = [
                    [(1, 0), (singles[0], 0), (singles[1], 7)],
                    [(4, 0), (singles[2], 0), (singles[3], 11)],
                    [(singles[4], 0), (singles[5], 0)],
                    [(singles[6], 0), (singles[7], 0)],
                    [(singles[8], 0), (singles[9], 0)],
                ] + [[(c, 0)] for c in [0, 2, 3, 15, 16, 17, 18, 19]]
                used_diffs = [set() for _ in range(i)]
                row_vals = [None] * L
                placed = True
                for comp in components:
                    cands = list(range(P))
                    rng.shuffle(cands)
                    found = False
                    for base in cands:
                        good = True
                        for r1 in range(i):
                            new_ds = set()
                            for c, off in comp:
                                v = (base + off) % P
                                d = (v - M[r1][c]) % P
                                if d in used_diffs[r1] or d in new_ds:
                                    good = False
                                    break
                                new_ds.add(d)
                            if not good:
                                break
                        if good:
                            for c, off in comp:
                                row_vals[c] = (base + off) % P
                            for r1 in range(i):
                                for c, off in comp:
                                    used_diffs[r1].add(((base + off) - M[r1][c]) % P)
                            found = True
                            break
                    if not found:
                        placed = False
                        break
                if placed:
                    M[i] = row_vals
                    row_ok = True
                    break
            if not row_ok:
                ok_all = False
                break
        if ok_all and not has_4cycle(M):
            assert verify_codeword(M, support)
            return M, support
    raise RuntimeError("Failed to construct multibit planted matrix")


def write_cpm(path: Path, M):
    with path.open("w", encoding="ascii") as f:
        f.write("CPM_CSS_V1\nPOSCTRL 37 20 5 5\n")
        for row in M:
            f.write(" ".join(map(str, row)) + "\n")
        for row in M:
            f.write(" ".join(map(str, row)) + "\n")


def parse_witnesses(tr_path: Path):
    wits = []
    tot_hits = None
    for ln in tr_path.read_text(encoding="ascii").splitlines():
        if ln.startswith("# PC-090102 exact transcript "):
            for tok in ln.split()[4:]:
                k, v = tok.split("=", 1)
                if k == "total_hits":
                    tot_hits = int(v)
        elif ln.startswith("# WITNESS "):
            qs = sorted(int(x) for x in ln.split()[3:])
            wits.append(qs)
    return tot_hits, wits


def main():
    print("=== PC-090102 Positive Control Suite ===")
    with tempfile.TemporaryDirectory(prefix="pc90102_pos_") as tmpdir:
        tmp = Path(tmpdir)
        exe = tmp / "solve_pc90102"
        cmd = [
            "g++", "-O3", "-march=native", "-fopenmp", "-std=c++20",
            str(CPP_SOURCE), "-o", str(exe),
        ]
        subprocess.run(cmd, check=True)

        m12, s12 = make_planted_matrix(101, list(range(2, 14)), deg4_row=None)
        m14d4, s14d4 = make_planted_matrix(102, list(range(1, 15)), deg4_row=2)
        m14m, s14m = make_planted_multibit(105)
        m16d2, s16d2 = make_planted_matrix(103, list(range(0, 16)), deg4_row=None)
        m16d4, s16d4 = make_planted_matrix(104, list(range(3, 19)), deg4_row=0)

        cases = [
            ("w12_deg2", m12, s12, 12, 1),
            ("w14_deg4_row2", m14d4, s14d4, 14, 1),
            ("w14_multibit_at_W14", m14m, s14m, 14, 2),
            ("w14_multibit_at_W16", m14m, s14m, 16, 2),
            ("w16_deg2", m16d2, s16d2, 16, 1),
            ("w16_deg4_row0", m16d4, s16d4, 16, 1),
        ]

        for name, M, supp, W, exp_hits in cases:
            cpm_path = tmp / f"{name}.cpm"
            tr_path = tmp / f"{name}.tr"
            write_cpm(cpm_path, M)
            subprocess.run(
                [str(exe), "--cpm", str(cpm_path), "--mode", "Hx", "--W", str(W), "--out", str(tr_path)],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            tot_hits, wits = parse_witnesses(tr_path)
            assert tot_hits == exp_hits, f"{name}: got hits={tot_hits}, expected {exp_hits}"
            exp_q = sorted(j * P + b for j, b in supp)
            assert exp_q in wits, f"{name}: planted support {exp_q} not in {wits}"
            for w in wits:
                pairs = [divmod(q, P) for q in w]
                assert verify_codeword(M, pairs), f"{name}: invalid returned witness {w}"
            print(f"  PASS {name:22s}: W={W}, hits={tot_hits}/{exp_hits}, exact planted support recovered")

    print("ALL 6 POSITIVE CONTROL CASES PASSED.")


if __name__ == "__main__":
    main()
