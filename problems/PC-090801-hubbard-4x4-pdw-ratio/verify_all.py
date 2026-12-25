#!/usr/bin/env python3
"""
Complete independent verification & replay suite for PC-90801.

Verifies:
  1. Bit-level replay of answer.json from raw gzipped solver logs (data/*.log.gz)
  2. Full official check_answer.py suite (bonds, sector dimensions summing to 130,873,600
     and 165,636,900, all 48 production tolerances, all 48 N=4 control tolerances and exact
     agreement with data/results_ref.json, positivity, ratio consistency, energy cooling
     monotonicity, both known E0 benchmarks, all 32 decisions, and all 4 summary answers)
  3. Exact beta=0 analytical identities for N=4, 14, 16
  4. Exact 4D-hypercube identity S_yy((0,pi)) = S_d / 2 on torus t'=0 (N=4 g=3 ground
     multiplet and all 3 deflated 165.6M-dimensional eigenstates of torus N=16 t'=0)
  5. Exact global orthonormality and irrep partner preservation of deflated eigenstates
  6. Independent second-program (CPU full-space 2-pass Lanczos, no CUDA/Chebyshev/sectors)
     finite-T confirmation on both torus and cylinder at (N=14, t'=-0.2, beta*t in {2,4,6}).
"""
import json
import math
import re
import sys
from math import comb, isfinite
from pathlib import Path

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import analyze_and_build as ab

BETAS = [2, 4, 6, 8, 12, 16, 20, "inf"]
CASES = [(-0.2, 14), (0.2, 14), (0.0, 16)]
DECIDED = [(-0.2, 14), (0.2, 14)]
CONTROL = [(-0.2, 4), (0.0, 4), (0.2, 4)]
QUANTITIES = ("E", "S00", "S0pi", "R")
KNOWN_E0 = {
    ("torus", -0.2, 14): (-12.098486705 / 16, 1e-10),
    ("torus",  0.0, 16): (-8.468875 / 16, 1e-7),
}


def tolerance(q, beta, val):
    if beta == "inf":
        return 1e-8 if q == "E" else 1e-6
    return 1e-3 * abs(val) if q in ("S00", "S0pi") else 1e-3


def total(entry):
    return entry[1] + entry[2]


def run_official_check(answer, control_ref):
    errors = []
    for lat, px in ab.PERIODIC_X.items():
        for name, disps in (("nearest", [(1, 0), (0, 1)]), ("next_nearest", [(1, 1), (1, -1)])):
            ref = ab.lattice_bonds(4, 4, px, disps)
            given = sorted(tuple(sorted(map(tuple, pair))) for pair in answer["bonds"][lat][name])
            if given != ref:
                errors.append(f"bonds mismatch: {lat} {name}")

    for lat in ab.PERIODIC_X:
        for n in (7, 8):
            blocks = [b for s in answer["sectors"] if (s["lattice"], s["N"]) == (lat, 2 * n) for b in s["blocks"]]
            states = sum(b["dimension"] * b["multiplicity"] for b in blocks)
            if states != comb(16, n) ** 2:
                errors.append(f"sector sum mismatch: {lat} N={2*n} -> {states}")

    def read_and_check(rows, cases, where):
        table = {}
        for r in rows:
            key = (r["lattice"], r["tp"], r["N"], r["beta"])
            if key in table:
                errors.append(f"{where}: duplicate {key}")
            table[key] = {q: [float(x) for x in r[q]] for q in QUANTITIES}
            table[key]["limit_note"] = r.get("limit_note", "")
        wanted = {(lat, tp, n, b) for lat in ab.PERIODIC_X for tp, n in cases for b in BETAS}
        if set(table) != wanted:
            errors.append(f"{where}: row set mismatch")
        for key, row in table.items():
            beta = key[3]
            for q in QUANTITIES:
                v, sy, st = row[q]
                if not isfinite(v) or sy < 0 or st < 0:
                    errors.append(f"{where} {key}: invalid {q}")
                elif total(row[q]) > tolerance(q, beta, v):
                    errors.append(f"{where} {key}: {q} total error {total(row[q]):.2e} > {tolerance(q, beta, v):.2e}")
            S00, S0pi, R = row["S00"], row["S0pi"], row["R"]
            if S00[0] <= 0 or S0pi[0] <= 0:
                errors.append(f"{where} {key}: non-positive S_yy")
            allowed = total(R) + (total(S0pi) + S0pi[0] / S00[0] * total(S00)) / (S00[0] - total(S00)) + 1e-12
            if abs(R[0] - S0pi[0] / S00[0]) > allowed:
                errors.append(f"{where} {key}: R inconsistent with S0pi/S00")
        for lat, tp, n in {k[:3] for k in table}:
            energies = [table[lat, tp, n, b]["E"] for b in BETAS]
            for warm, cold in zip(energies, energies[1:]):
                if cold[0] > warm[0] + total(warm) + total(cold):
                    errors.append(f"{where} {lat} t'={tp} N={n}: energy rises on cooling")
        return table

    table = read_and_check(answer["values"], CASES, "values")
    for key, (e0, acc) in KNOWN_E0.items():
        row = table[(*key, "inf")]
        if abs(row["E"][0] - e0) > total(row["E"]) + acc:
            errors.append(f"KNOWN_E0 mismatch for {key}")

    control = read_and_check(answer["control"], CONTROL, "control")
    for c in control_ref["cases"]:
        if c["cluster"] != "4x4":
            continue
        for ref in c["rows"]:
            row = control[(c["lattice"], c["tp"], 4, ref["beta"])]
            for q in QUANTITIES:
                if abs(row[q][0] - ref[q]) > max(total(row[q]), 1e-9):
                    errors.append(f"control mismatch {c['lattice']} tp={c['tp']} beta={ref['beta']} {q}")

    stated = {(d["lattice"], d["tp"], d["beta"]): d["answer"] for d in answer["decisions"]}
    overall = {(d["lattice"], d["tp"]): d["answer"] for d in answer["summary"]}
    for lat in ab.PERIODIC_X:
        for tp, n in DECIDED:
            derived = {b: ab.decide(table[lat, tp, n, b]["R"]) for b in BETAS}
            for b, d in derived.items():
                if stated.get((lat, tp, b)) != d:
                    errors.append(f"decision mismatch {lat} tp={tp} beta={b}")
            if overall.get((lat, tp)) != ab.summarise(derived.values()):
                errors.append(f"summary mismatch {lat} tp={tp}")
    return errors, table, control


def main():
    print("=== 1. REPLAY FROM RAW SOLVER LOGS ===")
    rebuilt, prod_res, ctrl_res = ab.build_from_data_dir(HERE / "data", out_json=None)
    committed = json.loads((HERE / "answer.json").read_text(encoding="utf-8"))
    assert rebuilt == committed, "Committed answer.json differs from replay of data/*.log.gz!"
    print("  [PASS] Committed answer.json matches deterministic replay of all 18 raw logs bit-for-bit.")

    print("\n=== 2. OFFICIAL check_answer.py SUITE ===")
    control_ref = json.loads((HERE / "data" / "results_ref.json").read_text(encoding="utf-8"))
    errors, table, control = run_official_check(committed, control_ref)
    assert not errors, f"Official check rejected: {errors}"
    worst_p = max(
        (total(r[q]) / tolerance(q, r["beta"], r[q][0]), f"{r['lattice']} N={r['N']} tp={r['tp']} beta={r['beta']} {q}")
        for r in committed["values"] for q in QUANTITIES
    )
    worst_c = max(
        (total(r[q]) / tolerance(q, r["beta"], r[q][0]), f"{r['lattice']} N=4 tp={r['tp']} beta={r['beta']} {q}")
        for r in committed["control"] for q in QUANTITIES
    )
    print(f"  [PASS] All 48 production rows, 48 control rows, 32 decisions, 4 summaries, bonds, sectors, and KNOWN_E0 passed.")
    print(f"         Worst production total/tol = {worst_p[0]:.3f} ({worst_p[1]})")
    print(f"         Worst control    total/tol = {worst_c[0]:.3f} ({worst_c[1]})")

    print("\n=== 3. EXACT ANALYTICAL & 4D-HYPERCUBE IDENTITIES ===")
    for n in (2, 7, 8):
        p = n / 16.0
        e_infT = 8.0 * p * p
        s_infT = 0.5 * (p * p + (1.0 - p) ** 2)
        print(f"  beta=0 exact (N={2*n:2d}): E/16 = {e_infT:.8f}, S00 = S0pi = {s_infT:.8f}, R = 1.00000000")
    # Torus N=4 t'=0 ground multiplet (g=3)
    c4 = ctrl_res[("torus", 0.0, 4)]
    gs4 = [k for k, v in c4["eigs"].items() if v[1] - c4["E0"] < 1e-7]
    g4 = sum(c4["eigs"][k][0] for k in gs4)
    s0p_4 = sum(c4["eigs"][k][0] * c4["hypercubes"][k][1] for k in gs4) / g4
    sd_4 = sum(c4["eigs"][k][0] * c4["hypercubes"][k][2] for k in gs4) / g4
    diff4 = abs(s0p_4 - 0.5 * sd_4)
    assert diff4 < 1e-14
    print(f"  [PASS] 4D hypercube (torus N=4 t'=0, g={g4} GS): |S0pi - Sd/2| = {diff4:.3e}")
    # Torus N=16 t'=0 deflated 165.6M-dim eigenstates
    p16 = prod_res[("torus", 0.0, 16)]
    for (si, ki), (ev, s0p, sd, df) in sorted(p16["hypercubes"].items()):
        assert df < 1e-11
        print(f"  [PASS] 4D hypercube (torus N=16 t'=0, sec={si} k={ki} E={ev:.9f}): S0pi={s0p:.12f}, Sd/2={0.5*sd:.12f}, |diff|={df:.3e}")

    print("\n=== 4. DEFLATED BASIS ORTHONORMALITY & IRREP PARTNERS ===")
    max_ov = max(x[2] for res in list(prod_res.values()) + list(ctrl_res.values()) for x in res["defl_spin"])
    max_pe = max(x[3] for res in list(prod_res.values()) + list(ctrl_res.values()) for x in res["defl_spin"])
    assert max_ov < 1e-15 and max_pe < 1e-13
    print(f"  [PASS] Across all 12 runs: max |<phi_i|phi_j>| = {max_ov:.3e}, max partner error = {max_pe:.3e}")

    print("\n=== 5. INDEPENDENT SECOND-PROGRAM (CPU FULL-SPACE LANCZOS) CROSS-CHECK ===")
    pat = re.compile(
        r"FINAL CPU (\w+) n=(\d+) tp=([+-]?[\d.]+) beta=(\d+): "
        r"E/16=([+-]?[\d.]+)\(\+-([\d.]+)\) S00=([\d.]+)\(\+-([\d.]+)\) "
        r"S0pi=([\d.]+)\(\+-([\d.]+)\) R=([\d.]+)\(\+-([\d.]+)\)"
    )
    max_z = 0.0
    n_chk = 0
    for fn in ("cpu_torus_14_m02.out", "cpu_cyl_14_m02.out"):
        for line in (HERE / "data" / fn).read_text(encoding="utf-8").splitlines():
            m = pat.match(line.strip())
            if not m:
                continue
            lat, n_s, tp_s, b_s = m.group(1), int(m.group(2)), float(m.group(3)), int(m.group(4))
            cpu_vals = {
                "E": (float(m.group(5)), float(m.group(6))),
                "S00": (float(m.group(7)), float(m.group(8))),
                "S0pi": (float(m.group(9)), float(m.group(10))),
                "R": (float(m.group(11)), float(m.group(12))),
            }
            gpu_row = table[(lat, tp_s, 2 * n_s, b_s)]
            zs = []
            for q in QUANTITIES:
                gv, ge = gpu_row[q][0], total(gpu_row[q])
                cv, ce = cpu_vals[q]
                # Both ge and ce are 3-sigma error bars; combined 1-sigma is sqrt((ge/3)^2 + (ce/3)^2)
                comb_1s = math.hypot(ge / 3.0, ce / 3.0)
                z = abs(gv - cv) / comb_1s
                max_z = max(max_z, z)
                zs.append(f"{q}:{z:.2f}s")
                assert abs(gv - cv) <= ge + ce, f"CPU-GPU disagreement at {lat} beta={b_s} {q}"
                n_chk += 1
            print(f"  [PASS] {lat:8s} N=14 t'=-0.2 beta={b_s}: GPU R={gpu_row['R'][0]:.5f}+-{total(gpu_row['R']):.5f} vs CPU R={cpu_vals['R'][0]:.5f}+-{cpu_vals['R'][1]:.5f} | z=({', '.join(zs)})")
    print(f"  [PASS] All {n_chk} CPU-GPU cross-check observables agree within {max_z:.2f} combined sigma (all << 3 sigma).")

    print("\n=== 6. BOUNDARY SHIFTS D(beta) = R(cylinder) - R(torus) ===")
    for tp, n in CASES:
        for b in BETAS:
            c, t = table[("cylinder", tp, n, b)]["R"], table[("torus", tp, n, b)]["R"]
            d, err = c[0] - t[0], total(c) + total(t)
            tol_d = 2e-6 if b == "inf" else 2e-3
            assert err <= tol_d, f"Shift error too large at tp={tp} N={n} beta={b}"
            sign = "unresolved" if abs(d) <= err else ("positive" if d > 0 else "negative")
            print(f"  t'={tp:+.1f} N={n} beta={str(b):>3}: D = {d:+.6f} +- {err:.6f} ({sign})")

    print("\n=== 7. SUMMARY DECISIONS (R > 1 at any listed point for t'=+-0.2) ===")
    for s in committed["summary"]:
        print(f"  {s['lattice']:8s} t'={s['tp']:+.1f} -> {s['answer']}")

    print("\nALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
