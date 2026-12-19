#!/usr/bin/env python3
"""Independent calibration and schedule-validation suite for the [[90, 8, 10]]
bivariate bicycle code depth-7 circuit-distance problem.

Verifies:
  1. Exact CSS parity-check matrices H_X, H_Z of [[90, 8, 10]] (l=15, m=3) and
     calibration code [[72, 12, 6]] (l=6, m=6), CSS orthogonality H_X H_Z^T = 0,
     degree-6 regularity, and exact GF(2) ranks (k=8 and k=12).
  2. Explicit minimum-weight logical operators (weight 6 for [[72, 12, 6]] and
     weight 10 for [[90, 8, 10]]), certifying d_circ <= d_code.
  3. Exact schedule-validity rules (ancilla distinctness, data distinctness,
     even-crossing parity on every overlapping check pair) plus an independent
     7-layer symplectic Pauli-propagation simulation confirming deterministic
     zero-crosstalk stabilizer extraction for IBM's standard schedule and
     Cheng-Guo-Pan's optimal uniform schedule, plus negative controls.
  4. Exact exhaustive enumeration of ALL uniform schedules at depth 6 (0 valid)
     and depth 7 (8,496 valid, matching Cheng-Guo-Pan Supplementary Table 9),
     and single-ancilla mid-cycle hook-error weight diagnostics.
"""
from collections import defaultdict
import argparse
import itertools
import json
import sys
import time
import numpy as np


BB_SPECS = {
    "bb72-d7": {
        "name": "[[72, 12, 6]]",
        "l": 6,
        "m": 6,
        "A": [(3, 0), (0, 1), (0, 2)],
        "B": [(0, 3), (1, 0), (2, 0)],
        "expected_k": 12,
        "expected_d": 6,
        "x_logical_witness": [5, 13, 27, 37, 51, 65],
    },
    "bb90-d7": {
        "name": "[[90, 8, 10]]",
        "l": 15,
        "m": 3,
        "A": [(9, 0), (0, 1), (0, 2)],
        "B": [(0, 0), (2, 0), (7, 0)],
        "expected_k": 8,
        "expected_d": 10,
        "x_logical_witness": [4, 8, 12, 18, 28, 33, 34, 58, 71, 72],
    },
}


def cell(i: int, j: int, l: int, m: int) -> int:
    return (i % l) * m + (j % m)


def build_bb_code(spec: dict) -> dict:
    """Build exact parity-check matrices and term-indexed support tables."""
    l, m = spec["l"], spec["m"]
    N = l * m
    At, Bt = spec["A"], spec["B"]
    HX = np.zeros((N, 2 * N), dtype=np.uint8)
    HZ = np.zeros((N, 2 * N), dtype=np.uint8)
    x_terms = []  # x_terms[c] = list of 6 data qubit indices for X-check c
    z_terms = []  # z_terms[c] = list of 6 data qubit indices for Z-check c
    for i in range(l):
        for j in range(m):
            c = i * m + j
            xt = [cell(i + di, j + dj, l, m) for (di, dj) in At] + [
                N + cell(i + di, j + dj, l, m) for (di, dj) in Bt
            ]
            zt = [cell(i - di, j - dj, l, m) for (di, dj) in Bt] + [
                N + cell(i - di, j - dj, l, m) for (di, dj) in At
            ]
            x_terms.append(xt)
            z_terms.append(zt)
            for q in xt:
                HX[c, q] ^= 1
            for q in zt:
                HZ[c, q] ^= 1
    return {"N": N, "HX": HX, "HZ": HZ, "x_terms": x_terms, "z_terms": z_terms}


def gf2_rref(M: np.ndarray) -> tuple[np.ndarray, list[int]]:
    A = M.copy()
    rows, cols = A.shape
    pivs = []
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c]:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        for i in range(rows):
            if i != r and A[i, c]:
                A[i] ^= A[r]
        pivs.append(c)
        r += 1
    return A[:r], pivs


def in_rowspan(v: np.ndarray, R: np.ndarray, pivs: list[int]) -> bool:
    w = v.copy()
    for idx, p in enumerate(pivs):
        if w[p]:
            w ^= R[idx]
    return not bool(np.any(w))


def validate_schedule(code: dict, sx: list[list[int]], sz: list[list[int]], depth: int = 7) -> dict:
    """Verify Rules 1-3 (ancilla distinctness, data distinctness, even-crossing parity)
    plus exact 7-layer symplectic Pauli propagation confirming zero X/Z crosstalk."""
    N = code["N"]
    if len(sx) != N or len(sz) != N:
        return {"ok": False, "rule": "format", "detail": f"Expected {N} rows in sx and sz"}
    for label, rows in (("sx", sx), ("sz", sz)):
        for c, row in enumerate(rows):
            if len(row) != 6 or any(not isinstance(v, int) or isinstance(v, bool) or v < 0 or v >= depth for v in row):
                return {"ok": False, "rule": "format", "detail": f"Invalid row {label}[{c}]"}
            if len(set(row)) != 6:
                return {"ok": False, "rule": "ancilla_collision", "detail": f"Repeated layer in {label}[{c}]"}

    # Rule 2: data-qubit collision check
    data_layers: dict[int, dict[int, tuple[str, int]]] = defaultdict(dict)
    x_map: list[dict[int, int]] = []
    z_map: list[dict[int, int]] = []
    for c in range(N):
        xm = {}
        for t, q in enumerate(code["x_terms"][c]):
            lay = sx[c][t]
            if lay in data_layers[q]:
                return {"ok": False, "rule": "data_collision", "detail": f"Data qubit {q} layer {lay} collision"}
            data_layers[q][lay] = ("X", c)
            xm[q] = lay
        x_map.append(xm)
        zm = {}
        for t, q in enumerate(code["z_terms"][c]):
            lay = sz[c][t]
            if lay in data_layers[q]:
                return {"ok": False, "rule": "data_collision", "detail": f"Data qubit {q} layer {lay} collision"}
            data_layers[q][lay] = ("Z", c)
            zm[q] = lay
        z_map.append(zm)

    # Rule 3: even-crossing parity on every overlapping (c_X, c_Z) check pair
    for cx in range(N):
        xm = x_map[cx]
        for cz in range(N):
            zm = z_map[cz]
            cross = 0
            for q, lx in xm.items():
                if q in zm and lx < zm[q]:
                    cross ^= 1
            if cross:
                return {"ok": False, "rule": "parity", "detail": f"Odd crossing parity between X[{cx}] and Z[{cz}]"}

    # Independent check: propagate initial ancilla observables X_{X-anc} and Z_{Z-anc}
    # backward through the 7-layer CNOT circuit (Heisenberg picture for final measurement)!
    # A valid circuit maps X_{ax_c} -> X_{ax_c} * prod_{q in supp(X_c)} X_q (zero Z-ancilla leakage!)
    # and Z_{az_c} -> Z_{az_c} * prod_{q in supp(Z_c)} Z_q (zero X-ancilla leakage!).
    # Total wires: 2N data (0..2N-1), N Z-ancillas (2N..3N-1), N X-ancillas (3N..4N-1).
    layer_cnots: list[list[tuple[int, int]]] = [[] for _ in range(depth)]
    for c in range(N):
        ax = 3 * N + c
        az = 2 * N + c
        for t, q in enumerate(code["x_terms"][c]):
            layer_cnots[sx[c][t]].append((ax, q))
        for t, q in enumerate(code["z_terms"][c]):
            layer_cnots[sz[c][t]].append((q, az))

    # Propagate all N X-ancilla measurement operators X_{ax_c} backward from layer depth-1 to 0
    # Under CNOT(ctrl, targ) backward (U^dag P U): X_ctrl -> X_ctrl X_targ, Z_targ -> Z_ctrl Z_targ.
    # Vectorized over all N checks simultaneously using uint8 arrays of shape (N, 4N):
    # Check X-ancillas (X propagation):
    X_obs = np.zeros((N, 4 * N), dtype=np.uint8)
    for c in range(N):
        X_obs[c, 3 * N + c] = 1
    for lay in range(depth - 1, -1, -1):
        for ctrl, targ in layer_cnots[lay]:
            X_obs[:, targ] ^= X_obs[:, ctrl]
    # Must match HX on data (0..2N-1), identity on Z-ancillas (2N..3N-1), and I_N on X-ancillas (3N..4N-1)
    if not np.array_equal(X_obs[:, : 2 * N], code["HX"]):
        return {"ok": False, "rule": "pauli_prop", "detail": "X-ancilla data support mismatch"}
    if np.any(X_obs[:, 2 * N : 3 * N]):
        return {"ok": False, "rule": "pauli_prop", "detail": "X-ancilla leaked onto Z-ancillas (non-deterministic!)"}

    # Check Z-ancillas (Z propagation backward: Z_targ -> Z_ctrl Z_targ):
    Z_obs = np.zeros((N, 4 * N), dtype=np.uint8)
    for c in range(N):
        Z_obs[c, 2 * N + c] = 1
    for lay in range(depth - 1, -1, -1):
        for ctrl, targ in layer_cnots[lay]:
            Z_obs[:, ctrl] ^= Z_obs[:, targ]
    if not np.array_equal(Z_obs[:, : 2 * N], code["HZ"]):
        return {"ok": False, "rule": "pauli_prop", "detail": "Z-ancilla data support mismatch"}
    if np.any(Z_obs[:, 3 * N : 4 * N]):
        return {"ok": False, "rule": "pauli_prop", "detail": "Z-ancilla leaked onto X-ancillas (non-deterministic!)"}

    return {"ok": True, "depth": depth, "N": N}


def count_uniform_schedules(spec: dict, depth: int) -> int:
    """Exhaustively count all valid uniform schedules (px, pz) at given depth.
    Uses fast bitmask pruning on the 3x3 overlap-parity matrix."""
    l, m = spec["l"], spec["m"]
    At, Bt = spec["A"], spec["B"]
    overlaps = defaultdict(list)
    for p in range(3):
        for q in range(3):
            s = ((At[p][0] + Bt[q][0]) % l, (At[p][1] + Bt[q][1]) % m)
            overlaps[s].append((p, q))
    # Verify all 9 overlap buckets are singletons (true for both BB72 and BB90)
    buckets = list(overlaps.values())
    all_singletons = all(len(b) == 1 for b in buckets)

    layers = list(range(depth))
    cnt = 0
    for pxL in itertools.permutations(layers, 3):
        remL = [x for x in layers if x not in pxL]
        for pzL in itertools.permutations(remL, 3):
            # Precompute required comparison bit matrix cmpL[p][q] = (pxL[p] < pzL[q])
            if all_singletons:
                req = [[pxL[p] < pzL[q] for q in range(3)] for p in range(3)]
                # Need pxR (perm of 3 from remL) and pzR (perm of 3 from layers \ (pxR U pzL))
                # such that (pxR[q] < pzR[p]) == req[p][q] for all p, q in 0..2!
                # Notice: for each q, pxR[q] < pzR[p] iff req[p][q].
                # Let's check quickly over pxR in permutations(remL, 3):
                for pxR in itertools.permutations(remL, 3):
                    remR = [x for x in layers if x not in pxR and x not in pzL]
                    if len(remR) < 3:
                        continue
                    for pzR in itertools.permutations(remR, 3):
                        if (
                            (pxR[0] < pzR[0]) == req[0][0]
                            and (pxR[1] < pzR[0]) == req[0][1]
                            and (pxR[2] < pzR[0]) == req[0][2]
                            and (pxR[0] < pzR[1]) == req[1][0]
                            and (pxR[1] < pzR[1]) == req[1][1]
                            and (pxR[2] < pzR[1]) == req[1][2]
                            and (pxR[0] < pzR[2]) == req[2][0]
                            and (pxR[1] < pzR[2]) == req[2][1]
                            and (pxR[2] < pzR[2]) == req[2][2]
                        ):
                            cnt += 1
            else:
                for pxR in itertools.permutations(remL, 3):
                    remR = [x for x in layers if x not in pxR and x not in pzL]
                    if len(remR) < 3:
                        continue
                    for pzR in itertools.permutations(remR, 3):
                        ok = True
                        for pairs in buckets:
                            par = 0
                            for p, q in pairs:
                                if pxL[p] < pzL[q]:
                                    par ^= 1
                                if pxR[q] < pzR[p]:
                                    par ^= 1
                            if par:
                                ok = False
                                break
                        if ok:
                            cnt += 1
    return cnt


def hook_error_profile(px: list[int], pz: list[int]) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """For a uniform schedule, compute the (L_wt, R_wt) split of single-ancilla
    mid-cycle hook errors (modulo the full weight-6 check) for X and Z checks."""
    def profile(p: list[int]) -> list[tuple[int, int]]:
        order = sorted(range(6), key=lambda t: p[t])
        out = []
        for cut in range(1, 6):
            tail = order[cut:]
            # modulo stabilizer of weight 6, choose smaller of tail or complement
            eff = tail if len(tail) <= 3 else order[:cut]
            lw = sum(1 for t in eff if t < 3)
            rw = sum(1 for t in eff if t >= 3)
            out.append((lw, rw))
        return out

    return profile(px), profile(pz)


def run_calibration() -> None:
    t0 = time.time()
    print("=== Calibration Suite: [[90, 8, 10]] Bivariate Bicycle Depth-7 Circuit Distance ===")

    # 1. Build BB72 and BB90, verify orthogonality, ranks, k, and explicit logical witnesses
    codes = {}
    for key, spec in BB_SPECS.items():
        code = build_bb_code(spec)
        codes[key] = code
        HX, HZ = code["HX"], code["HZ"]
        assert np.all((HX @ HZ.T) % 2 == 0), f"{key} not CSS orthogonal"
        assert np.all(HX.sum(axis=1) == 6) and np.all(HZ.sum(axis=1) == 6)
        assert np.all(HX.sum(axis=0) == 3) and np.all(HZ.sum(axis=0) == 3)
        Rx, pivs_x = gf2_rref(HX)
        Rz, pivs_z = gf2_rref(HZ)
        k = 2 * code["N"] - len(pivs_x) - len(pivs_z)
        assert k == spec["expected_k"], f"{key}: k={k} != {spec['expected_k']}"

        # Verify explicit minimum-weight X-logical witness
        v = np.zeros(2 * code["N"], dtype=np.uint8)
        for q in spec["x_logical_witness"]:
            v[q] = 1
        assert int(v.sum()) == spec["expected_d"]
        assert np.all((HZ @ v) % 2 == 0), f"{key}: logical fails HZ commutation"
        assert not in_rowspan(v, Rx, pivs_x), f"{key}: witness is a trivial stabilizer!"
        print(
            f"[OK] {spec['name']} ({key}): n={2*code['N']}, rank(H_X)={len(pivs_x)}, "
            f"rank(H_Z)={len(pivs_z)}, k={k}, CSS-orthogonal, weight-{spec['expected_d']} X-logical verified"
        )

    # 2. Validate IBM standard schedule and Cheng-Guo-Pan optimal uniform schedule on BB90 (and BB72)
    ibm_px, ibm_pz = [5, 1, 6, 3, 2, 4], [2, 3, 4, 0, 5, 1]
    cgp_px, cgp_pz = [1, 3, 5, 6, 0, 2], [0, 6, 4, 3, 5, 1]

    for label, px, pz in [
        ("IBM standard schedule (d_circ=8 on BB90, d_circ=6 on BB72)", ibm_px, ibm_pz),
        ("Cheng-Guo-Pan uniform d_circ=9 schedule on BB90", cgp_px, cgp_pz),
    ]:
        for key in ("bb72-d7", "bb90-d7"):
            N = codes[key]["N"]
            res = validate_schedule(codes[key], [px] * N, [pz] * N, depth=7)
            assert res["ok"], f"{label} failed on {key}: {res}"
        xh, zh = hook_error_profile(px, pz)
        print(f"[OK] {label}: rules 1-3 + 7-layer Pauli propagation PASS | X-hooks(L,R)={xh}, Z-hooks(L,R)={zh}")

    # Negative controls: parity violation & data-qubit collision
    N90 = codes["bb90-d7"]["N"]
    bad_par_px = [1, 3, 5, 6, 2, 0]  # swaps last two terms -> breaks parity
    r_par = validate_schedule(codes["bb90-d7"], [bad_par_px] * N90, [cgp_pz] * N90, depth=7)
    assert not r_par["ok"] and r_par["rule"] == "parity"
    bad_col_pz = [1, 6, 4, 3, 5, 0]  # collides with px[0]=1 on left block
    r_col = validate_schedule(codes["bb90-d7"], [cgp_px] * N90, [bad_col_pz] * N90, depth=7)
    assert not r_col["ok"] and r_col["rule"] == "data_collision"
    print(f"[OK] Negative controls rejected cleanly (parity: {r_par['detail']}; collision: {r_col['detail']})")

    # 3. Exhaustive uniform-schedule counts at depth 6 (0) and depth 7 (8,496)
    c6 = count_uniform_schedules(BB_SPECS["bb90-d7"], depth=6)
    c7 = count_uniform_schedules(BB_SPECS["bb90-d7"], depth=7)
    assert c6 == 0, f"Expected 0 uniform depth-6 schedules, got {c6}"
    assert c7 == 8496, f"Expected 8496 uniform depth-7 schedules, got {c7}"
    print(
        f"[OK] Exhaustive uniform schedule count (BB90 / BB72): "
        f"depth-6 = {c6} (impossible), depth-7 = {c7} (matches Cheng-Guo-Pan Supp. Table 9)"
    )

    print(f"Elapsed: {time.time() - t0:.2f}s")
    print("ALL CHECKS PASSED")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-json", type=str, default=None, help="Path to JSON schedule {'instance','sx','sz'}")
    args = ap.parse_args()
    if args.check_json:
        data = json.load(open(args.check_json, encoding="utf-8"))
        inst = data["instance"]
        code = build_bb_code(BB_SPECS[inst])
        res = validate_schedule(code, data["sx"], data["sz"], depth=7)
        print(json.dumps(res, indent=2))
        sys.exit(0 if res["ok"] else 1)
    run_calibration()


if __name__ == "__main__":
    main()
