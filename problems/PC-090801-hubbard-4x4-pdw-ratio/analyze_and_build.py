#!/usr/bin/env python3
"""
Standalone deterministic analyzer and answer.json builder for PC-90801.

Reconstructs answer.json from raw solver logs in data/*.log.gz using:
  - Exact T=0 Kato-Temple / Davis-Kahan systematic bounds from Lanczos residuals & spectral gap
  - Exact finite-T stratified (Q_+, Q_-) joint 4x4 covariance for (Z, E, S00, S0pi),
    accounting for numerator/denominator correlation in R = S0pi / S00
  - Welch-Satterthwaite effective degrees of freedom and Student-t 99.73% two-sided quantile
  - Explicit finite-T systematic bounds: Chebyshev truncation tail + deflation residual mixing
    + floating-point rounding + conservative 3x second-order ratio-estimator bias bound.
"""
import collections
import gzip
import json
import math
from pathlib import Path

try:
    from scipy.stats import t as student_t

    def t_9973(df: float) -> float:
        if df <= 1.0:
            return 235.8
        return float(student_t.ppf(0.9986501019683699, df))
except Exception:
    def t_9973(df: float) -> float:
        if df >= 1000.0:
            return 3.0
        if df <= 1.0:
            return 235.8
        z = 3.0
        g1 = (z**3 + z) / 4.0
        g2 = (5 * z**5 + 16 * z**3 + 3 * z) / 96.0
        g3 = (3 * z**7 + 19 * z**5 + 17 * z**3 - 15 * z) / 384.0
        g4 = (79 * z**9 + 776 * z**7 + 1482 * z**5 - 1920 * z**3 - 945 * z) / 92160.0
        return z + g1 / df + g2 / (df**2) + g3 / (df**3) + g4 / (df**4)

BETAS = [2, 4, 6, 8, 12, 16, 20]
EPS_MACH = 2.220446049250313e-16
PERIODIC_X = {"torus": True, "cylinder": False}


def _open_log(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def lattice_bonds(Lx: int, Ly: int, periodic_x: bool, displacements):
    out = set()
    for x in range(Lx):
        for y in range(Ly):
            for dx, dy in displacements:
                x2 = x + dx
                if periodic_x or 0 <= x2 < Lx:
                    pair = frozenset(((x, y), (x2 % Lx, (y + dy) % Ly)))
                    if len(pair) == 2:
                        out.add(pair)
    return sorted(tuple(sorted(p)) for p in out)


def decide(entry):
    tot = entry[1] + entry[2]
    if entry[0] - tot > 1.0:
        return "yes"
    return "no" if entry[0] + tot < 1.0 else "undecided"


def summarise(decisions):
    if "yes" in decisions:
        return "yes"
    return "no" if set(decisions) == {"no"} else "undecided"


def analyze_case(log_paths):
    if isinstance(log_paths, (str, Path)):
        log_paths = [Path(log_paths)]
    else:
        log_paths = [Path(p) for p in log_paths]

    meta = {}
    sectors = []
    scans = {}
    eigs = {}
    nexts = {}
    hypercubes = {}
    defl_spin = []
    strata = collections.defaultdict(lambda: [[] for _ in range(7)])
    E_lo = None
    cheb_tail = 0.0
    cheb_M = 0
    cheb_W = 0.0

    for lp_i, lp in enumerate(log_paths):
        cur_E_lo = None
        with _open_log(lp) as f:
            for line in f:
                p = line.split()
                if not p:
                    continue
                if p[0] == "META":
                    for tok in p[1:]:
                        k, v = tok.split("=")
                        meta[k] = v
                elif p[0] == "SECTOR" and lp_i == 0:
                    sectors.append({
                        "ix": int(p[1]), "iy": int(p[2]), "ispin": int(p[3]),
                        "mult": int(p[4]), "dim": int(p[5]), "name": " ".join(p[6:])
                    })
                elif p[0] == "CHEB":
                    cur_E_lo = float(p[1].split("=")[1])
                    if E_lo is None:
                        E_lo = cur_E_lo
                    cheb_W = max(cheb_W, float(p[3].split("=")[1]))
                    cheb_M = max(cheb_M, int(p[4].split("=")[1]))
                    cheb_tail = max(cheb_tail, float(p[5].split("=")[1]))
                elif p[0] == "SCAN":
                    si = int(p[1])
                    if si not in scans:
                        scans[si] = (int(p[5]), float(p[6]), float(p[7]), float(p[8]), float(p[9]), " ".join(p[10:]))
                elif p[0] == "EIG":
                    key = (int(p[1]), int(p[2]))
                    if key not in eigs:
                        eigs[key] = (int(p[3]), float(p[4]), float(p[5]), float(p[6]), float(p[7]), " ".join(p[8:]))
                elif p[0] == "NEXT":
                    si = int(p[1])
                    if si not in nexts:
                        nexts[si] = (int(p[2]), float(p[3]), float(p[4]), float(p[5]), float(p[6]), " ".join(p[7:]))
                elif p[0] == "HYPERCUBE":
                    key = (int(p[1]), int(p[2]))
                    if key not in hypercubes:
                        hypercubes[key] = (float(p[3]), float(p[4]), float(p[5]), float(p[6]))
                elif p[0] == "DEFL_SPIN":
                    defl_spin.append((int(p[1]), int(p[2]), float(p[3]), float(p[4])))
                elif p[0] == "SAMP":
                    st = p[1]
                    b = int(p[4])
                    scale = math.exp(-BETAS[b] * (cur_E_lo - E_lo)) if cur_E_lo is not None else 1.0
                    strata[st][b].append((
                        float(p[5]) * scale,
                        float(p[6]) * scale,
                        float(p[7]) * scale,
                        float(p[8]) * scale,
                    ))

    eig_list = sorted(eigs.values(), key=lambda x: x[1])
    E0 = eig_list[0][1]
    g_eigs = [x for x in eig_list if x[1] - E0 < 1e-7]
    g_deg = sum(x[0] for x in g_eigs)

    cand_next = [(x[1], x[5]) for x in eig_list if x[1] - E0 >= 1e-7]
    cand_next += [(x[1], x[5]) for x in nexts.values() if x[1] - E0 >= 1e-7]
    cand_next += [(x[1], x[5]) for x in scans.values() if x[1] - E0 >= 1e-7]
    cand_next.sort()
    next_E = cand_next[0][0]
    next_secs = sorted(set(s for e, s in cand_next if e - next_E < 1e-5))
    gap = next_E - E0
    max_g_res = max(x[2] for x in g_eigs)
    max_defl_res = max(x[2] for x in eig_list)

    s00_0 = sum(x[0] * x[3] for x in g_eigs) / g_deg
    s0pi_0 = sum(x[0] * x[4] for x in g_eigs) / g_deg
    R_0 = s0pi_0 / s00_0

    sys_E0 = (max_g_res**2 / max(gap, 1e-6) + 1e-13 * abs(E0)) / 16.0
    sys_S0 = 32.0 * max_g_res / max(gap, 1e-6) + 1e-12
    sys_R0 = (sys_S0 + R_0 * sys_S0) / max(s00_0 - sys_S0, 1e-9) + 1e-12

    rows = []
    for b_idx, beta in enumerate(BETAS):
        Z_det = sum(m * math.exp(-beta * (E - E_lo)) for m, E, _, _, _, _ in eig_list)
        E_det = sum(m * E * math.exp(-beta * (E - E_lo)) for m, E, _, _, _, _ in eig_list)
        S00_det = sum(m * s00 * math.exp(-beta * (E - E_lo)) for m, E, _, s00, _, _ in eig_list)
        S0pi_det = sum(m * s0pi * math.exp(-beta * (E - E_lo)) for m, E, _, _, s0pi, _ in eig_list)

        Z_tot, E_tot, S00_tot, S0pi_tot = Z_det, E_det, S00_det, S0pi_det
        st_covs, st_ns = {}, {}
        for st, arrs in strata.items():
            pts = arrs[b_idx]
            Rn = len(pts)
            if Rn == 0:
                continue
            mu = [sum(p[k] for p in pts) / Rn for k in range(4)]
            st_ns[st] = Rn
            Z_tot += mu[0]
            E_tot += mu[1]
            S00_tot += mu[2]
            S0pi_tot += mu[3]
            if Rn >= 2:
                st_covs[st] = [
                    [sum((p[i] - mu[i]) * (p[j] - mu[j]) for p in pts) / (Rn * (Rn - 1)) for j in range(4)]
                    for i in range(4)
                ]

        E_site = E_tot / (16.0 * Z_tot)
        S00_val = S00_tot / Z_tot
        S0pi_val = S0pi_tot / Z_tot
        R_val = S0pi_tot / S00_tot
        frac_det = Z_det / Z_tot
        C_tot = [[sum(C[i][j] for C in st_covs.values()) for j in range(4)] for i in range(4)]

        def ratio_err(grad):
            V_tot, denom_ws = 0.0, 0.0
            for st, C in st_covs.items():
                vs = max(0.0, sum(grad[i] * C[i][j] * grad[j] for i in range(4) for j in range(4)))
                V_tot += vs
                denom_ws += (vs * vs) / (st_ns[st] - 1)
            se = math.sqrt(V_tot)
            df = (V_tot * V_tot / denom_ws) if denom_ws > 0 else 1000.0
            tq = max(3.0, t_9973(df))
            return se, tq * se, df

        gE = [-E_tot / (16.0 * Z_tot * Z_tot), 1.0 / (16.0 * Z_tot), 0.0, 0.0]
        gS00 = [-S00_tot / (Z_tot * Z_tot), 0.0, 1.0 / Z_tot, 0.0]
        gS0p = [-S0pi_tot / (Z_tot * Z_tot), 0.0, 0.0, 1.0 / Z_tot]
        gR = [0.0, 0.0, -S0pi_tot / (S00_tot * S00_tot), 1.0 / S00_tot]

        _, stat_E, _ = ratio_err(gE)
        _, stat_S00, _ = ratio_err(gS00)
        _, stat_S0p, _ = ratio_err(gS0p)
        _, stat_R, dfR = ratio_err(gR)

        bias_E = 3.0 * abs(E_site * C_tot[0][0] - C_tot[0][1] / 16.0) / (Z_tot * Z_tot)
        bias_S00 = 3.0 * abs(S00_val * C_tot[0][0] - C_tot[0][2]) / (Z_tot * Z_tot)
        bias_S0p = 3.0 * abs(S0pi_val * C_tot[0][0] - C_tot[0][3]) / (Z_tot * Z_tot)
        bias_R = 3.0 * abs(R_val * C_tot[2][2] - C_tot[2][3]) / (S00_tot * S00_tot)

        base_sys = (
            100.0 * cheb_tail
            + 10.0 * beta * max_defl_res
            + 100.0 * cheb_M * EPS_MACH * (1.0 + cheb_W)
            + 1e-9
        )
        rows.append({
            "beta": beta,
            "E": [E_site, base_sys + bias_E, stat_E],
            "S00": [S00_val, base_sys + bias_S00, stat_S00],
            "S0pi": [S0pi_val, base_sys + bias_S0p, stat_S0p],
            "R": [R_val, base_sys * (1.0 + R_val) / max(S00_val, 0.1) + bias_R, stat_R],
            "frac_det": frac_det,
            "dfR": dfR,
            "st_ns": dict(st_ns),
        })

    rows.append({
        "beta": "inf",
        "E": [E0 / 16.0, sys_E0, 0.0],
        "S00": [s00_0, sys_S0, 0.0],
        "S0pi": [s0pi_0, sys_S0, 0.0],
        "R": [R_0, sys_R0, 0.0],
        "frac_det": 1.0,
        "dfR": 1e9,
        "st_ns": {},
    })

    return {
        "meta": meta, "sectors": sectors, "E0": E0, "next_E": next_E, "next_secs": next_secs,
        "g_deg": g_deg, "gap": gap, "max_g_res": max_g_res, "max_defl_res": max_defl_res,
        "cheb_M": cheb_M, "cheb_tail": cheb_tail, "g_eigs": g_eigs, "eig_list": eig_list,
        "eigs": eigs, "hypercubes": hypercubes, "defl_spin": defl_spin, "rows": rows,
    }


def build_from_data_dir(data_dir: Path, out_json: Path = None):
    prod_map = {
        ("torus", -0.2, 14): [data_dir / "v3_torus_14_m02.log.gz", data_dir / "v3_torus_14_m02_sh2.log.gz"],
        ("torus",  0.2, 14): [data_dir / "v3_torus_14_p02.log.gz", data_dir / "v3_torus_14_p02_sh2.log.gz"],
        ("torus",  0.0, 16): [data_dir / "v3_torus_16_00.log.gz",  data_dir / "v3_torus_16_00_sh2.log.gz"],
        ("cylinder", -0.2, 14): [data_dir / "v3_cyl_14_m02.log.gz", data_dir / "v3_cyl_14_m02_sh2.log.gz"],
        ("cylinder",  0.2, 14): [data_dir / "v3_cyl_14_p02.log.gz", data_dir / "v3_cyl_14_p02_sh2.log.gz"],
        ("cylinder",  0.0, 16): [data_dir / "v3_cyl_16_00.log.gz",  data_dir / "v3_cyl_16_00_sh2.log.gz"],
    }
    ctrl_map = {
        ("torus", -0.2, 4): [data_dir / "ctrl_torus_4_-0.2.log.gz"],
        ("torus",  0.0, 4): [data_dir / "ctrl_torus_4_0.0.log.gz"],
        ("torus",  0.2, 4): [data_dir / "ctrl_torus_4_0.2.log.gz"],
        ("cylinder", -0.2, 4): [data_dir / "ctrl_cylinder_4_-0.2.log.gz"],
        ("cylinder",  0.0, 4): [data_dir / "ctrl_cylinder_4_0.0.log.gz"],
        ("cylinder",  0.2, 4): [data_dir / "ctrl_cylinder_4_0.2.log.gz"],
    }

    bonds = {
        lat: {
            "nearest": [[list(a), list(b)] for a, b in lattice_bonds(4, 4, px, [(1, 0), (0, 1)])],
            "next_nearest": [[list(a), list(b)] for a, b in lattice_bonds(4, 4, px, [(1, 1), (1, -1)])],
        }
        for lat, px in PERIODIC_X.items()
    }

    sectors_out, seen_sec = [], set()
    values_out, decisions_out, summary_out = [], [], []
    prod_res, ctrl_res = {}, {}

    for (lat, tp, N), lps in sorted(prod_map.items()):
        res = analyze_case(lps)
        prod_res[(lat, tp, N)] = res
        if (lat, N) not in seen_sec:
            seen_sec.add((lat, N))
            sectors_out.append({
                "lattice": lat,
                "N": N,
                "blocks": [{"sector": s["name"], "dimension": s["dim"], "multiplicity": s["mult"]} for s in res["sectors"]],
            })
        for r in res["rows"]:
            values_out.append({
                "lattice": lat, "tp": tp, "N": N, "beta": r["beta"],
                "E": r["E"], "S00": r["S00"], "S0pi": r["S0pi"], "R": r["R"],
            })
            if N == 14:
                decisions_out.append({"lattice": lat, "tp": tp, "beta": r["beta"], "answer": decide(r["R"])})
        if N == 14:
            ds = [d["answer"] for d in decisions_out if d["lattice"] == lat and d["tp"] == tp]
            summary_out.append({"lattice": lat, "tp": tp, "answer": summarise(ds)})

    control_out = []
    for (lat, tp, N), lps in sorted(ctrl_map.items()):
        res = analyze_case(lps)
        ctrl_res[(lat, tp, N)] = res
        for r in res["rows"]:
            control_out.append({
                "lattice": lat, "tp": tp, "N": 4, "beta": r["beta"],
                "E": r["E"], "S00": r["S00"], "S0pi": r["S0pi"], "R": r["R"],
            })

    ans = {
        "bonds": bonds, "sectors": sectors_out, "values": values_out,
        "control": control_out, "decisions": decisions_out, "summary": summary_out,
    }
    if out_json is not None:
        out_json.write_text(json.dumps(ans, indent=2) + "\n", encoding="utf-8")
    return ans, prod_res, ctrl_res


if __name__ == "__main__":
    here = Path(__file__).parent
    build_from_data_dir(here / "data", here / "answer.json")
    print("Rebuilt answer.json successfully from data/*.log.gz")
