#!/usr/bin/env python3
"""
Final Assembly, 55-Digit Decimal Equalization, First-Order Jamming Check,
and Pure Exact Integer Certification for OpenPhysics-Bench Problem 25
(tammes-spherical-codes).
"""

import hashlib
import json
import math
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr

from verify_exact import (
    FROZEN_RECORDS,
    LIVE_TABLE_CONTEXT,
    certify_instance,
    verify_submission,
)

SIZES = [72, 85, 100, 110, 130, 150, 161, 218, 250, 400]


def normalize_pts(X: np.ndarray) -> np.ndarray:
    return X / np.linalg.norm(X, axis=1, keepdims=True)


def tangent_basis(X: np.ndarray):
    ref = np.zeros_like(X)
    use_x = np.abs(X[:, 0]) < 0.9
    ref[use_x, 0] = 1.0
    ref[~use_x, 1] = 1.0
    e1 = ref - np.sum(ref * X, axis=1, keepdims=True) * X
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(X, e1)
    return e1, e2


def check_first_order_jamming(X: np.ndarray):
    """Run one tiny-rho HiGHS minimax LP check to verify first-order stationarity & positive self-stress."""
    X = normalize_pts(X)
    N = X.shape[0]
    G = X @ X.T
    np.fill_diagonal(G, -2.0)
    c_curr = float(np.max(G))
    iu, ju = np.triu_indices(N, k=1)
    vals = G[iu, ju]
    mask = vals >= (c_curr - 1e-6)
    idx = np.flatnonzero(mask) if np.sum(mask) >= 3 * N else np.argpartition(vals, -3 * N)[-3 * N:]
    ii, jj = iu[idx], ju[idx]
    m = len(ii)
    cij = vals[idx]
    e1, e2 = tangent_basis(X)

    rows = np.repeat(np.arange(m, dtype=np.int32), 5)
    cols = np.empty(5 * m, dtype=np.int32)
    data = np.empty(5 * m, dtype=np.float64)
    cols[0::5] = 2 * ii
    cols[1::5] = 2 * ii + 1
    cols[2::5] = 2 * jj
    cols[3::5] = 2 * jj + 1
    cols[4::5] = 2 * N
    data[0::5] = np.einsum("ij,ij->i", e1[ii], X[jj])
    data[1::5] = np.einsum("ij,ij->i", e2[ii], X[jj])
    data[2::5] = np.einsum("ij,ij->i", e1[jj], X[ii])
    data[3::5] = np.einsum("ij,ij->i", e2[jj], X[ii])
    data[4::5] = -1.0

    A_ub = coo_matrix((data, (rows, cols)), shape=(m, 2 * N + 1)).tocsc()
    c_obj = np.zeros(2 * N + 1)
    c_obj[2 * N] = 1.0
    k_g = int(np.argmin(np.abs(X @ X[0]))) or 1
    rho = 1e-6
    bounds = [(-rho, rho)] * (2 * N) + [(None, None)]
    bounds[0] = (0.0, 0.0)
    bounds[1] = (0.0, 0.0)
    bounds[2 * k_g] = (0.0, 0.0)
    res = linprog(c_obj, A_ub=A_ub, b_ub=-cij, bounds=bounds, method="highs",
                  options={"primal_feasibility_tolerance": 1e-10,
                           "dual_feasibility_tolerance": 1e-10})
    pred_gain = c_curr - float(res.x[2 * N]) if res.success else float("nan")
    duals = -np.array(res.ineqlin.marginals) if (res.success and res.ineqlin is not None) else np.array([])
    n_pos_stress = int(np.sum(duals > 1e-12))
    sum_stress = float(np.sum(duals[duals > 0])) if len(duals) else 0.0
    return {
        "lp_pred_gain": pred_gain,
        "n_positive_self_stress_edges": n_pos_stress,
        "sum_self_stress": sum_stress,
        "jammed_first_order": bool(res.success and pred_gain < 1e-13 and abs(sum_stress - 1.0) < 1e-6),
    }


def polish_decimal_best(X_f64: np.ndarray, N: int):
    """
    Try high-precision 60-digit Decimal iterative-refinement equalization across
    active-contact tolerances {1e-12, 1e-13, 1e-11} plus plain 60-digit normalized
    float64, certify ALL candidates in exact integer arithmetic, and return the
    strictly sharpest 25-fractional-digit coordinate array!
    """
    getcontext().prec = 65

    def norm_dec(pts):
        out = []
        for x, y, z in pts:
            r = (x * x + y * y + z * z).sqrt()
            out.append([x / r, y / r, z / r])
        return out

    def to_25(pts):
        return [[f"{v:.25f}" for v in row] for row in pts]

    # Candidate 0: direct 65-digit normalization of float64 coordinates
    base_dec = norm_dec([[Decimal(f"{X_f64[i, c]:.17g}") for c in range(3)] for i in range(N)])
    best_fmt = to_25(base_dec)
    best_cert = certify_instance(N, best_fmt)
    best_hi = Decimal(best_cert["max_cos_hi"])

    X_f0 = np.array([[float(c) for c in row] for row in base_dec], dtype=np.float64)
    G0 = X_f0 @ X_f0.T
    np.fill_diagonal(G0, -2.0)
    c_max0 = float(np.max(G0))
    iu, ju = np.triu_indices(N, k=1)
    vals0 = G0[iu, ju]

    for tol in (1e-12, 1e-13, 1e-11):
        mask = vals0 >= (c_max0 - tol)
        ii, jj = iu[mask], ju[mask]
        m = len(ii)
        if m < N:
            continue
        X_dec = [row[:] for row in base_dec]
        for _ref in range(6):
            dots = [
                X_dec[int(ii[k])][0] * X_dec[int(jj[k])][0]
                + X_dec[int(ii[k])][1] * X_dec[int(jj[k])][1]
                + X_dec[int(ii[k])][2] * X_dec[int(jj[k])][2]
                for k in range(m)
            ]
            c_mean = sum(dots) / Decimal(m)
            spread = float(max(dots) - min(dots))
            if spread < 1e-32:
                break
            res_f = np.array([float(c_mean - d) for d in dots], dtype=np.float64)
            X_f = np.array([[float(c) for c in row] for row in X_dec], dtype=np.float64)
            e1, e2 = tangent_basis(X_f)
            rows = np.repeat(np.arange(m, dtype=np.int32), 5)
            cols = np.empty(5 * m, dtype=np.int32)
            data = np.empty(5 * m, dtype=np.float64)
            cols[0::5] = 2 * ii
            cols[1::5] = 2 * ii + 1
            cols[2::5] = 2 * jj
            cols[3::5] = 2 * jj + 1
            cols[4::5] = 2 * N
            data[0::5] = np.einsum("ij,ij->i", e1[ii], X_f[jj])
            data[1::5] = np.einsum("ij,ij->i", e2[ii], X_f[jj])
            data[2::5] = np.einsum("ij,ij->i", e1[jj], X_f[ii])
            data[3::5] = np.einsum("ij,ij->i", e2[jj], X_f[ii])
            data[4::5] = -1.0
            A = coo_matrix((data, (rows, cols)), shape=(m, 2 * N + 1)).tocsr()
            sol = lsqr(A, res_f, atol=1e-15, btol=1e-15, iter_lim=5000)[0]
            step = sol[0:2 * N:2, None] * e1 + sol[1:2 * N:2, None] * e2
            if float(np.max(np.abs(step))) > 1e-7:
                break
            old_max = max(dots)
            improved = False
            for damp in (1.0, 0.5, 0.25):
                cand = norm_dec([
                    [
                        X_dec[i][0] + Decimal(f"{damp * step[i, 0]:.17e}"),
                        X_dec[i][1] + Decimal(f"{damp * step[i, 1]:.17e}"),
                        X_dec[i][2] + Decimal(f"{damp * step[i, 2]:.17e}"),
                    ]
                    for i in range(N)
                ])
                new_dots = [
                    cand[int(ii[k])][0] * cand[int(jj[k])][0]
                    + cand[int(ii[k])][1] * cand[int(jj[k])][1]
                    + cand[int(ii[k])][2] * cand[int(jj[k])][2]
                    for k in range(m)
                ]
                if max(new_dots) < old_max:
                    X_dec = cand
                    improved = True
                    break
            if not improved:
                break
        cand_fmt = to_25(X_dec)
        cand_cert = certify_instance(N, cand_fmt)
        cand_hi = Decimal(cand_cert["max_cos_hi"])
        if cand_hi < best_hi:
            best_hi = cand_hi
            best_fmt = cand_fmt
            best_cert = cand_cert

    return best_fmt, best_cert


def main():
    base_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
    winners_dir = base_dir / "winners"
    sub_dir = base_dir / "submission"
    sub_dir.mkdir(parents=True, exist_ok=True)

    manifest = json.loads((winners_dir / "manifest.json").read_text())
    submission = {}
    jamming_report = {}

    for N in SIZES:
        info = manifest[str(N)]
        X = np.load(winners_dir / info["file"])
        assert X.shape == (N, 3)
        jam = check_first_order_jamming(X)
        fmt_pts, cert = polish_decimal_best(X, N)
        submission[str(N)] = fmt_pts
        jamming_report[str(N)] = jam
        print(
            f"N={N:3d}: cos_hi={cert['max_cos_hi_15']} (rec {cert['record']}) "
            f"vs_rec={cert['gain_vs_record']:+.3e} vs_live={cert['gain_vs_live']:+.3e} "
            f"[{cert['status']:5s}] sc={cert['score']:7.4f} "
            f"E={cert['n_contacts_1e12']} rat={cert['n_rattlers_1e12']} "
            f"jammed={jam['jammed_first_order']} (lp_gain={jam['lp_pred_gain']:.1e}, "
            f"stress_edges={jam['n_positive_self_stress_edges']})",
            flush=True,
        )

    tammes_path = sub_dir / "tammes.json"
    tammes_text = json.dumps(submission, separators=(",", ":")) + "\n"
    tammes_path.write_text(tammes_text)
    sha256 = hashlib.sha256(tammes_text.encode("utf-8")).hexdigest()

    # Re-verify the written tammes.json from disk with pure-stdlib verify_exact.py!
    full_verdict = verify_submission(tammes_path)
    full_verdict["tammes_json_sha256"] = sha256
    full_verdict["jamming"] = jamming_report
    full_verdict["provenance"] = manifest

    (base_dir / "verification_report.json").write_text(json.dumps(full_verdict, indent=2) + "\n")

    lines = []
    lines.append(f"OpenPhysics-Bench Problem 25 (tammes-spherical-codes) Independent Exact Verification")
    lines.append(f"Submission file: {tammes_path}")
    lines.append(f"SHA-256: {sha256}")
    lines.append(f"Frozen reference table: a9458f93be3a (2026-11-03)")
    lines.append("")
    lines.append(
        f"{'N':>4}  {'max_cos_hi (exact 2^-256)':>22}  {'frozen_rec':>14}  {'gain_vs_rec':>11}  "
        f"{'x_tgt':>7}  {'vs_live':>11}  {'status':>6}  {'score':>8}  {'E':>4}  {'rat':>3}  {'jam':>5}"
    )
    lines.append("-" * 120)
    for N in SIZES:
        r = full_verdict["instances"][str(N)]
        j = jamming_report[str(N)]
        lines.append(
            f"{N:4d}  {r['max_cos_hi']:>22}  {r['record']:>14}  {r['gain_vs_record']:+11.3e}  "
            f"{r['gain_over_target']:+7.2f}  {r['gain_vs_live']:+11.3e}  {r['status']:>6}  "
            f"{r['score']:8.4f}  {r['n_contacts_1e12']:4d}  {r['n_rattlers_1e12']:3d}  "
            f"{str(j['jammed_first_order']):>5}"
        )
    lines.append("-" * 120)
    lines.append(
        f"VERDICT: valid={full_verdict['valid']}  milestone={full_verdict['milestone']}  "
        f"T={full_verdict['score_T']:.4f}  Judge_P={full_verdict['judge_P']:.4f}  "
        f"beats={full_verdict['n_beat']} (full_target={full_verdict['n_full_target_beat']})  "
        f"matches={full_verdict['n_match']}"
    )
    out_txt = "\n".join(lines) + "\n"
    (base_dir / "verification_output.txt").write_text(out_txt)
    print("\n" + out_txt)


if __name__ == "__main__":
    main()
