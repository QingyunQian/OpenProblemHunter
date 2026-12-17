#!/usr/bin/env python3
"""Standalone verification for PC-90014 challenge.

Verifies:
  1. Catalog snapshot contradictions on PC-90014: status='open', checked='2026-12-15',
     settled=None, and best_known still highlighting proposer #307's 0.00762911 as the
     '**Record**', despite four accepted solutions submitted BEFORE checked='2026-12-15'
     (including two Audited Grade-A solutions #347 and #393) plus a fifth accepted
     solution #1676 on 2026-12-16, all strictly resolving criterion (a) (<= 0.00762148).
  2. Independent exact rational (fractions.Fraction) enstrophy verification
     <(Delta psi_s)^2> <= 1 on all 100 slabs for both accepted protocols
     protocol_393.json (#393, Audited Grade A) and protocol_1676.json (#1676).
  3. Independent 2D pseudospectral integrating-factor RK4 advection-diffusion PDE
     integration (N=192, 2/3 dealiasing, kappa=1e-3, T=10) confirming M_393 ~ 0.006630
     and M_1676 ~ 0.002867, both strictly below record_cutoff = 0.00762148 and
     proposer baseline 0.00762911.
"""

import json
import math
import os
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def verify_protocol(filename: str, N: int = 192, substeps: int = 10) -> tuple[float, float, int]:
    """Exact rational enstrophy check + independent 2D pseudospectral IF-RK4 PDE solve."""
    path = os.path.join(HERE, filename)
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)

    slabs = data["slabs"]
    assert len(slabs) == 100

    max_ens = Fraction(0)
    violations = 0
    half_slabs = []

    for slab in slabs:
        cos_g = slab["cos"]
        sin_g = slab["sin"]
        ens = Fraction(0)
        modes = []
        for p in range(-4, 5):
            for q in range(-4, 5):
                if p > 0 or (p == 0 and q > 0):
                    cp = Fraction(str(cos_g[p + 4][q + 4])) + Fraction(str(cos_g[-p + 4][-q + 4]))
                    sp = Fraction(str(sin_g[p + 4][q + 4])) - Fraction(str(sin_g[-p + 4][-q + 4]))
                    k2 = p * p + q * q
                    ens += Fraction(k2 * k2, 2) * (cp * cp + sp * sp)
                    if cp != 0 or sp != 0:
                        modes.append((p, q, float(cp), float(sp)))
        if ens > 1:
            violations += 1
        if ens > max_ens:
            max_ens = ens
        half_slabs.append(modes)

    assert violations == 0, f"{filename}: {violations} slab(s) violate enstrophy <= 1"
    assert max_ens <= 1

    # Independent 2D pseudospectral IF-RK4 solver on T^2 = [0, 2pi)^2
    kappa = 1e-3
    dt = 0.1 / substeps
    kx = np.fft.fftfreq(N, d=1.0 / N)
    ky = np.fft.rfftfreq(N, d=1.0 / N)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX * KX + KY * KY
    dealias = (np.abs(KX) <= N // 3) & (KY <= N // 3)
    E_half = np.exp(-kappa * K2 * (dt / 2.0)) * dealias
    E_full = np.exp(-kappa * K2 * dt) * dealias

    x = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    X, _ = np.meshgrid(x, x, indexing="ij")
    theta_hat = np.fft.rfft2(np.sin(X))

    def adv(th_h: np.ndarray, ux: np.ndarray, uy: np.ndarray) -> np.ndarray:
        tx = np.fft.irfft2(1j * KX * th_h, s=(N, N))
        ty = np.fft.irfft2(1j * KY * th_h, s=(N, N))
        return -np.fft.rfft2(ux * tx + uy * ty) * dealias

    for modes in half_slabs:
        psi_hat = np.zeros_like(theta_hat)
        for p, q, cp, sp in modes:
            if q > 0:
                psi_hat[p % N, q] += (N * N / 2.0) * (cp - 1j * sp)
            elif q == 0:
                psi_hat[p % N, 0] += (N * N / 2.0) * (cp - 1j * sp)
                psi_hat[(-p) % N, 0] += (N * N / 2.0) * (cp + 1j * sp)
            else:
                psi_hat[(-p) % N, -q] += (N * N / 2.0) * (cp + 1j * sp)
        ux = np.fft.irfft2(1j * KY * psi_hat, s=(N, N))
        uy = np.fft.irfft2(-1j * KX * psi_hat, s=(N, N))
        for _ in range(substeps):
            k1 = adv(theta_hat, ux, uy)
            k2 = adv(E_half * (theta_hat + 0.5 * dt * k1), ux, uy)
            k3 = adv(E_half * theta_hat + 0.5 * dt * k2, ux, uy)
            k4 = adv(E_full * theta_hat + dt * E_half * k3, ux, uy)
            theta_hat = E_full * theta_hat + (dt / 6.0) * (
                E_full * k1 + 2.0 * E_half * (k2 + k3) + k4
            )

    wt = np.full_like(K2, 2.0)
    wt[:, 0] = 1.0
    wt[:, -1] = 1.0
    inv_k2 = np.where(K2 > 0, 1.0 / np.where(K2 > 0, K2, 1.0), 0.0)
    h_m1_sq = float(np.sum(wt * (np.abs(theta_hat) ** 2) * inv_k2) / (N ** 4))
    # ||sin x||_{H^-1}^2 = 1/2
    M = math.sqrt(h_m1_sq / 0.5)
    return float(max_ens), M, violations


def main() -> None:
    snap_path = os.path.join(HERE, "catalog_snapshot_entry.json")
    with open(snap_path, "r", encoding="utf-8") as f:
        snap = json.load(f)

    prob = snap["problem"]
    sols = snap["commons_contributions_solutions"]

    # 1. Verify catalog record state and stale baseline claim
    assert prob["no"] == 90014
    assert prob["status"] == "open"
    assert prob["checked"] == "2026-12-15"
    assert not prob.get("settled")
    assert "**0.00762911**" in prob["best_known"]
    assert "0.00762148" in prob["statement"]

    # 2. Verify accepted solutions progression in commons_contributions.json
    baseline_M = 0.00762911
    cutoff_M = 0.00762148
    expected_chain = [
        ("347",  "2026-12-08", "Audited",    "A", 0.00703489),
        ("393",  "2026-12-09", "Audited",    "A", 0.00663013),
        ("937",  "2026-12-14", "AI-checked", "B", 0.00512338),
        ("958",  "2026-12-14", "AI-checked", "B", 0.00357304),
        ("1676", "2026-12-16", "AI-checked", "B", 0.00286651),
    ]
    pre_checked_count = 0
    audited_grade_a_count = 0
    prev_m = baseline_M
    for iss, date, st, gr, m_pinned in expected_chain:
        assert iss in sols, f"Missing accepted solution #{iss}"
        s = sols[iss]
        assert s["date"] == date
        assert s["status"] == st
        assert s["grade"] == gr
        assert m_pinned < cutoff_M < baseline_M
        assert m_pinned < prev_m
        prev_m = m_pinned
        if date < prob["checked"]:
            pre_checked_count += 1
        if st == "Audited" and gr == "A":
            audited_grade_a_count += 1

    assert pre_checked_count == 4
    assert audited_grade_a_count == 2

    # 3. Independent exact-rational enstrophy + 2D pseudospectral PDE verification
    ens_393, M_393, viol_393 = verify_protocol("protocol_393.json", N=192, substeps=10)
    ens_1676, M_1676, viol_1676 = verify_protocol("protocol_1676.json", N=192, substeps=10)

    assert viol_393 == 0 and ens_393 <= 1.0
    assert viol_1676 == 0 and ens_1676 <= 1.0
    assert abs(M_393 - 0.00663013) < 5e-7
    assert abs(M_1676 - 0.00286651) < 5e-7
    assert M_393 < cutoff_M and M_1676 < cutoff_M

    red_393_pct = 100.0 * (1.0 - M_393 / baseline_M)
    red_958_pct = 100.0 * (1.0 - 0.00357304 / baseline_M)
    red_1676_pct = 100.0 * (1.0 - M_1676 / baseline_M)

    print("=== PC-90014 Verification Report ===")
    print(f"Snapshot commit       : {snap['snapshot_commit']}")
    print(f"Catalog state         : status='{prob['status']}', checked='{prob['checked']}', settled={prob.get('settled')}")
    print(f"Catalog listed Record : M_pinned = {baseline_M:.8f} (criterion (a) cutoff = {cutoff_M:.8f})")
    print(f"Accepted solutions    : {len(expected_chain)} total ({pre_checked_count} before checked date; {audited_grade_a_count} Audited Grade A)")
    for iss, date, st, gr, m_pinned in expected_chain:
        rel = 100.0 * (1.0 - m_pinned / baseline_M)
        pre = "PRE-checked" if date < prob["checked"] else "post-checked/pre-snapshot"
        print(f"  #{iss:4s} ({date}, {pre:25s}): {st:10s} Grade {gr} | M_pinned = {m_pinned:.8f} (-{rel:.2f}% vs baseline)")
    print("--- Independent Exact-Rational Enstrophy & 2D Pseudospectral IF-RK4 PDE Replay (N=192) ---")
    print(f"  #393  (Audited Grade A) : max exact enstrophy = {ens_393:.15f} <= 1 (0/100 violations) | M = {M_393:.8f} (reported 0.00663013; -{red_393_pct:.2f}%)")
    print(f"  #1676 (AI-checked B)    : max exact enstrophy = {ens_1676:.15f} <= 1 (0/100 violations) | M = {M_1676:.8f} (reported 0.00286651; -{red_1676_pct:.2f}%)")
    print(f"  Pre-checked best (#958) : -{red_958_pct:.2f}% below catalog's listed Record")
    print(f"  Snapshot best (#1676)   : -{red_1676_pct:.2f}% ({baseline_M/M_1676:.2f}x reduction) below catalog's listed Record")
    print("ALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
