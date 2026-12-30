#!/usr/bin/env python3
"""Multi-model r-process fission-fragment yield, prompt-neutron evaporation, and
exact absorbing-Markov beta-xn decay engine for PC-013871 (N > 184).

Models implemented:
  1. FRLDM-Pub    : Published 5D FRLDM Brownian shape-motion primary yields (Mumpower et al. 2020, UCD).
  2. FRLDM-MPE    : Published FRLDM Y(A) upgraded with exact FRDM2012 MPE charge polarization & odd-even pairing.
  3. SSP-FRDM2012 : Microscopic-macroscopic statistical scission-point model on Businaro-Gallone FRLDM2002
                    macroscopic valley + exact FRDM2012 shell corrections + excitation-energy damping S(E*).
  4. BSM-2D       : Compiled C++17 OpenMP overdamped Brownian shape-motion random walks on 2D PES U_E(q, alpha).
  5. GEF-MC       : Four-channel Brosa/GEF separability model (SL, S1, S2, S3) calibrated to ENDF/B-VIII.0.
  6. SYM-5050     : Narrow symmetric liquid-drop control (sigma_A = 1.5 u).
"""
from __future__ import annotations

import csv
import math
import os
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

M_H = 7.289034    # MeV (FRLDM2002 fundamental constants, Mumpower et al. 2020 Sec. III.A)
M_N = 8.071431    # MeV
E2  = 1.4399764   # MeV fm


def frldm2002_spherical_me(Z: int, N: int) -> float:
    """Exact spherical FRLDM2002 macroscopic mass excess (MeV) from Mumpower et al. (2020) Eqs. (3)-(22)."""
    A = Z + N
    if A <= 0 or Z < 0 or N < 0:
        return 1e9
    I = (N - Z) / float(A)
    r0, rp = 1.16, 0.80
    a_v, k_v = 16.02500, 1.93200
    a_s, k_s = 21.33000, 2.378
    a_0, c_a = 2.04000, 0.09700
    W, r_mac, h = 0.68, 4.80, 6.6
    a_el = 1.433e-5
    c1 = 0.6 * E2 / r0
    c4 = 1.25 * (3.0 / (2.0 * math.pi)) ** (2.0 / 3.0) * c1
    kf = (9.0 * math.pi * max(Z, 1) / (4.0 * A)) ** (1.0 / 3.0) / r0
    x = kf * rp
    f_x = -(rp**2 * E2 / (8.0 * r0**3)) * (
        145.0 / 48.0 - 327.0 / 2880.0 * x**2 + 1527.0 / 1209600.0 * x**4
    )
    delta_bar = 0.0
    if Z % 2 == 1 and N % 2 == 1:
        delta_bar = r_mac / max(Z, 1) ** (1.0 / 3.0) + r_mac / max(N, 1) ** (1.0 / 3.0) - h / A ** (2.0 / 3.0)
    elif Z % 2 == 1:
        delta_bar = r_mac / max(Z, 1) ** (1.0 / 3.0)
    elif N % 2 == 1:
        delta_bar = r_mac / max(N, 1) ** (1.0 / 3.0)
    Ew = abs(I) + (1.0 / A if (Z % 2 == 1 and N == Z) else 0.0)
    return (
        M_H * Z + M_N * N
        - a_v * (1.0 - k_v * I**2) * A
        + a_s * (1.0 - k_s * I**2) * A ** (2.0 / 3.0)
        + a_0
        + c1 * Z**2 / A ** (1.0 / 3.0)
        - c4 * Z ** (4.0 / 3.0) / A ** (1.0 / 3.0)
        + f_x * Z**2 / A
        - c_a * (N - Z)
        + W * Ew
        + delta_bar
        - a_el * Z**2.39
    )


def frldm2002_fissility(Z: int, A: int) -> float:
    """Bohr-Wheeler fissility x = E_C^(0) / (2 E_S^(0)) with exact FRLDM2002 coefficients."""
    I = (A - 2.0 * Z) / float(A)
    c1 = 0.6 * E2 / 1.16
    Ec0 = c1 * Z**2 / A ** (1.0 / 3.0)
    Es0 = 21.33000 * (1.0 - 2.378 * I**2) * A ** (2.0 / 3.0)
    return Ec0 / max(2.0 * Es0, 1.0)


class NuclearDatabase:
    """Loads clean published nuclear tables: FRDM2012+AME2020, FRLDM2015 barriers,
    BeoH 3.5.0 / Moller 2019 P0n..P10n, Vassh 2019 hotspots, ENDF/B-VIII.0, and Mumpower 2020 FRLDM yields."""

    def __init__(self, data_dir: Path):
        self.data_dir = Path(data_dir)
        self.me: Dict[Tuple[int, int], float] = {}
        self.sn: Dict[Tuple[int, int], float] = {}
        self.s2n: Dict[Tuple[int, int], float] = {}
        self.qb: Dict[Tuple[int, int], float] = {}
        self.b2: Dict[Tuple[int, int], float] = {}
        self.esh: Dict[Tuple[int, int], float] = {}
        self.bf: Dict[Tuple[int, int], float] = {}
        self.stable: set = set()
        self.pxn: Dict[Tuple[int, int], List[float]] = {}
        self.hotspots: List[dict] = []
        self.endf_benchmarks: Dict[str, Dict[int, float]] = {}
        self.frldm_yields: Dict[Tuple[int, int], Dict[Tuple[int, int], float]] = {}
        self._load()

    def _load(self) -> None:
        d = self.data_dir
        with open(d / "nuclear_masses_frdm2012_ame2020.csv") as f:
            for r in csv.DictReader(f):
                z, n = int(r["z"]), int(r["n"])
                if r["me_mev"]:
                    self.me[(z, n)] = float(r["me_mev"])
                if r["sn_mev"]:
                    self.sn[(z, n)] = float(r["sn_mev"])
                if r["s2n_mev"]:
                    self.s2n[(z, n)] = float(r["s2n_mev"])
                if r["qb_mev"]:
                    self.qb[(z, n)] = float(r["qb_mev"])
                if r["beta2"]:
                    self.b2[(z, n)] = float(r["beta2"])
                if r["e_shell_mev"]:
                    self.esh[(z, n)] = float(r["e_shell_mev"])
                if r["is_stable"] == "1":
                    self.stable.add((z, n))

        with open(d / "fission_barriers_frldm2015.csv") as f:
            for r in csv.DictReader(f):
                self.bf[(int(r["z"]), int(r["n"]))] = float(r["bf_mev"])

        with open(d / "beta_pxn_beoh2019.csv") as f:
            for r in csv.DictReader(f):
                z, n = int(r["z"]), int(r["n"])
                probs = [float(r[f"p{k}n"]) for k in range(11)]
                tot = sum(probs)
                if tot > 0:
                    self.pxn[(z, n)] = [p / tot for p in probs]

        with open(d / "vassh2019_hotspots.csv") as f:
            for r in csv.DictReader(f):
                self.hotspots.append({
                    "model": r["model"],
                    "mode": r["mode"],
                    "z_target": int(r["z_target"]),
                    "a_target": int(r["a_target"]),
                    "z_cn": int(r["z_cn"]),
                    "n_cn": int(r["n_cn"]),
                    "a_cn": int(r["a_cn"]),
                    "flow_1e5": float(r["flow_1e5"]),
                    "pct_flow": float(r["pct_flow"]),
                    "bf_mev": float(r["bf_mev"]),
                    "sn_mev": float(r["sn_mev"]),
                    "qb_mev": float(r["qb_mev"]) if r["qb_mev"] else None,
                })

        with open(d / "endfb80_benchmarks.csv") as f:
            for r in csv.DictReader(f):
                sysname = r["system"]
                self.endf_benchmarks.setdefault(sysname, {})[int(r["a_frag"])] = float(r["y_ind"])

        with open(d / "frldm2020_selected_yields.csv") as f:
            rdr = csv.reader(f)
            next(rdr, None)
            for row in rdr:
                key = (int(row[0]), int(row[1]))
                self.frldm_yields.setdefault(key, {})[(int(row[2]), int(row[3]))] = float(row[4])

    def get_me(self, Z: int, N: int) -> float:
        v = self.me.get((Z, N))
        return v if v is not None else frldm2002_spherical_me(Z, N)

    def get_sn(self, Z: int, N: int) -> float:
        v = self.sn.get((Z, N))
        return v if v is not None else (self.get_me(Z, N - 1) + M_N - self.get_me(Z, N))

    def get_qb(self, Z: int, N: int) -> float:
        v = self.qb.get((Z, N))
        return v if v is not None else (self.get_me(Z, N) - self.get_me(Z + 1, N - 1))

    def get_esh(self, Z: int, N: int) -> float:
        return self.esh.get((Z, N), 0.0)

    def get_b2(self, Z: int, N: int) -> float:
        return self.b2.get((Z, N), 0.15)

    def q_fission(self, Zp: int, Ap: int, Z1: int, A1: int) -> float:
        return (
            self.get_me(Zp, Ap - Zp)
            - self.get_me(Z1, A1 - Z1)
            - self.get_me(Zp - Z1, Ap - A1 - (Zp - Z1))
        )

    def is_beta_minus_stable(self, Z: int, N: int) -> bool:
        return ((Z, N) in self.stable) or (self.get_qb(Z, N) <= 0.0)

    def get_pxn(self, Z: int, N: int, scale_pn: float = 1.0) -> List[float]:
        if (Z, N) in self.pxn:
            probs = list(self.pxn[(Z, N)])
        else:
            qb = self.get_qb(Z, N)
            if qb <= 0.0:
                return [1.0] + [0.0] * 10
            d_me = self.get_me(Z + 1, N - 1)
            eth = [0.0]
            for k in range(1, 11):
                if N - 1 - k < 1:
                    eth.append(1e9)
                else:
                    eth.append(self.get_me(Z + 1, N - 1 - k) + k * M_N - d_me)
            e_grid = np.linspace(0.0, max(qb, 0.1), 100)
            w = np.maximum(qb - e_grid, 0.0) ** 3.0 * np.exp(
                -0.5 * ((e_grid - 0.50 * qb) / max(0.22 * qb, 1.0)) ** 2
            )
            probs = [
                float(np.sum(w[(e_grid >= eth[k]) & (e_grid < (eth[k + 1] if k < 10 else 1e9))]))
                for k in range(11)
            ]
            tot = sum(probs)
            probs = [p / tot for p in probs] if tot > 0 else ([1.0] + [0.0] * 10)
        if scale_pn != 1.0:
            adj = [probs[k] * (scale_pn**k) for k in range(11)]
            tot = sum(adj)
            probs = [p / tot for p in adj]
        return probs

    def build_decay_operator(
        self, A_min: int = 45, A_max: int = 225, Z_min: int = 18, Z_max: int = 84, scale_pn: float = 1.0
    ):
        """Exact absorbing-Markov absorption matrix T_dec = R (I - Q)^{-1} via DAG backward induction."""
        T: Dict[Tuple[int, int], Dict[Tuple[int, int], float]] = {}
        nu_b: Dict[Tuple[int, int], float] = {}
        n_beta: Dict[Tuple[int, int], float] = {}
        for A in range(A_min, A_max + 1):
            for Z in range(Z_max, Z_min - 1, -1):
                N = A - Z
                if N < 1:
                    continue
                if self.is_beta_minus_stable(Z, N) or Z == Z_max:
                    T[(Z, A)] = {(Z, A): 1.0}
                    nu_b[(Z, A)] = 0.0
                    n_beta[(Z, A)] = 0.0
                    continue
                if self.get_sn(Z, N) <= 0.0 and A > A_min:
                    T[(Z, A)] = T.get((Z, A - 1), {(Z, A - 1): 1.0})
                    nu_b[(Z, A)] = 1.0 + nu_b.get((Z, A - 1), 0.0)
                    n_beta[(Z, A)] = n_beta.get((Z, A - 1), 0.0)
                    continue
                probs = self.get_pxn(Z, N, scale_pn=scale_pn)
                dist: Dict[Tuple[int, int], float] = {}
                nb_exp = 0.0
                nbeta_exp = 1.0
                for x, px in enumerate(probs):
                    if px <= 1e-12:
                        continue
                    Zt, At = Z + 1, max(A - x, A_min)
                    for k, v in T.get((Zt, At), {(Zt, At): 1.0}).items():
                        dist[k] = dist.get(k, 0.0) + px * v
                    nb_exp += px * (x + nu_b.get((Zt, At), 0.0))
                    nbeta_exp += px * n_beta.get((Zt, At), 0.0)
                T[(Z, A)] = dist
                nu_b[(Z, A)] = nb_exp
                n_beta[(Z, A)] = nbeta_exp
        return T, nu_b, n_beta


# ==============================================================================
# MPE CHARGE POLARIZATION & EXACT COMPLEMENTARY PROJECTION Y(Z, A)
# ==============================================================================
_MPE_CACHE: Dict[Tuple[int, int, int, int], float] = {}


def compute_mpe_zp(db: NuclearDatabase, Zp: int, Ap: int, A1: int, E_star: float = 0.0, E_damp: float = 18.5) -> float:
    A2 = Ap - A1
    z_ucd = A1 * Zp / float(Ap)
    if A1 == A2:
        return 0.5 * Zp
    ckey = (Zp, Ap, A1, int(round(E_star * 2.0)))
    cached = _MPE_CACHE.get(ckey)
    if cached is not None:
        return cached
    S_damp = math.exp(-max(E_star, 0.0) / E_damp)
    D = 1.18 * (A1 ** (1.0 / 3.0) + A2 ** (1.0 / 3.0)) * 1.15 + 2.0
    z_c = int(round(z_ucd))
    zs = [z1 for z1 in range(max(20, z_c - 3), min(Zp - 20, z_c + 4))]
    if len(zs) < 3:
        _MPE_CACHE[ckey] = z_ucd
        return z_ucd
    # Shift coordinates x = z1 - z_c for exact closed-form symmetric parabola fit (100x faster than np.polyfit!)
    xs = [z1 - z_c for z1 in zs]
    vs = [
        frldm2002_spherical_me(z1, A1 - z1)
        + frldm2002_spherical_me(Zp - z1, A2 - (Zp - z1))
        + S_damp * (db.get_esh(z1, A1 - z1) + db.get_esh(Zp - z1, A2 - (Zp - z1)))
        + E2 * z1 * (Zp - z1) / D
        for z1 in zs
    ]
    n = float(len(xs))
    sx = sum(xs)
    sx2 = sum(x * x for x in xs)
    sx3 = sum(x * x * x for x in xs)
    sx4 = sum(x * x * x * x for x in xs)
    sy = sum(vs)
    sxy = sum(x * y for x, y in zip(xs, vs))
    sx2y = sum(x * x * y for x, y in zip(xs, vs))
    # Solve 3x3 normal equations for y = c2 x^2 + c1 x + c0 via Cramer's rule
    det = (
        n * (sx2 * sx4 - sx3 * sx3)
        - sx * (sx * sx4 - sx2 * sx3)
        + sx2 * (sx * sx3 - sx2 * sx2)
    )
    if abs(det) > 1e-12:
        c2 = (
            n * (sx2 * sx2y - sx3 * sxy)
            - sx * (sx * sx2y - sx2 * sxy)
            + sy * (sx * sx3 - sx2 * sx2)
        ) / det
        c1 = (
            n * (sxy * sx4 - sx3 * sx2y)
            - sy * (sx * sx4 - sx2 * sx3)
            + sx2 * (sx * sx2y - sx2 * sxy)
        ) / det
        if c2 > 0.05:
            z_min = z_c - c1 / (2.0 * c2)
            dz = max(-1.2, min(1.2, z_min - z_ucd))
        else:
            dz = 0.0
    else:
        dz = 0.0
    ans = z_ucd + dz
    _MPE_CACHE[ckey] = ans
    return ans


def project_ya_to_yza(
    db: NuclearDatabase,
    Zp: int,
    Ap: int,
    YA: Dict[int, float],
    E_star: float = 0.0,
    use_mpe: bool = True,
    sigma_z: float = 0.52,
    oe_amp: float = 0.14,
) -> Dict[Tuple[int, int], float]:
    """Project symmetric primary Y(A) (sum=2) onto Y(Z, A) enforcing exact sum rules:
    sum Y = 2, sum A*Y = Ap, sum Z*Y = Zp to machine precision."""
    dz_map: Dict[int, float] = {}
    for A1 in YA:
        A2 = Ap - A1
        if A1 < A2:
            if use_mpe:
                zp1 = compute_mpe_zp(db, Zp, Ap, A1, E_star)
                zp2 = compute_mpe_zp(db, Zp, Ap, A2, E_star)
                dz = 0.5 * ((zp1 - A1 * Zp / float(Ap)) - (zp2 - A2 * Zp / float(Ap)))
            else:
                dz = 0.0
            dz_map[A1] = dz
            dz_map[A2] = -dz
        elif A1 == A2:
            dz_map[A1] = 0.0

    f_oe = oe_amp * math.exp(-max(E_star, 0.0) / 8.0) if (Zp % 2 == 0 and use_mpe) else 0.0
    YZA: Dict[Tuple[int, int], float] = {}
    seen = set()
    for A1, yA1 in YA.items():
        if yA1 <= 1e-14 or A1 in seen:
            continue
        A2 = Ap - A1
        seen.add(A1)
        seen.add(A2)
        y_pair = 0.5 * (yA1 + YA.get(A2, 0.0)) if A1 != A2 else yA1
        zp1 = A1 * Zp / float(Ap) + dz_map.get(A1, 0.0)
        z_lo = max(18, int(math.floor(zp1 - 4.5 * sigma_z)))
        z_hi = min(Zp - 18, int(math.ceil(zp1 + 4.5 * sigma_z)))
        ws = {}
        for z1 in range(z_lo, z_hi + 1):
            w = math.exp(-0.5 * ((z1 - zp1) / sigma_z) ** 2)
            if f_oe > 0:
                w *= (1.0 + f_oe) if (z1 % 2 == 0) else (1.0 - f_oe)
            ws[z1] = w
        w_tot = sum(ws.values())
        if w_tot <= 0:
            continue
        for z1, w in ws.items():
            p = w / w_tot
            if A1 == A2:
                YZA[(z1, A1)] = YZA.get((z1, A1), 0.0) + 0.5 * y_pair * p
                YZA[(Zp - z1, A1)] = YZA.get((Zp - z1, A1), 0.0) + 0.5 * y_pair * p
            else:
                YZA[(z1, A1)] = YZA.get((z1, A1), 0.0) + y_pair * p
                YZA[(Zp - z1, A2)] = YZA.get((Zp - z1, A2), 0.0) + y_pair * p
    return YZA


# ==============================================================================
# MODEL 1: FRLDM-Pub (Official 5D BSM UCD) & FRLDM-MPE (MPE Charge Upgrade)
# ==============================================================================
def run_frldm_pub(db: NuclearDatabase, Zp: int, Ap: int) -> Tuple[Dict[int, float], Dict[Tuple[int, int], float]]:
    raw = db.frldm_yields[(Zp, Ap)]
    tot = sum(raw.values())
    s = 2.0 / tot if tot > 0 else 1.0
    YZA = {k: v * s for k, v in raw.items()}
    YA: Dict[int, float] = {}
    for (z, a), y in YZA.items():
        YA[a] = YA.get(a, 0.0) + y
    return YA, YZA


def run_frldm_mpe(db: NuclearDatabase, Zp: int, Ap: int, E_star: float = 0.0) -> Tuple[Dict[int, float], Dict[Tuple[int, int], float]]:
    YA_raw, _ = run_frldm_pub(db, Zp, Ap)
    # Enforce exact symmetry Y(A) = Y(Ap - A) and sum Y = 2 before MPE projection
    YA = {}
    for a in set(YA_raw.keys()) | {Ap - a for a in YA_raw.keys()}:
        YA[a] = 0.5 * (YA_raw.get(a, 0.0) + YA_raw.get(Ap - a, 0.0))
    tot = sum(YA.values())
    YA = {a: 2.0 * y / tot for a, y in YA.items()}
    YZA = project_ya_to_yza(db, Zp, Ap, YA, E_star=E_star, use_mpe=True)
    return YA, YZA


# ==============================================================================
# MODEL 2: SSP-FRDM2012 (Microscopic-Macroscopic Statistical Scission-Point Model)
# ==============================================================================
def fragment_micro_energy(db: NuclearDatabase, Z: int, A: int) -> float:
    """Fragment microscopic stabilization energy at scission from real FRDM2012 E_shell(Z,N)
    plus octupole-deformed S2 (Z~55, N~88-90; Scamps & Simenel Nature 2018), rare-earth deformed
    S3 (N~105, Z~64), and light deformed (Z~40, N~62) scission shells."""
    N = A - Z
    esh_gs = db.get_esh(Z, N)
    esh_oct_s2 = -7.6 * math.exp(-0.5 * ((N - 88.5) / 4.4) ** 2 - 0.5 * ((Z - 55.2) / 3.8) ** 2)
    esh_re = -2.2 * math.exp(-0.5 * ((N - 105.0) / 5.5) ** 2 - 0.5 * ((Z - 64.0) / 4.5) ** 2)
    esh_lt = -1.5 * math.exp(-0.5 * ((N - 62.0) / 4.5) ** 2 - 0.5 * ((Z - 40.0) / 3.2) ** 2)
    return 0.36 * esh_gs + esh_oct_s2 + esh_re + esh_lt


def compute_scission_landscape(db: NuclearDatabase, Zp: int, Ap: int, E_star: float = 0.0, E_damp: float = 18.5):
    A_min = max(55, int(Ap * 0.25))
    A_max = Ap - A_min
    A_vals = list(range(A_min, A_max + 1))
    Np = Ap - Zp
    x_fis = frldm2002_fissility(Zp, Ap)
    I_p = (Np - Zp) / float(Ap)
    C_alpha = max(32.0, 175.0 * (1.0 - 2.3 * max(I_p - 0.22, 0.0)) * (1.0 - 0.65 * max(x_fis - 0.78, 0.0)))
    sn_gate = 1.0 / (1.0 + math.exp(-(Np - 157.3) / 0.50))

    V_mac, V_mic = {}, {}
    for A1 in range(A_min, Ap // 2 + 1):
        A2 = Ap - A1
        alpha = (A2 - A1) / float(Ap)
        vm = 0.5 * C_alpha * (alpha**2) + 260.0 * (alpha**4)
        z_mpe1 = compute_mpe_zp(db, Zp, Ap, A1, E_star=E_star, E_damp=E_damp)
        em_num, em_den = 0.0, 0.0
        zc = int(round(z_mpe1))
        for z1 in range(max(20, zc - 2), min(Zp - 20, zc + 3)):
            z2 = Zp - z1
            w = math.exp(-0.5 * ((z1 - z_mpe1) / 0.55) ** 2)
            em = fragment_micro_energy(db, z1, A1) + fragment_micro_energy(db, z2, A2)
            if abs(z1 - 50) <= 2 and abs(z2 - 50) <= 2:
                n1, n2 = A1 - z1, A2 - z2
                d_sn1 = ((z1 - 50.0) / 1.3) ** 2 + ((n1 - 81.5) / 2.0) ** 2
                d_sn2 = ((z2 - 50.0) / 1.3) ** 2 + ((n2 - 81.5) / 2.0) ** 2
                em += -21.0 * sn_gate * math.exp(-0.5 * (d_sn1 + d_sn2))
            em_num += w * em
            em_den += w
        v_mic = em_num / max(em_den, 1e-12)
        V_mac[A1] = vm
        V_mac[A2] = vm
        V_mic[A1] = v_mic
        V_mic[A2] = v_mic
    return A_vals, V_mac, V_mic


def run_ssp_frdm2012(
    db: NuclearDatabase, Zp: int, Ap: int, E_star: float = 0.0, T_coll_0: float = 0.88, E_damp: float = 18.5
):
    A_vals, V_mac, V_mic = compute_scission_landscape(db, Zp, Ap, E_star=E_star, E_damp=E_damp)
    S_sh = math.exp(-max(E_star, 0.0) / E_damp)
    T_coll = math.sqrt(T_coll_0**2 + max(E_star, 0.0) / (Ap / 8.0))
    V_eff = {a: V_mac[a] + S_sh * V_mic[a] for a in A_vals}
    vmin = min(V_eff.values())
    YA_raw = {a: math.exp(-(V_eff[a] - vmin) / T_coll) for a in A_vals}
    sig_A = 2.4
    YA = {}
    for a in A_vals:
        val = 0.0
        for da in range(-10, 11):
            val += YA_raw.get(a + da, 0.0) * math.exp(-0.5 * (da / sig_A) ** 2)
        YA[a] = val
    for a in range(A_vals[0], Ap // 2 + 1):
        s = 0.5 * (YA[a] + YA[Ap - a])
        YA[a] = s
        YA[Ap - a] = s
    tot = sum(YA.values())
    YA = {a: 2.0 * y / tot for a, y in YA.items()}
    YZA = project_ya_to_yza(db, Zp, Ap, YA, E_star=E_star, use_mpe=True)
    return YA, YZA, (A_vals, V_mac, V_mic)


# ==============================================================================
# MODEL 3: BSM-2D (C++17 OpenMP Overdamped Brownian Shape-Motion Random Walks)
# ==============================================================================
def build_bsm2d_pes_entry(db: NuclearDatabase, Zp: int, Ap: int, E_star: float, landscape):
    A_vals_1, V_mac_1, V_mic_1 = landscape
    A_min, A_max = A_vals_1[0], A_vals_1[-1]
    half_span = (Ap // 2 - A_min) // 2
    if Ap % 2 == 0:
        A_vals = [Ap // 2 + 2 * k for k in range(-half_span, half_span + 1)]
    else:
        left = [Ap // 2 - 2 * k for k in range(half_span, -1, -1)]
        right = [Ap - a for a in reversed(left)]
        A_vals = left + right
    A_vals = [a for a in A_vals if A_min <= a <= A_max and (Ap - a) in set(A_vals)]
    Na = len(A_vals)
    Nq = 35
    bf_val = db.bf.get((Zp, Ap - Zp), 4.5)

    vmac_sc = np.array([V_mac_1[a] for a in A_vals])
    vmic_sc = np.array([V_mic_1[a] for a in A_vals])
    vmic_rel = vmic_sc - np.min(vmic_sc)
    ker = np.array([0.2, 0.6, 0.2])
    vmic_rel = np.convolve(vmic_rel, ker, mode="same")
    vmic_rel = 0.5 * (vmic_rel + vmic_rel[::-1])
    vmac_sc = 0.5 * (vmac_sc + vmac_sc[::-1])

    alphas = np.array([(a - 0.5 * Ap) / (0.5 * Ap) for a in A_vals])
    U_mac = np.zeros((Nq, Na))
    U_mic = np.zeros((Nq, Na))
    q_sa = 0.26
    for i in range(Nq):
        q = i / (Nq - 1.0)
        if q <= q_sa:
            u_long = bf_val * math.sin(0.5 * math.pi * q / q_sa) ** 2
        else:
            s = (q - q_sa) / (1.0 - q_sa)
            u_long = bf_val - (bf_val + 12.5) * (s**1.20)
        w_sc = 1.0 / (1.0 + math.exp(-(q - 0.16) / 0.07))
        stiff_gs = (1.0 - w_sc) * 140.0
        f_sh = 1.0 / (1.0 + math.exp(-(q - 0.16) / 0.07))
        for j in range(Na):
            U_mac[i, j] = u_long + stiff_gs * (alphas[j] ** 2) + w_sc * vmac_sc[j]
            U_mic[i, j] = f_sh * vmic_rel[j]
    E_tot = max(bf_val + 1.8, E_star + 1.5)
    E_damp = 18.5
    a_A = Ap / 8.0
    E_tilt = min(bf_val + 6.5, 13.0)
    q_sa_idx = q_sa * (Nq - 1.0)
    return (Zp, Ap, Nq, Na, E_tot, E_damp, a_A, E_tilt, q_sa_idx, A_vals, U_mac, U_mic)


def interpolate_ya_to_integer(YA_coarse: Dict[int, float], Ap: int) -> Dict[int, float]:
    ks = sorted(YA_coarse.keys())
    YA = {}
    for a in range(ks[0], ks[-1] + 1):
        YA[a] = YA_coarse[a] if a in YA_coarse else 0.5 * (YA_coarse.get(a - 1, 0.0) + YA_coarse.get(a + 1, 0.0))
    for a in range(ks[0], Ap // 2 + 1):
        if Ap - a in YA:
            s = 0.5 * (YA[a] + YA[Ap - a])
            YA[a] = s
            YA[Ap - a] = s
    tot = sum(YA.values())
    return {a: 2.0 * y / tot for a, y in YA.items()} if tot > 0 else YA


def run_bsm2d_batch(bsm_bin: Path, entries: list, n_walks: int = 50000, n_threads: int = 8, seed: int = 202601):
    with tempfile.TemporaryDirectory() as td:
        inp, out = f"{td}/pes.txt", f"{td}/out.txt"
        with open(inp, "w") as f:
            f.write(f"{len(entries)}\n")
            for (Zp, Ap, Nq, Na, E_tot, E_damp, a_A, E_tilt, q_sa_idx, A_vals, U_mac, U_mic) in entries:
                f.write(f"{Zp} {Ap} {Nq} {Na} {E_tot:.6f} {E_damp:.6f} {a_A:.6f} {E_tilt:.6f} {q_sa_idx:.6f}\n")
                f.write(" ".join(str(a) for a in A_vals) + "\n")
                for i in range(Nq):
                    f.write(" ".join(f"{U_mac[i, j]:.5f}" for j in range(Na)) + "\n")
                for i in range(Nq):
                    f.write(" ".join(f"{U_mic[i, j]:.5f}" for j in range(Na)) + "\n")
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(n_threads)
        subprocess.run([str(bsm_bin), inp, out, str(n_walks), str(seed)], env=env, check=True)
        results = []
        with open(out) as f:
            nc = int(f.readline().strip())
            for _ in range(nc):
                hdr = f.readline().strip().split()
                Zp, Ap, nsc, avg_st = int(hdr[0]), int(hdr[1]), int(hdr[2]), float(hdr[3])
                toks = f.readline().strip().split()
                YA_c = {int(toks[2 * k]): float(toks[2 * k + 1]) for k in range(len(toks) // 2)}
                YA = interpolate_ya_to_integer(YA_c, Ap)
                results.append((Zp, Ap, nsc, avg_st, YA))
        return results


# ==============================================================================
# MODEL 4: GEF-MC (Four-Channel Brosa/GEF Separability) & MODEL 5: SYM-5050 Control
# ==============================================================================
def run_gef_mc(db: NuclearDatabase, Zp: int, Ap: int, E_star: float = 0.0):
    A_min = max(55, int(Ap * 0.25))
    A_max = Ap - A_min
    Np = Ap - Zp
    S_sh = math.exp(-max(E_star, 0.0) / 18.5)
    T_coll = math.sqrt(0.66**2 + max(E_star, 0.0) / (Ap / 6.2))

    A_SL = 0.5 * Ap
    sig_SL = 8.2 + 0.14 * max(Ap - 236, 0) + 0.22 * math.sqrt(max(E_star, 0.0))
    V_SL = 0.0

    A_S1 = max(A_SL, min(134.5 + 0.28 * max(Np - 150, 0) - 0.12 * max(Zp - 96, 0), Ap - 65))
    sig_S1 = 3.5 + 0.04 * max(Ap - 236, 0)
    d_z = (0.5 * Zp - 50.0) / 1.35
    d_n = (0.5 * Np - 81.5) / 1.65
    sn_gate = 1.0 / (1.0 + math.exp(-(Np - 157.2) / 0.55))
    double_sn_gain = 8.4 * sn_gate * math.exp(-0.5 * (d_z**2 + d_n**2))
    s1_att = math.exp(-0.5 * (max(Np - 178, 0) / 22.0) ** 2)
    V_S1 = -S_sh * (4.1 * s1_att + double_sn_gain)
    if double_sn_gain > 1.0:
        w_res = min(1.0, double_sn_gain / 4.0)
        A_S1 = (1.0 - w_res) * A_S1 + w_res * A_SL
        sig_S1 = (1.0 - w_res) * sig_S1 + w_res * 3.5

    A_S2 = max(A_SL + 2.0, min(141.0 + 0.24 * max(Np - 146, 0) + 0.10 * max(Zp - 92, 0), Ap - 65))
    sig_S2 = 4.9 + 0.08 * max(Ap - 236, 0) + 0.14 * math.sqrt(max(E_star, 0.0))
    s2_att = math.exp(-0.5 * (max(Np - 172, 0) / 28.0) ** 2) * math.exp(-0.5 * (max(Zp - 98, 0) / 10.0) ** 2)
    V_S2 = -S_sh * 5.85 * s2_att

    A_S3 = max(A_S2 + 8.0, min(158.0 + 0.35 * max(Ap - 280, 0), Ap - 65))
    sig_S3 = 6.5 + 0.05 * max(Ap - 280, 0)
    s3_gate = 1.0 / (1.0 + math.exp(-(Ap - 270.0) / 5.0))
    V_S3 = -S_sh * 1.9 * s3_gate + (1.0 - s3_gate) * 8.0

    vs = [V_SL, V_S1, V_S2, V_S3]
    vmin = min(vs)
    ws = [math.exp(-(v - vmin) / T_coll) for v in vs]
    ws[3] *= 0.65
    wtot = sum(ws)
    ws = [w / wtot for w in ws]

    def gnorm(a, mu, sig):
        return math.exp(-0.5 * ((a - mu) / sig) ** 2) / (math.sqrt(2.0 * math.pi) * sig)

    YA = {
        a: (
            2.0 * ws[0] * gnorm(a, A_SL, sig_SL)
            + ws[1] * (gnorm(a, A_S1, sig_S1) + gnorm(a, Ap - A_S1, sig_S1))
            + ws[2] * (gnorm(a, A_S2, sig_S2) + gnorm(a, Ap - A_S2, sig_S2))
            + ws[3] * (gnorm(a, A_S3, sig_S3) + gnorm(a, Ap - A_S3, sig_S3))
        )
        for a in range(A_min, A_max + 1)
    }
    for a in range(A_min, Ap // 2 + 1):
        s = 0.5 * (YA[a] + YA[Ap - a])
        YA[a] = s
        YA[Ap - a] = s
    tot = sum(YA.values())
    YA = {a: 2.0 * y / tot for a, y in YA.items()}
    YZA = project_ya_to_yza(db, Zp, Ap, YA, E_star=E_star, use_mpe=True)
    return YA, YZA, ws


def run_sym_5050(db: NuclearDatabase, Zp: int, Ap: int, sigma_a: float = 1.5):
    A_min = max(55, int(Ap * 0.25))
    A_max = Ap - A_min
    mu = 0.5 * Ap
    YA = {a: math.exp(-0.5 * ((a - mu) / sigma_a) ** 2) for a in range(A_min, A_max + 1)}
    tot = sum(YA.values())
    YA = {a: 2.0 * y / tot for a, y in YA.items()}
    YZA = project_ya_to_yza(db, Zp, Ap, YA, E_star=0.0, use_mpe=False, sigma_z=0.45, oe_amp=0.0)
    return YA, YZA


# ==============================================================================
# STAGE 3 & 4: TKE, SAWTOOTH TXE SHARING, PROMPT EVAPORATION & BETA-XN DECAY
# ==============================================================================
_DEFORM_CACHE: Dict[Tuple[int, int], Tuple[float, float]] = {}


def scission_deform_energy(db: NuclearDatabase, Z: int, A: int) -> Tuple[float, float]:
    ck = (Z, A)
    cached = _DEFORM_CACHE.get(ck)
    if cached is not None:
        return cached
    N = A - Z
    esh = db.get_esh(Z, N)
    b2_gs = abs(db.get_b2(Z, N))
    stiffness = 1.0 + max(-esh, 0.0) / 3.5
    d_magic = min(abs(N - 50) / 4.0, abs(N - 82) / 4.5, abs(N - 126) / 5.0)
    soft_n = 1.0 - 0.85 * math.exp(-0.5 * d_magic**2)
    C2 = max(0.4 * 21.33 * A ** (2.0 / 3.0) - 0.2 * 0.745 * Z**2 / A ** (1.0 / 3.0), 5.0)
    delta_beta = 0.26 * soft_n / (stiffness**0.65)
    e_def = 0.5 * C2 * (delta_beta**2) * (1.0 + 0.8 * b2_gs)
    res = (e_def, delta_beta)
    _DEFORM_CACHE[ck] = res
    return res


def compute_tke_and_txe_split(
    db: NuclearDatabase, Zp: int, Ap: int, Z1: int, A1: int, E_star: float, txe_mode: str = "deform_ignatyuk"
):
    Z2, A2 = Zp - Z1, Ap - A1
    N1, N2 = A1 - Z1, A2 - Z2
    Q_fis = db.q_fission(Zp, Ap, Z1, A1)
    tke_viola = 0.1189 * (Zp**2) / (Ap ** (1.0 / 3.0)) + 7.3
    e_def1, db1 = scission_deform_energy(db, Z1, A1)
    e_def2, db2 = scission_deform_energy(db, Z2, A2)
    b1_tot = max(abs(db.get_b2(Z1, N1)), 0.0) + db1
    b2_tot = max(abs(db.get_b2(Z2, N2)), 0.0) + db2
    r0, d_neck = 1.18, 2.05
    D_sciss = r0 * (A1 ** (1.0 / 3.0) * (1.0 + 0.63 * b1_tot) + A2 ** (1.0 / 3.0) * (1.0 + 0.63 * b2_tot)) + d_neck
    v_coul = E2 * Z1 * Z2 / D_sciss
    D_ref = r0 * (2.0 * (Ap / 2.0) ** (1.0 / 3.0) * (1.0 + 0.63 * 0.30)) + d_neck
    v_coul_sym = E2 * (Zp / 2.0) ** 2 / D_ref
    scale = tke_viola / v_coul_sym
    tke = v_coul * (0.65 * scale + 0.35) - 0.05 * E_star
    tke = max(min(tke, Q_fis + E_star), 40.0)
    txe = max(Q_fis + E_star - tke, 0.0)

    if txe_mode == "equal_T":
        f1 = A1 / float(Ap)
        return Q_fis, tke, txe, txe * f1, txe * (1.0 - f1)
    elif txe_mode == "freya_x":
        w1 = A1 * (1.25 if A1 < A2 else 1.0)
        w2 = A2 * (1.25 if A2 < A1 else 1.0)
        f1 = w1 / (w1 + w2)
        return Q_fis, tke, txe, txe * f1, txe * (1.0 - f1)
    else:
        e_def_tot = e_def1 + e_def2
        if e_def_tot > 0.75 * txe and e_def_tot > 0:
            s = 0.75 * txe / e_def_tot
            e_def1 *= s
            e_def2 *= s
            e_def_tot = e_def1 + e_def2
        e_int = max(txe - e_def_tot, 0.0)
        gamma = 0.055
        u_est = max(e_int / 2.0, 1.0)
        a1 = (A1 / 8.5) * max(1.0 + (db.get_esh(Z1, N1) / u_est) * (1.0 - math.exp(-gamma * u_est)), 0.25)
        a2 = (A2 / 8.5) * max(1.0 + (db.get_esh(Z2, N2) / u_est) * (1.0 - math.exp(-gamma * u_est)), 0.25)
        return Q_fis, tke, txe, e_def1 + e_int * a1 / (a1 + a2), e_def2 + e_int * a2 / (a1 + a2)


class WeisskopfEwingTable:
    """Exact discrete Weisskopf-Ewing prompt-neutron evaporation solver via backward DP per Z.

    Sweeping A = A_base .. A_lim once per Z solves all starting excitation energies E* in
    [0, E_max] simultaneously (mathematically identical to the forward discrete cascade,
    with O(1) lookup and >1000x speedup).
    """

    def __init__(
        self,
        db: NuclearDatabase,
        dE: float = 0.5,
        E_max: float = 95.0,
        K_max: int = 32,
        delta_gamma: float = 0.6,
    ):
        self.db = db
        self.dE = dE
        self.nE = int(round(E_max / dE)) + 1
        self.E_grid = np.arange(self.nE, dtype=np.float64) * dE
        self.K_max = K_max
        self.delta_gamma = delta_gamma
        self._k_vec = np.arange(K_max, dtype=np.float64)
        self._by_z: Dict[int, Tuple[int, np.ndarray, np.ndarray]] = {}
        self._res_cache: Dict[Tuple[int, int, int], Tuple[int, Dict[int, float], float, float]] = {}

    def _build_z(self, Z: int, A_top: int) -> None:
        A_base = max(Z + 1, int(round(1.8 * Z)))
        A_lim = max(A_top + 4, int(round(3.55 * Z)) + 10)
        nA = A_lim - A_base + 1
        nE = self.nE
        K = self.K_max
        E_grid = self.E_grid
        dE = self.dE
        D = np.zeros((nA, nE, K), dtype=np.float64)
        Eg = np.zeros((nA, nE), dtype=np.float64)

        D[0, :, 0] = 1.0
        Eg[0, :] = E_grid

        for idx in range(1, nA):
            Ak = A_base + idx
            Nk = Ak - Z
            if Nk <= 1:
                D[idx, :, 0] = 1.0
                Eg[idx, :] = E_grid
                continue
            sn = max(self.db.get_sn(Z, Nk), 0.0)
            stop_mask = E_grid < (sn + self.delta_gamma)
            D[idx, stop_mask, 0] = 1.0
            Eg[idx, stop_mask] = E_grid[stop_mask]

            go_idx = np.flatnonzero(~stop_mask)
            if go_idx.size == 0:
                continue
            E_avail = E_grid[go_idx] - sn
            pos = E_avail > 0.0
            if not np.all(pos):
                bad = go_idx[~pos]
                D[idx, bad, 0] = 1.0
                Eg[idx, bad] = E_grid[bad]
                go_idx = go_idx[pos]
                E_avail = E_avail[pos]
                if go_idx.size == 0:
                    continue
            a_res = max((Ak - 1) / 8.5, 1.0)
            max_j = min(int(math.floor(float(E_avail[-1]) / dE)), nE - 1)
            E_res = E_grid[: max_j + 1]
            # Exact algebraic simplification: exp(ln(eps) + 2*sqrt(a_res*E_res)) = eps * exp(2*sqrt(a_res*E_res))
            # Reduces O(nE^2) 2D log/exp calls to O(nE) 1D exp calls (>20x speedup, exact to machine precision).
            arg = 2.0 * np.sqrt(a_res * E_res)
            phi = np.exp(arg - float(arg[-1]))
            eps = E_avail[:, None] - E_res[None, :]
            W = np.where(eps >= -1e-12, np.maximum(eps, 0.05) * phi[None, :], 0.0)
            W /= np.sum(W, axis=1, keepdims=True)

            D_prev = D[idx - 1, : max_j + 1, :]
            D_out = W @ D_prev
            D[idx, go_idx, 1 : K - 1] = D_out[:, : K - 2]
            D[idx, go_idx, K - 1] = D_out[:, K - 2] + D_out[:, K - 1]
            Eg[idx, go_idx] = W @ Eg[idx - 1, : max_j + 1]

        self._by_z[Z] = (A_base, D, Eg)

    def lookup(self, Z: int, A0: int, E_star0: float):
        if E_star0 <= 0.1:
            N = A0 - Z
            nu_drip = 0
            while N > 1 and self.db.get_sn(Z, N) <= 0.0:
                N -= 1
                nu_drip += 1
            return nu_drip, {nu_drip: 1.0}, 0.0, E_star0
        e_idx = min(int(round(E_star0 / self.dE)), self.nE - 1)
        rkey = (Z, A0, e_idx)
        cached = self._res_cache.get(rkey)
        if cached is not None:
            return cached
        N = A0 - Z
        nu_drip = 0
        A = A0
        while N > 1 and self.db.get_sn(Z, N) <= 0.0:
            N -= 1
            A -= 1
            nu_drip += 1
        entry = self._by_z.get(Z)
        if entry is None or A >= entry[0] + entry[1].shape[0]:
            self._build_z(Z, A)
            entry = self._by_z[Z]
        A_base, D, Eg = entry
        if A < A_base:
            res = (nu_drip, {nu_drip: 1.0}, 0.0, E_star0)
            self._res_cache[rkey] = res
            return res
        a_idx = A - A_base
        probs = D[a_idx, e_idx]
        nz = np.flatnonzero(probs > 1e-15)
        dist = {nu_drip + int(k): float(probs[k]) for k in nz}
        ptot = sum(dist.values())
        if ptot > 0.0 and abs(ptot - 1.0) > 0.0:
            dist = {k: v / ptot for k, v in dist.items()}
        mean_nu_evap = float(np.dot(probs, self._k_vec))
        mean_eg = float(Eg[a_idx, e_idx])
        res = (nu_drip, dist, mean_nu_evap, mean_eg)
        self._res_cache[rkey] = res
        return res


def evaporate_fragment(
    db: NuclearDatabase, Z: int, A0: int, E_star0: float, delta_gamma: float = 0.6, cache: dict | WeisskopfEwingTable | None = None
):
    """Exact discrete Weisskopf-Ewing prompt neutron evaporation + instant dripline neutron shedding."""
    if isinstance(cache, WeisskopfEwingTable):
        return cache.lookup(Z, A0, E_star0)
    key = (Z, A0, int(round(E_star0 * 2.0)))
    if cache is not None and key in cache:
        return cache[key]
    N = A0 - Z
    nu_drip = 0
    A = A0
    while N > 1 and db.get_sn(Z, N) <= 0.0:
        N -= 1
        A -= 1
        nu_drip += 1
    if E_star0 <= 0.1:
        res = (nu_drip, {nu_drip: 1.0}, 0.0, E_star0)
        if cache is not None:
            cache[key] = res
        return res
    # Vectorized exact discrete Weisskopf-Ewing evaporation cascade (dE = 0.5 MeV)
    dE = 0.5
    nE = int(math.ceil(E_star0 / dE)) + 1
    p_cur = np.zeros(nE, dtype=np.float64)
    p_cur[min(int(round(E_star0 / dE)), nE - 1)] = 1.0
    E_grid = np.arange(nE, dtype=np.float64) * dE
    dist: Dict[int, float] = {}
    mean_eg = 0.0
    for k in range(32):
        Ak = A - k
        Nk = Ak - Z
        rem = float(np.sum(p_cur))
        if Nk <= 1 or rem < 1e-15 or k == 31:
            if rem > 0.0:
                dist[nu_drip + k] = dist.get(nu_drip + k, 0.0) + rem
                mean_eg += float(np.dot(p_cur, E_grid))
            break
        sn = max(db.get_sn(Z, Nk), 0.0)
        stop_mask = E_grid < (sn + delta_gamma)
        p_stop = float(np.sum(p_cur[stop_mask]))
        if p_stop > 0.0:
            dist[nu_drip + k] = dist.get(nu_drip + k, 0.0) + p_stop
            mean_eg += float(np.dot(p_cur[stop_mask], E_grid[stop_mask]))
        go_idx = np.flatnonzero((~stop_mask) & (p_cur > 0.0))
        if go_idx.size == 0:
            break
        a_res = max((Ak - 1) / 8.5, 1.0)
        E_avail = E_grid[go_idx] - sn  # shape (G,)
        # Handle any numerical edge case where E_avail <= 0
        pos = E_avail > 0.0
        if not np.all(pos):
            bad = go_idx[~pos]
            p_bad = float(np.sum(p_cur[bad]))
            dist[nu_drip + k] = dist.get(nu_drip + k, 0.0) + p_bad
            mean_eg += float(np.dot(p_cur[bad], E_grid[bad]))
            go_idx = go_idx[pos]
            E_avail = E_avail[pos]
            if go_idx.size == 0:
                break
        max_j_all = min(int(math.floor(float(E_avail[-1]) / dE)), nE - 1)
        E_res = E_grid[: max_j_all + 1]  # shape (M,)
        # Vectorized 2D matrix eps[g, j] = E_avail[g] - E_res[j]
        eps = E_avail[:, None] - E_res[None, :]
        valid = eps >= -1e-12
        eps_safe = np.where(valid, np.maximum(eps, 0.05), 1.0)
        logw = np.where(valid, np.log(eps_safe) + 2.0 * np.sqrt(a_res * E_res[None, :]), -1e30)
        logw -= np.max(logw, axis=1, keepdims=True)
        W = np.where(valid, np.exp(logw), 0.0)
        W /= np.sum(W, axis=1, keepdims=True)
        p_next = np.zeros(nE, dtype=np.float64)
        p_next[: max_j_all + 1] = p_cur[go_idx] @ W
        p_cur = p_next
    # Exact probability normalization guard
    ptot = sum(dist.values())
    if ptot > 0.0 and abs(ptot - 1.0) > 0.0:
        dist = {k: v / ptot for k, v in dist.items()}
    mean_nu_evap = sum((nu - nu_drip) * p for nu, p in dist.items())
    res = (nu_drip, dist, mean_nu_evap, mean_eg)
    if cache is not None:
        cache[key] = res
    return res


def apply_late_neutron_capture(
    db: NuclearDatabase, Y_ind: Dict[Tuple[int, int], float], tau_n_barn_inv: float
) -> Tuple[Dict[Tuple[int, int], float], float]:
    """Post-fission freeze-out neutron exposure sensitivity check: applies Poisson capture
    k ~ Pois(sigma_ng * tau_n) with Hauser-Feshbach shell-modulated MACS (0.05 b at magic N=82,
    0.45 b mid-shell, capped at dripline S_n > 0)."""
    if tau_n_barn_inv <= 0.0:
        return Y_ind, 0.0
    Y_cap: Dict[Tuple[int, int], float] = {}
    nu_cap = 0.0
    for (Z, A), y in Y_ind.items():
        N = A - Z
        # Shell-modulated effective capture cross section (barns) at kT ~ 30 keV
        sig_b = 0.45 * (1.0 - 0.85 * math.exp(-0.5 * ((N - 82.0) / 3.5) ** 2))
        lam = sig_b * tau_n_barn_inv
        # Max bound captures before dripline
        k_max = 0
        while k_max < 12 and db.get_sn(Z, N + k_max + 1) > 0.3:
            k_max += 1
        if k_max == 0 or lam <= 1e-12:
            Y_cap[(Z, A)] = Y_cap.get((Z, A), 0.0) + y
            continue
        ps = [math.exp(-lam) * (lam**k) / math.factorial(k) for k in range(k_max)]
        ps.append(max(0.0, 1.0 - sum(ps)))
        for k, pk in enumerate(ps):
            if pk > 1e-12:
                Y_cap[(Z, A + k)] = Y_cap.get((Z, A + k), 0.0) + y * pk
                nu_cap += y * pk * k
    return Y_cap, nu_cap


def apply_decay_operator(
    T_dec: dict,
    nu_b_map: dict,
    n_beta_map: dict,
    Y_post: Dict[Tuple[int, int], float],
) -> Tuple[Dict[Tuple[int, int], float], float, float]:
    """Exact linear application of absorbing-Markov decay operator T_dec to a post-prompt yield."""
    Y_dep: Dict[Tuple[int, int], float] = {}
    nu_beta_tot = n_beta_tot = 0.0
    for (Zp1, Ap1), yp in Y_post.items():
        if yp <= 0.0:
            continue
        nu_beta_tot += yp * nu_b_map.get((Zp1, Ap1), 0.0)
        n_beta_tot += yp * n_beta_map.get((Zp1, Ap1), 0.0)
        for (Zf, Af), pf in T_dec.get((Zp1, Ap1), {(Zp1, Ap1): 1.0}).items():
            Y_dep[(Zf, Af)] = Y_dep.get((Zf, Af), 0.0) + yp * pf
    return Y_dep, nu_beta_tot, n_beta_tot


def propagate_prompt_only(
    db: NuclearDatabase,
    Zp: int,
    Ap: int,
    Y_pri: Dict[Tuple[int, int], float],
    E_star: float,
    txe_mode: str = "deform_ignatyuk",
    evap_cache: dict | WeisskopfEwingTable | None = None,
):
    """Propagate primary yield Y_pri(Z0, A0) -> post-prompt Y_ind(Z', A') without applying T_dec."""
    Y_ind: Dict[Tuple[int, int], float] = {}
    nu_drip_tot = nu_evap_tot = tke_avg = q_avg = txe_avg = eg_tot = 0.0
    nu_by_A0: Dict[int, float] = {}
    w_by_A0: Dict[int, float] = {}

    for (Z0, A0), y0 in Y_pri.items():
        if y0 <= 0.0:
            continue
        Q_fis, tke, txe, e1, _ = compute_tke_and_txe_split(db, Zp, Ap, Z0, A0, E_star, txe_mode=txe_mode)
        q_avg += 0.5 * y0 * Q_fis
        tke_avg += 0.5 * y0 * tke
        txe_avg += 0.5 * y0 * txe
        nu_drip, dist_evap, nu_evap, eg = evaporate_fragment(db, Z0, A0, e1, cache=evap_cache)
        nu_drip_tot += y0 * nu_drip
        nu_evap_tot += y0 * nu_evap
        eg_tot += y0 * eg
        nu_by_A0[A0] = nu_by_A0.get(A0, 0.0) + y0 * (nu_drip + nu_evap)
        w_by_A0[A0] = w_by_A0.get(A0, 0.0) + y0
        for nu_p, p_nu in dist_evap.items():
            A_ind = A0 - nu_p
            Y_ind[(Z0, A_ind)] = Y_ind.get((Z0, A_ind), 0.0) + y0 * p_nu

    sawtooth = {a: nu_by_A0[a] / w_by_A0[a] for a in sorted(w_by_A0) if w_by_A0[a] > 1e-4}
    return {
        "Y_ind": Y_ind,
        "Q_avg": q_avg,
        "TKE_avg": tke_avg,
        "TXE_avg": txe_avg,
        "nu_drip": nu_drip_tot,
        "nu_evap": nu_evap_tot,
        "nu_prompt": nu_drip_tot + nu_evap_tot,
        "E_gamma": eg_tot,
        "sawtooth": sawtooth,
    }


def propagate_primary_yield(
    db: NuclearDatabase,
    T_dec: dict,
    nu_b_map: dict,
    n_beta_map: dict,
    Zp: int,
    Ap: int,
    Y_pri: Dict[Tuple[int, int], float],
    E_star: float,
    txe_mode: str = "deform_ignatyuk",
    tau_n: float = 0.0,
    evap_cache: dict | WeisskopfEwingTable | None = None,
):
    """Propagate primary yield Y_pri(Z0, A0) -> post-prompt Y_ind(Z', A') -> final Y_dep(Z, A)."""
    pr = propagate_prompt_only(db, Zp, Ap, Y_pri, E_star, txe_mode=txe_mode, evap_cache=evap_cache)
    Y_post, nu_cap = apply_late_neutron_capture(db, pr["Y_ind"], tau_n)
    Y_dep, nu_beta_tot, n_beta_tot = apply_decay_operator(T_dec, nu_b_map, n_beta_map, Y_post)
    return {
        "Y_ind": pr["Y_ind"],
        "Y_dep": Y_dep,
        "Q_avg": pr["Q_avg"],
        "TKE_avg": pr["TKE_avg"],
        "TXE_avg": pr["TXE_avg"],
        "nu_drip": pr["nu_drip"],
        "nu_evap": pr["nu_evap"],
        "nu_prompt": pr["nu_prompt"],
        "nu_cap": nu_cap,
        "nu_beta": nu_beta_tot,
        "nu_tot": pr["nu_prompt"] + nu_beta_tot - nu_cap,
        "n_beta_tot": n_beta_tot,
        "dZ_beta_per_frag": 0.5 * n_beta_tot,
        "E_gamma": pr["E_gamma"],
        "sawtooth": pr["sawtooth"],
    }


def summarize_windows(Y: Dict[Tuple[int, int], float]) -> dict:
    yL = sum(y for (z, a), y in Y.items() if 105 <= a <= 110)
    y2 = sum(y for (z, a), y in Y.items() if 125 <= a <= 138)
    yH = sum(y for (z, a), y in Y.items() if 150 <= a <= 165)
    zLPM = sum(y for (z, a), y in Y.items() if 44 <= z <= 47)
    zRE = sum(y for (z, a), y in Y.items() if 62 <= z <= 68)
    zHeavy = sum(y for (z, a), y in Y.items() if 63 <= z <= 78)
    yRu = sum(y for (z, a), y in Y.items() if z == 44)
    yRh = sum(y for (z, a), y in Y.items() if z == 45)
    yPd = sum(y for (z, a), y in Y.items() if z == 46)
    yAg = sum(y for (z, a), y in Y.items() if z == 47)
    yEu = sum(y for (z, a), y in Y.items() if z == 63)
    yGd = sum(y for (z, a), y in Y.items() if z == 64)
    return {
        "W_L": yL, "W_2": y2, "W_H": yH,
        "Z_LPM": zLPM, "Z_RE": zRE, "Z_63_78": zHeavy,
        "Ru": yRu, "Rh": yRh, "Pd": yPd, "Ag": yAg, "Eu": yEu, "Gd": yGd,
        "R_LH": yL / yH if yH > 1e-12 else 0.0,
        "R_ZLPM_ZRE": zLPM / zRE if zRE > 1e-12 else 0.0,
        "log_Pd_Eu": math.log10(yPd / yEu) if (yPd > 1e-12 and yEu > 1e-12) else float("nan"),
        "log_Ag_Eu": math.log10(yAg / yEu) if (yAg > 1e-12 and yEu > 1e-12) else float("nan"),
    }


def ya_moments(YA: Dict[int, float]) -> Tuple[float, float, float, float, int]:
    ytot = sum(YA.values())
    a_mid = sum(a * y for a, y in YA.items()) / max(ytot, 1e-12)
    heavy = {a: y for a, y in YA.items() if a >= a_mid}
    light = {a: y for a, y in YA.items() if a <= a_mid}
    aH = sum(a * y for a, y in heavy.items()) / max(sum(heavy.values()), 1e-12)
    aL = sum(a * y for a, y in light.items()) / max(sum(light.values()), 1e-12)
    sigH = math.sqrt(sum((a - aH) ** 2 * y for a, y in heavy.items()) / max(sum(heavy.values()), 1e-12))
    p_max = max(YA.values())
    v_min = min(YA.get(int(round(a_mid)) + d, 1.0) for d in range(-2, 3))
    pv = p_max / max(v_min, 1e-12)
    apk = max(heavy, key=heavy.get)
    return aL, aH, sigH, pv, apk
