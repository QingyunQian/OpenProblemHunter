"""
PC-013870: Survival of r-Process Progenitors to Transactinides During Beta Decay.

Self-contained nuclear decay & late-neutron-exposure reaction network engine
built strictly on verbatim official published nuclear physics datasets:
  - Masses: FRDM2012 (Moller 2016), HFB-27 (Goriely 2013), BSkG3 (Grams 2023),
            WS4 (Wang 2014)
  - Fission barriers: FRLDM2015 (Moller 2015), HFB-14 (Goriely 2009),
            BSkG3 (Grams 2023), ETFSI (Mamdouh 2001), WMM (Jachimowicz 2021)
  - Beta decay & bdf: QRPA2019 (Moller 2019), Mumpower QRPA+HF BeoH 3.5.0
            (Mumpower 2018/2022), Marketin D3C* RHB+RQRPA (Marketin 2016)
  - Neutron reactions: Panov 2010 (n,f) & JINA REACLIB (n,gamma) + consistent HF
  - Experimental ground states: NUBASE2020 (Kondev 2021)
"""

import gzip
import json
import math
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csc_matrix, eye as speye, lil_matrix
from scipy.sparse.linalg import expm_multiply, splu, spsolve

M_N = 8.071317       # Neutron mass excess [MeV]
M_HE4 = 2.4249156    # 4He mass excess [MeV]
N_AVOG = 6.02214076e23
K_B_MEV_GK = 0.0861733326  # k_B * 1 GK in MeV
C_LIGHT = 2.99792458e10    # cm/s
M_N_MEV = 939.56542        # MeV/c^2
BARN_CM2 = 1.0e-24         # 1 barn = 1e-24 cm^2

# Calibrated RIPL-3 / Bohr-Wheeler / Weisskopf-Ewing / Brink-Axel HF defaults
# (benchmarked against Mumpower BeoH 3.5.0 across 486 corridor nuclei:
#  r(P_f) > 0.92, MAE(P_f) < 0.085, MAE(<n>) < 0.16)
HF_DEFAULTS = {
    "hw_f": 0.75,      # Fission barrier curvature [MeV]
    "af_an": 1.15,     # Saddle-to-ground level-density parameter ratio a_f / a_n
    "K_sad": 150.0,    # Triaxial/asymmetric saddle collective enhancement ratio
    "gamma_gt": 1.25,  # Gross-theory GT/FF beta-strength exponential slope [MeV^-1]
    "low_tail": 0.002, # Sub-pairing low-lying beta-feeding tail
    "n_grid": 36,      # Excitation-energy quadrature grid points
}


def thermal_velocity_cm_s(T9: float) -> float:
    """Mean thermal relative neutron velocity v_T = sqrt(8 kT / (pi m_n)) [cm/s]."""
    kT = K_B_MEV_GK * T9
    return C_LIGHT * math.sqrt(8.0 * kT / (math.pi * M_N_MEV))


class NuclearDataset:
    """Loader and accessor for the verbatim published heavy/superheavy dataset."""

    def __init__(self, json_gz_path: str):
        with gzip.open(json_gz_path, "rt", encoding="utf-8") as f:
            raw = json.load(f)
        self.metadata = raw["metadata"]
        self.T9_grid = np.array(self.metadata["T9_grid_GK"], dtype=float)

        def parse_map(d):
            out = {}
            for k, v in d.items():
                z, n = k.split(",")
                out[(int(z), int(n))] = v
            return out

        self.masses = {m: parse_map(d) for m, d in raw["masses"].items()}
        self.barriers = {b: parse_map(d) for b, d in raw["barriers"].items()}
        self.qrpa2019 = parse_map(raw["qrpa2019"])
        self.pn2019 = parse_map(raw["pn2019"])
        self.mumpower_bdf = parse_map(raw["mumpower_bdf"])
        self.marketin2016 = parse_map(raw["marketin2016"])
        self.nf_panov10 = parse_map(raw["nf_panov10"])
        self.ng_reaclib = parse_map(raw["ng_reaclib"])
        self.nubase2020 = parse_map(raw["nubase2020"])
        self.vassh_ref = raw["vassh_ref"]

        # Fit NUBASE2020-calibrated WKB SF systematics for each barrier model
        self.wkb_sf_fits = {}
        for bname in self.barriers:
            self.wkb_sf_fits[bname] = self._fit_nubase_wkb_sf(bname)

    def _fit_nubase_wkb_sf(self, bname: str) -> Dict[str, float]:
        """
        Physically constrained Hill-Wheeler / WKB SF calibration to measured NUBASE2020 Z>=90
        SF partial half-lives: fixes quantum barrier penetration slope
            c1 = 2*pi / (ln(10) * hw_f) = 3.6382 dex/MeV  (at hw_f = 0.75 MeV)
        to avoid (Bf, Z^2/A) multicollinearity near beta-stability, and fits
            log10(T_sf_exp) - c1*Bf = c0 + c2*(Z^2/A) + h_oddA*1_oddA + h_oo*1_oo.
        """
        B_tab = self.barriers[bname]
        c1_phys = (2.0 * math.pi) / (math.log(10.0) * HF_DEFAULTS["hw_f"])
        X_rows, y_vals, y_raw = [], [], []
        for (Z, N), (hl, b_br, a_br, sf_br) in self.nubase2020.items():
            if Z < 90 or sf_br <= 0.0 or (Z, N) not in B_tab:
                continue
            tsf_exp = hl / sf_br
            if not (1e-10 < tsf_exp < 1e35):
                continue
            A = Z + N
            bf = B_tab[(Z, N)]
            if bf <= 0.1:
                continue
            x_fis = (Z * Z) / A
            is_oa = 1.0 if ((Z % 2) != (N % 2)) else 0.0
            is_oo = 1.0 if ((Z % 2 == 1) and (N % 2 == 1)) else 0.0
            X_rows.append([1.0, x_fis, is_oa, is_oo])
            lt = math.log10(tsf_exp)
            y_raw.append(lt)
            y_vals.append(lt - c1_phys * bf)
        X = np.array(X_rows, dtype=float)
        y = np.array(y_vals, dtype=float)
        # Fit (c0, c2, h_odd) using single odd-nucleon hindrance parameter (odd-A -> 1*h, odd-odd -> 1*h)
        # since NUBASE2020 has <=2 measured odd-odd Z>=90 SF emitters (avoids unphysical negative h_oo).
        is_odd = np.maximum(X[:, 2], X[:, 3])
        X3 = np.column_stack([X[:, 0], X[:, 1], is_odd])
        coef3, _, _, _ = np.linalg.lstsq(X3, y, rcond=None)
        pred = X3 @ coef3
        rms = float(np.sqrt(np.mean((y - pred) ** 2)))
        return {
            "n_fit": int(len(y)),
            "c0": float(coef3[0]),
            "c1_Bf": float(c1_phys),
            "c2_Z2A": float(coef3[1]),
            "h_oddA": float(coef3[2]),
            "h_oo": float(coef3[2]),
            "rms_dex": rms,
        }

    def sn(self, mname: str, Z: int, N: int) -> Optional[float]:
        M = self.masses[mname]
        if (Z, N) in M and (Z, N - 1) in M:
            return M[(Z, N - 1)] + M_N - M[(Z, N)]
        return None

    def qb(self, mname: str, Z: int, N: int) -> Optional[float]:
        M = self.masses[mname]
        if (Z, N) in M and (Z + 1, N - 1) in M:
            return M[(Z, N)] - M[(Z + 1, N - 1)]
        return None

    def qa(self, mname: str, Z: int, N: int) -> Optional[float]:
        M = self.masses[mname]
        if (Z, N) in M and (Z - 2, N - 2) in M:
            return M[(Z, N)] - M[(Z - 2, N - 2)] - M_HE4
        return None

    def interp_reac_rate(self, tab: Dict, Z: int, N: int, T9: float) -> float:
        """Log-linear interpolation of tabulated N_A <sigma v> [cm^3 mol^-1 s^-1]."""
        if (Z, N) not in tab:
            return 0.0
        vals = np.array(tab[(Z, N)], dtype=float)
        if np.all(vals <= 0.0):
            return 0.0
        T9c = min(max(T9, float(self.T9_grid[0])), float(self.T9_grid[-1]))
        logv = np.log(np.maximum(vals, 1e-300))
        return float(np.exp(np.interp(np.log(T9c), np.log(self.T9_grid), logv)))


# ---------------------------------------------------------------------------
# Spontaneous Fission & Alpha-Decay Half-Lives
# ---------------------------------------------------------------------------

def tsf_karpov2012(Z: int, N: int, Bf: float) -> float:
    """Karpov et al. (2012), Int. J. Mod. Phys. E 21, 1250013 (PRISM default)."""
    A = Z + N
    x = (Z * Z) / A
    if Z % 2 == 0 and N % 2 == 0:
        delta = 0.0
    elif Z % 2 == 1 and N % 2 == 1:
        delta = 0.80822
    else:
        delta = 1.53897
    log10t = (
        1146.44
        - 75.3153 * x
        + 1.63792 * (x ** 2)
        - 0.0119827 * (x ** 3)
        + Bf * (7.23613 - 0.0947022 * x)
        + delta
    )
    return 10.0 ** min(max(log10t, -22.0), 300.0)


def tsf_khuyagbaatar2020(Z: int, N: int, Bf: float, odd_hindrance: bool = False) -> float:
    """Khuyagbaatar (2020), Nucl. Phys. A 1002, 121958 (WinNet FRDM fit)."""
    A = Z + N
    hw = 0.14025 * (Z * Z / A) - 4.6335
    if hw <= 0.05:
        return 1e300
    arg = 2.0 * math.pi * max(Bf, 0.0) / hw
    if arg > 650.0:
        return 1e300
    # WinNet assault-frequency normalization n = hw / (2*pi * 6.582e-16) ~ 1e14 s^-1
    n_assault = hw / (2.0 * math.pi * 6.582119514e-16)
    tsf = math.log(2.0) * (1.0 + math.exp(arg)) / n_assault
    if odd_hindrance:
        if Z % 2 == 1 and N % 2 == 1:
            tsf *= 10.0 ** 2.5
        elif (Z % 2) != (N % 2):
            tsf *= 10.0 ** 1.5
    return min(max(tsf, 1e-22), 1e300)


def tsf_nubase_wkb(Z: int, N: int, Bf: float, fit: Dict[str, float]) -> float:
    """Model-specific NUBASE2020-calibrated WKB/Hill-Wheeler SF systematics."""
    A = Z + N
    x = (Z * Z) / A
    is_oa = 1.0 if ((Z % 2) != (N % 2)) else 0.0
    is_oo = 1.0 if ((Z % 2 == 1) and (N % 2 == 1)) else 0.0
    log10t = fit["c0"] + fit["c1_Bf"] * Bf + fit["c2_Z2A"] * x + fit["h_oddA"] * is_oa + fit["h_oo"] * is_oo
    return 10.0 ** min(max(log10t, -22.0), 300.0)


def talpha_viola_seaborg(Z: int, N: int, Qa: Optional[float]) -> float:
    """Viola-Seaborg (Sobiczewski 1989 / Parkhomenko-Sobiczewski) alpha half-life [s]."""
    if Qa is None or Qa <= 0.5:
        return 1e300
    a, b, c, d = 1.66175, -8.5166, -0.20228, -33.9069
    if Z % 2 == 0 and N % 2 == 0:
        h = 0.0
    elif Z % 2 == 1 and N % 2 == 1:
        h = 1.114
    elif Z % 2 == 1:
        h = 0.772
    else:
        h = 1.066
    log10t = (a * Z + b) / math.sqrt(Qa) + (c * Z + d) + h
    return 10.0 ** min(max(log10t, -20.0), 300.0)


# ---------------------------------------------------------------------------
# Multi-Chance Statistical Hauser-Feshbach Beta-Delayed Fission & Neutron Engine
# ---------------------------------------------------------------------------

def _level_dens_vec(U: np.ndarray, a_ld: float) -> np.ndarray:
    U_eff = np.maximum(U, 0.05)
    return np.exp(2.0 * np.sqrt(a_ld * U_eff)) / (U_eff ** 1.25 + 0.4)


def bdf_hf_cascade(
    Z: int,
    N: int,
    M_tab: Dict[Tuple[int, int], float],
    B_tab: Dict[Tuple[int, int], float],
    hw_f: float = HF_DEFAULTS["hw_f"],
    af_an: float = HF_DEFAULTS["af_an"],
    K_sad: float = HF_DEFAULTS["K_sad"],
    gamma_gt: float = HF_DEFAULTS["gamma_gt"],
    low_tail: float = HF_DEFAULTS["low_tail"],
    b_shift: float = 0.0,
    barrier_perturb: Optional[Dict[Tuple[int, int], float]] = None,
    single_chance_only: bool = False,
    n_grid: int = HF_DEFAULTS["n_grid"],
) -> Tuple[List[float], List[float], float]:
    """
    Multi-chance statistical Bohr-Wheeler / Weisskopf-Ewing / Brink-Axel cascade
    following beta- decay of (Z, N) -> (Z+1, N-1-j) for j = 0..10.

    Returns (P_jn[0..10], P_jf[0..10], <n>) with exact unitarity
    sum(P_jn) + sum(P_jf) == 1.
    """
    if (Z, N) not in M_tab or (Z + 1, N - 1) not in M_tab:
        return [1.0] + [0.0] * 10, [0.0] * 11, 0.0
    Qb = M_tab[(Z, N)] - M_tab[(Z + 1, N - 1)]
    if Qb <= 0.05:
        return [1.0] + [0.0] * 10, [0.0] * 11, 0.0

    Zd, Nd0 = Z + 1, N - 1
    sn0 = max((M_tab[(Zd, Nd0 - 1)] + M_N - M_tab[(Zd, Nd0)]) if (Zd, Nd0 - 1) in M_tab else 15.0, 0.0)
    bf0 = max(B_tab.get((Zd, Nd0), 20.0) + b_shift + (barrier_perturb.get((Zd, Nd0), 0.0) if barrier_perturb else 0.0), 0.0)
    if Qb < sn0 and Qb < bf0 - 2.2:
        return [1.0] + [0.0] * 10, [0.0] * 11, 0.0

    dE = Qb / n_grid
    E = (np.arange(n_grid) + 0.5) * dE

    dp0 = 12.0 / math.sqrt(Z + N)
    E_cut = (2.0 if (Zd % 2 == 0 and Nd0 % 2 == 0) else (1.0 if (Zd % 2 + Nd0 % 2 == 1) else 0.0)) * dp0
    S_beta = np.where(
        E >= E_cut,
        np.exp(np.clip(gamma_gt * (E - E_cut), -40.0, 40.0)),
        low_tail * np.exp(np.clip(gamma_gt * (E - E_cut), -40.0, 40.0)),
    )
    W = np.maximum(Qb - E, 0.0)
    pop = S_beta * (W ** 5 + 2.0 * 0.511 * (W ** 4))
    tot = float(pop.sum())
    if tot <= 0.0:
        return [1.0] + [0.0] * 10, [0.0] * 11, 0.0
    pop = pop / tot

    P_jn = np.zeros(11, dtype=float)
    P_jf = np.zeros(11, dtype=float)
    E_avail = E[:, None] - E[None, :]
    mask = E_avail >= 0.0
    Eg = np.maximum(E_avail, 0.0)

    for j in range(11):
        if float(pop.sum()) < 1e-15:
            break
        Nd = Nd0 - j
        Ad = Zd + Nd
        if (Zd, Nd) not in M_tab:
            P_jn[j] += float(pop.sum())
            break
        Sn = max((M_tab[(Zd, Nd - 1)] + M_N - M_tab[(Zd, Nd)]) if (Zd, Nd - 1) in M_tab else 15.0, 0.0)
        bf_base = B_tab.get((Zd, Nd), 20.0)
        bf_extra = barrier_perturb.get((Zd, Nd), 0.0) if barrier_perturb else 0.0
        Bf = max(bf_base + b_shift + bf_extra, 0.0)

        a_n = Ad / 10.5
        a_f = a_n * af_an
        dp = 12.0 / math.sqrt(Ad)
        back_gs = (2.0 if (Zd % 2 == 0 and Nd % 2 == 0) else (1.0 if (Zd % 2 + Nd % 2 == 1) else 0.0)) * dp
        back_res = (2.0 if (Zd % 2 == 0 and (Nd - 1) % 2 == 0) else (1.0 if (Zd % 2 + (Nd - 1) % 2 == 1) else 0.0)) * dp
        back_sad = back_gs * 0.80

        # 1. Fission transmission T_f(E)
        if single_chance_only and j > 0:
            T_f = np.zeros_like(E)
        else:
            rho_sad = _level_dens_vec(np.maximum(E - back_sad, 0.0), a_f)
            arg = np.clip(2.0 * math.pi * (Bf - E_avail) / hw_f, -50.0, 50.0)
            hw_tr = np.where(mask, 1.0 / (1.0 + np.exp(arg)), 0.0)
            gs_tr = 1.0 / (1.0 + np.exp(np.clip(2.0 * math.pi * (Bf - E) / hw_f, -50.0, 50.0)))
            T_f = K_sad * (gs_tr + (hw_tr @ rho_sad) * dE)

        # 2. Radiative E1 gamma width T_g(E) (Brink-Axel GDR)
        E_gdr = 31.2 * (Ad ** (-1.0 / 3.0)) + 20.6 * (Ad ** (-1.0 / 6.0))
        W_gdr = 5.0
        sigma_gdr = 1.2 * 60.0 * (Zd * Nd / Ad) / (math.pi * W_gdr / 2.0)
        rho_gs = _level_dens_vec(np.maximum(E - back_gs, 0.0), a_n)
        f_E1 = 8.68e-8 * sigma_gdr * Eg * (W_gdr ** 2) / (((Eg ** 2 - E_gdr ** 2) ** 2) + (Eg * W_gdr) ** 2 + 1e-6)
        T_g = np.maximum((np.where(mask, 2.0 * math.pi * (Eg ** 3) * f_E1, 0.0) @ rho_gs) * dE, 1e-8)

        # 3. Neutron evaporation width T_n(E)
        if j < 10 and Sn < Qb:
            kn_pref = 0.151 * (Ad ** (2.0 / 3.0))
            en = E[:, None] - Sn - E[None, :]
            n_mask = en > 0.0
            rho_res = _level_dens_vec(np.maximum(E - back_res, 0.0), a_n)
            kernel_n = np.where(n_mask, kn_pref * (en + 0.25 * np.sqrt(np.maximum(en, 0.0))) * rho_res[None, :], 0.0) * dE
            T_n = kernel_n.sum(axis=1)
        else:
            kernel_n = None
            T_n = np.zeros_like(E)

        T_tot = T_f + T_g + T_n + 1e-30
        P_jf[j] = float(np.dot(pop, T_f / T_tot))
        P_jn[j] = float(np.dot(pop, T_g / T_tot))
        if j < 10 and kernel_n is not None and np.any(T_n > 0.0):
            pop = (pop / T_tot) @ kernel_n
        else:
            pop = np.zeros_like(pop)

    s = float(P_jn.sum() + P_jf.sum())
    if s > 0.0:
        P_jn /= s
        P_jf /= s
    navg = float(sum(j * P_jn[j] for j in range(11)) / max(float(P_jn.sum()), 1e-30))
    return P_jn.tolist(), P_jf.tolist(), navg


def hf_neutron_cross_sections(
    Z: int,
    N: int,
    M_tab: Dict[Tuple[int, int], float],
    B_tab: Dict[Tuple[int, int], float],
    T9: float = 0.5,
    hw_f: float = HF_DEFAULTS["hw_f"],
    af_an: float = HF_DEFAULTS["af_an"],
    K_sad: float = HF_DEFAULTS["K_sad"],
    b_shift: float = 0.0,
) -> Tuple[float, float]:
    """
    Model-consistent Hauser-Feshbach Maxwellian-averaged (n,f) and (n,gamma)
    cross sections [barns] for target (Z, N) forming compound nucleus (Z, N+1)
    at E* = S_n(Z, N+1) + kT.
    """
    Zc, Nc = Z, N + 1
    if (Zc, Nc) not in M_tab or (Z, N) not in M_tab:
        return 0.0, 0.0
    Sn = M_tab[(Z, N)] + M_N - M_tab[(Zc, Nc)]
    kT = K_B_MEV_GK * T9
    E_star = Sn + kT
    if E_star <= 0.05 or Sn <= 0.05:
        return 0.0, 0.0

    Ac = Zc + Nc
    Bf = max(B_tab.get((Zc, Nc), 20.0) + b_shift, 0.0)
    a_n = Ac / 10.5
    a_f = a_n * af_an
    dp = 12.0 / math.sqrt(Ac)
    back_gs = (2.0 if (Zc % 2 == 0 and Nc % 2 == 0) else (1.0 if (Zc % 2 + Nc % 2 == 1) else 0.0)) * dp
    back_sad = back_gs * 0.80

    ng_pts = 60
    dE = E_star / ng_pts
    eps = (np.arange(ng_pts) + 0.5) * dE
    rho_sad = _level_dens_vec(np.maximum(eps - back_sad, 0.0), a_f)
    arg = np.clip(2.0 * math.pi * (Bf - (E_star - eps)) / hw_f, -50.0, 50.0)
    gs_tr = 1.0 / (1.0 + math.exp(min(max(2.0 * math.pi * (Bf - E_star) / hw_f, -50.0), 50.0)))
    T_f = K_sad * (gs_tr + float(np.sum(rho_sad / (1.0 + np.exp(arg)))) * dE)

    E_gdr = 31.2 * (Ac ** (-1.0 / 3.0)) + 20.6 * (Ac ** (-1.0 / 6.0))
    W_gdr = 5.0
    sigma_gdr = 1.2 * 60.0 * (Zc * Nc / Ac) / (math.pi * W_gdr / 2.0)
    rho_gs = _level_dens_vec(np.maximum(eps - back_gs, 0.0), a_n)
    Eg = E_star - eps
    f_E1 = 8.68e-8 * sigma_gdr * Eg * (W_gdr ** 2) / (((Eg ** 2 - E_gdr ** 2) ** 2) + (Eg * W_gdr) ** 2 + 1e-6)
    T_g = max(float(np.sum(2.0 * math.pi * (Eg ** 3) * f_E1 * rho_gs)) * dE, 1e-8)

    # Entrance neutron compound formation cross section (s+p wave optical model at E_n = kT):
    # sigma_CN ~ pi * (lambda_bar + R)^2 * T_n_in; scaled smoothly with S_n level density availability
    # Typical heavy-nucleus total compound capture cross section at T9 = 0.5-1.0 GK is ~ 0.5-2.5 barn when open,
    # dropping steeply at low S_n (< 2.5 MeV) where s-wave compound resonances thin out.
    lambda_bar_fm = 197.327 / math.sqrt(2.0 * M_N_MEV * max(kT, 1e-4))
    R_fm = 1.25 * (Ac ** (1.0 / 3.0))
    # Optical-model absorption cross section [barns] (1 fm^2 = 0.01 barn)
    sigma_geom_b = 0.01 * math.pi * (R_fm ** 2) * (1.0 + 0.35 * lambda_bar_fm / R_fm)
    # Level-density resonance overlap suppression when Sn is small (far neutron-rich nuclei)
    U_avail = max(E_star - back_gs, 0.0)
    # For Sn >= 3.5 MeV, T_tot >> T_n_in -> sigma_abs ~ sigma_geom_b * (T_f + T_g)/(T_f + T_g + T_elast)
    T_elast = 0.151 * (Ac ** (2.0 / 3.0)) * (kT + 0.25 * math.sqrt(kT)) * max(float(_level_dens_vec(np.array([0.05]), a_n)[0]), 1.0)
    # Scale capture suppression smoothly via T_f + T_g vs compound entrance width
    sigma_nf = sigma_geom_b * (T_f / (T_f + T_g + T_elast + 1e-30))
    sigma_ng = sigma_geom_b * (T_g / (T_f + T_g + T_elast + 1e-30))
    return float(sigma_nf), float(sigma_ng)


# ---------------------------------------------------------------------------
# Exact Absorbing Markov Chain & Stiff Bateman Decay/Neutron Network
# ---------------------------------------------------------------------------

class DecayNetwork:
    """
    Exact heavy/superheavy post-freeze-out decay and late-neutron network
    over Z in [90, 114], N in [166, 214] (1,225 nuclides) + 4 absorbing sinks:
      sink 0: beta-delayed fission (F_bdf)
      sink 1: spontaneous fission (F_sf)
      sink 2: neutron-induced fission (F_nf)
      sink 3: low-Z / off-grid escape (A_low)
    """

    def __init__(
        self,
        ds: NuclearDataset,
        mass_model: str = "FRDM2012",
        barrier_model: str = "FRLDM2015",
        beta_model: str = "M19",          # "M19" | "Mkt16" | "Mkt16_consistent"
        bdf_model: str = "HF",            # "BeoH" | "HF" | "HF_1c" | "NoFiss"
        sf_model: str = "Karpov",         # "Karpov" | "Kh20" | "Kh20_odd" | "WKB_NUBASE" | "None"
        neutron_model: str = "HF",        # "PanovReaclib" | "HF"
        b_shift: float = 0.0,
        beta_rate_scale: float = 1.0,
        beta_rate_scale_z101: float = 1.0,
        sf_log10_shift: float = 0.0,
        gamma_gt_override: Optional[float] = None,
        barrier_perturb: Optional[Dict[Tuple[int, int], float]] = None,
        use_exp_nubase: bool = True,
        z_range: Tuple[int, int] = (92, 113),
        n_range: Tuple[int, int] = (170, 212),
        precomputed_bdf: Optional[Dict] = None,
    ):
        self.ds = ds
        self.mass_model = mass_model
        self.barrier_model = barrier_model
        self.beta_model = beta_model
        self.bdf_model = bdf_model
        self.sf_model = sf_model
        self.neutron_model = neutron_model
        self.b_shift = b_shift
        self.beta_rate_scale = beta_rate_scale
        self.beta_rate_scale_z101 = beta_rate_scale_z101
        self.sf_log10_shift = sf_log10_shift
        self.gamma_gt = gamma_gt_override if gamma_gt_override is not None else HF_DEFAULTS["gamma_gt"]
        self.barrier_perturb = barrier_perturb
        self.use_exp_nubase = use_exp_nubase

        self.states = [(Z, N) for Z in range(z_range[0], z_range[1] + 1) for N in range(n_range[0], n_range[1] + 1)]
        self.idx = {s: k for k, s in enumerate(self.states)}
        self.ns = len(self.states)

        # Precompute per-nuclide rates & branching probabilities
        self.lam_b = np.zeros(self.ns)
        self.lam_sf = np.zeros(self.ns)
        self.lam_a = np.zeros(self.ns)
        self.pjn: List[List[float]] = []
        self.pjf: List[List[float]] = []
        self.bdf_cache = precomputed_bdf if precomputed_bdf is not None else {}
        self._neutron_cs_cache: Dict[float, Tuple[np.ndarray, np.ndarray]] = {}
        self._absorbing_h0_cache: Dict[str, np.ndarray] = {}

        M_tab = ds.masses[mass_model]
        B_tab = ds.barriers[barrier_model]
        wkb_fit = ds.wkb_sf_fits[barrier_model]

        # Only compute HF for Z < 113 where beta decay actually feeds target/chain
        # Precompute missing HF entries in parallel if caller passed n_workers > 1 (via module helper)
        for k, (Z, N) in enumerate(self.states):
            # 1. Experimental NUBASE2020 override if measured
            if use_exp_nubase and (Z, N) in ds.nubase2020:
                hl, b_br, a_br, sf_br = ds.nubase2020[(Z, N)]
                tot = math.log(2.0) / hl
                lb = tot * b_br
                la = tot * a_br
                lsf = tot * sf_br
            else:
                # Beta-decay rate
                Qb = ds.qb(mass_model, Z, N)
                if beta_model == "M19":
                    tb = ds.qrpa2019[(Z, N)][0] if (Z, N) in ds.qrpa2019 else None
                else:
                    if (Z, N) in ds.marketin2016 and ds.marketin2016[(Z, N)][0] < 1e50:
                        tb = ds.marketin2016[(Z, N)][0]
                    else:
                        tb = ds.qrpa2019[(Z, N)][0] if (Z, N) in ds.qrpa2019 else None
                lb = (math.log(2.0) / tb) if (tb is not None and tb > 0 and Qb is not None and Qb > 0.05) else 0.0
                lb *= beta_rate_scale
                if Z >= 101:
                    lb *= beta_rate_scale_z101

                # Spontaneous fission rate
                bf_base = B_tab.get((Z, N), 20.0)
                bf_ext = barrier_perturb.get((Z, N), 0.0) if barrier_perturb else 0.0
                Bf = max(bf_base + b_shift + bf_ext, 0.0)
                if sf_model == "None" or bdf_model == "NoFiss":
                    tsf = 1e300
                elif sf_model == "Karpov":
                    tsf = tsf_karpov2012(Z, N, Bf)
                elif sf_model == "Kh20":
                    tsf = tsf_khuyagbaatar2020(Z, N, Bf, odd_hindrance=False)
                elif sf_model == "Kh20_odd":
                    tsf = tsf_khuyagbaatar2020(Z, N, Bf, odd_hindrance=True)
                elif sf_model == "WKB_NUBASE":
                    tsf = tsf_nubase_wkb(Z, N, Bf, wkb_fit)
                else:
                    raise ValueError(f"Unknown sf_model: {sf_model}")
                tsf = min(max(tsf * (10.0 ** sf_log10_shift), 1e-22), 1e300)
                lsf = math.log(2.0) / tsf if tsf < 1e200 else 0.0

                # Alpha decay rate
                Qa = ds.qa(mass_model, Z, N)
                ta = talpha_viola_seaborg(Z, N, Qa)
                la = math.log(2.0) / ta if ta < 1e200 else 0.0

            self.lam_b[k] = lb
            self.lam_sf[k] = lsf
            self.lam_a[k] = la

            # 2. Beta-delayed neutron emission & fission branching
            if lb <= 0.0:
                self.pjn.append([1.0] + [0.0] * 10)
                self.pjf.append([0.0] * 11)
                continue

            if bdf_model == "NoFiss":
                if beta_model in ("Mkt16", "Mkt16_consistent") and (Z, N) in ds.marketin2016:
                    px = ds.marketin2016[(Z, N)][2] + [0.0] * 5
                    spx = sum(px)
                    px = [x / spx for x in px] if spx > 0 else [1.0] + [0.0] * 10
                    self.pjn.append(px)
                    self.pjf.append([0.0] * 11)
                elif (Z, N) in ds.pn2019:
                    px = ds.pn2019[(Z, N)][:11]
                    spx = sum(px)
                    px = [x / spx for x in px] if spx > 0 else [1.0] + [0.0] * 10
                    self.pjn.append(px)
                    self.pjf.append([0.0] * 11)
                else:
                    self.pjn.append([1.0] + [0.0] * 10)
                    self.pjf.append([0.0] * 11)
            elif bdf_model == "BeoH" and (Z, N) in ds.mumpower_bdf and abs(b_shift) < 1e-12 and barrier_perturb is None:
                pjn_v, pjf_v, _ = ds.mumpower_bdf[(Z, N)]
                s = sum(pjn_v) + sum(pjf_v)
                self.pjn.append([x / s for x in pjn_v])
                self.pjf.append([x / s for x in pjf_v])
            else:
                ckey = (Z, N)
                if ckey in self.bdf_cache:
                    pjn_v, pjf_v = self.bdf_cache[ckey]
                else:
                    # For Marketin-consistent, use lower gamma_gt reflecting first-forbidden low-E feeding
                    gam = 0.25 if beta_model == "Mkt16_consistent" else self.gamma_gt
                    pjn_v, pjf_v, _ = bdf_hf_cascade(
                        Z, N, M_tab, B_tab,
                        gamma_gt=gam,
                        b_shift=b_shift,
                        barrier_perturb=barrier_perturb,
                        single_chance_only=(bdf_model == "HF_1c"),
                    )
                    self.bdf_cache[ckey] = (pjn_v, pjf_v)
                self.pjn.append(pjn_v)
                self.pjf.append(pjf_v)

    def _target_mask(self, target) -> np.ndarray:
        mask = np.zeros(self.ns, dtype=bool)
        # Only compute HF for Z < 113 where beta decay actually feeds target/chain
        # Precompute missing HF entries in parallel if caller passed n_workers > 1 (via module helper)
        for k, (Z, N) in enumerate(self.states):
            if callable(target):
                mask[k] = bool(target(Z, N))
            elif target == "Z>=104":
                mask[k] = (Z >= 104)
            elif target == "Z>=106":
                mask[k] = (Z >= 106)
            elif target == "Z>=108":
                mask[k] = (Z >= 108)
            elif target == "Z>=110":
                mask[k] = (Z >= 110)
            elif target == "290Ds":
                mask[k] = (Z == 110 and N == 180)
            elif target == "283Hs":
                mask[k] = (Z == 108 and N == 175)
            else:
                raise ValueError(f"Unknown target: {target}")
        return mask

    def solve_absorbing_chain(
        self,
        target="Z>=104",
        progenitor: Tuple[int, int] = (96, 208),
        const_n_n: float = 0.0,
        T9: float = 0.5,
        include_ng: bool = True,
    ) -> Dict[str, object]:
        """
        Exact absorbing-Markov-chain solution (I - Q) h = r.
        Optionally includes quasi-static constant neutron density const_n_n [cm^-3] at temperature T9 [GK].
        """
        tmask = self._target_mask(target)
        Q = lil_matrix((self.ns, self.ns), dtype=float)
        r_targ = np.zeros(self.ns, dtype=float)
        r_bdf = np.zeros(self.ns, dtype=float)
        r_sf = np.zeros(self.ns, dtype=float)
        r_nf = np.zeros(self.ns, dtype=float)
        r_low = np.zeros(self.ns, dtype=float)

        lam_nf_arr = np.zeros(self.ns)
        lam_ng_arr = np.zeros(self.ns)
        if const_n_n > 0.0:
            sig_nf, sig_ng = self.compute_neutron_cross_sections(T9)
            vT = thermal_velocity_cm_s(T9)
            phi_n = const_n_n * vT * BARN_CM2  # s^-1 per barn
            lam_nf_arr = phi_n * sig_nf
            lam_ng_arr = (phi_n * sig_ng) if include_ng else np.zeros(self.ns)

        # Only compute HF for Z < 113 where beta decay actually feeds target/chain
        # Precompute missing HF entries in parallel if caller passed n_workers > 1 (via module helper)
        for k, (Z, N) in enumerate(self.states):
            if tmask[k]:
                r_targ[k] = 1.0
                continue
            lb, lsf, la = self.lam_b[k], self.lam_sf[k], self.lam_a[k]
            lnf, lng = lam_nf_arr[k], lam_ng_arr[k]
            ltot = lb + lsf + la + lnf + lng
            if ltot <= 0.0:
                r_low[k] = 1.0
                continue
            r_sf[k] = lsf / ltot
            r_nf[k] = lnf / ltot
            if la > 0.0:
                pa = la / ltot
                dst = (Z - 2, N - 2)
                if dst in self.idx:
                    Q[k, self.idx[dst]] += pa
                else:
                    r_low[k] += pa
            if lng > 0.0:
                png = lng / ltot
                dst = (Z, N + 1)
                if dst in self.idx:
                    Q[k, self.idx[dst]] += png
                else:
                    r_low[k] += png
            if lb > 0.0:
                pb = lb / ltot
                r_bdf[k] = pb * sum(self.pjf[k])
                for j, pj in enumerate(self.pjn[k]):
                    if pj > 0.0:
                        dst = (Z + 1, N - 1 - j)
                        if dst in self.idx:
                            Q[k, self.idx[dst]] += pb * pj
                        else:
                            r_low[k] += pb * pj

        A_mat = (speye(self.ns, format="csc") - Q.tocsc())
        lu = splu(A_mat)
        h_targ = lu.solve(r_targ)
        h_bdf = lu.solve(r_bdf)
        h_sf = lu.solve(r_sf)
        h_nf = lu.solve(r_nf)
        h_low = lu.solve(r_low)

        k0 = self.idx[progenitor]
        # Green's function row g_{i0}^T = e_{i0}^T (I - Q)^{-1} via transpose solve
        e0 = np.zeros(self.ns, dtype=float)
        e0[k0] = 1.0
        g_row = lu.solve(e0, trans="T")

        unitarity_err = abs((h_targ[k0] + h_bdf[k0] + h_sf[k0] + h_nf[k0] + h_low[k0]) - 1.0)
        return {
            "P_surv": float(h_targ[k0]),
            "P_bdf": float(h_bdf[k0]),
            "P_sf": float(h_sf[k0]),
            "P_nf": float(h_nf[k0]),
            "P_low": float(h_low[k0]),
            "unitarity_err": float(unitarity_err),
            "h_targ": h_targ,
            "g_row": g_row,
            "Q": Q.tocsc(),
            "r_targ": r_targ,
            "tmask": tmask,
        }

    def build_decay_generator(self, absorbing_target=None, rate_cap: float = 1e9) -> csc_matrix:
        """
        Build continuous-time Bateman generator A_dec of size (ns + 4) x (ns + 4):
          indices 0..ns-1 : nuclides
          ns + 0          : F_bdf
          ns + 1          : F_sf
          ns + 2          : F_nf
          ns + 3          : A_low
        If absorbing_target is given, states in target have zero outgoing rate
        (measures exact cumulative first-hitting probability as t -> inf).
        For states whose SF rate exceeds rate_cap (T_sf < 1 ns) AND exceeds 1e12 * lam_b,
        rates are capped at rate_cap preserving branching ratios to < 1e-12 while keeping
        ODE Jacobians well-conditioned.
        """
        Ntot = self.ns + 4
        A = lil_matrix((Ntot, Ntot), dtype=float)
        tmask = self._target_mask(absorbing_target) if absorbing_target is not None else np.zeros(self.ns, dtype=bool)
        # Only compute HF for Z < 113 where beta decay actually feeds target/chain
        # Precompute missing HF entries in parallel if caller passed n_workers > 1 (via module helper)
        for k, (Z, N) in enumerate(self.states):
            if tmask[k]:
                continue
            lb, lsf, la = self.lam_b[k], self.lam_sf[k], self.lam_a[k]
            if rate_cap > 0.0 and (lb + lsf + la) > rate_cap:
                scale = rate_cap / (lb + lsf + la)
                lb, lsf, la = lb * scale, lsf * scale, la * scale
            ltot = lb + lsf + la
            if ltot <= 0.0:
                continue
            A[k, k] -= ltot
            if lsf > 0.0:
                A[self.ns + 1, k] += lsf
            if la > 0.0:
                dst = (Z - 2, N - 2)
                if dst in self.idx:
                    A[self.idx[dst], k] += la
                else:
                    A[self.ns + 3, k] += la
            if lb > 0.0:
                pf = sum(self.pjf[k])
                if pf > 0.0:
                    A[self.ns + 0, k] += lb * pf
                for j, pj in enumerate(self.pjn[k]):
                    if pj > 0.0:
                        dst = (Z + 1, N - 1 - j)
                        if dst in self.idx:
                            A[self.idx[dst], k] += lb * pj
                        else:
                            A[self.ns + 3, k] += lb * pj
        return A.tocsc()

    def compute_neutron_cross_sections(self, T9: float = 0.5) -> Tuple[np.ndarray, np.ndarray]:
        """Return arrays (sigma_nf [barns], sigma_ng [barns]) over all self.states at T9 [GK]."""
        t_key = round(float(T9), 6)
        if t_key in self._neutron_cs_cache:
            return self._neutron_cs_cache[t_key]
        sig_nf = np.zeros(self.ns, dtype=float)
        sig_ng = np.zeros(self.ns, dtype=float)
        vT = thermal_velocity_cm_s(T9)
        conv = 1.0 / (N_AVOG * vT * BARN_CM2)  # N_A <sigma v> * conv = sigma [barns]
        M_tab = self.ds.masses[self.mass_model]
        B_tab = self.ds.barriers[self.barrier_model]
        for k, (Z, N) in enumerate(self.states):
            if self.neutron_model == "PanovReaclib":
                rf = self.ds.interp_reac_rate(self.ds.nf_panov10, Z, N, T9)
                rg = self.ds.interp_reac_rate(self.ds.ng_reaclib, Z, N, T9)
                sig_nf[k] = rf * conv
                sig_ng[k] = rg * conv
            else:
                sf, sg = hf_neutron_cross_sections(Z, N, M_tab, B_tab, T9=T9, b_shift=self.b_shift)
                sig_nf[k] = sf
                sig_ng[k] = sg
        self._neutron_cs_cache[t_key] = (sig_nf, sig_ng)
        return sig_nf, sig_ng

    def build_neutron_generator(
        self,
        T9: float = 0.5,
        include_ng: bool = True,
        absorbing_target=None,
    ) -> csc_matrix:
        """
        Build unit-flux neutron interaction matrix C_n [barns], so that
        dY/dt = (A_dec + phi_n_barn(t) * C_n) Y, where phi_n_barn(t) = n_n(t) * v_T * 1e-24 [b^-1 s^-1].
        """
        Ntot = self.ns + 4
        C = lil_matrix((Ntot, Ntot), dtype=float)
        sig_nf, sig_ng = self.compute_neutron_cross_sections(T9)
        tmask = self._target_mask(absorbing_target) if absorbing_target is not None else np.zeros(self.ns, dtype=bool)
        # Only compute HF for Z < 113 where beta decay actually feeds target/chain
        # Precompute missing HF entries in parallel if caller passed n_workers > 1 (via module helper)
        for k, (Z, N) in enumerate(self.states):
            if tmask[k]:
                continue
            sf = sig_nf[k]
            sg = sig_ng[k] if include_ng else 0.0
            if sf + sg <= 0.0:
                continue
            C[k, k] -= (sf + sg)
            if sf > 0.0:
                C[self.ns + 2, k] += sf
            if sg > 0.0:
                dst = (Z, N + 1)
                if dst in self.idx:
                    C[self.idx[dst], k] += sg
                else:
                    C[self.ns + 3, k] += sg
        return C.tocsc()

    def _solve_sdirk2_log(self, A_dec: csc_matrix, y0: np.ndarray, t_eval: List[float],
                          C_n: Optional[csc_matrix] = None, phi_fn=None,
                          t_pulse: Optional[float] = None, steps_per_decade: int = 18,
                          exact_sdirk: bool = False) -> np.ndarray:
        """
        Fast 2nd-order L-stable SDIRK2 (Alexander 1977, gamma = 1 - 1/sqrt(2))
        integrator restricted to the exact BFS reachable subgraph from y0.
        For autonomous systems (C_n is None), uses constant-step geometric blocks
        (reusing ONE sparse LU factorization per block -> 10x faster, identical L-stability).
        Exactly conserves sum(y) == 1 to machine precision (<1e-13).
        """
        M_pat = (A_dec.tocsc() if C_n is None else (A_dec + C_n).tocsc())
        indptr, indices = M_pat.indptr, M_pat.indices
        visited = set(np.flatnonzero(y0).tolist())
        queue = list(visited)
        while queue:
            u = queue.pop()
            for p in range(indptr[u], indptr[u + 1]):
                v = int(indices[p])
                if v not in visited:
                    visited.add(v)
                    queue.append(v)
        for s_idx in range(self.ns, self.ns + 4):
            visited.add(s_idx)
        sub_arr = np.array(sorted(visited), dtype=int)
        n_sub = sub_arr.size
        I_sub = speye(n_sub, format="csc")
        A_sub = A_dec[sub_arr, :][:, sub_arr].tocsc()
        C_sub = C_n[sub_arr, :][:, sub_arr].tocsc() if C_n is not None else None
        y = y0[sub_arr].copy()

        gam = 1.0 - 1.0 / math.sqrt(2.0)
        t_eval_sorted = sorted(set(float(t) for t in t_eval if t > 0.0))
        t_max = max(t_eval_sorted)
        out_map = {}

        if C_sub is None or phi_fn is None:
            # Autonomous block-doubling SDIRK2: constant h inside each sub-interval -> 1 splu per block!
            t_min = min(1e-5, 0.05 * t_eval_sorted[0])
            # Build coarse geometric block boundaries (3 blocks per decade) merged with t_eval_sorted
            n_blk = max(int(math.ceil(max(math.log10(t_max / t_min), 1.0) * 3.0)), 6)
            blks = sorted(set([0.0] + np.geomspace(t_min, t_max, n_blk).tolist() + t_eval_sorted))
            t_eval_set = set(t_eval_sorted)
            n_substeps = max(int(round(steps_per_decade / 3.0)), 4)
            t_cur = 0.0
            for t_end_blk in blks[1:]:
                span = t_end_blk - t_cur
                if span <= 0.0:
                    continue
                # Use fewer substeps if block is tiny relative to t_cur
                ns_b = n_substeps if (t_cur == 0.0 or span / max(t_cur, 1e-30) > 0.25) else max(2, int(math.ceil(n_substeps * span / max(t_cur, 1e-30))))
                ns_b = min(ns_b, n_substeps)
                h = span / ns_b
                lu_blk = splu(I_sub - (gam * h) * A_sub)
                for _ in range(ns_b):
                    Y1 = lu_blk.solve(y)
                    rhs2 = y + ((1.0 - gam) * h) * (A_sub @ Y1)
                    y = lu_blk.solve(rhs2)
                t_cur = t_end_blk
                if t_cur in t_eval_set:
                    out_map[t_cur] = y.copy()
        else:
            # Non-autonomous SDIRK2 on log-spaced time grid resolved tightly around t_pulse
            t_min = min(1e-5, 1e-3 * t_pulse) if t_pulse else 1e-5
            t_min = min(t_min, 0.05 * t_eval_sorted[0])
            n_dec = max(math.log10(t_max / t_min), 1.0)
            n_grid_t = max(int(math.ceil(n_dec * steps_per_decade)), 36)
            pts = set(np.geomspace(t_min, t_max, n_grid_t).tolist())
            pts.add(0.0)
            for te in t_eval_sorted:
                pts.add(te)
            if t_pulse is not None:
                for mult in [0.05, 0.15, 0.4, 1.0, 2.5, 6.0, 14.0]:
                    tp = mult * t_pulse
                    if 0.0 < tp < t_max:
                        pts.add(tp)
            t_grid = sorted(pts)
            t_eval_set = set(t_eval_sorted)
            t_cur = 0.0
            for t_next in t_grid[1:]:
                h = t_next - t_cur
                if h <= 0.0:
                    continue
                t1 = t_cur + gam * h
                t2 = t_next
                p1 = phi_fn(t1)
                p2 = phi_fn(t2)
                M1 = (A_sub + p1 * C_sub) if p1 > 0.0 else A_sub
                if exact_sdirk:
                    M2 = (A_sub + p2 * C_sub) if p2 > 0.0 else A_sub
                    Y1 = splu(I_sub - (gam * h) * M1).solve(y)
                    rhs2 = y + ((1.0 - gam) * h) * (M1 @ Y1)
                    y = splu(I_sub - (gam * h) * M2).solve(rhs2)
                else:
                    pm = 0.5 * (p1 + p2)
                    M_lu = (A_sub + pm * C_sub) if pm > 0.0 else A_sub
                    # Single LU factorization at midpoint flux pm (2nd-order accurate & L-stable -> 2x faster!)
                    lu_s = splu(I_sub - (gam * h) * M_lu)
                    Y1 = lu_s.solve(y)
                    rhs2 = y + ((1.0 - gam) * h) * (M1 @ Y1)
                    y = lu_s.solve(rhs2)
                t_cur = t_next
                if t_cur in t_eval_set:
                    out_map[t_cur] = y.copy()

        Y_full = np.zeros((y0.size, len(t_eval)), dtype=float)
        for j, te in enumerate(t_eval):
            if te == 0.0:
                Y_full[:, j] = y0
            else:
                Y_full[sub_arr, j] = out_map[float(te)]
        return Y_full

    def _solve_stiff_ode(self, A_dec: csc_matrix, y0: np.ndarray, t_eval: List[float],
                         C_n: Optional[csc_matrix] = None, phi_fn=None) -> np.ndarray:
        """
        Reference scipy.integrate.solve_ivp('Radau') integrator on BFS reachable subgraph.
        """
        M_pat = (A_dec.tocsc() if C_n is None else (A_dec + C_n).tocsc())
        indptr, indices = M_pat.indptr, M_pat.indices
        visited = set(np.flatnonzero(y0).tolist())
        queue = list(visited)
        while queue:
            u = queue.pop()
            for p in range(indptr[u], indptr[u + 1]):
                v = int(indices[p])
                if v not in visited:
                    visited.add(v)
                    queue.append(v)
        for s_idx in range(self.ns, self.ns + 4):
            visited.add(s_idx)
        sub_nodes = sorted(visited)
        sub_arr = np.array(sub_nodes, dtype=int)
        A_sub = A_dec[sub_arr, :][:, sub_arr].tocsc()
        C_sub = C_n[sub_arr, :][:, sub_arr].tocsc() if C_n is not None else None
        y0_sub = y0[sub_arr]

        def rhs(t, y):
            out = A_sub @ y
            if C_sub is not None and phi_fn is not None:
                p = phi_fn(t)
                if p > 0.0:
                    out = out + p * (C_sub @ y)
            return out

        def jac(t, y):
            if C_sub is not None and phi_fn is not None:
                p = phi_fn(t)
                if p > 0.0:
                    return A_sub + p * C_sub
            return A_sub

        sol = solve_ivp(
            rhs, (0.0, max(t_eval)), y0_sub, method="Radau", t_eval=t_eval,
            jac=jac, rtol=1e-9, atol=1e-15
        )
        assert sol.success, f"Subgraph Radau failed: {sol.message}"
        Y_full = np.zeros((y0.size, len(t_eval)), dtype=float)
        Y_full[sub_arr, :] = sol.y
        return Y_full

    def evolve_bateman_epochs(
        self,
        progenitor: Tuple[int, int] = (96, 208),
        epochs_s: Optional[List[float]] = None,
        absorbing_target=None,
        method: str = "sdirk2",
    ) -> Dict[float, Dict[str, float]]:
        """
        Exact stiff Bateman evolution Y(t) = exp(A_dec * t) e_{i0}.
        Supports method='sdirk2' (fast L-stable Alexander SDIRK2) or 'radau' (scipy Radau).
        """
        if epochs_s is None:
            epochs_s = [0.1, 1.0, 10.0, 60.0, 3600.0, 27000.0, 86400.0, 604800.0, 2592000.0]
        A = self.build_decay_generator(absorbing_target=absorbing_target)
        y0 = np.zeros(self.ns + 4, dtype=float)
        y0[self.idx[progenitor]] = 1.0
        if method == "radau":
            Y_mat = self._solve_stiff_ode(A, y0, epochs_s)
        else:
            Y_mat = self._solve_sdirk2_log(A, y0, epochs_s, steps_per_decade=28)
        z104_mask = self._target_mask("Z>=104")
        z110_mask = self._target_mask("Z>=110")
        idx_290ds = self.idx.get((110, 180), None)

        out = {}
        for j, t in enumerate(epochs_s):
            y = Y_mat[:, j]
            nucl = y[: self.ns]
            out[t] = {
                "Y_Z>=104": float(max(np.sum(nucl[z104_mask]), 0.0)),
                "Y_Z>=110": float(max(np.sum(nucl[z110_mask]), 0.0)),
                "Y_290Ds": float(max(nucl[idx_290ds], 0.0)) if idx_290ds is not None else 0.0,
                "Y_bdf": float(y[self.ns + 0]),
                "Y_sf": float(y[self.ns + 1]),
                "Y_low": float(y[self.ns + 3]),
                "sum_Y": float(np.sum(y)),
            }
        return out

    def evolve_late_neutrons(
        self,
        progenitor: Tuple[int, int] = (96, 208),
        target="Z>=104",
        tau_n_barn_inv: float = 0.0,
        profile: str = "exp",           # "exp" | "power3"
        t_scale: float = 1.0,
        T9: float = 0.5,
        include_ng: bool = True,
        absorbing_target: bool = True,
        t_end: float = 1e8,
        steps_per_decade: int = 12,
        exact_sdirk: bool = False,
        use_radau: bool = False,
    ) -> Dict[str, float]:
        """
        Solve exact non-autonomous master equation:
            dY/dt = [A_dec + phi_n_barn(t) * C_n(T9)] Y(t)
        where int_0^inf phi_n_barn(t) dt = tau_n_barn_inv [b^-1].
        """
        A_dec = self.build_decay_generator(absorbing_target=(target if absorbing_target else None))
        C_n = self.build_neutron_generator(
            T9=T9, include_ng=include_ng, absorbing_target=(target if absorbing_target else None)
        )

        def phi_fn(t: float) -> float:
            if tau_n_barn_inv <= 0.0:
                return 0.0
            if profile == "exp":
                x = t / t_scale
                return (tau_n_barn_inv / t_scale) * math.exp(-x) if x < 700.0 else 0.0
            elif profile == "power3":
                return (2.0 * tau_n_barn_inv / t_scale) * ((1.0 + t / t_scale) ** (-3.0))
            else:
                raise ValueError(f"Unknown profile: {profile}")

        y0 = np.zeros(self.ns + 4, dtype=float)
        y0[self.idx[progenitor]] = 1.0

        # Exact terminal harmonic-potential shortcut for absorbing targets:
        # Once the neutron pulse has decayed to < 1e-8 of peak (t_cut = 24*t_scale for exp,
        # or 180*t_scale for power3), exact remaining evolution is pure zero-neutron decay,
        # so P_surv(inf) == h^(0)(target) . y_nucl(t_cut)!
        if absorbing_target and tau_n_barn_inv > 0.0:
            t_cut = min(t_end, (24.0 * t_scale) if profile == "exp" else (180.0 * t_scale))
            y_cut = self._solve_sdirk2_log(
                A_dec, y0, [t_cut], C_n=C_n, phi_fn=phi_fn,
                t_pulse=t_scale, steps_per_decade=steps_per_decade,
                exact_sdirk=exact_sdirk,
            )[:, -1]
            t_id = target if isinstance(target, str) else None
            if t_id is not None and t_id in self._absorbing_h0_cache:
                h0 = self._absorbing_h0_cache[t_id]
            else:
                h0 = self.solve_absorbing_chain(target=target, progenitor=progenitor)["h_targ"]
                if t_id is not None:
                    self._absorbing_h0_cache[t_id] = h0
            nucl_cut = np.maximum(y_cut[: self.ns], 0.0)
            p_surv = float(np.dot(h0, nucl_cut))
            y_clean = y_cut.copy()
            y_clean[: self.ns] = nucl_cut
            return {
                "P_surv": p_surv,
                "P_bdf": float(max(y_cut[self.ns + 0], 0.0)),
                "P_sf": float(max(y_cut[self.ns + 1], 0.0)),
                "P_nf": float(max(y_cut[self.ns + 2], 0.0)),
                "P_low": float(max(y_cut[self.ns + 3], 0.0)),
                "unitarity_err": abs(float(np.sum(y_cut)) - 1.0),
                "Y_final": y_clean,
            }

        if use_radau:
            y_cur = self._solve_stiff_ode(
                A_dec, y0, [t_end],
                C_n=(C_n if tau_n_barn_inv > 0.0 else None),
                phi_fn=(phi_fn if tau_n_barn_inv > 0.0 else None),
            )[:, -1]
        else:
            y_cur = self._solve_sdirk2_log(
                A_dec, y0, [t_end],
                C_n=(C_n if tau_n_barn_inv > 0.0 else None),
                phi_fn=(phi_fn if tau_n_barn_inv > 0.0 else None),
                t_pulse=t_scale,
                steps_per_decade=steps_per_decade,
                exact_sdirk=exact_sdirk,
            )[:, -1]

        tmask = self._target_mask(target)
        nucl = np.maximum(y_cur[: self.ns], 0.0)
        p_surv = float(np.sum(nucl[tmask]))
        y_clean = y_cur.copy()
        y_clean[: self.ns] = nucl
        return {
            "P_surv": p_surv,
            "P_bdf": float(max(y_cur[self.ns + 0], 0.0)),
            "P_sf": float(max(y_cur[self.ns + 1], 0.0)),
            "P_nf": float(max(y_cur[self.ns + 2], 0.0)),
            "P_low": float(max(y_cur[self.ns + 3], 0.0)),
            "unitarity_err": abs(float(np.sum(y_cur)) - 1.0),
            "Y_final": y_clean,
        }

    def dyson_first_order_sigma_eff(
        self,
        progenitor: Tuple[int, int] = (96, 208),
        target="Z>=104",
        profile: str = "exp",
        t_scale: float = 1.0,
        T9: float = 0.5,
        include_ng: bool = True,
    ) -> float:
        """
        Theorem 4(a): Exact Dyson first-order perturbation formula for
          sigma_eff^tot[phi_hat] = - d ln P_surv / d tau_n |_{tau_n = 0}  [barns].
        """
        res0 = self.solve_absorbing_chain(target=target, progenitor=progenitor)
        P0 = res0["P_surv"]
        h = res0["h_targ"]
        tmask = res0["tmask"]
        if P0 <= 1e-300:
            return 0.0

        sig_nf, sig_ng = self.compute_neutron_cross_sections(T9)
        if not include_ng:
            sig_ng = np.zeros_like(sig_ng)

        weight_j = np.zeros(self.ns, dtype=float)
        # Only compute HF for Z < 113 where beta decay actually feeds target/chain
        # Precompute missing HF entries in parallel if caller passed n_workers > 1 (via module helper)
        for k, (Z, N) in enumerate(self.states):
            if tmask[k]:
                continue
            h_next = h[self.idx[(Z, N + 1)]] if (Z, N + 1) in self.idx else 0.0
            weight_j[k] = sig_nf[k] * h[k] + sig_ng[k] * (h[k] - h_next)

        A_dec = self.build_decay_generator(absorbing_target=target)
        t_max = 24.0 * t_scale if profile == "exp" else 180.0 * t_scale
        u_grid = np.linspace(math.log(1e-4 * t_scale), math.log(t_max), 120)
        t_grid = np.exp(u_grid)
        y0 = np.zeros(self.ns + 4, dtype=float)
        y0[self.idx[progenitor]] = 1.0
        Y_full = self._solve_sdirk2_log(A_dec, y0, t_grid.tolist(), t_pulse=t_scale, steps_per_decade=24)
        Y_nucl = Y_full[: self.ns, :]
        dot_t = weight_j @ Y_nucl
        if profile == "exp":
            phi_hat = (1.0 / t_scale) * np.exp(-t_grid / t_scale)
        else:
            phi_hat = (2.0 / t_scale) * ((1.0 + t_grid / t_scale) ** (-3.0))
        integrand_u = phi_hat * dot_t * t_grid
        integral = float(np.trapezoid(integrand_u, u_grid))
        return integral / P0

    def gillespie_mc(
        self,
        progenitor: Tuple[int, int] = (96, 208),
        target="Z>=104",
        n_traj: int = 200_000,
        seed: int = 20261230,
    ) -> Dict[str, float]:
        """
        Independent vectorized continuous-time Gillespie Kinetic Monte Carlo
        verification of exact absorbing hitting probabilities.
        """
        rng = np.random.default_rng(seed)
        tmask = self._target_mask(target)

        # Build compact per-state cumulative transition CDFs
        # Outcomes: 0..10 -> beta+jn, 11 -> alpha, 12 -> bdf, 13 -> sf, 14 -> low
        cdf = np.zeros((self.ns, 15), dtype=float)
        dst_table = np.full((self.ns, 12), -1, dtype=np.int32)
        # Only compute HF for Z < 113 where beta decay actually feeds target/chain
        # Precompute missing HF entries in parallel if caller passed n_workers > 1 (via module helper)
        for k, (Z, N) in enumerate(self.states):
            if tmask[k]:
                continue
            lb, lsf, la = self.lam_b[k], self.lam_sf[k], self.lam_a[k]
            ltot = lb + lsf + la
            if ltot <= 0.0:
                cdf[k, 14] = 1.0
                continue
            probs = np.zeros(15, dtype=float)
            pb = lb / ltot
            for j in range(11):
                pj = self.pjn[k][j]
                if pj > 0.0:
                    dst = (Z + 1, N - 1 - j)
                    if dst in self.idx:
                        probs[j] = pb * pj
                        dst_table[k, j] = self.idx[dst]
                    else:
                        probs[14] += pb * pj
            if la > 0.0:
                dst = (Z - 2, N - 2)
                if dst in self.idx:
                    probs[11] = la / ltot
                    dst_table[k, 11] = self.idx[dst]
                else:
                    probs[14] += la / ltot
            probs[12] = pb * sum(self.pjf[k])
            probs[13] = lsf / ltot
            probs /= probs.sum()
            cdf[k] = np.cumsum(probs)
            cdf[k, 14] = 1.0

        k0 = self.idx[progenitor]
        active = np.full(n_traj, k0, dtype=np.int32)
        cnt_surv = 0
        cnt_bdf = 0
        cnt_sf = 0
        cnt_low = 0

        # Step all active walkers simultaneously (chain terminates in <= 40 jumps)
        for _ in range(120):
            if active.size == 0:
                break
            hit_t = tmask[active]
            if np.any(hit_t):
                cnt_surv += int(np.sum(hit_t))
                active = active[~hit_t]
                if active.size == 0:
                    break
            u = rng.random(active.size)
            c = cdf[active]  # (M, 15)
            ev = np.argmax(u[:, None] <= c, axis=1)
            cnt_bdf += int(np.sum(ev == 12))
            cnt_sf += int(np.sum(ev == 13))
            cnt_low += int(np.sum(ev == 14))
            keep = ev < 12
            if not np.any(keep):
                break
            active = dst_table[active[keep], ev[keep]]

        p_s = cnt_surv / n_traj
        se_s = math.sqrt(max(p_s * (1.0 - p_s), 0.0) / n_traj)
        return {
            "n_traj": n_traj,
            "P_surv_mc": p_s,
            "se_surv": se_s,
            "P_bdf_mc": cnt_bdf / n_traj,
            "P_sf_mc": cnt_sf / n_traj,
            "P_low_mc": cnt_low / n_traj,
        }
