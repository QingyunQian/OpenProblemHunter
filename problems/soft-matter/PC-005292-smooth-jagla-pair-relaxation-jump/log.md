# Research and Verification Log — PC-005292

## Phase 1: Primary Literature Extraction and Control Validation
- Opened and read `arXiv:2506.06957v2` (Tian et al.) in full. Extracted exact definitions of nearest-neighbor cutoff $r_{\min}$ (first minimum of $g(r)$), first static structure factor peak $q_{\max}$, unwrapped pair coordinates $\mathbf r_\pm(t) = \frac{1}{2}[\mathbf r_i(t) \pm \mathbf r_j(t)]$, isotropic $F_\pm(q_{\max}, t) = \langle \mathrm{sinc}(q_{\max}|\Delta\mathbf r_\pm(t)|)\rangle$, $e^{-1}$ crossings $\tau_\pm$, ratio $\gamma_\tau(T) = \tau_+/\tau_-$, and the four trajectory classes $P_I$–$P_{IV}$.
- Opened `arXiv:1803.08956` (Pedersen et al. 2018) to obtain the exact equilibrium melting point $T_m(P=0) = 0.525(4)$ of 80:20 Kob–Andersen binary Lennard-Jones (`KA-BLJ`).
- Built an OpenMP C++17 3D MD engine and validated it on `KA-BLJ` NPT $P = 0$, cleanly reproducing Tian et al.'s smooth interior minimum ($P_{IV}$).

## Phase 2: Exploratory Screening of Five Distinct 3D Glass Formers (Negative Controls)
To avoid artificial toy proxies, we systematically tested established 3D glass-forming liquids across their supercooled intervals:
1. **Coslovich–Pastore NTW tetrahedral network (`arXiv:0906.1684`)**: Strong Arrhenius liquid; still produced a smooth interior minimum ($P_{IV}$).
2. **Stillinger–Weber mW water & 3D Gaussian-Core Model (`arXiv:1008.2597`) & Kremer–Grest bead-spring polymer**: All still exhibited smooth $P_{IV}$ interior minima.
3. **Stillinger–Weber silicon (`arXiv:2205.13841`, pure $\lambda = 21, 20.5$ and binary $\sigma_B = 0.92$)**: Broad flat double-peaked $S(q)$ caused erratic $q_{\max}$ hopping between competing peaks and partial crystallization in slow LDL runs.
4. **Fermi–Jagla and Binary Fermi–Jagla (`arXiv:1709.03224`)**: Exhibited a nearly horizontal LLPT coexistence slope ($dP/dT \approx -0.08$) and crystallized in the LDL phase ($Q_6 = 0.35\text{–}0.44$) below $T = 0.122$.

## Phase 3: Discovery and Calibration of the Continuous Smooth Jagla (`SJ`) Liquid
- Opened `arXiv:1204.6107` (Luo et al. 2012) on the two-scale Jagla ramp ($b/a = 1.72, c/a = 3.00, U_R/U_0 = 3.56, U_A = -1.0$), which avoids crystallization for $b/a \ge 1.59$ and has a positively sloped LDL–HDL coexistence line.
- Constructed a smooth $C^\infty$-interior / $C^1$-cutoff continuous version (`SJ20`: $r^{-20}$ core, softplus $\delta = 0.04$, cubic switch on $[3.05, 3.25]$) and also tested steeper-core variants (`SJ36`: $(r/0.98)^{-36}$ and varying $U_R \in [1.8, 4.5]$).
- **Key selection criterion ($T_c < T_m$):** Direct two-phase FCC coexistence MD showed that `SJ36` had $T_c \approx 0.32 > T_m^{\mathrm{FCC}} \approx 0.305$ (equilibrium LLPT), whereas `SJ20` had $T_c \approx 0.255 < T_m^{\mathrm{FCC}} \approx 0.288$, placing the entire first-order LLPT strictly inside the supercooled liquid regime while keeping $Q_6 < 0.035$ everywhere and $q_{\max} \approx 4.5\text{–}4.7$ stable across both phases.
- Tested pure isobaric cooling ($P = 0.38, 0.44, 0.455, 0.46, 0.47, 0.62, 0.75$) and affine compression–cooling lines $P(T) = A - B T$. Pure isobaric $P = 0.455$ showed stochastic nucleation (1 of 3 seeds jumping from $\gamma_\tau = 0.575$ to $0.838$), whereas the transverse affine path $P_{\mathrm{LLPT}}(T) = 1.175 - 3.0\,T$ drove 100% of independent seeds through a deterministic, razor-sharp jump at $T_{LL}^{\mathrm{cool}} \approx 0.234$ with fast relaxation on both sides.

## Phase 4: Grade-A Production, Bug Detection, and Full Independent Verification
- Ran $N = 1000$ 8-seed production on `SJ_LLPT` ($T \in [0.226, 0.310]$, $\Delta T = 0.002$ across $[0.226, 0.236]$), 6-seed in-model parallel-ramp controls `SJ_SUP` ($P = 1.335 - 3.0\,T$) and `SJ_LDL` ($P = 1.015 - 3.0\,T$), 4-seed reheating hysteresis `SJ_LLPT_HEAT`, 8-seed `KA-BLJ` NPT $P = 0$ benchmark ($N = 1000$), $N = 1024$ FCC two-phase melting brackets, deep calorimetric cooling ($T = 0.300 \to 0.100$), system-size scaling ($N = 500, 1000, 2000$), and sensitivity audits (microcanonical NVE, discrete 3D $\mathbf q$-shell, $\Delta t = 0.0025$, $2\times$ longer equilibration, and first/second-half aging).
- **Bugs caught and fixed during verification:**
  1. In an intermediate `KA-BLJ` lower-branch run, using a first-local-peak `find_rmin` locked onto the minor $B\text{–}B/A\text{–}B$ shoulder ($r \approx 0.90$) instead of the main $A\text{–}A$ peak ($r \approx 1.07$). Fixed immediately to use the global-maximum first peak (`rmin = 1.40–1.42`) and re-ran all 8 lower-branch `KA-BLJ` seeds cleanly.
  2. In the standalone `DT_00025` HDL direct-quench test, initializing a perturbed cubic lattice directly at $\rho = 0.47, T = 0.228$ caused 1 of 4 seeds to retain partial lattice order ($Q_6 = 0.098$); documented explicitly and confirmed the remaining 3 amorphous seeds ($Q_6 \le 0.013$) match $\Delta t = 0.005$ to $0.7\%$.
  3. In the standalone C++ `--selftest` bistability check, turning on the barostat before NVT thermalization caused premature compression of the $N = 256$ LDL box; fixed by adding 600 NVT pre-thermalization steps.
- Executed the complete 8-stage `verify_all.py` suite; all 8 stages passed with zero errors.
