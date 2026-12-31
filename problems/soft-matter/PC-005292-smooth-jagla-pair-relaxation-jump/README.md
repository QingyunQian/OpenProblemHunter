# PC-005292: Sharp-Jump ($P_{III}$) Pair-Relaxation Trajectory in a Supercooled Smooth Jagla Liquid

**Problem:** Physics Commons **PC-005292** — *Existence of supercooled liquids following non-crossover pair-relaxation trajectories toward the glass transition* (`soft_matter | construction`, $d=1$).

**Answer:** **Yes.** We construct an explicit, single-component 3D continuous glass-forming liquid—the **Smooth Jagla (`SJ`) liquid**—together with a specified affine compression–cooling vitrifying protocol $P_{\mathrm{LLPT}}(T) = 1.175 - 3.0\,T$, for which the pair-relaxation time ratio $\gamma_\tau(T) = \tau_+(T)/\tau_-(T)$ defined in Tian et al. (`arXiv:2506.06957`) follows a **reproducible sharp jump (Path $P_{III}$)** strictly inside the crystal-free supercooled interval $(T_g, T_m) \approx (0.202, 0.288)$, driven by a first-order low-density-liquid to high-density-liquid phase transition (LLPT).

## Key Verified Results ($N = 1000$, 8 Independent Cooling Seeds)

| Trajectory / Control | Protocol | $\gamma_\tau(T)$ Behavior | Jump $\Delta\gamma_\tau$ (LDL $\to$ HDL) | Model Selection ($\Delta\mathrm{BIC} = \mathrm{BIC}_{\mathrm{quad}} - \mathrm{BIC}_{\mathrm{step}}$) | Max $Q_6$ |
| :--- | :--- | :--- | :---: | :---: | :---: |
| **`SJ_LLPT` (Primary)** | $P(T)=1.175-3.0\,T$ | **Sharp jump ($P_{III}$)** at $T_{LL}^{\mathrm{cool}} \approx 0.234$ | **`+0.1577 ± 0.0095`** ($16.5\sigma$, literal)<br>**`+0.1949 ± 0.0078`** ($24.9\sigma$, fixed outer)<br>**`+0.0873 ± 0.0076`** ($11.6\sigma$, fixed inner) | **`+63.79`** (tanh **`+110.69`**)<br>**`+128.29`** (tanh **`+168.35`**)<br>**`+35.66`** (tanh **`+42.85`**) | `0.025` (mean), `< 0.035` all seeds |
| **`SJ_LLPT_HEAT` (Hysteresis)** | Reheating along $P(T)=1.175-3.0\,T$ | **First-order hysteresis loop** ($T_{LL}^{\mathrm{heat}} \approx 0.248$) | Gap at $T=0.240$: **`+0.1023`** ($t=9.3$, literal), **`+0.1507`** ($t=13.7$, outer) | Reversible closure at $T=0.228$ & $T \ge 0.258$ | `< 0.035` |
| **`SJ_SUP` (Control A)** | $P(T)=1.335-3.0\,T$ ($+0.16$ above $P_c$) | Smooth supercritical HDL (no jump) | No positive jump (`-0.0126` outer) | `-1.91` (linear/smooth favored, outer) | `< 0.025` |
| **`SJ_LDL` (Control B)** | $P(T)=1.015-3.0\,T$ ($-0.16$ below LLPT) | Flat/smooth pure LDL (no jump) | No jump (`+0.0192`, noise level) | `-1.03` (quad/flat favored) | `< 0.041` |
| **`KA-BLJ` (Control C)** | 80:20 binary LJ, NPT $P=0$ | **Smooth interior minimum ($P_{IV}$)** | Smooth U-curve ($0.671 \to 0.510 \to 0.555$) | **`-20.86`** (convex quadratic $c_2=+1.66$ strongly favored) | `0.028` |

## Directory Contents

- [`proof.md`](proof.md): Complete derivation, potential specification, phase-diagram calibration ($T_m$, $T_c$, $T_g$), full data tables, statistical model selection, hysteresis analysis, finite-size scaling ($N=500, 1000, 2000$), and convergence/rigor proofs.
- [`src/sj_kablj_md.cpp`](src/sj_kablj_md.cpp): Self-contained C++17 3D MD engine with analytical Smooth Jagla potential, force/virial finite-difference check, $C^1$ cutoff continuity check, microcanonical NVE $\mathcal O(\Delta t^2)$ verification, and live LDL/HDL bistability test (`--selftest`).
- [`verify_all.py`](verify_all.py): Independent 8-stage verification and replay script (compiles and runs `--selftest` plus full statistical replay on `data/`).
- [`verification_output.txt`](verification_output.txt): Complete captured output of `python3 -B verify_all.py` (`ALL 8 INDEPENDENT VERIFICATION SUITES PASSED (0 ERRORS)`).
- [`data/`](data/): Raw production datasets, two-phase $T_m$ coexistence logs, calorimetric $T_g$ cooling curves, system-size scaling ($N=500, 1000, 2000$), sensitivity/NVE/$\mathbf q$-shell/aging audits, `KA-BLJ` benchmark data, and representative $g(r)$, $S(q)$, and $F_s/F_+/F_-(q_{\max}, t)$ curve snapshots.
- [`log.md`](log.md): Chronological research and screening log (including negative screening of five other 3D glass formers and bug fixes discovered during development).
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Complete redacted AI session trajectory exported directly from the solver transcript.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 manifest covering all tracked files.

## Reproduction

Requires `g++` (C++17) and Python 3.10+ with `numpy` and `scipy`:

```bash
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
```
