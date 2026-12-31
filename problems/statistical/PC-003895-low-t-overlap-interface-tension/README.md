# PC-003895: Low-Temperature Interface Tension Between Overlap Phases of a Three-Dimensional Glass Former

Complete computational solution and exact 3D RFIM mapping for Physics Commons problem **PC-003895**, resolving the open question posed in Section 5 of Guiselin, Berthier, and Tarjus (*SciPost Phys.* **12**, 091 (2022)).

## Key Findings

- **Calibration ($T = 0.15, T_0 = 0.06$):** $\Upsilon(0.15, 0.06) = 0.00360 \pm 0.00241$ ($\ln L/L^2$, slope $A = 0.143$), matching Guiselin–Berthier–Tarjus's published $\Upsilon \approx 0.0041$ ($A \approx 0.14$) within $0.21\sigma$, and pooled $\sqrt{\Delta_\epsilon} = 0.1150$ across 147 dof ($0.1007$ at $T=0.15$, matching GBT's $0.097$).
- **Low-temperature macroscopic tension ($T_0 = 0.06$):**
  - $T = 0.12$: $\Upsilon_{\ln L/L^2} = 0.00490 \pm 0.00272$, $\Upsilon_{1/L^2} = 0.00629 \pm 0.00210$, $w_{10\text{–}90} = 3.01\,\sigma$
  - $T = 0.10$: $\Upsilon_{\ln L/L^2} = 0.00395 \pm 0.00217$, $\Upsilon_{1/L^2} = 0.00531 \pm 0.00167$, $w_{10\text{–}90} = 2.95\,\sigma$
  - $T = 0.08$: $\Upsilon_{\ln L/L^2} = 0.00351 \pm 0.00191$, $\Upsilon_{1/L^2} = 0.00528 \pm 0.00149$, $w_{10\text{–}90} = 2.50\,\sigma$
  - $T = 0.06$ ($T/T_c = 0.35$): **$\Upsilon_{\ln L/L^2} = 0.00706 \pm 0.00246$**, **$\Upsilon_{1/L^2} = 0.00822 \pm 0.00185$**, $w_{10\text{–}90} = 2.12\,\sigma$, planar slab dominance $S_{\mathrm{planar}}/S_{\mathrm{diag}} = 10.97$ at $L = 10$.
- **RFIM ratio $\sqrt{\Delta_{\mathrm{RFIM}}}/\mathcal{J}$ vs $2.3$ (compatible coarse graining $\ell$, canonical $s_i = \pm 1$):**
  - **Direct bare-Ising plug-in ($\mathcal{J}_{\mathrm{bare}} = \frac{1}{2}\ell^2 \Upsilon$):** **NO** — yields $R_{\mathrm{bare}} = 6.75\text{–}11.64 > 2.3$ for $\ell \in [1.0, 2.5]\,\sigma$ and underpredicts $T_c$ ($T_c^{\mathrm{pure}} \le 0.10 \ll 0.17$), proving that ignoring random-field roughening severely underestimates $\mathcal{J}$.
  - **Exact non-perturbative 3D Gaussian RFIM tension inversion ($\Upsilon = \frac{2\mathcal{J}}{\ell^2} f_\infty(h/\mathcal{J})$ via $L=8\dots 20$ graph min-cut):** **YES** — yields $h/\mathcal{J} = \mathbf{1.93\text{–}2.09} < 2.272 \approx 2.3$, and at the measured interface width $\ell = w_{10\text{–}90} = 2.12\text{–}2.50\,\sigma$ gives $\mathcal{J} \approx 0.054\text{–}0.081$, simultaneously matching the observed critical endpoint $T_c \approx 0.17$.

## Directory Contents

- [proof.md](proof.md) — Full derivation, simulation protocol, 27-dataset finite-size scaling tables, slab-profile analysis, exact 3D RFIM min-cut curve, and physical resolution.
- [verify_all.py](verify_all.py) — Deterministic replay and independent verification script covering all identities, validation audits, all 27 datasets, macroscopic FSS, and live exact 3D RFIM min-cut checks.
- [verification_output.txt](verification_output.txt) — Saved output of `python3 verify_all.py` (`ALL VERIFICATION CHECKS PASSED`).
- [code/hybrid_engine.cpp](code/hybrid_engine.cpp) — C++17 OpenMP Hybrid NVT-MD (BAOAB) + Windowed Swap MC + Clean Half-Frozen Slab (`cslab`) umbrella-sampling engine.
- [code/sim_engine.cpp](code/sim_engine.cpp) — Independent Pure Metropolis Swap MC cross-check engine.
- `data/clean_runs/` — All 27 production umbrella-sampling summary tables (`.tsv`) and aligned 1D slab overlap profiles (`.tsv.prof`).
- `data/validation/` — Hybrid MD vs Pure MC cross-check, $T=0.08$ equilibration audit, and stratified vs i.i.d. diameter variance data.
- `data/rfim_mincut_fss.json` — Exact 3D Gaussian RFIM $T=0$ min-cut domain-wall tension table ($L \in \{8, 12, 16, 20\}$).
- `data/final_master_summary.json` — Machine-readable summary of all 27 runs and macroscopic extrapolations.
- [log.md](log.md) — Chronological engineering and research log documenting bugs caught and resolved.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory.
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all tracked files.

## Reproduction

```bash
# 1. Run full replay & verification suite on archived simulation data (~10 s)
python3 verify_all.py

# 2. Compile and self-test the C++17 Hybrid NVT-MD + Swap MC engine
g++ -O3 -march=native -fno-math-errno -fno-trapping-math -fopenmp -std=c++17 \
    code/hybrid_engine.cpp -o hybrid_engine
./hybrid_engine --selftest
```
