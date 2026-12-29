# Origin of the Post-Newtonian Scaling of Black-Hole Ringdown Amplitudes (PC-007556)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Problem:** [PC-007556](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7556) (gravitation / black-holes-uniqueness-and-stability) · **Result:** Analytical derivation from causal QNM Green's-function merger dynamics and 7-suite spectral + 1+1D PDE verification

## Main Results

1. **Entry-Point Verdict (Light-Ring Boundary Matching — Qualitative Only, Fails Quantitatively):**
   - Exact $C^1$ two-mode light-ring matching of circular inspiral multipoles reproduces the monotonic leading-order mass-ratio correlations for $(2,2)$, $(2,1)$, and $(3,3)$ ($C > 0.98$), **but fails quantitatively**: evaluating circular EOB $h_{22}^{\rm EOB}$ at the resonant light-ring frequency produces a spurious $+49.8\%$ drift in $|h_{22}|/\eta$ (vs. $\sim 3\%$ flatness in NR), errs by **$4.7\times\text{--}12.2\times$** in relative amplitudes for $(2,1)$, $(3,2)$, $(4,4)$, and $(4,3)$ (due to missing radial plunge momentum $p_{r_*}$ and mode-dependent excitation factors $B_{\ell m 0}$), and misses every complex-plane dip and phase transition.

2. **Theorem 1 & 2 (Causal Light-Ring Bandpass Filter & Master Factorization):**
   - Using the minimal-gauge hyperboloidal causal QNM Green's function (arXiv:2506.21668) driven by EOB multipolar plunge sources (arXiv:0811.2069), stationary fundamental QNM amplitudes are governed by a localized linear light-ring filter with stationary-phase saddle at $r_{\rm saddle} \approx 3.23\text{--}3.33M$, integrand peak at $r_{\rm peak} \approx 2.21\text{--}2.45M$, and horizon-redshift quenching as $(r'-r_+)^{1-|\omega^{\rm I}|/\kappa_h}$.
   - With **zero free parameters**, direct 1+1D time-domain Regge–Wheeler–Zerilli plunge PDEs and exact causal Green's-function integrals (using exact $B_{20} = 0.126902+0.020315i$, $B_{30} = -0.093890-0.049193i$, $B_{40} = 0.065348+0.065239i$) agree to **$1.9\%\text{--}4.6\%$** across all six modes $(2,2),(2,1),(3,3),(3,2),(4,4),(4,3)$ and reproduce the $\eta\to 0$ NR relative ringdown amplitudes of arXiv:1801.08208 to **$0.7\%\text{--}7.8\%$** (grid-converged to $0.04\%$).

3. **Theorems 3 & 4 (Why Leading-Order PN Scalings Persist in Protected Modes):**
   - **Nonspinning $(2,2),(2,1),(3,3)$:** Kinematic multipole factors $c_2(\eta) = 1$, $c_3(\eta) = -\delta$ have no interior zeros on $(0, 1/4]$; exchange symmetry locks odd-$m$ corrections to $\delta$; angular selection rules suppress loud $\mathcal{O}(\eta^2)$ nonlinear couplings; and expressing reference time in total-mass units $M$ cancels more than half of the spin-induced damping slowdown ($M_f|\operatorname{Im}\omega_{220}|$ spread $8.78\%$ drops to $3.96\%$ in $M|\operatorname{Im}\omega_{220}|$).
   - **Aligned-spin $(2,1)$:** The 0.5PN spin current quadrupole ($\chi_a + \delta\chi_s$) passes through the same linear Regge–Wheeler filter, yielding complex weighted velocity $\langle v_\Omega \rangle_{210} = 0.5813\,e^{-0.0954i}$ whose phase matches London's NR extraction ($-0.0977\text{ rad}$) to **$0.0023\text{ rad}$**. Normalizing $\hat{A}_{21} = A_{21}/A_{22}$ cancels the large $\gamma_{220}(\chi_s)$ damping variation down to $|\gamma_{210} - \gamma_{220}| \le 0.0105/M$, preserving $C_{21} > 0.999$ (GF+Kerr) and $0.945\text{--}0.981$ (NR fit) at $t=+20M$.

4. **Theorems 5–7 (Exact Mechanisms of Every Observed Breakdown):**
   - **Aligned-spin $(2,2)$ postmerger $\chi_s^2$ curvature:** Because $\hat{A}_{22} = A_{22}$ is unnormalized, extremal-Kerr zero-damping bending of $M|\operatorname{Im}\omega_{220}|$ ($0.0911/M \to 0.0505/M$ for $\chi_s \in [-0.9, +0.9]$) induces strong positive quadratic curvature ($c_{ss}/c_s = +0.969$, raising $C_{22}$ from $0.856$ linear to $0.947$ quadratic at $t=+20M$).
   - **Complex-plane dips & $\sim\pi$ phase transitions in $(3,2,0),(4,4,0),(4,3,0),(5,5,0)$:** Kinematic factors $1-3\eta$ and $1-2\eta$ drop by $4\times$ and $2\times$ toward $\eta=1/4$, amplifying both 1PN corrections and second-order merger sourcing of *linear* QNMs. Direct 1+1D second-order Zerilli PDE evolution for $(2,2)\times(2,2)\to(4,4)$ yields $|c_{\rm NL\to lin}(\omega_{440})|/|c_{\rm NL\to quad}(2\omega_{220})| = 0.409$ (2-mode residual $0.0117$), raising the $\eta=0.25$ nonlinear/linear ratio from $0.230$ pre-merger ($t=-3M$, preserving monotonicity) to $0.839$ in the linear $(4,4,0)$ QNM; the same interference predicts the 2D $(3,2,0)$ phase-transition locus $\eta_*(\chi_s) = (c_0 - 4 v_{\rm eff}\chi_s)^{-1}$ to $|\Delta\eta_*| \le 0.012$ against arXiv:1801.08208 Fig. 2.
   - **Oscillatory postmerger dips in spherical $h_{32}(t), h_{43}(t)$ (arXiv:2508.21216):** Exact Kerr spherical–spheroidal mixing ($\sigma_{32,220} = 0.0689\,e^{-0.15i}$, $\sigma_{43,330} = 0.0872\,e^{-0.10i}$) beating against the intrinsically dipped $(3,2,0)/(4,3,0)$ modes reproduces the sharp dips ($C_{32} = +0.438$ at $17.5M$, $C_{43} = +0.579$ at $19.0M$) and rebounds ($+0.997$ at $30.0M$, $+0.976$ at $32.5M$).

## Reproduce

Run the self-contained 7-suite spectral, causal Green's-function, and 1+1D RWZ PDE verification script (`numpy` + `scipy` only):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```

## Contents

- [proof.md](proof.md) — Complete analytical derivation (Theorems 1–7), comparison tables, scope assessment, and falsifiable predictions
- [verify_all.py](verify_all.py) — Deterministic 7-suite verification script (Leaver Kerr QNMs & spheroidal mixing, exact Schwarzschild $B_{\ell 0}$, causal hyperboloidal Green's-function integral, 6-mode 1+1D RWZ leapfrog PDE, and 1+1D 2nd-order $(2,2)^2\to(4,4)$ PDE)
- [verification_output.txt](verification_output.txt) — Exact captured output of `verify_all.py` (`ALL 7 VERIFICATION SUITES PASSED`)
- [log.md](log.md) — Chronological research, numerical diagnostics, and debugging log
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted session trajectory
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all tracked files
