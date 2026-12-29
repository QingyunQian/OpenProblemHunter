# PC-005677: Hexatic Ordering and Activity in a Two-Dimensional Model of Marangoni Surfers

- **Problem ID:** `PC-005677` (`PC-5677`)
- **Domain:** Soft Matter / Active Matter / Statistical Physics
- **Status:** Solved & Verified (Exact Analytical Theorems 1–4 + 116-Run 2D Pseudospectral PDE Simulations across 10 $(M,\bar\alpha)$ Slices & $N = 144\text{--}1024$ + Exact Matched Equilibrium KTHNY Control)

## Summary of Results

We solve `PC-005677` completely for the noiseless periodic 2D Gaussian-source Marangoni surfer model $\partial_t\varphi = \nabla^2\varphi - \bar\alpha\varphi + \sum_j G(\mathbf{r}-\mathbf{r}_j)$, $\dot{\mathbf{r}}_i = -M\int G(\mathbf{r}-\mathbf{r}_i)\nabla\varphi\,d^2r$ with occupied area fraction $\phi = N\pi\sigma^2/L^2$:

1. **Exact Single-Particle & Crystal Stability Boundaries (Theorems 1–2):**
   - Exact single-particle pitchfork threshold: $M_c(\bar\alpha) = \frac{8\pi}{(1+\bar\alpha)e^{\bar\alpha}E_1(\bar\alpha)-1}$.
   - Exact Bloch–Hopf linear stability of the 2D triangular lattice proves that crystal destabilization occurs via a finite-frequency oscillatory Hopf bifurcation at the $C_3$-degenerate Brillouin-zone corner $\mathbf{K}$ ($K^2 = \frac{8\pi}{3\sqrt{3}}\phi$), with closed-form 3-star scaling $M_c^{\mathrm{cryst}}(\phi,\bar\alpha) \approx \frac{\sqrt{3}(K^2+\bar\alpha)(3K^2+\bar\alpha)}{24\phi^2}e^{\frac{8\pi}{\sqrt{3}}\phi}$.
   - Across 10 simulated $(M,\bar\alpha)$ slices spanning $\bar\alpha \in [0.02, 2.0]$ and $M/M_c \in [1.5, 10]$, the sixfold ordering onset tracks tightly below the exact arrest curve ($\phi_{\mathrm{on}}/\phi_{\mathrm{stab}} \in [0.83, 0.98]$):
     - **Varying $M$ (fixed $\bar\alpha$):** $\phi_{\mathrm{on}}$ shifts monotonically **upward** logarithmically ($\phi_{\mathrm{on}} \simeq \frac{\sqrt{3}}{8\pi}\ln M + C(\bar\alpha)$, from $0.089$ at $1.5M_c$ to $0.258$ at $10M_c$ for $\bar\alpha=0.10$), while narrowing the pre-arrest active window $1 - \phi_{\mathrm{on}}/\phi_{\mathrm{stab}}$ from $17\%$ to $2.5\%$.
     - **Varying $\bar\alpha$:** At **fixed relative activity $M/M_c(\bar\alpha)$**, increasing $\bar\alpha$ shrinks the screening length $\ell_c = \sigma/\sqrt{\bar\alpha}$ and shifts $\phi_{\mathrm{on}}$ monotonically **upward** ($0.108 \to 0.245$ across $\bar\alpha = 0.02 \to 2.0$ at $M/M_c = 3$). At **fixed absolute $M$**, increasing $\bar\alpha$ suppresses $M/M_c(\bar\alpha)$ and shifts $\phi_{\mathrm{on}}$ monotonically **downward** ($0.198 \to 0.144$ at $M=103.33$, $\bar\alpha=0.10 \to 0.50$) until motion ceases completely at $M_c(\bar\alpha) = M$.

2. **Local Bond-Orientational Autocorrelation $C_6(t)$ (Theorem 3):**
   - In the active liquid, the $1/e$ decay time $\tau_{6,e}(\phi; M,\bar\alpha)$ increases by $>2$ orders of magnitude as $\phi \to \phi_{\mathrm{on}}^-$ (e.g., $1.47 \to 242$ at $\bar\alpha=0.10, M=3M_c$). At matched $\phi/\phi_{\mathrm{stab}}$, raising either $M$ or $\bar\alpha$ (at fixed $M/M_c$) accelerates decay inversely with the Hopf frequency ($\omega_{\mathrm{Hopf}}\tau_{6,e} \approx 10\text{--}21$ invariant across all 10 slices).
   - Near and above $\phi_{\mathrm{on}}$, $C_6(t)$ exhibits coherent **Hopf-oscillatory recoil** ($dC_6/dt > 0$ at $\omega_K$, directly violating equilibrium complete monotonicity), transitioning to a persistently oscillating plateau in the active Hopf crystal ($\phi_{\mathrm{hs}} < \phi < \phi_{\mathrm{stab}}$) and a static non-ergodic arrested plateau $C_6(t\to\infty) = q_\infty > 0$ above $\phi_{\mathrm{stab}}$.

3. **Quantitative Mapping to Equilibrium 2D Liquid–Hexatic (KTHNY) Melting (Theorem 4):**
   - **Direct answer: No.** Head-to-head $N=1024$ simulations against an exact overdamped Brownian equilibrium control using the identical quasi-static pair potential $V_{\mathrm{eff}}(r; M,\bar\alpha) = M U(r;\bar\alpha)$ demonstrate six quantitative breakdowns: (i) inverted density-driving mechanism (equilibrium bare KTHNY $T_m^{\mathrm{bare}}(\phi)$ *decreases* with $\phi > 0.14$ due to Gaussian-core softening, whereas active crowding cools $T_{\mathrm{eff}}(\phi) \to 0$); (ii) a nonequilibrium **Active Hopf-Oscillating Crystal** phase ($f_{\mathrm{def}}=0$, $v_{\mathrm{rms}} \approx 0.41\text{--}0.51$, $C_v$ swinging $\pm 0.99$) with no equilibrium analogue; (iii) a **$51.6\times$ defect-density mismatch** at matched $\eta_6^{\mathrm{sub}} \approx 0.13$ and $D_{\mathrm{eff}} \approx 0.0021\text{--}0.0027$ ($f_{\mathrm{def}} = 11.86\%$ in equilibrium KTHNY vs $0.23\%$ in active Marangoni); (iv) violation of equilibrium complete monotonicity of $C_6(t)$ ($0/25$ positive increments in equilibrium vs $2\text{--}10/25$ in active runs, $\omega_{\mathrm{peak}}$ matching Theorem 2's $\omega_K$ to $1.3\text{--}2.7\%$); (v) $2.9\text{--}4.6\times$ enhanced local Voronoi density variance $\rho_{\mathrm{var}}$; and (vi) noiseless absorbing polycrystalline arrest ($v_{\mathrm{rms}} \to 0$, frozen $f_{\mathrm{def}} \approx 0.05\text{--}0.11$) above $\phi_{\mathrm{stab}}$.

## Files

- `proof.md` — Complete mathematical proofs (Theorems 1–4), 10-slice $(M,\bar\alpha)$ phase diagram, $N=144\text{--}1024$ finite-size scaling, and head-to-head $N=1024$ equilibrium KTHNY control analysis.
- `src/marangoni_sim.cpp` — Zero-dependency C++17 2D real-to-half-complex pseudospectral solver (`ETD2/AB2`, exact Gaussian recurrence, supporting `--mode active|eq|single|pair`).
- `src/analyze_traj.cpp` — Zero-dependency C++17 exact periodic Voronoi tessellation, topological defect, spatial $g_6(r)/g_G(r)$, sub-block $\Psi_6(L_B)$, and time-autocorrelation $C_6(t)/C_v(t)/\mathrm{MSD}(t)$ analyzer.
- `data/all_campaigns_summary.csv` — Complete 116-run archived simulation table covering all 10 $(M,\bar\alpha)$ slices, fine random+hex scans, $N=144\text{--}1024$ finite-size scaling, $N=1024$ equilibrium KTHNY controls, and grid/timestep convergence runs.
- `data/*_{spatial,time,subblock}.csv` — Full $N=1024$ spatial $g_6(r)/g_G(r)$, sub-block $\langle|\Psi_6(L_B)|^2\rangle$, and $C_6(t)/C_v(t)/\mathrm{MSD}(t)$ curves for active vs equilibrium KTHNY head-to-head comparisons.
- `verify_all.py` — Self-contained Python 3 standard-library + C++17 verification suite checking Theorems 1–4, live C++17 solver physics benchmarks, and all archived datasets.
- `verification_output.txt` — Recorded output from executing `python3 verify_all.py`.
- `log.md` — Research log documenting derivations, numerical diagnostics, bug fixes, and convergence audits.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported from the solver transcript.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## How to Verify

```bash
python3 verify_all.py
```

Requires Python 3 (standard library only) and a C++17 compiler (`g++` or `clang++`).
