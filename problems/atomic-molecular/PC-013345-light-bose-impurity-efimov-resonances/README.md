# PC-013345: Effect of Deep Efimov Channels on Intermediate Resonances of a Light Bose Impurity

- **Problem ID**: `PC-013345` (`atomic_molecular`, posed in Mostaan, Goldman & Grusdt, `arXiv:2305.00835`, Sec. II.C)
- **Author**: Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), https://github.com/QingyunQian)
- **Verdict**: Complete analytical and first-principles numerical resolution of how coupling to deep Efimov trimer channels shifts intermediate impurity–multiboson resonances, determines their lifetimes, and partitions the spectrum into surviving vs. washed-out levels on the $a_{\mathrm{IB}} > 0$ side of a Feshbach resonance.

## Executive Summary

In a 3D weakly repulsive BEC on the positive impurity–boson scattering-length side ($a_{\mathrm{IB}} > 0$), single-$s$-wave bound-mode descriptions of non-Gaussian many-body bound states $ms_n$ (`arXiv:2305.00835`) have identically vanishing diagonal Lee–Low–Pines recoil attraction ($\langle n | \hat{H}_{\mathrm{QLLP}}^{(\mathrm{B})} | n \rangle \equiv 0$, **Lemma 1**). For a **light mobile impurity** ($\kappa = m/M \gg 1$, e.g. $^{6}\mathrm{Li}$–$^{133}\mathrm{Cs}$ with $\kappa = 22.17$, $\lambda_0 = 4.865$), off-diagonal $\ell \ge 1$ pair correlations pull a dense tower of **deep Efimov trimers** $I B_2^{(\nu)}$ below the shallow dimer $E_d$, embedding every intermediate impurity–multiboson resonance in open deep-trimer continua.

Combining **four independent, mutually cross-checked first-principles methods** — (1) exact zero-range STM integral equations & cubic BEC Dyson theory, (2) full 9D non-Born–Oppenheimer 3-body and 4-body Complex-Scaled Explicitly Correlated Gaussians (CS-ECG, compiled C++17+OpenMP, benchmarked to $< 0.04\%$ against Blume `arXiv:1901.03542`), (3) exact $S_3$-symmetric ($A_1$) Smith–Whitten 2D FEM-DVR Born–Oppenheimer Slow-Variable-Discretization + Wigner–Eisenbud R-matrix & Siegert pole solver ($\|S^\dagger S - I\| < 10^{-15}$), and (4) exact $N$-center BO Perron–Frobenius + Jastrow multi-boson scaling ($N = 3\text{–}7$) embedded in a 3D BEC — we establish four core theorems:

1. **Theorem 1 ($N = 1$, $ms_1$ Dressed Shallow Dimer)**: The exact 1-loop BEC Dyson equation coupled to the universal log-periodic atom–dimer scattering length $a_{\mathrm{AD}}/a_{\mathrm{IB}} = c_1(\kappa) + c_2(\kappa)\cot(\theta_* + i\eta_*)$ reduces identically to the cubic $s^3 - a_{\mathrm{AD}}^{-1} s^2 - 4\pi n_0 = 0$. Deep trimers induce a log-periodic shift (upward for $\theta_* \in (0, \pi/2)$) and force an exact universal resonant merger at every atom–dimer Efimov resonance $a_{\mathrm{IB}} = a_*^{(\nu)}$ with quality factor $Q_{ms_1}(a_*^{(\nu)}) = \sqrt{3}/2 \approx 0.866 < 1$ (verified: $Q = 0.90$ at $\theta_* = 0.02$ vs. $Q = 5.39$ at $\theta_* = \pi/2$ and $Q = 779.4$ on the attractive half-period $\theta_* = 2.50$).
2. **Theorem 2 ($N = 3$, $I B_3$ Intermediate Tetramers)**:
   - **Nearest-deep-channel dominance**: $> 99.99\%$ of the decay width enters the single nearest deep trimer channel $\nu = n - 1$ ($\mathrm{BR}_1 = 1.00000$, $\mathrm{BR}_0 = 0.00000$).
   - **Upward dispersive pushing & Efimov power-law scaling**: Coupling to open deep trimers universally shifts intermediate tetramers **upward** ($\Delta E_{4,\mathrm{deep}} > 0$) with tight power-law scaling across light mixtures ($\kappa \in [10, 22.17]$): $\Delta E_{4,\mathrm{deep}}/|E_3^{(1)}| = 0.1295\,\lambda_{0,\mathrm{BO}}^{-0.7283}$ ($R^2 = 0.99967$) and $(\Gamma_{4,\mathrm{deep}}/2)/|E_3^{(1)}| = 0.1246\,\lambda_{0,\mathrm{BO}}^{-1.2625}$ ($R^2 = 0.99909$).
   - **Positive-$a_{\mathrm{IB}}$ narrowing & boson–boson repulsion barrier**: Moving onto $a_{\mathrm{IB}} > 0$ narrows both $\Delta E$ and $\Gamma$ monotonically, while increasing $a_{\mathrm{BB}}/r_c$ from $0 \to 2.5$ suppresses $(\Gamma/2)/|E_3^{(1)}|$ by **$15.1\times$** ($13.4\times$ from $0.3 \to 2.5 r_c$) and BEC trimer–atom quenching $\beta_{1\to 0}$ by nearly three orders of magnitude ($82.8 \to 0.097\,r_c/m$), while compressing the tetramer binding gap by $5.6\times$.
3. **Theorem 3 ($N \ge 3$ Density Hierarchy & Combinatorial $\binom{N}{3}$ Scaling)**: Elastic deep-trimer decay obeys an exact four-tier hierarchy in BEC density $n_0$ and bound-boson number $N$: $N = 0 \propto n_0^3$, $N = 1 \propto n_0^2$, $N = 2 \propto n_0^1 \beta_{2\to\mathrm{tr}}$, and $N \ge 3 \propto n_0^0 \binom{N}{3}\mathcal{F}_{\mathrm{corr}}(N, a_{\mathrm{BB}})\Gamma_3^{(\mathrm{vac})}$. Exact $N$-center BO + Jastrow Monte Carlo ($N = 3\text{–}7$) confirms $\binom{N}{3}$ at $a_{\mathrm{BB}} = 0$ and $> 11\times$ steric core-hole suppression ($\mathcal{F}_{\mathrm{corr}} = 0.092 \to 0.079$) at $a_{\mathrm{BB}} = 2.8 r_c$.
4. **Theorem 4 (Complete Survival Classification, $Q_\alpha = \Delta E_{\mathrm{sep},\alpha}/\Gamma_\alpha > 1$)**:
   - **Robustly survive**: Repulsive polaron ($N=0$, $Q = 862\text{–}2472$, *narrower* for lighter impurities), dressed shallow dimer $ms_1$ ($N=1$, outside narrow windows around $a_*^{(\nu)}$), and well-bound excited Efimov trimers $I B_2^{(n)}$ ($N=2$, $Q = 4.1\text{–}7.1$ at $\eta_* = 0.05$).
   - **Conditionally survive**: Lower Efimov-tied tetramer $I B_3^{(n,1)}$ ($Q = 26\text{–}162$ at $\eta_* = 0$; survives at $\eta_* = 0.05$ for low-$a_{\mathrm{BB}}$ $^{6}\mathrm{Li}$–$^{133}\mathrm{Cs}$ ($60\,a_0$, $Q = 2.50$) and $^{6,7}\mathrm{Li}$–$^{87}\mathrm{Rb}$ ($Q = 1.17, 1.02$), washes out at high $a_{\mathrm{BB}} = 200\,a_0$ or in $^{6}\mathrm{Li}$–$^{41}\mathrm{K}$); shallow clusters $ms_2, ms_3$ revive under strong Jastrow suppression ($Q = 6.0\text{–}7.5$).
   - **Wash out ($Q < 1$)**: Shallow $ms_2$ above $E_d$, upper shallow tetramers $I B_3^{(n,2)}$ ($Q = 0.06\text{–}0.17$), and higher multi-boson clusters $N \ge 4$ ($Q(N=4) = 0.48\text{–}0.76$, $Q(N=5) = 0.20\text{–}0.31$; Mostaan $ms_4\text{–}ms_6$ have $Q = 0.07\text{–}0.57$ at weak $a_{\mathrm{BB}}$) whenever deep Efimov trimer channels remain open — contrasting sharply with the heavy $^{40}\mathrm{K}$–$^{87}\mathrm{Rb}$ control where all $ms_0\dots ms_6$ survive ($Q \ge 19.4$).

## Repository Files

- `proof.md` — Complete mathematical proofs of Lemma 1 and Theorems 1–4, microscopic derivations, quantitative tables, cross-method reconciliation, and verified references.
- `verify_all.py` — Self-contained 6-suite verification script (Python + embedded C++17/OpenMP CS-ECG library compiled at runtime).
- `verification_output.txt` — Unmodified stdout log from running `verify_all.py` (`SUITE 6: ALL 6 VERIFICATION SUITES PASSED`).
- `log.md` — Full research and bug-audit log documenting dead ends, numerical bug catches, and convergence checks.
- `trace/session_trajectory_redacted.jsonl` — Full redacted real AI session trajectory exported directly from the solver session transcript.
- `SHA256SUMS` — Cryptographic checksums covering all committed files.

## Reproduction

Requires Python 3.10+ (`numpy`, `scipy`) and a C++17 compiler with OpenMP (`g++ -O3 -std=c++17 -fopenmp`):

```bash
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 python3 verify_all.py
```
