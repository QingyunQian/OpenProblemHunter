# Research & Verification Audit Log — PC-013345

This log records the complete research trajectory, intermediate dead ends, numerical bug catches, and validation checks performed while solving Physics Commons `PC-013345`.

## 1. Literature Audit & Primary-Source Identification
- Fetched and inspected the LaTeX sources of `arXiv:2305.00835`, `arXiv:2108.03175`, `arXiv:2306.09075`, `arXiv:1901.03542`, `arXiv:1610.09805`, `arXiv:1707.03149`, `arXiv:1505.04530`, and `arXiv:1710.02968`.
- **Key source verification catch**: Confirmed that `arXiv:2305.00835` is authored by Mostaan, Goldman & Grusdt (not Christianen, Cirac & Schmidt, who authored `arXiv:2108.03175` and `arXiv:2306.09075`) and directly poses `PC-013345` in Sec. II.C (*"For lighter impurities, the few-body bound states we describe are expected to decay into deeply bound Efimov states but we leave a detailed analysis of their influence to future research."*).
- Verified the exact origin of missing Efimov physics in single-bound-mode projections: $\langle n | \hat{H}_{\mathrm{QLLP}}^{(\mathrm{B})} | n \rangle \equiv 0$ identically for an $s$-wave bound orbital $\eta(r)$.

## 2. Stage-by-Stage Numerical Development & Bug Audits

### Stage 1: Exact Zero-Range STM Equation (`I B_2`)
- Verified $s_0(\kappa)$ and $\lambda_0(\kappa) = e^{\pi/s_0(\kappa)}$ across 13 mass ratios to $< 2\times 10^{-5}$ against Blume (2019) Table II.
- Verified the inhomogeneous STM solver on the exact equal-mass fermion benchmark: obtained $a_{\mathrm{AD}}/a = 1.1790662350$ (exact Skorniakov–Ter-Martirosian value $1.1790662349$, error $5.7\times 10^{-11}$).
- **Bug catch #1**: Initial bounded optimization of the cotangent phase $\phi$ in `a_AD/a_IB = c1 + c2*cot(s0*ln(a_IB) + phi)` hit local minima across poles for $^{6}\mathrm{Li}$–$^{133}\mathrm{Cs}$ and $^{6}\mathrm{Li}$–$^{41}\mathrm{K}$. Adding a 160-point global scan in $[0, \pi)$ prior to local refinement reduced RMS residuals to $1.8\times 10^{-4}\text{–}1.1\times 10^{-3}$ across all 6 mixtures.

### Stage 2: Full Non-BO 3-Body & 4-Body Complex-Scaled ECG (C++17+OpenMP)
- **Bug catch #2**: The Gaussian potential $V(r) = -V_0 e^{-r^2/(2 r_0^2)}$ has its first unitarity resonance at $2\mu r_0^2 V_0 = 1.3420023255$ (half of the $e^{-(r/r_0)^2}$ threshold $2.68400465$). Updated the calibration bracket accordingly.
- **Bug catch #3 (Physics + Basis Insight)**: Initial ECG bases restricted to symmetric $A_{ij} < 0$ or random Cholesky matrices missed the hopping-center configurations where the light impurity sits within $r_0$ of a single boson while the other heavy bosons sit at distance $R \gg r_0$. Switching to an explicit Faddeev hopping-center parameterization $A = \alpha_1 \mathbf{e}_1\mathbf{e}_1^T + \sum_{i<j}\beta_{ij}(\mathbf{e}_i-\mathbf{e}_j)(\mathbf{e}_i-\mathbf{e}_j)^T$ plus symmetric negative/positive correlation matrices immediately converged 3-body unitarity $|E_3^{\mathrm{gr}}|/E_{\mathrm{sr}}$ from $0.09833 \to 0.098785$ (Blume: `0.09881`, $0.025\%$ error) and 4-body bound states to $E_4^{\mathrm{gr}}/E_3^{\mathrm{gr}} = 3.6065$ (Blume: `3.606`, $0.01\%$) and $E_4^{\mathrm{exc},1}/E_3^{\mathrm{gr}} = 1.7103$ (Blume: `1.711`, $0.04\%$).
- Contracted exact deep-trimer + spectator-boson channel basis along the exact block-diagonal Jacobi vector $\mathbf{y}_3 = \mathbf{x}_3 - \frac{\kappa}{2\kappa+1}(\mathbf{x}_1 + \mathbf{x}_2)$ cleanly resolved the complex-scaled tetramer resonance poles at unitarity and on $a_{\mathrm{IB}} > 0$ with $a_{\mathrm{BB}} \ge 0$.

### Stage 3: Exact $S_3$-Symmetric ($A_1$) Smith–Whitten FEM-DVR BO-SVD + Wigner–Eisenbud R-Matrix
- **Dead end #1 (Global HHs & Rotated-Potential SVD)**: Global $A_1$ hyperspherical harmonics up to $K_{\max} = 56$ could not resolve the tiny angular coalescence cone $\alpha \sim r_c / R_H$ at $R_H = 150$. Furthermore, rotating $R_H \to e^{i\theta} R_H$ inside a truncated *real* hyperangular basis $\Phi_\mu(\Omega; R_i)$ fails to represent the complex-rotated trimer wavefunction $\psi_{\mathrm{tr}}(e^{i\theta}R_{12})$.
- **Resolution**: Constructed a geometrically graded 2D Gauss–Legendre spectral-element (FEM-GL) basis directly in Smith–Whitten variables $(\bar{y}, \phi_H) \in [0, 1] \times [0, \pi/3]$ with Neumann BCs enforcing exact $A_1$ symmetry, coupled via real-axis Slow Variable Discretization (SVD) to a Gauss–Lobatto FEM-DVR radial grid with exact Bloch operator and Wigner–Eisenbud R-matrix / Siegert pole root-finding.
- **Bug catch #4 (Nyquist Resolution & Free-Eigenvalue Tolerance)**: Under-resolving channel-0 oscillations at large $\kappa$ ($\kappa \ge 30$) or small $r_c$ caused the secant solver to lock onto spurious wide poles. Enforcing strict Nyquist element sizing $k_0 \Delta R_{\mathrm{el}} \le 3.3$ (with $p = 5$ Lobatto elements) and verifying real-axis eigenphase jumps $\Delta\delta_{\mathrm{sum}}/\pi \approx 1$ eliminated all artifacts and revealed the exact power-law scaling of both shift and width with $\lambda_{0,\mathrm{BO}}(\kappa)$ to $< 1\%$. Also changed the Suite 3A free $\hat{\Lambda}^2$ assertion from absolute error $< 0.05$ to relative error $< 10^{-3}$ (actual max relative error $4.0 \times 10^{-4}$).

### Stage 4 & 5: Multi-Boson ($N = 3\text{–}7$) BO Perron–Frobenius + 3D BEC Embedding
- Verified the exact Perron–Frobenius $N$-center BO potential against the exact $N = 3$ cubic to $< 10^{-11}$ and confirmed exact $\binom{N}{3}$ scaling of uncorrelated 3-boson core contact plus $> 11\times$ steric Jastrow suppression at $a_{\mathrm{BB}} = 2.8 r_c$.
- **Bug catch #5 (Resonance Separation Near $a_*^{(\nu)}$ & Cubic Dyson Riemann-Sheet Selection)**: In the first BEC prototype, computing `sep1` for $ms_1$ using only `min(|E_RP - E_1|, |E_d|)` missed the emerging Efimov trimer approaching $E_d$ at $a_{\mathrm{IB}} \to a_*^{(\nu)}$. Furthermore, when $\mathrm{Re}(a_{\mathrm{AD}}) < 0$ (attractive half-period, e.g. $\theta_* = 2.50$), an early root-sorting heuristic misclassified the unique physical-sheet ($\mathrm{Re}\,s > 0$) attractive molecular polaron as a trimer root. Enforcing exact Riemann-sheet root selection (`phys_idx = argmax(Re s)` on the physical sheet vs. `rep_idx` with $\mathrm{Im}\,\omega < 0$ on the second sheet) cleanly recovered both the universal unitarity merger $Q_{ms_1} \to \sqrt{3}/2 < 1$ at $\theta_* \to 0^+$ ($Q = 0.90$ at $\theta_* = 0.02$) and the razor-sharp attractive molecular polaron ($Q = 779.4$ at $\theta_* = 2.50$).
- **Bug catch #6 (Double-Counting of $a_{\mathrm{BB}}$ Barrier & Direct Calibration in Suite 5B)**: Caught an early double-counting of the boson–boson repulsion factor in `Q(N=4), Q(N=5)` inside Suite 5B (`exp(-ratio_bb)` applied to an already-suppressed `ghalf_vac`). Replaced all ad-hoc exponentials with direct interpolation of exact Suite 3D ($a_{\mathrm{BB}}$ sweep) and Suite 4 (exact Jastrow $\mathcal{F}_{\mathrm{corr}}$) outputs, plus increased `locate_pole`'s real-axis phase grid from 110 to 260 points so even narrow high-$Q$ resonances ($\kappa = 10, Q = 167$) resolve $\Delta\delta/\pi = 1.086$ without phase-unwrap aliasing.
- **Final Verification Gate**: Re-ran the complete self-contained `verify_all.py` end-to-end (`SUITE 6: ALL 6 VERIFICATION SUITES PASSED`, runtime 642.7 s) and cross-audited every table and equation in `proof.md` and `README.md` 1-to-1 against `verification_output.txt`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14286#issuecomment-8211464581) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/1145367d8c6f3fe89f503334b007cc7c8862ae46/problems/atomic-molecular/PC-013345-light-bose-impurity-efimov-resonances). The revision separates the finite-range inputs from the assumed level spacings and the rotation-angle sensitivity from numerical convergence.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14286#issuecomment-8231019607) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/7b4735c2dc2566685e170e80701dafe1134d5867/problems/atomic-molecular/PC-013345-light-bose-impurity-efimov-resonances). I specify the softened Born–Oppenheimer surface and shifts, compare with Blume Table III and separate the Gaussian rotation test from the softened model.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
