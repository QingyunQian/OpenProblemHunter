# Research Log — PC-013975

## Objective
Identify the physical mechanism controlling the jamming-density gap between the effective-potential (`EP`) hard-sphere crunch and contact-event overdamped inflation (`ED`) in the Mari–Kurchan (`MK`) model, adjudicate between effective thermalization (H1) and absence of liquid shell structure (H2), and determine whether the same mechanism explains why `EP` reaches relatively low jamming densities in ordinary unshifted hard spheres (`HS`).

## Chronology of Investigation
1. **Literature Extraction:** Downloaded and inspected the LaTeX sources and figures of `arXiv:2304.11100`, `arXiv:2410.05784`, `arXiv:2009.00492`, `arXiv:2201.07629`, `arXiv:1912.05697`, and `arXiv:1111.7225`. Extracted exact MK/HS conventions ($\widehat{\varphi} = 2^d\varphi/d$, $\widehat{\varphi}_{\mathrm{MK}} = 2\widehat{\varphi}_{\mathrm{RLG}}$), `EP` potential and cutoff rules, `ED` matrix equations, and published jamming benchmarks across $d=2\text{–}6$ and $d\to\infty$. Noted and verified the gap-saturation convention ($\theta,\alpha \to 1 - s_f$) from the monotonic decay of $\varphi_J$ in Fig. 1 of `2304.11100` and Fig. 6 of `2009.00492`.
2. **Protocol Implementation & Debugging:** Built compiled C++17+OpenMP implementations of exact Lerner `ED` (with Cholesky solves, tensile-contact rewiring, null-space jamming detection, and collision-safe gap correction), `EP` (`FIRE`, pure zero-inertia monotone steepest-descent `GD`, and zero-inertia monotone `L-BFGS`), and $T=\infty$ harmonic soft-sphere quenches (`SS-GD` and `SS-FIRE`). Resolved early numerical issues in `EP` (exact crossing interpolation so $h_{n+1}=h_n$, consistent initial gap regularization, neighbor-list step guards, and sufficient cycle limits in $d=2$ and $N=128$).
3. **Entry-Point & Hypothesis 1 Tests:** Replaced `FIRE` with pure zero-inertia `GD` and monotone `L-BFGS` in MK $d=2, 3, 4$ and HS $d=2, 3, 4$. Found that zero-inertia `EP-GD` and `EP-LBFGS` retain 95–115% of the entire `EP`–`ED` gap once converged. Verified via $\tau$-convergence controls at `sf=0.2` that apparent `EP-GD` drops at small $\tau$ are purely step-budget under-convergence. Established a sharp double dissociation with soft spheres: `SS-FIRE` genuinely exceeds `SS-GD` by $+6\text{–}11\%$ due to overlap-driven inertial saddle jumping, whereas hard-sphere `EP` shows no significant inertial boost.
4. **Barrier-Steepness, Cutoff, and Force-Decomposition Ablations:** Swept barrier exponent $p \in \{0, 1, 2, 4, 8, 16\}$ and empirical cutoff $z_{\mathrm{cut}}/d \in \{1.5, 2.0, 2.5, 3.0, 4.0, 6.0\}$ in both MK $d=3$ and HS $d=3$. Both $p \to 16$ and $z_{\mathrm{cut}} \to 2d$ smoothly eliminated 80–100% of the gap, collapsing zero-inertia `EP` quantitatively onto `ED`. Direct force decomposition confirmed $\|\mathbf{F}_{\mathrm{nc}}\|/\|\mathbf{F}_{\mathrm{tot}}\| \approx 1.86$ at $p=0$, proving that non-contacting near-neighbors inside $h_c$ provide the dominant tangent steering force.
5. **Stage-Split & Planted-Equilibrium Calibration:** Forward (`EP -> ED`) and reverse (`ED -> EP`) stage splits in MK $d=3$ demonstrated that $<10\%$ of the gap forms below $\widehat{\varphi}=2.5$ (far below planted equilibrium fluid `Eq(2.0) -> ED = 4.066`), 88% forms in $\widehat{\varphi} \in [2.5, 3.8]$, and switching `ED -> EP` at $\widehat{\varphi} = 3.3$ recovers 98.4% of the full gap.
6. **HS-to-MK Interpolation & RLG High-$d$ Geometry:** Measured continuous shift interpolation $\lambda \in [0, 1]$ ($d=3, N=64$ bidisperse), tracking $g_{\mathrm{sh}}$, $C_{\triangle}$ (normalized against the exact Erdős–Rényi finite-$N$ baseline), and $\mathrm{MSD}$, showing smooth $5\text{–}10\times$ amplification of the same analytic-center mechanism as shell structure disappears. Verified the same zero-inertia interior-point vs contact-boundary separation in the exact periodic Random Lorentz Gas ($d=2\text{–}8$), connecting directly to `arXiv:2410.05784` and proving growth with $d$ and shorter path length $|\mathbf{x}|/r$.
7. **Self-Contained Independent Verification:** Packaged all analytical identities, the exact 2D dual-cavity theorem, and 7 independent C++17 simulation suites into `verify_all.py`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13400#issuecomment-8203179193) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/5cd9748d2e1cfdee0a1607e5fda5642c54f6d9a8/problems/statistical/PC-013975-mari-kurchan-crunch-jamming-gap). The review separated empirical contact count from the ideal-gas closure. The corrected curvature calculation and gap accounting below replace the earlier attribution.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13400#issuecomment-8232830458) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/01c176ddb0c8a224092b9e8eb7ef2386c6754fcf/problems/statistical/PC-013975-mari-kurchan-crunch-jamming-gap). I withdraw the untraceable table and its removal fraction. The reviewer suggested the matched FIRE comparison. Every fraction below is recomputed from the same ten initial configurations.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
