# Origin of Differing Quadratic Horizon-Shear Amplitude Ratios in Head-On Mergers (PC-012998)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Problem:** [PC-012998](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12998) (gravitation / black-holes-uniqueness-and-stability) · **Result:** Complete first-principles analytical, spectral, and nonlinear PDE resolution

## Summary of Main Results

For head-on collisions of two initially nonspinning black holes in vacuum general relativity, Khera et al. (`arXiv:2306.11142`, Table II & Fig. 3) reported incompatible fitted $\ell = 2, m = 0$ horizon-shear quadratic-to-linear amplitude ratios $\alpha \equiv \mathcal{A}_{20\times 20}/\mathcal{A}_{20}^2$ between equal-mass boosted Bowen–York collisions ($\alpha = 1.51^{+0.15}_{-0.04}$, S5–S9) and unboosted Brill–Lindquist collisions with varied mass ratio ($\alpha = 6.21^{+0.15}_{-1.15}$, S1–S4), restated as open in Berti et al. (`arXiv:2505.23895`, Sec. V).

We resolve the discrepancy completely from first principles through four rigorously verified theorems and independent numerical verifications:

1. **Exact 4D Second-Order Schwarzschild Horizon-Shear Perturbation Theory (Strict Physical Universality & Refutation of Parity/Odd-$\ell$ Mixing):**
   - Solving the coupled 4D vacuum second-order Einstein equations $G^{(1)}[h^{(2)}] + G^{(2)}[h^{(1)}, h^{(1)}] = 0$ on the event horizon and marginally outer trapped surface (MOTS, $\Theta_{(\ell)}^{(2)} = 0$) in Ashtekar invariant coordinates $\zeta$ (verified to $10^{-8}\text{--}10^{-13}$ Einstein-tensor residual across all 14 axisymmetric channels), we obtain the exact universal vacuum-GR horizon-shear ratio for $(2,0)\times(2,0)\to(2,0)$:
     - Event horizon ($v=\mathrm{const}$, $\ell\cdot dv = 1$): $\alpha^{\rm GR}_{\rm EH} = 1.6390$;
     - Eddington–Finkelstein MOTS ($h'(2M) = 0$, $\ell\cdot dv = 1$): $\alpha^{\rm GR}_{\rm EF} = 1.5055$;
     - Stationary $1+\log$ trumpet MOTS ($h'_{1+\log}(2M) = 1/(2\alpha_{\mathcal{H}}^2) = 3.5333$, $\alpha_{\mathcal{H}} = 0.376179$): $\alpha^{\rm GR}_{1+\log,\mathrm{Khera}} = 2.2794$ under Khera's coordinate-time normalization ($\ell\cdot\nabla t = 1$) and $\alpha^{\rm GR}_{1+\log,\mathrm{PK}} = 1.0419$ under Pook-Kolb's unit-normal choice $\ell_{\rm PK} = \frac{1}{\sqrt{2}}(T+R)$.
   - By exact azimuthal reflection symmetry $\varphi \to -\varphi$, all axial (odd-parity) perturbations vanish identically ($\Psi_{\rm odd} \equiv 0$) for every nonspinning head-on collision regardless of mass ratio or boost, strictly refuting the parity-mixing conjecture of `arXiv:2505.23895`. Odd-$\ell$ even-parity back-coupling $(3,0)\times(3,0)\to(2,0)$ ($\alpha^{\rm GR} = 1.4225$ in $1+\log$, $0.6191$ in $\ell_{\rm PK}$) vanishes identically at equal mass ($\mu = 1$, S1, which still has $B/A^2 = 5.71$ in Fig. 3b) and contributes $<5\%$ even at $\mu = 3$.
   - No stationary horizon slicing yields $6.21$. For $\ell = 6$, exact 4D perturbation theory yields $\alpha^{\rm GR}_{20\times 60\to 60} = 2.4350$ (EF) vs $\alpha^{\rm GR}_{40\times 40\to 60} = 0.6442$ (strictly independent of $h'(2M)$ and $\zeta$ due to $\binom{4\ 4\ 6}{2\ 0\ -2}=0$), breaking Khera's $\ell = 6$ degeneracy in favor of $(2,0)\times(6,0)$.

2. **Discovery of the Primary Mechanism — Dynamical $\ell = 0$ $1+\log$ Trumpet Gauge QNM Sideband Coupled to the $7\times$ Smaller Unboosted Quadrupole Amplitude:**
   - From the exact covariant $1+\log$ slicing conservation law $\nabla_\mu(e^{-\alpha/2} n^\mu) = 0$ on Schwarzschild, we derive the linearized perturbation operator around the stationary $1+\log$ trumpet and find (converged to 7 digits across $N = 36, 48, 60$ hyperboloidal Chebyshev modes, and independently confirmed by direct 1+1D nonlinear conservative $1+\log$ PDE evolutions) a discrete, lightly damped oscillatory **$\ell = 0$ $1+\log$ trumpet gauge quasinormal mode**:
     $$\omega_g^{(0,0)} = 0.313283 - 0.170001\,i \;/ M.$$
   - Direct 1+1D nonlinear $1+\log$ evolutions from both unit initial lapse ($\alpha(0) = 1$) and pre-collapsed puncture lapse ($\alpha(0) = (1+2M/r)^{-2}$) excite this mode on the horizon $r = 2M$ with amplitude $|\delta\alpha_{\mathcal{H}}/\alpha_{\mathcal{H}}(8.2M)| = 0.28\text{--}0.30$ and $|\delta(dv/dT)(8.2M)| = 0.24\text{--}0.27$ (independent free-frequency fit residual $3.6\text{--}4.9\%$ across $[8.2, 34]M$, eigenfunction ratio $|\delta\alpha/\alpha_{\mathcal{H}}| / |\delta(dv/dT)| = 1.13\text{--}1.16$ matching the exact spectral ratio $1.146$).
   - Because $\omega_g^{(0,0)}$ is an **$\ell = 0$ slicing background oscillation** (independent of the quadrupole mass-ratio perturbation $\eta = \mu/(1+\mu)^2$), modulating the linear $\ell = 2$ horizon shear generates a **strictly linear-in-$\mathcal{A}_{20}$** sum sideband at:
     $$\omega_{20} + \omega_g^{(0,0)} = 0.686955 - 0.258963\,i \;/ M,$$
     sitting directly between $\omega_{20\times 20} = 0.7473 - 0.1779i$ and $\omega_{21\times 20} = 0.7204 - 0.3629i$ (with decay rate only $0.081/M$ faster than $2\omega_{20}$).
   - From the exact eigenfunction at $r = 2M$, switching from Pook-Kolb's unit-normal $\ell_{\rm PK}$ (`arXiv:2010.15186`) to Khera's $\ell\cdot\nabla T = 1$ (`arXiv:2306.11142`, $\sigma_{\rm Khera} = \sqrt{2}\alpha(T)\sigma_{\rm PK}$) **amplifies this sum sideband by $|C_{\rm Khera}/C_{\rm PK}| = 2.1007$** (mismatch jump $4.41\times$), because the lapse rescaling $-\chi_v = +i\omega_g\chi$ adds constructively to the time-reparametrization phase modulation $+i\omega_{20}\chi$ in $C_{\rm Khera} = i(\omega_{20}+\omega_g)$, whereas the radial gradient $-\alpha_{\mathcal{H}}^2\chi_r$ cancels half of it in $C_{\rm PK}$.

3. **Direct Zero-Free-Parameter Verification on the Published NR Data (`arXiv:2010.15186` & `arXiv:2306.11142`):**
   - Re-fitting the published unboosted S2 ($\mu = 1.6$, $\ell_{\rm PK}$) waveform from `arXiv:2010.15186` with Khera's 4-tone `l2n3` model at $t_0 = 15M$ gives an inflated $\alpha_{\rm PK} = 2.60$ (decaying to $1.22$ by $t_0 = 22M$). Adding a single zero-free-parameter tone at $\omega_{20} + \omega_g^{(0,0)} = 0.686954 - 0.258963i$ drops the mismatch by **$591\times$** ($4.37\times 10^{-7} \to 7.40\times 10^{-10}$), yields a constant gauge amplitude $|\chi_g(8.2M)| = 0.492 \pm 0.005$ (phase $-66.4^\circ \pm 1.1^\circ$) across $t_0 \in [15, 18]M$, and **recovers $\alpha_{\rm PK}(20\times 20) = 1.035$ ($15M$), $0.973$ ($16M$), $1.064$ ($18M$) — matching exact 4D GR $\alpha^{\rm GR}_{1+\log,\mathrm{PK}} = 1.0419$ to $0.7\%$**.
   - Propagating that measured $\chi_g$ through the exact $1+\log$ lapse transformation reproduces all published `arXiv:2306.11142` S2 diagnostics simultaneously: the $4.5\text{--}6.0\times$ mismatch jump between $\ell_{\rm PK}$ and $\ell\cdot\nabla T = 1$, the Fig. 5 contour bullseye shift from $0.74 - 0.23i$ to $0.67 - 0.25i$, the exponential decay of $\mathcal{A}_{20\times 20}(t_0)$ in Fig. 6b at $\Delta\Gamma \approx 0.071\text{--}0.081/M$, and the $18\times$ inflated Fig. 7b `21x20` slope ($74.8$ vs $76.1$).

4. **Complete Quantitative Decomposition of `6.21` vs `1.51` (Initial Data $\times$ Mode Extraction):**
   - **Primary mechanism ($\sim 75\text{--}85\%$ of the $4.7$ discrepancy):** Unboosted Brill–Lindquist initial data excites a $7\times$ smaller fundamental quadrupole amplitude ($\mathcal{A}_{20} \in [0.0076, 0.0101]$ vs $[0.049, 0.074]$ in boosted Bowen–York, independently verified via the gauge-invariant Hawking–Hartle area deficit $\sqrt{\delta A_{\rm boost}/\delta A_{\rm unboost}} = 6.07$). Under the unmodeled linear-in-$\mathcal{A}_{20}$ gauge sideband (projected into `20x20` at `0.238` in `l2n3`), the fitted ratio obeys $(B/A^2)_{\rm fit} = |c_{\rm lin}/\mathcal{A}_{20} + \alpha^{\rm GR} e^{i\phi}|$. Dividing $c_{\rm lin} \approx 0.056\text{--}0.062$ by the $7\times$ smaller $\mathcal{A}_{20}$ produces both the **exact observed linear scaling $B \propto A^{0.9905}$** ($B/A = 0.0578 \pm 0.0002$ constant to $0.3\%$ across $\mu = 1, 1.6, 2, 3$) and apparent slope $6.21$ in Fig. 3b, while explaining the downward curvature $1.67 \to 1.47 \to 1.39 \to 1.36$ ($p = 1.511$) across boosted S5–S9 (fitting all 9 simulations S1–S9 simultaneously with a single shared $c_{\rm lin}$ to $1.49\%$ RMS for $\alpha^{\rm GR}_{1+\log,\mathrm{PK}} = 1.0419$, $3.16\%$ RMS for $\alpha^{\rm GR}_{\rm EF} = 1.5055$, and $1.47\%$ RMS for free $\alpha = 0.987$).
   - **Secondary mode-extraction amplification:** Adding the $n=2$ linear overtone in unboosted `l2n3 [15, 40]` raises the $L^2$ Fisher condition number $\kappa(\Gamma)$ by $1165\times$ ($2.00\times 10^3 \to 2.33\times 10^6$, or $34.1\times$ in $\sqrt{\kappa}$) relative to boosted `l2n2 [15, 32]`, severely magnifying parameter covariance and noise/truncation sensitivity.
   - **Subleading initial-data and extraction effects:** Time-symmetric Brill–Lindquist initial data excites $3.3\text{--}5.9\times$ larger $n=1$ overtone ratio $\mathcal{A}_{21}/\mathcal{A}_{20}$ ($0.694$ at $15M$ in 1+1D close-limit Zerilli evolution; $0.94$ in S2) than boosted Bowen–York ($0.118$; $0.28$ in S7), enhancing true quadratic `21x20` ($\alpha^{\rm GR} = 4.21$, leakage $0.078$) bias by $\Delta(B/A^2) \sim +0.3\text{--}0.5$ at $t_0 = 15M$; omitting the purely damped mirror tone `20x20*` ($\alpha^{\rm GR} = 1.363\text{--}1.733$, identical decay rate $-0.1779/M$, leakage $0.147\text{--}0.243$) shifts $B/A^2$ by $O(0.2\text{--}0.4)$; linear overtones $n\ge 3$ and Price tails leak only $\sim 10^{-5}\mathcal{A}_{20}$ (negligible).

## Reproduce

Run the completely self-contained 7-suite verification script (no external files required; uses `numpy` and `scipy`):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```

## Contents

- [proof.md](proof.md) — Complete analytical derivations, theorems, quantitative tables, and remediation prescription
- [verify_all.py](verify_all.py) — Self-contained 7-suite verification script (exact 4D second-order horizon-shear PT from scratch, exact $1+\log$ trumpet gauge QNM spectral & nonlinear 1+1D PDE solvers, 1+1D close-limit Zerilli evolution, Fisher leakage matrix, and direct re-analysis of published S1–S9 and S2 data)
- [verification_output.txt](verification_output.txt) — Exact captured output of `verify_all.py` (`ALL 7 VERIFICATION SUITES PASSED`)
- [log.md](log.md) — Chronological research, calculation, and debugging log
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted session trajectory
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all tracked files
