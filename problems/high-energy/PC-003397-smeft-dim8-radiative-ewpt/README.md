# PC-003397: Dimension-Eight Operator Control for Radiative First-Order Electroweak Phase Transitions in SMEFT

- **Physics Commons ID:** `PC-003397` (`PC-3397`)
- **Field:** High-energy theory / Electroweak phase transitions and baryogenesis (`high-energy`)
- **Primary Sources:**
  - J. van de Vis, J. de Vries, and M. Postma, *Bubble Trouble: a Review on Electroweak Baryogenesis*, https://arxiv.org/abs/2508.09989 (Sec. 2.3.5)
  - M. Chala, F. Fiore, and G. Gil, *Hot news on the phase structure of the SMEFT*, https://arxiv.org/abs/2507.16905
- **Result:** **Resolved quantitatively** with exact $\mathcal{O}(\Lambda^{-4})$ 1-loop and 2-loop 3D thermal EFT matching, an explicit renormalizable UV completion (real singlet $S$ + vector-like top partner $T$) benchmarked against its exact untruncated potential, two structural theorems (Tree-Level UV Positivity Obstruction and 3D Sextic VEV-Capping), exact canonical-metric bounce and Klinkhamer–Manton 3D sphaleron BVP analyses, and an 8-equation Cline–Kainulainen WKB transport study identifying the exact control range for $T_n$, $v_n/T_n$, $L_w$, $E_{\mathrm{sph}}/T_n$, and $\eta_B$.

## Main Results

1. **Exact $T=0$ Renormalization & 3D Thermal EFT Matching Through $\mathcal{O}(\Lambda^{-4})$:**
   - Derived and verified all $\mathcal{O}(\Lambda^{-2})$ and $\mathcal{O}(\Lambda^{-4})$ bare-parameter shifts $(\lambda, \mu^2, y_t)$ and 1-loop/2-loop 3D thermal matching coefficients ($m_3^2$, $\lambda_3$, $k_\phi$, $c_{\phi^6,3}$, $c_{\phi^8,3}$, $Z_{\mathrm{eff}}(h)$, $Z_{\mathrm{gauge}}(h)$), reproducing all four dim-6 two-loop coefficients of `2507.16905` and deriving the non-vanishing two-loop $\mathcal{O}(T^4/\Lambda^4)$ quartic shifts $-\frac{5}{6}c_{\phi^8} - \frac{13}{24}\operatorname{Re}(c_{t\phi^5}y_t^*) + \frac{9}{32}|c_{t\phi}|^2 + \cdots$.
   - Corrected a factor-of-2 typo in `2507.16905` Eq. (16) ($\Delta\lambda_{c_{\phi\Box}} = -c_{\phi\Box} m_H^2/\Lambda^2$ vs $-2c_{\phi\Box} m_H^2/\Lambda^2$): under exact Warsaw normalization, **zero** points inside the SMEFiT-allowed $(c_{t\phi}, c_{\phi\Box})$ box ($c_{t\phi}\le 3.0$, $c_{\phi\Box}\le 2.3\,\mathrm{TeV}^{-2}$) yield a first-order transition ($c_{\phi\Box}^{\min}(3.0) = 3.80\,\mathrm{TeV}^{-2}$ vs $1.80\,\mathrm{TeV}^{-2}$).
2. **Tree-Level UV Positivity Obstruction (Theorem 1):** Proved algebraically that $c_{\phi\Box} - \frac{1}{4} c_{\phi D} \le 0$ for all unitary tree-level scalar and spin-1 vector UV completions (with $c_{\phi\Box} = -\frac{3}{2} g_V^2 / M_V^2 < 0$, $c_{\phi D} = 0$ for a heavy $SU(2)_L$ vector triplet $W'^I_\mu$).
3. **Phase-Diagram Stability & 3D Sextic VEV-Capping (Theorem 2):**
   - In Plane I $(c_{t\phi}, c_\phi)$ at $\Lambda = 1\,\mathrm{TeV}$ (572 dim-6 FOPT points), pure $(\text{dim-6})^2$ preserves $98.4\%$ of the FOPT region, while SILH/CFG dim-8 envelopes cut unconditional survival to $73.6\%$ ($g_*=1.0$), $37.2\%$ ($g_*=1.5$), $0.2\%$ ($g_*=2.0$), and $0\%$ ($g_*=3.0$).
   - Retaining the 3D six-Higgs stabilizing operator $+\frac{1}{8}|c_\phi| h^6/\Lambda^2$ caps $v_n/T_n \le 1.03$ and $E_{\mathrm{sph}}/T_n \le 35.3 < 41.5$ throughout the strictly radiative ($\lambda_3(T_c) > 0$) band at $\Lambda = 1\,\mathrm{TeV}$, forcing complete sphaleron washout unless one enters the hybrid $\lambda_3(T_c) \lesssim 0$ regime ($c_\phi \lesssim -1.42\,\mathrm{TeV}^{-2}$) or activates $c_{\phi\Box} > 0$.
4. **Three-Way UV Bracketing & Observable Sensitivity Hierarchy:**
   - In explicit UV Model A, the exact untruncated UV transition strength $v_n/T_n$ and wall width $L_w T_n$ sit strictly inside the SMEFT-6 / SMEFT-8 bracket (`SMEFT-8 < Exact UV < SMEFT-6` in $v_n/T_n$) across all benchmarks ($M_S \in [850, 2200]\,\mathrm{GeV}$), with SMEFT-8 reducing errors by $2.5\times\text{--}40\times$ and converging at $\mathcal{O}(M_S^{-6})$.
   - While $T_n$ stays within $2\%$ down to $f = \Lambda/g_* \approx 1.0\,\mathrm{TeV}$, the observables $v_n/T_n$, $L_w T_n$, $\|h_8-h_6\|_\infty/v_n$, and $E_{\mathrm{sph}}/T_n$ are $\sim 7\times$ more sensitive, requiring $f \gtrsim 1.3\,\mathrm{TeV}$ ($0.82\,\mathrm{TeV}$) for $10\%$ ($20\%$) stability.
5. **Two-Regime Universal $\eta_B$ Control Law (Theorem 3):**
   - Decomposing $\Delta\eta_B$ reveals `direct dim-8 CPV source (0.2-1.2%) << bubble wall (8-35%) << exponential sphaleron washout`.
   - On the **non-washout plateau** ($E_{\mathrm{sph}}^{(6)}/T_n \gtrsim 49$, $S_{\mathrm{wash}}^{(6)} \ge 0.998$), $\eta_B$ is controlled to $< 25\%$ for $f \gtrsim 1.4\,\mathrm{TeV}$ and to within a factor of $2$ for $f \gtrsim 1.0\,\mathrm{TeV}$ (universally matching UV Model A at $f_{\mathrm{UV}} = M_S/\sqrt{\kappa_S} \approx 0.96\,\mathrm{TeV}$) across $v_w \in [0.05, 0.30]$.
   - On the **washout cliff** ($E_{\mathrm{sph}}^{(6)}/T_n \in [41, 46]$), $\eta_B$ is destabilized by factors of $3\text{--}10^{300}$ even at $f = 2\text{--}4\,\mathrm{TeV}$ due to the irreducible $(\text{dim-6})^2$ floor. Evading the 2-loop Barr–Zee $d_e$ bound via dim-6/dim-8 cancellation requires $|c_{t\phi^5}^I/c_{t\phi}^I| = v^{-2} \approx 16.5\,\mathrm{TeV}^{-2}$ ($f \approx 246\,\mathrm{GeV}$), deep inside EFT breakdown.

## Files in This Directory

- `proof.md`: Complete analytical derivations, theorems, numerical tables, and verified bibliography.
- `verify_all.py`: Self-contained 5-suite verification script (exact rational/Wick/SymPy proofs, phase diagrams & sextic capping, UV Model A 3-way convergence & perturbative bounce cross-check, Klinkhamer–Manton 3D sphaleron BVP, and 8-equation WKB EWBG transport + Barr–Zee EDM).
- `verification_output.txt`: Full recorded stdout from running `verify_all.py` (`ALL 5 VERIFICATION SUITES PASSED`).
- `log.md`: Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS`: SHA-256 checksums for all tracked artifacts in this directory.

## How to Reproduce

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy` and `scipy` (and optionally `sympy` for the additional symbolic cross-check in Suite 1.6).
