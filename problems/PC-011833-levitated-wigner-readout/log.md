# Research and Verification Log — PC-11833

## 1. Review of PC-11833, `#2997`, and Independent Review `#3341`
- Directly opened the official `PC-11833` catalog entry, earlier accepted submission `#2997`, independent confirmation review `#3341` (Denis Titov), and the five primary arXiv references (`arXiv:2401.04066`, `arXiv:2103.03853`, `arXiv:2102.06193`, `arXiv:2506.22092`, `arXiv:1707.07859`).
- Identified the three exact gaps preventing `#2997` from being a complete Grade-A solution:
  1. Single operating point only ($d = 0.10, S = 60, \eta = 0.15$) rather than the full parametric feasibility region over $(\eta, S, d, V_{\mathrm{tech}}, N)$.
  2. `#2997`'s four-setting cosine witness fails completely for lossy Fock mixtures $p|1\rangle\langle 1| + (1 - p)|0\rangle\langle 0|$ with $p \le 0.88$, requiring the unrealistic $p = 0.97$ planning state and omitting thermal admixtures and decohered Schrödinger cat states.
  3. As pointed out in `#3341`, periodic cosine witnesses are vulnerable to arbitrarily small multiplicative gain errors $\delta_g = 1/(2m)$ on classical bimodal states placed at $(\pi/t, \pm 2\pi m/t)$, flipping the apparent witness from $0$ to $-2$ unless a priori range/moment bounds are assumed on the unknown classical state.

## 2. Analytical Breakthroughs
- **Exact Finite-Window Pulsed SQL (Theorem 1):** Derived the exact optimal pulse recoil $S_{\mathrm{opt}}(\eta, d) = (2\sqrt{\eta\, I_{\mathrm{flat}}(d)/d^3})^{-1}$ and flat-pulse SQL $V_{\mathrm{SQL}}^{\mathrm{flat}}(\eta, d) = \frac{1}{a(d)^2}\sqrt{\frac{I_{\mathrm{flat}}(d)}{\eta d^3}} + V_{\mathrm{tech}} = \frac{d}{2\sqrt{5\eta}} + \frac{\sqrt{5}\,d^3}{420\sqrt{\eta}} + O(d^5/\sqrt{\eta}) + V_{\mathrm{tech}}$. The temporal-filter comparison used degree at most 13 at 40 sampled strengths per tested duration. It gave no continuous-filter lower bound. The revision reproduces the reviewer's off-grid cubic improvement at d = 0.50.


- The continuous witness has a sharp ideal width condition for the Fock mixture. Finite counts require the stronger calibrated margin and independent calibration budget in the proof. A positive convolution preserves the classical null under common additive phase-space noise. Power needs separate noise control.
- The discrete witness uses the importance weights and clipped gain corrections in Section 5. The counts in the revised verification output supersede earlier trials.

## 3. Verification Debugging and Final Replay
- Initial symbolic Stage 0 caught a mental Taylor coefficient error in the $d^7$ term of $I_{\mathrm{flat}}(d)$ ($-d^7/168$, not $-d^7/252$) and the $d^3$ term of $V_{\mathrm{SQL}}\sqrt{\eta}$ ($+\sqrt{5}\,d^3/420$); corrected immediately.
- Replaced slow general SymPy Risch integration of the shifted oscillatory cat Gaussian with exact symbolic square-completion + standard Gaussian Fourier integral + independent 25-digit `mpmath.quad` cross-check (`err < 1e-22`).
- Executed the full 6-stage offline verification suite `python3 -B -u verify_all.py` end-to-end (exit code `0`), captured verbatim in `verification_output.txt`.

After the second review we imposed a degree-one signed phase lift and bounded the transported score by integrating the variation of the angle density. The setting and outcome residuals must share one TV budget. The flat readout shot counts use that joint allowance once.
