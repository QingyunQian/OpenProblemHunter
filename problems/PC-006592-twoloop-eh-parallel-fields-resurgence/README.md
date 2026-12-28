# PC-006592: Two-Loop Weak-Field Resurgence of the Euler–Heisenberg Lagrangian in Parallel Electric and Magnetic Fields

Complete analytic and numerically verified solution to Physics Commons open problem **PC-006592** (`PC-6592`) for both 4D **spinor QED** and **scalar QED**, covering both **1PI** and **1PR** two-loop diagrams at arbitrary positive field ratio $r = B/E$.

## Summary of Main Results

- **Exact Closed-Form Two-Loop Borel Transforms:** Derived exact single-integral representations of $\mathcal{B}^{(2,\mathrm{1PI})}(t; r)$ (via exact Borel-Laplace inversion of the on-shell mass-renormalization logarithm) and exact Borel-convolution representations of $\mathcal{B}^{(2,\mathrm{1PR})}(t; r)$, obeying exact electric–magnetic duality $\mathcal{B}^{(2)}(t; r) = -i r^3 \mathcal{B}^{(2)}(i r t; 1/r)$.
- **Leading $n=1$ Electric & $k=1$ Magnetic Singularities (1PI):** Proved exact symbolic cancellation of $\delta^{-2}\ln\delta$, $\delta^{-2}$, and $\delta^{-1}\ln\delta$ at $t = \pi - \delta$ for all $r \ge 0$, leaving $\frac{R_2(r)}{\pi-t} + A_2(r)\ln^2(\pi-t) + A_1(r)\ln(\pi-t) + O(1)$ with:
  - Spinor QED: $R_2^{\mathrm{sp}}(r) = \frac{r\coth(\pi r)}{8\pi} + \frac{r^2}{16\pi^2}$ (exact $O(\alpha)$ Schwinger anomalous magnetic moment shift of the spin-polarized lowest Landau level) and $A_2^{\mathrm{sp}}(r) = -\frac{2}{3}(1+r^2)\pi R_1^{\mathrm{sp}}(r)$.
  - Scalar QED: $R_2^{\mathrm{sc}}(r) = \frac{r}{16\pi\sinh(\pi r)}$ (zero anomalous-moment term) and $A_2^{\mathrm{sc}}(r) = -\frac{2}{3}(1+r^2)\pi R_1^{\mathrm{sc}}(r)$.
  - Resolves the pure-field ($r \to 0^+$) Dunne–Harris empirical $(2n)^{-3/4}$ fit as the exact $\ln(2n)/(2n)$ tail of $\ln^2(1-t/\pi)$, yielding the universal soft-photon fluctuation term $-\frac{4\alpha}{3}(1+r^2) g\ln(1/g)$.
- **Multi-Instanton Branch Points ($n, k \ge 2$, 1PI):** Proved exact $(n\pi - t)^{-3/2}$ algebraic branch points with closed-form parallel-field Lebedev–Ritus amplitudes $C_{\mathrm{sp},n}^{(-3/2)}(r)$ and $C_{\mathrm{sc},n}^{(-3/2)}(r)$ and universal Coulomb-repulsion ratio $c_n^{\mathrm{eff}}(r) = \frac{\sqrt{\pi r \sinh(n\pi r)}}{2n}\sum_{\ell=1}^{n-1}[\sinh(\ell\pi r)\sinh((n-\ell)\pi r)]^{-1/2}$.
- **1PR Singularities:** Pure logarithmic branch point $2\pi^2\alpha_{E,1}(r) b_E'(0; r)\ln(\pi-t)$ at $n=1$ (exact pure-field scalar constant $\frac{14}{45\pi} \approx 0.09903$) and lateral triple/double/simple poles + logarithmic cuts at $n \ge 2$.
- **Mixed Electric–Magnetic Actions $S_{m,k}^{\pm}(r) = m\pi \pm i k\pi/r$:** Proved strict holomorphy on the entire cut principal Borel sheet $\Omega_r$ (no mixed actions in perturbative large-order growth or physical real-$g$ $\operatorname{Im}\mathcal{L}^{(2)}$), AND proved that the complete Stokes-closed two-loop resurgent trans-series **strictly requires** mixed actions $S_{m,k}^{\pm}(r) = m\pi \pm i k\pi/r$ via exact non-zero second-sheet simple-pole residues of $\operatorname{Disc}_{[m\pi,\infty)}\mathcal{B}^{(2,\mathrm{1PI})}$ ($+\frac{r\coth(m\pi r)\coth(k\pi/r)}{4\pi}$ for spinor, $-\frac{(-1)^{m+k}r}{32\pi\sinh(m\pi r)\sinh(k\pi/r)}$ for scalar) and corresponding 1PR second-sheet poles.

## Contents

- `proof.md` — Complete self-contained mathematical proof (Theorems 1–5).
- `verify_all.py` — Self-contained Python verification suite (8 independent symbolic & arbitrary-precision numerical test suites).
- `verification_output.txt` — Exact stdout from running `verify_all.py` (all 8/8 suites pass).
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Sanitized research trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.
