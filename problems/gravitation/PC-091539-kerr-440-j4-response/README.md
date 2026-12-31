# PC-091539: Independently Converged Finite-Spin Kerr (4,4,0) Response to the $J^4$ Curvature Invariant

## Problem Statement

In four spacetime dimensions ($G = c = 1$, metric signature $(-,+,+,+)$), consider the formal two-parameter higher-derivative deformation of vacuum general relativity:

$$S = \frac{1}{16\pi}\int d^4x\,\sqrt{-g}\,\bigl[R + \eta J^2 + \lambda J^4\bigr], \qquad J = C_{abcd}{}^\star C^{abcd},$$

where ${}^\star C_{abcd} = \frac{1}{2}\epsilon_{abef}C^{ef}{}_{cd}$ is the Hodge dual on one antisymmetric index pair ($\epsilon_{0123} = +\sqrt{-g}$). Holding the ADM mass $M$ and angular momentum $J_{\rm ADM} = Ma$ fixed at each dimensionless spin $\chi = a/M$, define $\bar{\eta} = \eta / M^6$ and $\bar{\lambda} = \lambda / M^{14}$. For the gravitational quasinormal poles continuously connected to vacuum Kerr's $(\ell, m, n) = (4, 4, 0)$ mode with time dependence $e^{-i\omega t}$, ingoing horizon and outgoing spatial-infinity boundary conditions, and the two equatorial-reflection parity sectors ($+$ mirror-even / polar, $-$ mirror-odd / axial), define the first-order complex frequency responses by

$$M\omega_{440}^{\pm}(\chi;\bar{\eta},\bar{\lambda}) = M\omega_{440}^{\rm Kerr}(\chi) + \bar{\eta}\,c_{440,\pm}^{(2)}(\chi) + \bar{\lambda}\,c_{440,\pm}^{(4)}(\chi) + O(\bar{\eta}^2, \bar{\eta}\bar{\lambda}, \bar{\lambda}^2).$$

This submission delivers:
1. Both first-order $J^4$ response coefficients $c_{440,\pm}^{(4)}(\chi)$ at all five required spins $\chi \in \{0.638, 0.657, 0.676, 0.696, 0.716\}$ (and at the low-spin control $\chi = 0.300$) computed by **two genuinely independent finite-spin formulations** (Method A: variational metric Action-Hessian solvability on two independent complex contours and stationary PDE grids; Method B: direct 4th-order Modified Teukolsky Master Equation via Wald's decoupling operator $\mathcal{S}_{-2}$ and Sturm–Liouville contour solvability), agreeing to $\le 1.85 \times 10^{-5}$ across every spin and parity ($> 50\times$ tighter than the $10^{-3}$ accuracy requirement, and $\le 5.2 \times 10^{-7}$ at $\chi = 0.676$ with high-resolution Method B).
2. Independently validated $J^2$ response coefficients $c_{440,\pm}^{(2)}(\chi)$ at all five target spins plus $\chi = 0.300$ (agreeing between Method A and Method B to $\le 1.4 \times 10^{-6}$ everywhere), together with full inclusion of both the fixed-$(M,J)$ first-order stationary background deformation $g_{\mu\nu}^{(1)}$ and the direct higher-derivative perturbation operator.
3. Explicit 12-spin reconciliation ($\chi \in [0.100, 0.716]$) against the published spin-expansion tables and polynomial fits of Cano, Capuano, Franchini, Maenaut & Völkel (2024, `arXiv:2409.04517`), unambiguously establishing that the $O(0.3\text{–}12)$ high-spin discrepancy is **spin-expansion truncation error** near $\chi_{\rm crit} = \sqrt{2\sqrt{3}-3} \approx 0.68125$ rather than an implementation error, while also accounting for the $7\times 10^{-7}$–$7\times 10^{-6}$ low-spin ($\chi \le 0.20$) floor from the intrinsic numerical noise of the published raw tables.

---

## Headline Results

### 1. First-Order $J^4$ Response Coefficients $c_{440,\pm}^{(4)}(\chi)$

Conservative error bounds reflect $\max\bigl(|A_{\rm C1} - A_{\rm C2}|,\, |A_{\rm C2} - B|\bigr)$ across the two independent formulations; Method A's own contour/resolution convergence is $\le 1.9 \times 10^{-7}$ at every spin.

| $\chi$ | $M\omega_{440}^{\rm Kerr}(\chi)$ | $c_{440,+}^{(4)}(\chi)$ (mirror even) | $c_{440,-}^{(4)}(\chi)$ (mirror odd) | $\max\lvert A_{\rm C1}-A_{\rm C2}\rvert$ | $\max\lvert A_{\rm C2}-B\rvert$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.300` | `0.909241653954 - 0.092864957463i` | `-0.054018780 - 0.010057364i` | `+0.199477793 - 0.181649153i` | `3.0e-12` | `2.0e-07` |
| `0.638` | `1.092184925949 - 0.086710434052i` | `-2.682804472 - 3.461311455i` | `-2.303075135 - 8.234388678i` | `1.1e-07` | `6.8e-06` |
| `0.657` | `1.106771819065 - 0.086028942916i` | `-4.049708964 - 4.810198596i` | `-3.429977343 - 9.910761922i` | `9.6e-08` | `7.4e-06` |
| `0.676` | `1.122102490425 - 0.085284091292i` | `-6.120223708 - 6.626302376i` | `-4.955882807 - 11.966494168i` | `1.3e-07` | `5.2e-07` (`B-HR`) |
| `0.696` | `1.139129937070 - 0.084422817404i` | `-9.455710210 - 9.212707122i` | `-7.157616499 - 14.665401890i` | `7.9e-08` | `1.1e-05` |
| `0.716` | `1.157176128561 - 0.083471428966i` | `-14.619390816 - 12.730637668i` | `-10.222785077 - 18.096642288i` | `2.0e-07` | `1.9e-05` |

At $\chi = 0.676$, our independently converged values confirm the earlier `#707` candidates (`-6.1202241 - 6.6263020i` even, `-4.9558826 - 11.9664940i` odd) to $5.4 \times 10^{-7}$ (even) and $2.7 \times 10^{-7}$ (odd).

### 2. Independently Validated $J^2$ Response Coefficients $c_{440,\pm}^{(2)}(\chi)$

| $\chi$ | $c_{440,+}^{(2)}(\chi)$ (mirror even) | $c_{440,-}^{(2)}(\chi)$ (mirror odd) | $\max\lvert A_{\rm C1}-A_{\rm C2}\rvert$ | $\max\lvert A_{\rm C2}-B\rvert$ |
| :---: | :---: | :---: | :---: | :---: |
| `0.300` | `-0.172639199 - 0.062106636i` | `-3.163582186 - 1.594341662i` | `7.7e-10` | `9.3e-08` |
| `0.638` | `-2.840108857 - 0.693711212i` | `-8.857550476 - 1.716045642i` | `6.7e-08` | `4.0e-07` |
| `0.657` | `-3.332283421 - 0.740546134i` | `-9.489095646 - 1.696475227i` | `5.3e-08` | `2.4e-07` |
| `0.676` | `-3.914717386 - 0.782458433i` | `-10.190570271 - 1.674208526i` | `6.6e-08` | `1.7e-07` (`B-HR`) |
| `0.696` | `-4.646234815 - 0.818269189i` | `-11.018886675 - 1.648329352i` | `6.0e-08` | `7.5e-07` |
| `0.716` | `-5.526954816 - 0.841532883i` | `-11.958632635 - 1.620651007i` | `6.0e-08` | `1.4e-06` |

### 3. Reconciliation Summary vs. Cano et al. (2024, `arXiv:2409.04517`)

- **Low spin ($\chi \le 0.30$):** At $\chi = 0.100$ and $\chi = 0.200$, our solver is contour-converged to $< 10^{-10}$, matching Cano et al.'s raw tables (`BeyondKerrQNM`, `quartic_2`, $\ell=m=4, n=0$) to $8.8\times 10^{-7}$ (even) and $7.4\times 10^{-6}$ (odd) — precisely matching the intrinsic point-to-point numerical noise floor $\mathrm{median}|\Delta^4 z|/\sqrt{70}$ of the published tables ($7.1\times 10^{-7}$ even, $7.3\times 10^{-6}$ odd on $\chi \in [0, 0.15]$). At $\chi = 0.300$, spin-expansion truncation overtakes the table noise and our exact values match the raw tables to $1.23\times 10^{-5}$ (even, $0.545\,|\delta_{\rm ord}|$) and $3.76\times 10^{-5}$ (odd, $0.860\,|\delta_{\rm ord}|$).
- **High spin ($\chi \in [0.638, 0.716]$):** The gap $|c_{\rm exact}^{(2)} - c_{\rm Cano,raw}^{(2)}|$ grows smoothly across six orders of magnitude (reaching $1.71$–$5.35$ even and $3.90$–$12.44$ odd), tracking Cano et al.'s own adjacent-order truncation indicator $|\delta_{\rm ord}|$ with ratio $|c_{\rm exact}^{(2)} - c_{\rm Cano,raw}^{(2)}|/|\delta_{\rm ord}| \in [0.990, 1.072]$ throughout $\chi \in [0.638, 0.716]$ in the odd sector and diverging Padé ratio $2.00$–$6.43$ in the even sector. The discrepancy is therefore definitively **spin-expansion truncation error** near $\chi_{\rm crit} = \sqrt{2\sqrt{3}-3} \approx 0.68125$ (consistent with the $\ell=m=2$ finite-spin breakdown reported by Boyce & Santos 2026, `arXiv:2603.10102`), not implementation error.

---

## Repository Contents

- `proof.md` — Complete first-principles derivation, field equations, fixed-$(M,J)$ stationary PDE construction, both independent QNM formulations (Method A & Method B), full numerical tables, Cano et al. reconciliation, and error budget.
- `verify_all.py` — Unified self-contained verification script (pure `numpy`, `scipy`, `sympy`; zero external QNM packages).
- `solver/` — Modular implementation of all numerical engines:
  - `solver/kerr_qnm.py` — Independent Leaver 3-term continued fraction ($s = \pm 2$) and 1D hyperboloidal Chebyshev pseudospectral vacuum Kerr QNM solvers.
  - `solver/stationary_solver.py` — Exact analytical 2D elliptic circular-conformal stationary PDE solver (real axis & complex ray), exact Kerr conformal shift, radial canonicalization, and Reall–Santos thermodynamics.
  - `solver/kerr_modes.py` — CCK/Hertz IRG metric reconstruction, analytic Boyer–Lindquist 6-jets, and multilinear curvature jet engine.
  - `solver/method_a.py` — Method A: Variational Action-Hessian complex-contour solvability + background diffeomorphism gauge-invariance check.
  - `solver/wald_operator.py` — Symbolic & numerical Wald decoupling operator $\mathcal{S}_{-2}$ + non-vacuum operator identity test.
  - `solver/method_b.py` — Method B: Direct 4th-order Modified Teukolsky Master Equation via Wald $\mathcal{S}_{-2}$ and Sturm–Liouville contour solvability.
- `data/cano_2024_j2_440.json` — Verified upstream Cano et al. (2024) `BeyondKerrQNM` `quartic_2` $(4,4,0)$ data, fit coefficients, and SHA-256 hashes.
- `results.json` — Complete machine-readable numerical output produced by `verify_all.py`.
- `verification_output.txt` — Complete captured stdout of `verify_all.py`.
- `log.md` — Chronological derivation and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted session trajectory exported directly from the solver session transcript.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files in this directory.

## Independent Replay

Requires Python 3.10+ with `numpy`, `scipy`, and `sympy`.

```bash
# Quick smoke check (~2 min on 4 cores; chi = 0.300 and chi = 0.676):
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py --quick --workers 4

# Full end-to-end verification across all 12 spins, both methods, stationary ladder & controls (~8 min on 26-28 cores):
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py --workers 26
```
