# PC-014364: Partial Transport Barriers Between Sticky Resonance Layers in the Paraboloid Billiard

Complete analytical and computational resolution of Physics Commons problem **PC-014364** for the 4D exact symplectic return map $P$ of the 3D paraboloid billiard ($z = 0$ and $z = 1 - \frac{1}{2}[(x/a)^2 + (y/b)^2]$ with $a = 1.04$, $b = 1.12$; total 4D phase-space volume $\mathrm{Vol}_4(M) = 2\pi^2 ab = 22.9922304128$).

## Main Results

1. **Exact Multi-Bounce Symplectic Generating Formulation (Theorem 1):** Exact multi-bounce ray tracing ($27.35\%$ of phase space undergoes $m \ge 2$ curved bounces per return, up to $m = 5$) preserves $\omega = \mathrm{d}p_x \wedge \mathrm{d}x + \mathrm{d}p_y \wedge \mathrm{d}y$ with exact optical-path-length generating relation $P^*\theta - \theta = \mathrm{d}L$, four reversing involutions $(R_0, R_x, R_y, R_{xy})$, and central vertical-orbit linear frequencies $\nu_x^{\mathrm{fp}} = 0.411431285524$, $\nu_y^{\mathrm{fp}} = 0.351302774574$.
2. **Classification of 4D Partial-Barrier Backbones (Theorem 2):** Codimension-1 (3D) partial barriers separating sticky resonance layers are organized by codimension-2 (2D) Normally Hyperbolic Invariant Manifolds (NHIMs) $\mathcal{M}$ foliated on positive-measure Cantor sets by 1D whiskered invariant tori (NHITs) and their 3D manifolds $W^s(\mathcal{M}), W^u(\mathcal{M})$, spanning three classes:
   - **Class I (Uncoupled 2D Periodic NHIMs):** `3:0:1`, `10:0:3`, and the primary sticky backbone `22:0:7` (continued through the sticky crossing zone to $A_y = 0.19633$, $\exp(\chi) = 1.8432$).
   - **Class II (4D Cantorus-NHIMs):** Approximated by pairs of both-hyperbolic–elliptic (HE/HE) periodic NHIMs continued into 4D along noble continued-fraction convergents (`18:59`, `29:95` for Cantorus-NHIM A at $\nu_x^* = [0; 3, 3, 1, 1, \dots] \approx 0.30519616$, and `10:33` for Cantorus-NHIM B; plus the `Fix(R_0)`/`Fix(P R_x)` even-period pair `11:36`).
   - **Class III (Non-Product Diagonal Coupled-Resonance 2D NHIMs):** Directly answering `arXiv:2210.09863` Sec. VII via the `2:1:1` ($2\nu_x + \nu_y = 1$) channel (`Fix(R_0)` HE branch with peak $\exp(\chi) = 1.09844$ paired with `Fix(R_y)` EE branch from $\Sigma_x$ toward $\Sigma_y$).
3. **Exact 4D Symplectic Routhian Flux Theorem & Direct 4D Volume Cross-Check (Theorem 3):** On bounded 2D NHIM disks/cylinders in $\mathbb{R}^4$, the lateral boundary integral of $\alpha = \frac{1}{2}\theta\wedge\omega$ yields the exact Legendre-reduced 1-step 4D flux formula $\Phi^{4\mathrm{D}} = \int_{A_1}^{A_2} \Delta W_{\mathrm{Routh}}(A)\,\mathrm{d}A$ with $W_{\mathrm{Routh}}(A) = \langle L_n \rangle_{\mathcal{T}(A)} - n\nu(A)A$ and $\mathrm{d}W_{\mathrm{Routh}}/\mathrm{d}A = -n\nu(A)$. On a strictly H2-clean 3D iterated single-turnstile dividing surface for `3:0:1`, 12M-point direct 4D Monte Carlo agrees with Theorem 3 to **`+0.090%`** ($A_y^* = 0.10$) and **`+0.095%`** ($A_y^* = 0.20$), whereas omitting the Routhian term ($\int \Delta L\,\mathrm{d}A_y$) fails by **`+10.90%`** and **`+21.19%`**.
4. **Quantitative 1-Step 4D Flux Atlas & Dynamical Confirmation (Theorem 4):**

| Partial Barrier Structure | Class | Action Range | Local 3D Flux Density $\Delta W_{\mathrm{Routh}}$ | 1-Step 4D Flux $\Phi^{4\mathrm{D}}$ (Full Symmetric Ring/Channel) |
| :--- | :---: | :---: | :---: | :---: |
| `3:0:1` (`6:2` iterated turnstile) | I | $A_y \in [0, 0.10]$ | `4.3706e-03` ($A_y=0$) | `7.82659e-04` (MC avg: `7.83363e-04`, `+0.090%`) |
| `3:0:1` (`6:2` iterated turnstile) | I | $A_y \in [0, 0.20]$ | `4.3706e-03` ($A_y=0$) | `1.40587e-03` (MC avg: `1.40721e-03`, `+0.095%`) |
| `2:1:1` ($2\nu_x+\nu_y=1$, diagonal) | III | $A_\parallel \in [-1.694, +0.868]$ | peak `3.2559e-04` | `1.18351e-03` (single branch `5.91754e-04`) |
| `10:0:3` inner primary homoclinic | I | $\Sigma_x$ ($A_y = 0$) | `9.2813e-05` (`103×` below PO bound) | — |
| `10:0:3` periodic NHIM (`3:10`) | I/II | $A_y \in [0, 0.001]$ | `9.5349e-03` $\to$ `9.5180e-03` | `1.90529e-05` (single `9.52646e-06`) |
| Cantorus-NHIM B (`10:33`, HE/HE) | II | $A_y \in [0, 0.001]$ | `5.4515e-05` $\to$ `5.4220e-05` | `1.08704e-07` (single `5.43519e-08`) |
| Cantorus-NHIM A (`18:59`, HE/HE) | II | $A_y \in [0, 0.001]$ | `8.5147e-06` $\to$ `8.4669e-06` | `1.69521e-08` (single `8.47606e-09`) |
| Cantorus-NHIM A (`29:95`, HE/HE) | II | $A_y \in [0, 0.001]$ | `5.8235e-06` $\to$ `5.6975e-06` | `1.14896e-08` (single `5.74477e-09`) |

Direct ensemble escape measurements across the razor-thin Cantorus-NHIM A boundary ($x \approx 0.5398$) confirm a **`78.1×` jump in 2D mean escape time** (`755` $\to$ `58,962` bounces) and a **`32.0×` jump in 4D median escape time** (`213` $\to$ `6,817` bounces; `18.1×` in 4D mean).

## Files

- `proof.md` — Full mathematical proof (Theorems 1–4), exterior-calculus derivation of the 4D Symplectic Routhian Flux Theorem, quantitative flux atlas, and verified bibliography.
- `paraboloid_flux_suite.cpp` — Self-contained C++17 + OpenMP solver (exact multi-bounce map + analytical Jacobian, Fourier–Newton 1D whiskered-torus continuation, strictly H2-clean 3D dividing surface + 12M-point direct 4D Monte Carlo cross-check, primary homoclinic shooting, 4D Cantorus-NHIM convergence, diagonal coupled `2:1:1` NHIM sweep, and 2D/4D dynamical escape statistics).
- `verify_all.py` — Automated Python 3 stdlib verification driver compiling and executing `paraboloid_flux_suite.cpp` and checking all 16 quantitative assertions.
- `verification_output.txt` — Saved full stdout of `verify_all.py` (`ALL 16/16 VERIFICATION CHECKS PASSED`).
- `log.md` — Chronological research and debugging log (including dead ends and fixes).
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory.
- `SHA256SUMS` — Integrity manifest for all files in this directory.

## Reproduction

Requires `python3` (3.10+, standard library only) and `g++` with C++17 + OpenMP support:

```bash
shasum -a 256 -c SHA256SUMS
OMP_NUM_THREADS=16 python3 -B verify_all.py
```
