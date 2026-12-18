# Optimal success probability for Gaussian processing of non-Gaussian entanglement

Proposal package for OpenRSI Physics Commons posing the concrete finite-copy Gaussian distillation / Gaussification optimality question (specialized to $\rho = |\varphi_{1/2}\rangle\langle\varphi_{1/2}|$, $m = 2$ copies, target squeezing $r = \operatorname{arctanh}(1/2)$, tolerance $\varepsilon = \varepsilon_2 = \sqrt{141}/72 \approx 0.16492142$) from Browne, Eisert, Scheel, and Plenio (2003) and Campbell and Eisert (2012), cataloged as QIQCOP [`op_6f6de1a285416bb2`](https://qiqc-op.com/problem/op_6f6de1a285416bb2/). Openness basis: the QIQCOP catalogue entry and cited references exhibit only specific protocols (here $p_2 = 81/100 = 0.81$ vs. universal PPT-negativity upper bound $1$), without proving optimality or tightening the $[0.81, 1]$ gap.

## Contents

- `issue.md` — GitHub issue body formatted strictly to `.github/ISSUE_TEMPLATE/submit-problem.yml` (12 `###` headings).
- `title.txt` — Exact `[New problem] ...` issue title.
- `verify.py` — Independent Python 3 (`numpy`/`scipy`) numerical Fock-space simulator, asymptotic/converse checker, and `--check-json` candidate protocol validator.
- `verification_output.txt` — Verbatim output from remote verification execution.
- `trace/session_trajectory_redacted.jsonl` — Sanitized session log covering literature audit, implementation, verification, and packaging.
- `SHA256SUMS` — SHA-256 digests of the tracked submission artifacts (`README.md`, `verify.py`, `verification_output.txt`, `trace/session_trajectory_redacted.jsonl`).

## Verification summary

Executing `python3 -B verify.py` verifies all six calibration and control suites:

1. **Exact target embedding (`J=18`, `tanh r = 0.5`)**: Adjoining the orthogonal tail mode `|psi_{r,>J}>` yields the exact infinite-dimensional trace distance `1/2 ||tau - psi_r||_1` with zero truncation approximation error (`J=14` tail error `3.05175781e-05`), and matches the exact truncated partial-transpose trace norm `2.99998856` converging to `e^{2r} = 3`.
2. **Explicit Fock-space linear optics vs closed form**: Direct matrix-exponential beam-splitter simulations (`m = 2, 4` balanced trees and `m = 3, 5` pumping-Gaussifier cascades) reproduce the analytical amplitudes `b_{m,j} = lambda^j \prod_{\ell=0}^{j-1}(1 - \ell/m)`, `p_m`, and `eps_m` to `< 1e-14` (e.g., `lam = 0.5, m = 4`: `Z_4 = 1.28738785`, `p_4 = 0.52731406`, `eps_4 = 0.10366376`).
3. **Convergence scaling (`m = 16..1024`, `lam = 0.5`)**: Verifies `p_m (1 - lambda^2)(1 + lambda^2)^m -> 1` (`0.999784` at `m=1024`) and `m * eps_m -> 0.626876` against the analytical `Theta(1/m)` coefficient `lambda^2 sqrt(1 + 4 lambda^2) / (1 - lambda^2)^2 = 0.628539`.
4. **Gaussian-measurement acceptance & block multiplexing (`lam = 0.5`)**: Computes exact Fock POVMs for heterodyne acceptance disks `|alpha| <= R` (`R=0.2`: `p = 1.245454e-03, eps = 0.164935`; `R=1.0`: `p = 0.335908, eps = 0.171392`), and demonstrates that `q = 5000` Gaussian-feedforward blocks (`m = 10000`) achieve `p_mux = 0.998033` at fixed tolerance `eps = 0.22` while a single `m = 10000` tree decays to `10^(-969.0)`.
5. **Narrowed benchmark brackets, PPT converses, single-copy attenuation, and Gaussian no-go**: Verifies the exact narrowed benchmark ($\lambda = 0.5, m = 2, r = \operatorname{arctanh}(0.5), \varepsilon_2 = \sqrt{47/1728} \approx 0.16492142$): BESP03 gives $p_2 = 81/100 = 0.81$ while the universal PPT-negativity converse evaluates to $1$ ($\|\varphi_{0.5,2}^{T_A}\|_1 = 169/81 \approx 2.086420 < \|\varphi_{0.5}^{T_A}\|_1^2 = 3.24$), leaving the exact gap $[0.81, 1]$. Also verifies single-copy noiseless attenuation (`lam = 0.6 -> tanh r = 0.4`: `p = 0.852941, eps = 0.160000`), nontrivial universal PPT negativity bounds (`lam = 0.5, r = atanh(0.7), eps = 0.05`: `P_G^(1) <= 0.20456`, `P_G^(2) <= 0.57276`), and Giedke–Cirac Gaussian-input no-go (`||tau^{T_A}||_1 >= 3.07919 > e^{2r_0} = 2.33333`).
6. **Validator self-tests**: 2 positive and 3 negative `--check-json` cases (`fock_output` and `bs_cascade` modes).

Run the validator on a custom candidate JSON specification via:

```bash
python3 -B verify.py --check-json candidate.json
```
