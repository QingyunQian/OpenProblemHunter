# PC-90282 — Complete Unconditional Refutation of the Four-Fifths Compactness Conjecture for Polytropic Self-Gravitating Photon Shells

Complete unconditional refutation (`Result: Solution`) of **Physics Commons PC-90282** ([GitHub Issue #2740](https://github.com/OpenRSI-Foundation/physics-commons/issues/2740)), settling Conjecture 1.1 of Andréasson, Fajman, and Thaller (*Ann. Henri Poincaré* **18** (2017), 681–705) in the negative.

## Main Result

Using an exact dimensionless scaling reduction of AFT (2017) Eqs. (2.12)–(2.19) to a 1-parameter 2D ODE in $(w(t), \xi(t))$ and rigorous outward-rounded `mpmath.iv` interval-arithmetic ODE enclosures (Picard–Lindelöf rough enclosures + Lohner-QR mean-value Taylor integration with exact dyadic steps and Leibniz alternating binomial–Beta series tails), we construct and rigorously certify **five explicit asymptotically flat isolated photon shells** obeying $\Gamma = \sup_{r > 0} \frac{2m(r)}{r} < \frac{4}{5}$:

| Counterexample | $(k, \ell)$ | Coupling $\kappa$ | $q = k+\ell+\frac{3}{2}$ | Certified $\Gamma = \sup_{r>0} \frac{2m(r)}{r}$ | Certified Gap $\frac{4}{5} - \Gamma$ | Certified $w(R_1) > \frac{2}{3}$ | Exterior Vacuum Gap $R_{\mathrm{re}}/R_1 > 1$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CE1 (Thm 1)** | $(0, -\frac{1}{2})$ | $9$ | $1$ | $[0.78584544,\; 0.78584611]$ | $\ge 0.01415389$ | $[0.69197011,\; 0.69197012]$ | $[1.0800121,\; 1.0800122]$ |
| **CE2a (Thm 2a)** | $(\frac{1}{4}, -\frac{1}{2})$ | $\frac{37}{2}$ | $\frac{5}{4}$ | $[0.79346617,\; 0.79358561]$ | $\ge 0.00641439$ | $[0.69693715,\; 0.69730377]$ | $[1.0967609,\; 1.0980119]$ |
| **CE2b (Thm 2b)** | $(\frac{1}{2}, -\frac{1}{2})$ | $\frac{71}{2}$ | $\frac{3}{2}$ | $[0.79918257,\; 0.79931132]$ | $\ge 0.00068868$ | $[0.69177703,\; 0.69197162]$ | $[1.0793684,\; 1.0800172]$ |
| **CE3 (Thm 3, strictly interior)** | $(\frac{1}{5}, -\frac{2}{5})$ | $\frac{39}{2}$ | $\frac{13}{10}$ | $[0.79533275,\; 0.79545281]$ | $\ge 0.00454719$ | $[0.69547582,\; 0.69567180]$ | $[1.0917950,\; 1.0924592]$ |
| **CE4 (Thm 4, AFT Fig. 3\*)** | $(0, -\frac{1}{10})$ | AFT Fig. 3\* | $\frac{7}{5}$ | $[0.79926509,\; 0.79939089]$ | $\ge 0.00060911$ | $[0.68815155,\; 0.68834531]$ | $[1.0673818,\; 1.0680177]$ |

Remarkably, **CE4** uses the exact parameters of AFT (2017)'s own starred cell `0.80*` in Figure 3 ($k = 0, \ell = -\frac{1}{10}, L_0 = \frac{1}{20}, y_0 = \frac{11}{50}, A = 1$), demonstrating that its true compactness lies strictly below $\frac{4}{5}$ and was masked by two-decimal rounding.

## Files

- `proof.md` — Complete self-contained mathematical proof, vacuum-matching proposition, interval-arithmetic validation lemmas, and Theorems 1–4.
- `verify_all.py` — Standalone zero-network verification suite (`python3 -I verify_all.py`, exit code 0 in ~39s).
- `verification_output.txt` — Recorded output of `python3 -I verify_all.py`.
- `log.md` — Chronological research log.
- `sources.md` — Verified primary sources opened and inspected.
- `trace/session_trajectory_redacted.jsonl` — Redacted solver trajectory.
- `SHA256SUMS` — SHA-256 checksums of all package files.

## Reproduction

```bash
python3 -I verify_all.py
```
