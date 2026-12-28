# PC-5004 · Large-N superfluid response with a matched Euclidean probe and corrected order-one c3

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** In the parity-even conformal superfluid EFT basis of Creminelli, Janssen, and Senatore (arXiv:2207.14224, Eqs. (34) and (66)) with Weyl-invariant metric g_hat = |partial chi - A|^2 g, we prove via exact 3d Weyl reduction, Seeley-DeWitt heat-kernel expansion, independent flat-space 1-loop current and stress-tensor correlators, and continuum-cut dispersive sum rules that all eight leading-order O(N) coefficients are:
c1^(N) = N/(2 pi), c2^(N) = N/(48 pi), c3^(N) = 0, b^(N) = 0, d^(N) = 0, c4^(N) = N/(1920 pi), c5^(N) = N/(960 pi), c6^(N) = 0,
reproducing the round-sphere NNLO combination c4^(N) + c5^(N)/2 = N/(960 pi) = -c4_DS^(N) of arXiv:2409.06781 identically. Under gauge-, diffeomorphism-, and Weyl-invariant minimal / mu=0 vacuum subtraction (zero finite local counterterms at mu=0 and background-T subtraction for subleading <TT>), we compute the exact order-N^0 current-response coefficients using a background-unitary two-component gauge probe and a local shift-invariant UV regulator Pi_reg(q) = Pi(q) + q^p/L^(p+1) (yielding the universal UV crossover boundary term Delta w2_UV(r) = -7(r^2+1)/(192 pi^3)):
c1^(0) = +0.01685616075073677..., b^(0) = +0.00685026461858984..., d^(0) = +0.00074096630255552..., c2^(0) = -0.00121579636562199... (matching the independent cylinder value -0.001215796(3) of arXiv:2409.06781 to all 7 digits), and c3^(0) ≈ −0.00201242129944448. The three nonstatic projections agree within 9.87 × 10⁻¹⁸. The order-one sum c2 + c3 is approximately −0.00322821766506647 and γ^(0) ≈ −0.02868518637 in the stated normalization. The order-one current positivity margin (b+d)/4 − c3 is approximately +0.00391022903. The leading stress margin remains N/(1440π).

Whole problem: exact leading-order O(N) matching of all independent parity-even current and stress-tensor response coefficients (c1, c2, c3, b, d, c4, c5, c6) in the basis of arXiv:2207.14224 Eqs. (34) and (66), explicit specification of the source contact-term subtraction convention, exact determination of the order-N^0 term c3^(0) (along with c1^(0), c2^(0), b^(0), d^(0)), and complete verification of all dispersive positivity inequalities at every controlled order.

[Creminelli, Janssen and Senatore, Eqs. (45)–(47)](https://arxiv.org/pdf/2207.14224) supply the independent two-point response used to check the corrected projection. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10956#issuecomment-8144957344).

[Proof](proof.md) · [Research log](log.md) · [Evidence](trace/)

Complete analytical and high-precision matching of the parity-even conformal superfluid EFT current and stress-tensor response coefficients of the 3d critical $O(N)$ vector CFT in the large-charge superfluid regime ($Q/N \gg 1$), in the basis of Creminelli, Janssen, and Senatore (`arXiv:2207.14224`, Eqs. (34) and (66)) and cross-checked against Dondi and Sberveglieri (`arXiv:2409.06781`).

## Summary of Matched Coefficients

* **Leading order $O(N)$ (exact closed form):**
  * $c_1^{(N)} = \dfrac{N}{2\pi}$, $c_2^{(N)} = \dfrac{N}{48\pi}$, $c_3^{(N)} = 0$, $b^{(N)} = 0$, $d^{(N)} = 0$,
  * $c_4^{(N)} = \dfrac{N}{1920\pi}$, $c_5^{(N)} = \dfrac{N}{960\pi}$, $c_6^{(N)} = 0$ (round-sphere check: $c_4^{(N)} + \frac{1}{2} c_5^{(N)} = \frac{N}{960\pi}$).
* **Order $O(N^0)$ current-response coefficients (exact reduced integrals, three nonstatic projections):**
  * $c_1^{(0)} = +0.01685616075073677\dots$ ($c_1^{\text{DS},(0)} = +0.00280936012512279\dots$),
  * $b^{(0)} = +0.00685026461858984\dots$, $d^{(0)} = +0.00074096630255552\dots$ ($b^{(0)} + d^{(0)} = +0.00759123092114536\dots$),
  * $c_2^{(0)} = -0.00121579636562199\dots$ (matches `arXiv:2409.06781` cylinder value $-0.001215796(3)$ to all 7 digits),
  * $c_3^{(0)} = -0.00201242129944448\dots$ (verified with spread $9.87\times 10^{-18}$ across $r \in \{1/\sqrt{2}, 1, \sqrt{2}\}$).
* **Dispersive positivity inequalities (`arXiv:2207.14224` Eqs. (72)–(78)):** All seven bounds hold at every controlled order: at $O(N)$, $c_1 > 0$, $c_5 > 0$, and $4c_4 + 2c_5 + c_6 - 4(c_2+c_3)^2/c_1 = \frac{N}{1440\pi} > 0$ hold strictly while $d, b+d, c_6$ and the $\xi \to 1^-$ current bound saturate; at $O(N^0)$, $d^{(0)} > 0$, $b^{(0)}+d^{(0)} > 0$, and the critical $\xi \to 1^-$ bound $c_3^{(0)} \le \frac{1}{4}(b^{(0)}+d^{(0)})$ hold strictly with margin $+0.00391023\dots$.

## Files

* `proof.md` — Complete self-contained derivation, source contact-term subtraction convention, UV regulator boundary-term theorem, and dispersive positivity tests.
* `verify_all.py` — Standalone Python (`sympy`, `mpmath`, `numpy`) verification suite covering all 7 stages.
* `verification_output.txt` — Complete archived verification transcript (`ALL 7 VERIFICATION STAGES PASSED WITH ZERO ERRORS`).
* `log.md` — Chronological derivation and verification log.
* `trace/session_trajectory_redacted.jsonl` — Redacted research trajectory.
* `SHA256SUMS` — SHA-256 checksums of all tracked files.

## Reproducing the Verification

```bash
python3 verify_all.py
```
