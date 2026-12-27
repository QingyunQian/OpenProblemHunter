# PC-005004: Large-$N$ Matching of Current and Stress-Tensor Response in the 3d Critical $O(N)$ Superfluid

Complete analytical and high-precision matching of the parity-even conformal superfluid EFT current and stress-tensor response coefficients of the 3d critical $O(N)$ vector CFT in the large-charge superfluid regime ($Q/N \gg 1$), in the basis of Creminelli, Janssen, and Senatore (`arXiv:2207.14224`, Eqs. (34) and (66)) and cross-checked against Dondi and Sberveglieri (`arXiv:2409.06781`).

## Summary of Matched Coefficients

* **Leading order $O(N)$ (exact closed form):**
  * $c_1^{(N)} = \dfrac{N}{2\pi}$, $c_2^{(N)} = \dfrac{N}{48\pi}$, $c_3^{(N)} = 0$, $b^{(N)} = 0$, $d^{(N)} = 0$,
  * $c_4^{(N)} = \dfrac{N}{1920\pi}$, $c_5^{(N)} = \dfrac{N}{960\pi}$, $c_6^{(N)} = 0$ (round-sphere check: $c_4^{(N)} + \frac{1}{2} c_5^{(N)} = \frac{N}{960\pi}$).
* **Order $O(N^0)$ current-response coefficients (exact reduced integrals, 16+ verified digits):**
  * $c_1^{(0)} = +0.01685616075073677\dots$ ($c_1^{\text{DS},(0)} = +0.00280936012512279\dots$),
  * $b^{(0)} = +0.00685026461858984\dots$, $d^{(0)} = +0.00074096630255552\dots$ ($b^{(0)} + d^{(0)} = +0.00759123092114536\dots$),
  * $c_2^{(0)} = -0.00121579636562199\dots$ (matches `arXiv:2409.06781` cylinder value $-0.001215796(3)$ to all 7 digits),
  * $c_3^{(0)} = -0.00439001351428208\dots$ (verified with spread $3.29\times 10^{-18}$ across $r \in \{1/\sqrt{2}, 1, \sqrt{2}\}$).
* **Dispersive positivity inequalities (`arXiv:2207.14224` Eqs. (72)–(78)):** All seven bounds hold at every controlled order: at $O(N)$, $c_1 > 0$, $c_5 > 0$, and $4c_4 + 2c_5 + c_6 - 4(c_2+c_3)^2/c_1 = \frac{N}{1440\pi} > 0$ hold strictly while $d, b+d, c_6$ and the $\xi \to 1^-$ current bound saturate; at $O(N^0)$, $d^{(0)} > 0$, $b^{(0)}+d^{(0)} > 0$, and the critical $\xi \to 1^-$ bound $c_3^{(0)} \le \frac{1}{4}(b^{(0)}+d^{(0)})$ hold strictly with margin $+0.00628782\dots$.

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
