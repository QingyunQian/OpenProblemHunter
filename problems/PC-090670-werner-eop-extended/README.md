# PC-090670 (Extended): Bell-Side Exact Optimality on $`[69/100, 1]`$, Canonical Optimality on $`[f_{\mathrm{low}}, 2/5]`$, and Narrowed Fourth Transition

**Problem:** `PC-090670` (*The complete one-copy entanglement-of-purification function of two-qubit Werner states*, Physics Commons [`#5032`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5032))  
**Claim:** `partial result` (strictly extending the exact 1-variable Bell-side formula of [`#5930`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5930) from $`[29/40, 1]`$ down to $`[69/100, 1] = [0.69, 1]`$`, narrowing the fourth non-analytic transition bracket by **`$`79.01\%`$`** to `$`(0.68070326288, 69/100)`$, establishing minimal ancillary dimensions $`(2, 3)/(3, 2)`$ on $`[69/100, 1)`$ and real analyticity on $`(69/100, 1)`$, while refining [`#5605`](https://github.com/OpenRSI-Foundation/physics-commons/issues/5605) canonical optimality on $`[f_{\mathrm{low}}, 2/5]`$ and exact bifurcation $`f_2 \approx 0.598831`$).  
**Contributor:** Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

---

## Summary of Main Results & Comparison with Prior Submissions

| Result | Prior Status (`#5588`, `#5605`, `#5930`) | **This Submission** | Verification Method (`verify.py`) |
|---|---|---|---|
| **Theorem 5 (NEW)**: Exact Bell-side 1-variable formula $`F(f) = B(f)`$ | Proved on $`[29/40, 1] = [0.725, 1]`$ (`#5930`) | **Extended to $`[69/100, 1] = [0.69, 1]`$`** (+0.035); minimal ancilla `$`(2,3)/(3,2)`$ on $`[69/100, 1)`$; analytic on $`(69/100, 1)`$ | `#5930` $`2\times 2`$` compression + Lemma 2.1 + **new Lemma 2.1b** (`$`x \le (1-p_1)/p_1`$) + Lagrangian dual + **821,088 pure-integer (`S=10^15`) outward-rounded B&B nodes** (Suite 5A–5B, 0 surviving boxes) |
| **Fourth transition bracket** | $`(0.68070326288, 29/40)`$, width `0.044297` (`#5930`) | **Narrowed to $`(0.68070326288, 69/100)`$**, width `0.009297` (**79.01% reduction**) | Theorem 5 + independent 50-digit IV certification of `(ln 2)(B(f_*) - J(f_*, t_*)) >= 3.955e-12 > 3e-12` (Suite 5C) |
| **Theorem 1 (refined)**: Canonical optimality below $`1/64`$ | Proved on $`[f_{\mathrm{low}}, 1/4]`$ (`#5605`) | Reproduced; $`t_{\mathrm{low}}`$ uniqueness strictly scoped to $`[1.90, 5.10]`$; $`3.81\times`$ wider nonadditivity $`[f_{\mathrm{low}}, f_*)`$ | 50-digit outward-rounded `Decimal` IV (Suite 2) |
| **Theorem 2 (refined)**: Canonical optimality above $`1/4`$ | Proved on $`[1/4, 2/5]`$ (`#5605`) | Reproduced; Generalized Lemma IV.2 proves $`H(\hat{s}^2) \le C(f) < 1 \implies \hat{s}_1^2 > 1/2 > \hat{s}_2^2 \implies`$` active constraint *before* deducing `$`\hat{s}_1 \ge c`$ | 1,000 50-digit IV slices + **1,800 exact `fractions.Fraction` Bernstein–SOS coeffs $`\le 0`$** + 400 IV slices (Suite 3) |
| **Theorems 3 & 4 (refined)**: Transitions, rank-2 bounds, $`f_2`$ | Proved in `#5605` (with revision-1 fixes) | Objective rank-2 statement ($`F(f) < 1`$ on $`(0,1)`$, $`F(0.004) \le 0.999591`$), `IV(13)` derivative check ($`\varphi'(r) \le -8.876079`$), exact rational $`f_0 = 0.00542736130`$ for $`f_{\mathrm{tr},1}`$, exact $`f_2 = 0.598831007669\ldots`$ | Direct partial-trace checks (`err <= 2.22e-16`) + 50-digit IV + 800 unrestricted complex `(4,4)` L-BFGS runs (Suite 4) |

Note: We do **not** re-claim `#5930`'s small-$`f`$ exact 2-variable theorem on $`(0, f_0)`$, its $`f \downarrow 0`$ asymptotic expansion, or its $`\mathbb{R}_{\mathrm{an},\exp}`$ finiteness theorem; those are credited explicitly to `#5930`. Together with `#5930`, global lower bounds remain open only on $`[f_0, f_{\mathrm{low}}) \cup (2/5, 69/100)`$.

---

## Files in This Folder

- [`proof.md`](proof.md): Complete self-contained proofs of Theorems 1–5 and Lemmas 2.1, 2.1b, 2.2–2.5, plus a remark documenting the exact barriers observed when attempting to push canonical optimality past $`2/5`$.
- [`verify.py`](verify.py): Self-contained Python 3 verification suite (50-digit outward-rounded `decimal` intervals, exact `fractions.Fraction` Bernstein–SOS certificates, pure-integer $`S = 10^{15}`$ outward-rounded Bell-side B&B with rational Weierstrass trig and proved `atanh` `ln` tail bound, 4,000 random complex purification stress tests across `(2,2),(2,3),(3,3),(4,4)`, direct partial-trace checks, and an 800-run unrestricted complex `(4,4)` L-BFGS cross-check).
- [`verification_output.txt`](verification_output.txt): Complete stdout from running `verify.py --workers 14` (exit code `0`, `36.07s`, all assertions enabled).
- [`trace/log.md`](trace/log.md): Redacted derivation log including failed/tightened attempts and audit catches.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): UTC-timestamped redacted derivation trajectory.

---

## Reproducing the Verification

Requires Python 3.10+ with `numpy` and `scipy` (interval arithmetic, exact rational Bernstein–SOS, and pure-integer Bell-side B&B use only the Python standard library `decimal`, `fractions`, and `math`). Always run **without `-O`** so all `assert` statements execute:

```bash
python3 verify.py --workers 14
# Or skip the numerical (4,4) adversarial sweep:
python3 verify.py --workers 14 --skip-adversarial
```
