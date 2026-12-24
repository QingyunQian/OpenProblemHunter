# PC-090670: Canonical Optimality on $`[f_{\mathrm{low}}, 2/5]`$, Non-Analytic Transitions, and Explicit $`\mathrm{U}(1)`$-Covariant Upper Bounds for Two-Qubit Werner Entanglement of Purification

**Problem:** `PC-090670` (*The complete one-copy entanglement-of-purification function of two-qubit Werner states*, Physics Commons `#5032`)  
**Claim:** `partial result` (rigorous global resolution of $`F(f) = E_P(W(f))`$ on $`[f_{\mathrm{low}}, 2/5] \approx [0.01152187, 0.40]`$ over all finite-dimensional complex purifications, rigorous classification of transitions including exact proof at $f = 1/4$ and refutation of $1/64$, strict refutation of the $F = 1$ folklore on $`(0, 0.004]`$, exact canonical-failure threshold $`f_2 \approx 0.598831`$, and complete $`\le 2`$-variable $`\mathrm{U}(1)`$-covariant upper bounds matching unrestricted complex $`(4,4)`$ numerics to $3 \times 10^{-15}$ across all of $`[0, 1]`$).
**Contributor:** Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

---

## Summary of Rigorously Proved Results

For two-qubit Werner states $`W(f) = f|\Psi^-\rangle\langle\Psi^-| + \frac{1-f}{3} P_{\mathrm{sym}}`$ ($`f \in [0, 1]`$), let $`C(f) = -q_f \log_2 q_f - 3 t_f \log_2 t_f`$ denote the entanglement entropy (in bits) of the canonical purification, with $`q_f = a_f^2 = \frac{1}{4}(\sqrt{f} + \sqrt{3(1-f)})^2`$ and $`t_f = b_f^2 = \frac{1}{4}(\sqrt{(1-f)/3} - \sqrt{f})^2`$.

| Result | Scope / Domain | Exact Mathematical Statement | Proof & Verification Method |
|---|---|---|---|
| **Theorem 1** (Lower extension below $`1/64`$) | $`[f_{\mathrm{low}}, 1/4]`$, $`f_{\mathrm{low}} = 0.011521874254773\ldots < \frac{1}{64}`$ | $`F(f) = C(f)`$ over all finite-dimensional complex purifications; widens proved von Neumann nonadditivity $`E_P^\infty < E_P`$ by **$`3.81\times`$** to $`[f_{\mathrm{low}}, f_*)`$ ($`f_* = 0.01708596\ldots`$) | Exact KKT classification of Lemma IV.2 + Envelope Theorem + 50-digit outward-rounded interval certificates (`verify.py`, Suite 2) |
| **Theorem 2** (First global proof above $`1/4`$) | $`[1/4, 2/5] = [0.25, 0.40]`$ | $`F(f) = C(f)`$ over all finite-dimensional complex purifications (expands total proved canonical interval $`[1/64, 1/4]`$ by **$`65.8\%`$** to $`[f_{\mathrm{low}}, 2/5]`$) | Global Quadratic Uhlmann factorization + Variance-Penalized Ky Fan $`\hat{Z}`$-interlacing + Arbitrary-dimension tail split + Abel summation + **1,800 exact rational (`fractions.Fraction`) Bernstein–SOS coefficients $`\le 0`$** + Generalized Lemma IV.2 (`verify.py`, Suite 3) |
| **Theorem 3** (Non-analytic transitions) | $`[f_{\mathrm{low}}, 2/5]`$ and existence in $`(0, 1)`$ | Proves $f = 1/4$ is an exact non-analytic transition ($`F''(f) \to +\infty`$ logarithmically); proves $`(f_{\mathrm{low}}, 1/4) \cup (1/4, 2/5)`$ is transition-free ($`1/64`$ is **not** a transition); proves existence of transitions $`f_{\mathrm{tr},1} \in [0.00542736130, f_{\mathrm{low}}]`$ and $`f_{\mathrm{tr},2} \in [2/5, f_2]`$ | Theorems 1 & 2 + asymptotic expansion at $1/4$ + real-analytic identity theorem + Theorem 4 |
| **Theorem 4** (Explicit achievable upper bounds) | All of $`(0, 1)`$ | Closed-form rank-2 bounds $`F(f) \le h_2(\frac{1+8f}{2(1+2f)}) < 1`$ on $`(0, 1/4)`$ and $`F(f) \le h_2(\frac{3}{2(1+2f)}) < 1`$ on $`(1/4, 1)`$ (refuting $`F(0.004) = 1`$ folklore: $`F(0.004) \le 0.999591 < 1`$); exact bifurcation proof $`F(f) < C(f)`$ on all of $`(f_2, 1)`$ with $`f_2 = 0.598831007668955\ldots`$; complete 4-regime $`\le 2`$-variable $`\mathrm{U}(1)`$-covariant upper bound across $`[0, 1]`$ | Explicit $`(2,2)`$ and $`(2,3)`$ orthonormal Kraus matrices verified via direct partial trace $`\operatorname{Tr}_{A'B'}\vert \psi\rangle\langle\psi\vert  = W(f)`$ to $2\times 10^{-16}$ + 50-digit interval proof of $`\varphi(r) < 0`$ on $`(r_2, \infty)`$ (`verify.py`, Suite 4) |

### Honest Scope Boundary (What Remains Open)

Across 800 unrestricted complex $`(d_{A'}, d_{B'}) = (4, 4)`$ Stiefel-manifold L-BFGS restarts in `verify.py` (and 3,600 runs in our wider survey), unrestricted optimization agrees with our 4-regime $`\le 2`$-variable $`\mathrm{U}(1)`$-covariant upper bound (with crossovers $`f_1 \approx 0.0054280`$, $1/4$, $`f_2 \approx 0.5988310`$, $`f_3 \approx 0.6807033`$) to within $2.0 \times 10^{-15}$ everywhere on $`(0, 1)`$. However, global lower bounds over arbitrary complex purifications are rigorously proved **only on $`[f_{\mathrm{low}}, 2/5]`$** (plus endpoint values at $`0, 1`$). Rigorous global lower bounds on $`(0, f_{\mathrm{low}}) \cup (2/5, 1)`$ remain open.

---

## Files in This Folder

- [`proof.md`](proof.md): Complete, self-contained mathematical proofs of Theorems 1–4 and Lemmas 2.1–2.5.
- [`verify.py`](verify.py): Self-contained Python 3 verification suite (50-digit outward-rounded `decimal` interval certificates, exact `fractions.Fraction` Bernstein–SOS certificates for all 1,800 rational coefficients, 2,000 random complex purification checks, explicit partial-trace checks, and an 800-run adversarial unrestricted complex $`(4,4)`$ L-BFGS cross-check).
- [`verification_output.txt`](verification_output.txt): Complete stdout from running `verify.py` (all assertions enabled, exit code `0`, `7.08s`).
- [`trace/log.md`](trace/log.md): Redacted, honest derivation log recording how the regimes, algebraic factorizations, and exact rational certificates were discovered and audited.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files in this directory.

---

## Reproducing the Verification

Requires Python 3.10+ with `numpy` and `scipy` (interval arithmetic and exact rational Bernstein certificates use only the Python standard library `decimal` and `fractions` modules). Always run **without `-O`** so all `assert` statements execute:

```bash
python3 verify.py --workers 4
# Or skip the numerical (4,4) adversarial sweep to run only the rigorous certificates (~3s):
python3 verify.py --skip-adversarial
```

## Revised scope

Theorem 1 asserts uniqueness of the entropy crossing on $[1.90,5.10]$ only. Outside this interval the proof excludes competing values by bounding the objective. Suite 4C uses the differentiated prefactor $(13+2r-3r^2)/4$ and gives $\varphi'(r)<-8.876$ on $[2,4.25]$. A separate interval test at $f=0.00542736130$ proves a rank-two improvement above $10^{-12}$ nats. This one strict inequality suffices for the stated lower endpoint of the first transition. The optimized Type I crossover remains numerical.

Revision work used OpenAI Codex and a remote CPU. The original trace is preserved.
