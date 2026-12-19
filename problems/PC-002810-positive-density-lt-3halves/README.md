# PC-002810: Semiclassical Optimality of Positive-Density Lieb–Thirring Constants for $\gamma \ge 3/2$

Complete proof of the main conjecture of Physics Commons problem **PC-002810** (submitted as `partial result` because the complementary sub-critical regime $1 \le \gamma < 3/2, d \ge 2$ subsumes the open zero-density Lieb–Thirring conjecture):

1. **Theorem 1 ($\gamma \ge 3/2$, all $d \ge 1$):** For every $d \ge 1$, $\mu > 0$, $\gamma \ge 3/2$, and real $V \in L^2(\mathbb{R}^d) \cap L^{\gamma + d/2}(\mathbb{R}^d)$,
   $$R_\gamma(\mu, V) \le L^{\mathrm{cl}}_{\gamma,d}\int_{\mathbb{R}^d}\bigl[(\mu - V)_+^p - \mu^p + p\mu^{p-1} V\bigr]\,dx, \qquad L'_{\gamma,d} = L^{\mathrm{cl}}_{\gamma,d} = (2\pi)^{-d}\int_{|\xi|<1}(1-|\xi|^2)^\gamma\,d\xi.$$
   Proved via (i) positive-density Aizenman–Lieb Beta convolution lifting, (ii) a non-commutative matrix truncation lemma reducing arbitrary $M(x) = A_0 + W(x)$ to $\widetilde{M}(x) \le \mu I$, (iii) a multi-channel positive-density Buslaev–Faddeev–Zakharov trace formula via Jost–Pais and Wronskian flux conservation, and (iv) Laptev–Weidl dimension induction with Galerkin ($M \to \infty$), finite-speed-of-propagation convex mollification ($L \to \infty$), and $L^2 \cap L^p$ density extension. Also yields the sharp $d = 1$ bound for all $\gamma \ge 3/2$ with zero logarithmic correction.
2. **Theorem 2 ($1 \le \gamma < 3/2$ structure & sharp $d = 1$ threshold):** Proves $L'_{\gamma,d}/L^{\mathrm{cl}}_{\gamma,d}$ is non-increasing in $\gamma \ge 1$, $L'_{\gamma,d} \ge L_{\gamma,d} \ge L^{\mathrm{cl}}_{\gamma,d}$, and the exact $d = 1$ Lindhard ratio $\Phi_{\gamma,1}(2\sqrt{\mu};\mu)/\Phi_{\gamma,1}(0;\mu) = \frac{1}{2(\gamma-1)} > 1$ for $1 < \gamma < 3/2$.

## Contents

- `proof.md` — Complete mathematical proof (Lemmas 1–3, Theorems 1–2), verification tables, and API-verified references.
- `verify_all.py` — Independent 7-suite parallel symbolic (SymPy) and high-precision numerical (NumPy/SciPy) verification script.
- `verification_output.txt` — Verbatim output of `python3 -W error -B verify_all.py` (all 7 suites passing, exit code `0`, zero warnings).
- `log.md` — Research log documenting literature review, proof discovery, numerical checks, and verification history.
- `trace/session_trajectory_redacted.jsonl` — Redacted chronological trajectory of the derivation and verification process.
- `SHA256SUMS` — SHA-256 checksums for all 6 files above.

## Reproduction

Requires Python 3 with `numpy`, `scipy`, and `sympy`:

```bash
python3 -W error -B verify_all.py
shasum -a 256 -c SHA256SUMS
```

Runs all 7 verification suites in parallel via `concurrent.futures.ProcessPoolExecutor` and exits `0` with `ALL 7 VERIFICATION SUITES PASSED!`.
