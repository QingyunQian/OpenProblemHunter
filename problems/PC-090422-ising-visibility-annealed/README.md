# Exact Annealed Visibility Exponent, Integer-Moment Spectrum, and Quenched–Annealed Phase Diagram for a Sparsely Inaccessible Ising Record

**Author:** Qingyun Qian  
**Problem:** [PC-90422](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90422) (proposal [#3274](https://github.com/OpenRSI-Foundation/physics-commons/issues/3274))

This directory contains a complete analytic proof and independent finite-torus / high-precision numerical verification of the **annealed interference visibility exponent**, the **full positive integer-moment (multifractal) spectrum**, the **exact quenched–annealed phase diagram and exponential non-self-averaging window**, the **low-temperature / high-moment Wulff-droplet regime**, and the **exact small-$`r`$ lower-tail large-deviation rate asymptotic** directly on the exact odd-torus 2D Ising model of `#3274`.

## Relation to Prior Solutions

- **[Issue #3959](https://github.com/OpenRSI-Foundation/physics-commons/issues/3959) (Qian & Yu)** proved the original quenched conjecture of `#3274`: $`-L^{-1}\log V_L(E) \to \min\{a\kappa_K, 2\tau_K\}`$ in probability over uniform $E$ of size $`\lfloor aL \rfloor`$.
- **[Issue #3986](https://github.com/OpenRSI-Foundation/physics-commons/issues/3986) (Titov)** extended `#3959` to tilted overlaps $`\theta \in (0, 1)`$, bounded piecewise-constant spatial sampling intensities $w$, fixed finite stochastic readout channels $W$, and almost sure convergence for deterministic cell counts.

Neither `#3959` nor `#3986` studies $`\mathbb{E}_E[V_L(E)]`$, higher moments $`\mathbb{E}_E[V_L(E)^p]`$, the quenched–annealed gap, non-self-averaging of $`V_L(E)`$, spontaneous Wulff-droplet emergence under uniform sampling $E$, or lower-tail large deviations. This submission is a **dependent extension** building on the directional contour/FK inputs of `#3959` and `#3986` (with an explicit GKS-II justification recorded in Lemma 2.1 of [proof.md](proof.md)), making no claim to the prior quenched results.

## Summary of Results

On the odd $`L \times L`$ square torus at finite $`K > K_c = \frac{1}{2}\log(1 + \sqrt{2})`$, with $E$ uniform of size $`\lfloor aL \rfloor`$ ($a > 0$), $`m = m_*(K) = [1 - \sinh^{-4}(2K)]^{1/8}`$, $`\kappa_K = -\frac{1}{2}\log(1 - m^2)`$, and $`\tau_K = 2K + \log\tanh K`$:

1. **Theorem 1 (Exact Annealed Visibility Exponent and Integer-Moment Spectrum):** For every integer $`p \ge 1`$,

   ```math
   \lim_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \mathbb{E}_E\big[V_L(E)^p\big]\right) = \Lambda_K(p) := \inf_{(f,g) \in \mathcal{A}} \left[\frac{p}{2}\big(P(f) + P(g)\big) - a\log\!\big(|\{f = g\}| + |\{f \neq g\}|\,e^{-p\kappa_K}\big)\right],
   ```

   where $`\mathcal{A}`$ consists of polygonal partitions $`f, g : \mathbb{T} \to \{\pm 1\}`$ with $`|\{f = +1\}| \ge \frac{1}{2}`$ and $`|\{g = -1\}| \ge \frac{1}{2}`$, and $P$ is the anisotropic perimeter in the dual inverse correlation norm $`\xi`$. At $p = 1$, $`I_K^{\mathrm{ann}}(a) := \Lambda_K(1)`$ gives the exact average-case phase-identification bias $`\mathbb{E}_E[p_{\mathrm{success}}(E)] = \frac{1}{2}(1 + \mathbb{E}_E[V_L(E)])`$.
2. **Theorem 1b (Tilted Overlap and Channel Extension):** Exact analogous formula $`\Lambda_{K,\theta,W}(p)`$ for every $`\theta \in (0, 1)`$, fixed finite stochastic readout channel $W$, and integer $`p \ge 1`$.
3. **Theorem 2 (Exact Quenched–Annealed Phase Diagram & Non-Self-Averaging):** With $`a_0^{(p)}(K) = p\tau_K / \log\frac{1+e^{p\kappa_K}}{2}`$, $`a^*(K) = 2\tau_K/\kappa_K`$, and $`a_1^{(p)}(K) = p\tau_K / \log\frac{2}{1+e^{-p\kappa_K}}`$ satisfying $`0 < a_0^{(p)}(K) < a^*(K) < a_1^{(p)}(K)`$:
   - Exact coexistence threshold: $`\Lambda_K(p) = 2p\tau_K`$ for $`a \ge a_1^{(p)}(K)`$, and strictly smaller for $`a < a_1^{(p)}(K)`$.
   - Exact pure-phase equality $`\Lambda_K(p) = pa\kappa_K`$ for $`0 < a \le a_{\mathrm{low}}^{(p)}(K)`$ with explicit $`a_{\mathrm{low}}^{(p)}(K) > 0`$.
   - Universal strict gap $`\Lambda_K(p) < p I_K(a)`$ on $`(a_0^{(p)}(K), a_1^{(p)}(K))`$, and exponential non-self-averaging $`\mathrm{Var}_E(V_L(E))/(\mathbb{E}_E[V_L(E)])^2 = \exp(L[2\Lambda_K(1) - \Lambda_K(2) + o(1)]) \to \infty`$ unconditionally across $`[a_1^{(1)}(K), a_1^{(2)}(K))`$ (even where $`I_K^{\mathrm{ann}}(a) = I_K(a) = 2\tau_K`$).
   - Exact three-branch closed form $`\Lambda_K(p) = \min\{pa\kappa_K, p\tau_K + a\log\frac{2}{1+e^{-p\kappa_K}}, 2p\tau_K\}`$ whenever $`p\kappa_K \le \log 2`$ (for $p = 1$: all $`K \in (K_c, K_{\mathrm{3br}}(1)]`$, where $`K_{\mathrm{3br}}(1) = \frac{1}{2}\operatorname{arsinh}((256/175)^{1/4})`$).
   - Low-temperature and high-moment Wulff-droplet asymptotics: $`\Lambda_K(p) = 2a(1 + \log\frac{p\tau_K}{a}) + O(a/K)`$ as $`K \to \infty`$ (unbounded gap ratio $`I_K^{\mathrm{ann}}(a)/I_K(a) \to 0`$) and $`\Lambda_K(p) = 2a\log p + O_{a,K}(1)`$ as $`p \to \infty`$.
4. **Corollary 3 (Lower-Tail Rate Asymptotic):** Exact Markov moment lower bound for all $`r \in (0, I_K(a))`$, and exact small-$`r`$ asymptotic $`-L^{-1}\log\Pr_E[V_L(E) \ge e^{-rL}] = 2a\log\frac{w_K}{2r} + o(1)`$ as $`r \downarrow 0`$ (where $`w_K = \inf\{P(S) : S \subset \mathbb{R}^2,\ |S| = 1\}`$).

## Files

- [proof.md](proof.md) — Complete analytic proof of Theorems 1, 1b, 2 and Corollary 3, plus Lemmas 2.1–2.5.
- [verify.py](verify.py) — Exact $`3 \times 3`$ torus enumeration, algebraic identity checks, and 150-digit `Decimal` / grid verifications of Theorem 2 and Corollary 3.
- [verification_output.txt](verification_output.txt) — Recorded output of `python3 -IB verify.py`.
- [trace/log.md](trace/log.md) — Concise work log documenting prior-work audit, derivation, error caught and fixed, and verification.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Redacted UTC-timestamped session record.

## Reproduction

```bash
python3 -IB verify.py
```

Requires Python 3.12 with `numpy` and `scipy`. The exact $`3 \times 3`$ enumeration and high-precision checks are diagnostics and are not extrapolated to prove any thermodynamic limit.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
