# Work Log — PC-90422 (Annealed Visibility Exponent & Integer-Moment Spectrum)

UTC date: 2026-12-24

## 1. Prior-Work Audit (Read-Only)
- Checked Physics Commons issue `#3274` (PC-90422, open problem), accepted solution `#3959` (Qian & Yu, commit `28f81ca`), and accepted solution `#3986` (DTitovAI, commit `095fd18192c85ef4a5386a4b28a56606a39b3d5f`).
- Read `#3986`'s `proof.md`, `geometry.md`, and `review.md` in full, and verified `#3959`'s `README.md`.
- Searched `OpenRSI-Foundation/physics-commons` for `90422`, `3274`, and `ising visibility`; confirmed no other submissions exist.
- Confirmed neither `#3959` nor `#3986` addresses annealed visibility $\mathbb{E}_E[V_L(E)]$, positive integer moments $\mathbb{E}_E[V_L(E)^p]$, the quenched–annealed gap, exponential non-self-averaging, spontaneous Wulff-droplet emergence under uniform sampling $E$, or lower-tail large deviations.
- Verified `#3986` `geometry.md` §1's terse localization statement is sound via GKS-II monotonicity when adding back the current-jump edges $\gamma \subset G_0 \subset G_1$.

## 2. Citation Verification
- Verified DOIs via Crossref API:
  - Onsager (1944): `10.1103/PhysRev.65.117`
  - Yang (1952): `10.1103/PhysRev.85.808`
  - Ioffe (1994): `10.1007/BF02186818`
  - Ioffe (1995): `10.1007/BF01192464`
  - Ioffe & Schonmann (1998): `10.1007/s002200050497` (caught and corrected a wrong suffix `050485` from an initial search snippet!)
- Verified HTTP 200 on `arXiv:2406.09232`, `arXiv:1003.6034`, `arXiv:math/0610636`, `arXiv:math/0303117`.

## 3. Derivation & Self-Corrections
- Derived Theorem 1 (exact $\Lambda_K(p)$ for all $p \in \mathbb{N}$ via $p$-replica expansion, Cauchy–Schwarz on $y$ and $E$, Maclaurin inequality, wrap-around-safe separated-box multi-replica Hoeffding bound, exact binomial identity, and generalized Hölder decoupling; lower bound via conditional hypergeometric event $\mathcal{E}_L$, exact Gibbs/KL variational identity, and exterior-projection product domination).
- Derived Theorem 1b extending Theorem 1 to arbitrary $\theta \in (0, 1)$ and fixed finite stochastic readout channels $W$ using exact affine representations of one-site factors on $\{\pm 1\}$.
- **Error caught & fixed during derivation (Theorem 2):** An initial attempt to bound $\Phi_p(t)$ from below on $[0, 1/2]$ and $[1/2, 1]$ by its secant chords reversed the convexity direction (since $\Phi_p$ is strictly convex, secant chords lie *above* $\Phi_p$!). Caught immediately against the low-temperature droplet example ($K = 10, a = 1/2, p = 1$: droplet cost $\approx 4.69 \ll 20$). Replaced by two exact elementary proofs:
  - Part 1 ($a \ge a_1^{(p)}(K)$): exact identity $\Phi_p(t) = a\log\frac{1+c}{1+c(2t-1)}$, inequality $\sqrt{2u}+\sqrt{2v}-1 \ge \sqrt{2(u+v)-1}$, and monotonicity of $y_0 \mapsto y_0^{-1/2}\log(1 + cy_0)$ on $(0, 1]$ for $c \in (0, 1)$.
  - Part 4 ($p\kappa_K \le \log 2$): exact inequality $g(u) = \sqrt{2u}-2u \ge 2u(\frac{1}{2}-u)$ (also caught and corrected an initial constant $2\sqrt{2}-2$ to the sharp constant $\frac{1}{2}$, which shifted the exact threshold to $p\kappa_K \le \log 2$!) and strict concavity of $z \mapsto z + \beta z(1-z) - \log(1+\beta z)/\log(1+\beta)$ on $[0, 1]$ for $\beta \in (0, \frac{1}{2}]$.
- **Other small fixes caught during write-up:**
  - Exceptional cutoff $C$ in Theorem 1 raised from $2p\tau_K + 1$ to $4p\tau_K + 2$ (in Theorem 1b: $(2p\tau_K + 1)/\min(\theta, 1-\theta)$) so that $C\lambda > 2p\tau_K \ge \Lambda_{K,\theta,W}(p)$.
  - Tightened low-temperature dual correlation bound from $2K - \log 4$ to $2K - \log 3$ (self-avoiding walk step branching factor $3$ after the first step).
  - Corrected low-temperature gap ratio for $a > 1$ to $(1+o(1))\frac{a}{\min\{a,1\}}\frac{\log K}{2K} \to 0$.
  - Adjusted Lemma 2.2 strict-majority margin to $m\delta_f L^2$ (keeping the factor $m$).
  - Added exact wrap-around-safe coloring with $B_R = (4R+5)^2$ colors in Lemma 2.4 for arbitrary odd $L$.
  - Sharpened Corollary 3 from $O_{a,K}(1)$ additive error to exact $+o(1)$ as $r \downarrow 0$ via $p = \lceil 2a/r \rceil$ and $\sqrt{\alpha}\,S_\varepsilon$.

## 4. Numerical Verification Fixes
- First run of `verify.py` hit `ZeroDivisionError` at $K = 5.0$ in IEEE float64 because $1 - m^2 \approx 1.7 \times 10^{-17}$ underflowed to `0.0`.
- Switched binomial identity test to `Decimal`; second run at 50 digits hit catastrophic cancellation at $K = 5.0, d = 6$ (since $(1 - m^2)^6 \approx 2.4 \times 10^{-102}$).
- Increased `Decimal` precision to 150 digits and re-ran `verify.py` on a remote Python 3.12 environment (`numpy` 2.4.3, `scipy` 1.17.1).
- Caught and fixed `K_3br(1)` decimal approximation (`0.474811` → `0.475095`, exact 150-digit value `0.475094919544...`, matching closed form `0.5 * arsinh((256/175)^(1/4))` to `4.32e-49`).
- Guarded `arg_lo > 0` in the `c = 1.0` boundary grid check of `verify.py` to remove the harmless `log(0)` warning and re-ran cleanly (`ALL VERIFICATION CHECKS PASSED`, zero warnings).
- Verified GitHub Markdown MathJax rendering on `README.md`, `proof.md`, and `issue.md` via `gh api markdown -f mode=gfm`; caught indented `$$` blocks inside lists and GFM emphasis eating multi-underscore inline `$...$` spans. Converted indented display blocks to indented `` ```math `` fences and inline math to GitHub's `$`...`$` form using a single-pass tokenizer, achieving `0` errors, `0` bad tags, `0` stray `$$`, and `0` stray `$` across all three files (`README.md`: 65 tags, `proof.md`: 1349 tags, `issue.md`: 79 tags).
