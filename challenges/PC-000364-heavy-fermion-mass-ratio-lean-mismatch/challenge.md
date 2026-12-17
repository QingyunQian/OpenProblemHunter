# [Challenge] PC-364: Registered Lean statement inverts the mass ratio to `m_imp/m_f >= 2` (`alpha <= 1/2`), trivializing `L4` to `maxFermions = 1` outside the cluster-binding regime

### Problem

PC-364

### Challenge type

Statement is ambiguous or differs from its source

### Description

`PC-364` poses the open few-body problem in terms of the **fermion-to-impurity mass ratio** $\alpha = m_f / m_{\mathrm{imp}}$ across the heavy-fermion, light-impurity universal non-Efimovian domain ($0 < \alpha < \alpha_c(4,1) = 13.279(2)$, specifically the cluster-binding regime where universal $2+1$ trimers, $3+1$ tetramers, and $4+1$ pentamers bind above $\alpha = 8.173$, $8.862$, and $9.672$, citing Kartavtsev–Malykh 2007 and Bazak–Petrov 2017 `arXiv:1612.09341`). Yet the registered V1 `Lean statement` target (`exists_uniform_vacuum_cluster_bound`, labeled `checker: "Lean statement"` rather than `"checker for a scoped milestone"`) switches to Moser & Seiringer's (`arXiv:1609.08342`, Eq. (2.2)) **reciprocal mass ratio** `mass = m_imp / m_f = 1 / α` and restricts the universal quantifier solely to **`2 ≤ mass`** — i.e., **$\alpha = m_f / m_{\mathrm{imp}} \le 1/2$**:

```lean
theorem exists_uniform_vacuum_cluster_bound :
    ∃ maxFermions : ℕ, ∀ mass : ℝ, 2 ≤ mass →
      ∀ n : ℕ, maxFermions < n + 1 → ¬ FermiImpurity.HasEnergyBelowBreakup mass n
```

On the heavy-impurity half-line $m_{\mathrm{imp}}/m_f \ge 2$ ($\alpha \le 1/2$), **no $(N+1)$-body cluster with $N \ge 2$ even exists**: the $2+1$ trimer threshold $\alpha = 8.173$ corresponds to $m_{\mathrm{imp}}/m_f = 0.12235$ (more than **$16.35\times$** below `mass = 2`), the $4+1$ pentamer threshold $\alpha = 9.672$ corresponds to $m_{\mathrm{imp}}/m_f = 0.10339$ (**$19.34\times$** below `mass = 2`), and Moser & Seiringer (`arXiv:1609.08342`, *Commun. Math. Phys.* 356, 329–355 (2017)) already proved $N$-independent stability of the contact quadratic form down to $m^* \approx 0.36$ ($5.56\times$ below `mass = 2`). As verified symbolically in `verify.py`, an elementary odd/even kernel decomposition proves `chargeForm >= 0` for all $m \ge 2$, $\eta \ge 1$, and all $n \ge 1$ with a large constant margin ($2\pi^2 - 27\pi/16 \approx 14.44 > 0$), forcing the trivial dimer cap `maxFermions = 1` across the entire registered Lean domain.

This mismatch has already triggered a live scoring anomaly: accepted submission `#616` (which transparently declared `Claim: partial result`) proved `maxFermions = 1` on `2 ≤ mass` and received the full **`L4` (`level: "A"`, `score: 1`, `accepted 1/1: ['exists_uniform_vacuum_cluster_bound']`, `Machine-verified`)** verdict, while `PC-364`'s actual heavy-fermion open question remains completely untouched (`status: "open"`, unmodified `still_open`).

Please either (a) reclassify the current `2 ≤ mass` Lean target as a **scoped heavy-impurity milestone** (changing `checker` from `"Lean statement"` to `"checker for a scoped milestone"`, capping `2 ≤ mass` below `L4`, and documenting `mass = m_imp / m_f = 1/α` explicitly), OR (b) replace the registered `Lean statement` domain `2 ≤ mass` with the actual heavy-fermion non-Efimovian mass-ratio interval (e.g. `1 / α_c(4,1) < mass`, or any stated subinterval intersecting the cluster-binding window $0.0753 < m_{\mathrm{imp}}/m_f < 0.1224$, i.e. $8.173 < \alpha < 13.279$). Suggested minimal replacement wording for the checker scope note and `still_open`:

> **Checker scope note (revised):** "The currently registered Lean theorem `exists_uniform_vacuum_cluster_bound` uses the reciprocal mass variable `mass = m_imp / m_f = 1/α` of Moser & Seiringer (`arXiv:1609.08342`) and quantifies only over the heavy-impurity regime `2 ≤ mass` (`α ≤ 1/2`), where no $N \ge 2$ clusters bind and `maxFermions = 1` is settled by accepted submission `#616`. It should be labeled a scoped milestone rather than the full problem target."
>
> **Still open (revised):** "For heavy identical spin-polarized fermions of mass $m_f$ interacting via a zero-range s-wave Bethe–Peierls contact condition ($a > 0$) with a lighter distinguishable impurity of mass $m_{\mathrm{imp}}$ in the universal non-Efimovian heavy-fermion domain (in particular the cluster-binding regime $8.173 < \alpha = m_f/m_{\mathrm{imp}} < \alpha_c(4,1) = 13.279(2)$, equivalently $0.0753 < m_{\mathrm{imp}}/m_f < 0.1224$, beyond `#616`'s heavy-impurity bound `maxFermions = 1` for $m_{\mathrm{imp}}/m_f \ge 2$), prove or disprove the existence of a finite cluster-size cap $N_{\max}(\alpha) < \infty$ (and a uniform cap across the non-Efimovian domain) in vacuum and in a zero-temperature Fermi sea."

This correction preserves the original catalog problem statement, keeps accepted submission `#616`'s `Machine-verified` Grade-B credit intact as a valid heavy-impurity partial result, and ensures `L4` cannot be triggered without entering the actual non-Efimovian cluster-binding regime.

### Evidence and references

#### 1. Symbolic and quantitative verification (`verify.py`)

1. **Exact mass-ratio inversion in `FermiImpurity.kinetic`:** For $n$ spin-polarized fermions of mass $m_f = 1$ with momenta $q_1, \dots, q_n \in \mathbb{R}^3$ and one impurity of mass $m = m_{\mathrm{imp}}/m_f = 1/\alpha$ carrying momentum $-\sum_{i=1}^n q_i$, multiplying the physical relative kinetic energy $T_{\mathrm{phys}} = \frac{1}{2}\sum_{i=1}^n |q_i|^2 + \frac{1}{2m}|\sum_{i=1}^n q_i|^2$ by $2\mu = \frac{2m}{m+1}$ yields identically
   $$2\mu\, T_{\mathrm{phys}} = \frac{m}{m+1}\sum_{i=1}^n |q_i|^2 + \frac{1}{m+1}\left|\sum_{i=1}^n q_i\right|^2,$$
   matching `FermiImpurity.kinetic` (reproduced verbatim in `#616`'s `submission/Solution.lean`, lines 44–47, explicitly commented *"The mass variable is the impurity mass divided by the fermion mass"*) and Moser & Seiringer (`arXiv:1609.08342`, Eq. (2.2)). In terms of `PC-364`'s parameter $\alpha = m_f / m_{\mathrm{imp}}$, this equals $\frac{1}{1+\alpha}\sum |q_i|^2 + \frac{\alpha}{1+\alpha}|\sum q_i|^2$, so `2 ≤ mass` is literally **$\alpha \le 1/2$**.
2. **Triviality of `maxFermions = 1` on `2 ≤ mass`:** For $n = 0$ ($1+1$ dimer), `chargeForm(m, η, 1) = 2π²(√η - 1) ≥ 0 ⇔ η ≥ 1`. For $n \ge 1$ and $\eta \ge 1$, exact square completion with $\lambda = \frac{2}{m+1}$, $a = \frac{1}{m+2}$, $u = s + a k$, $v = t + a k$, $C = \eta + \frac{m}{m+1}(S_r + a|k|^2)$ gives the exchange denominator $|u|^2 + |v|^2 + C + \lambda u\cdot v$ and diagonal weight $2\pi^2\sqrt{d}$ with $d = C + \frac{m(m+2)}{(m+1)^2}|u|^2$ (verified identically in SymPy). On $m \ge 2$, $\lambda \le \frac{2}{3}$ gives $\frac{\lambda}{1 - \lambda^2/4} \le \frac{3}{4}$ and the exact centered-ball radial envelope integral $4\pi\left(\int_0^{\sqrt{A/3}} \frac{3\sqrt{3}}{16 A^{3/2}}\,dr + \int_{\sqrt{A/3}}^\infty \frac{r}{(A+r^2)^2}\,dr\right) = \frac{9\pi}{4A}$, bounding the odd-kernel row weight by $\frac{27\pi}{16} \approx 5.301438 < 2\pi^2 \approx 19.739209$ (margin $> 14.43$). Since the even kernel is positive semidefinite, `chargeForm >= 0` holds for every $n \ge 1$, $\eta \ge 1$, and $m \ge 2$, forcing `maxFermions = 1`.
3. **Complete exclusion of all physical $N \ge 2$ cluster thresholds (`arXiv:1612.09341`):**
   - $2+1$ trimer binding: $\alpha = 8.173 \iff m = 0.12235$ ($16.35\times$ below $m = 2$).
   - $3+1$ tetramer binding: $\alpha = 8.862 \iff m = 0.11284$ ($17.72\times$ below $m = 2$).
   - $4+1$ pentamer binding: $\alpha = 9.672 \iff m = 0.10339$ ($19.34\times$ below $m = 2$).
   - $5$-body Efimov threshold: $\alpha_c(4,1) = 13.279 \iff m = 0.07531$ ($26.56\times$ below $m = 2$).
   - $3$-body Efimov threshold: $\alpha_c(2,1) = 13.607 \iff m = 0.07349$ ($27.21\times$ below $m = 2$).
   - Moser–Seiringer (2017) stability bound: $m^* \approx 0.36 \iff \alpha \approx 2.78$ ($5.56\times$ below $m = 2$).

#### 2. Verified primary sources and catalog snapshot

- **Accepted submission `#616`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/616, status `Machine-verified`, Grade `B`, `Claim: partial result`; verified commit `b5ddc07c4903edab301007a3592fab25f2e30f8b`, `submission/Solution.lean` lines 44–78 and final theorem, and `check_output.txt`: `{"valid": true, "level": "A", "milestone": "L4", "score": 1, "message": "accepted 1/1: ['exists_uniform_vacuum_cluster_bound']; time all:104s"}`).
- **B. Bazak and D. S. Petrov**, *"Five-Body Efimov Effect and Universal Pentamer in Fermionic Mixtures"*, *Phys. Rev. Lett.* 118, 083002 (2017), arXiv:1612.09341 (https://arxiv.org/abs/1612.09341, posted Dec. 2016; cited on PC-364): establishes the heavy-fermion mass-ratio thresholds $M/m = m_f/m_{\mathrm{imp}} = 8.173$ ($2+1$ trimer), $8.862(1)$ ($3+1$ tetramer), $9.672(6)$ ($4+1$ pentamer), $\alpha_c(4,1) = 13.279(2)$, and $\alpha_c(2,1) = 13.607$.
- **T. Moser and R. Seiringer**, *"Stability of a Fermionic $N+1$ Particle System with Point Interactions"*, *Comm. Math. Phys.* 356, 329–355 (2017), arXiv:1609.08342 (https://arxiv.org/abs/1609.08342, posted Sept. 2016): defines the reciprocal mass ratio $m = m_{\mathrm{imp}}/m_f$ and proves $N$-independent stability for $m > m^* \approx 0.36$ via the even/odd kernel decomposition (Eq. (2.2), Lemmas 2–4).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), [data/commons_founding.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_founding.json) and [data/commons_contributions.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_contributions.json).

### Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checker`: `"Lean statement"`
- `statement`:
  > "Consider N identical, non-interacting spin-polarized fermions of mass m_f and a single distinguishable impurity of mass m_imp in three spatial dimensions interacting via a zero-range s-wave Bethe-Peierls contact condition with positive scattering length a > 0 (wide-resonance limit, with no three-body or short-distance Efimov parameter). For a given mass ratio alpha = m_f / m_imp in the universal non-Efimovian domain where the (k + 1)-body zero-range Hamiltonian is self-adjoint and bounded from below without short-range regularization for all 1 <= k <= N (in particular alpha < alpha_c(4, 1) = 13.279(2) for N >= 4, where universal 2+1 trimer, 3+1 tetramer, and 4+1 pentamer states bind above alpha = 8.173, 8.862, and 9.672), prove or disprove that there exists a finite upper limit N_max(alpha) < infinity (and determine whether a uniform bound N_max holds across the entire non-Efimovian domain) such that no stable (N + 1)-body vacuum bound state (strictly below all breakup thresholds into smaller clusters plus free fermions) exists for N > N_max(alpha)—and determine whether an analogous finite upper bound limits stable non-Efimovian fermion-impurity bound states in the presence of a zero-temperature Fermi sea."
- `settled[0]`:
  > "For impurity-to-fermion mass ratios of at least two and any positive scattering length, a vacuum cluster bound below all breakup thresholds contains at most one fermion. Lean proves the registered theorem with maxFermions = 1 by comparing the odd exchange term with the excess diagonal energy above…" (`url`: `https://github.com/OpenRSI-Foundation/physics-commons/issues/616`)
