# [Challenge] PC-597: Registered Lean statement `spin_multiplicity_independent_stability` asserts a provably false affirmative conjecture, rejecting Lean-verified refutation `#193` while `status` remains `"open"`

### Problem

PC-597

### Challenge type

Checker rejects a correct submission

### Description

`PC-597` (`checker: "Lean statement"`, `verification: "lean"`, `status: "open"`) poses a yes/no question (from Lieb & Seiringer's monograph via AIM Problem 1039): *"Do there exist universal constants $c_0, c_1 > 0$, independent of $q, N, M, R_a, Z_a$, and $A$, such that $0 < \alpha < c_0$, $\alpha Z_a \le 2/\pi$, and $q\alpha(\pi \alpha Z_a / 2)^2 < c_1$ for all $a = 1, \dots, M$ imply $H_{N,M}(\alpha, A) \ge 0$?"*

The mathematical answer to `PC-597` is **NO** — the affirmative existential claim is **provably false** for every coupling $\alpha > 0$ and every constant $c_1 > 0$ (even at $A = 0$ and arbitrarily small $Z_a > 0$, instability occurs as soon as $q \alpha^4$ is sufficiently large):

1. **The registered `Lean statement` (`spin_multiplicity_independent_stability`) hardcodes ONLY the provably FALSE affirmative proposition (`StabilityClaim`):**
   ```lean
   def StabilityClaim : Prop :=
       ∃ c₀ c₁ : ℝ, 0 < c₀ ∧ 0 < c₁ ∧
         ∀ (N M q : ℕ), 0 < N → 0 < M → 0 < q →
         ∀ (α : ℝ) (R : Fin M → Position) (Z : Fin M → ℝ) (A : Position → Position),
           0 < α → α < c₀ → Function.Injective R → locallySquareIntegrable A →
           (∀ a, 0 < Z a ∧ α * Z a ≤ 2 / Real.pi ∧
             (q : ℝ) * α * (Real.pi / 2 * α * Z a) ^ 2 < c₁) →
           ∀ ψ : WaveFunction N q,
             MemLp ψ 2 volume → antisymmetric ψ →
             (∀ i, magneticKineticEnergy A i ψ < ⊤) →
             Integrable (coulombIntegrand R Z ψ) volume →
             0 ≤ (∑ i : Fin N, (magneticKineticEnergy A i ψ).toReal)
               + α * (∫ x, coulombIntegrand R Z ψ x)
   ```
   Because `¬ StabilityClaim` is a theorem (proved directly in Lean 4 against these exact verbatim definitions with zero `sorry` and only standard axioms `[propext, Classical.choice, Quot.sound]` in submission `#193`, `pc597_refutation : ¬ StabilityClaim`), **no valid proof of `spin_multiplicity_independent_stability` can exist in consistent mathematics**, and the official Lean checker structurally rejects every true (negative) resolution!
2. **Live rejection and catalog status contradiction:**
   - On submission `#193`, the automated checker returned `{"valid": false, "level": null, "milestone": null, "score": null}` (`accepted 0/1: []; rejected ['spin_multiplicity_independent_stability']`) solely because `#193` proved the exact negation `¬ StabilityClaim` instead of the false affirmative proposition. The maintainer explicitly confirmed the Lean formalization's mathematical soundness in `#193` Comment 4 (*"Thank you for this submission and for the Lean 4 formalization of the counterexample, which matches the problem's definitions with no `sorry` or custom axioms"*), noting it was not listed only due to prior public qualitative refutation by Zixuan He (`doi:10.5281/zenodo.24767056`, via Solovej `arXiv:math-ph/0406014`).
   - Subsequent accepted submission `#1736` (`AI-checked`, Grade B) established the matching sharp scaling law: stability holds when $\max(q\alpha^4, q\alpha^3 Z^2)$ is sufficiently small and fails whenever $\max(q\alpha^4, q\alpha^3 Z^2)$ is sufficiently large (so at weak coupling, instability occurs at $q \sim \alpha^{-4}$ for arbitrarily small $Z_a$).
   - Despite BOTH the confirmed qualitative refutation (`#193` / Zixuan He) and accepted quantitative resolution `#1736`, `PC-597` still displays `status: "open"`, a truncated unmodified `still_open`, and a `Lean statement` checker that demands a proof of the false affirmative statement.

Please (1) replace or retire the unprovable affirmative `Lean statement` target `spin_multiplicity_independent_stability` (either allowing `¬ StabilityClaim` / `StabilityClaim ∨ ¬ StabilityClaim` or pivoting to a valid open quantitative target such as explicit sharp constants for $\max(q\alpha^4, q\alpha^3 Z^2)$), and (2) update `PC-597`'s `status` from `"open"` to `"solved"` (or `"partially_resolved"` if narrowed to explicit optimal constants) and update `still_open` to record the refutation. Suggested minimal replacement wording:

> **Status:** `"solved"` (qualitative existence question refuted; or `"partially_resolved"` if reframed to optimal constants)
>
> **Still open (revised):** "The qualitative question posed in `PC-597` is settled negatively: no universal constants $c_0, c_1 > 0$ independent of $q$ guarantee $H_{N,M}(\alpha, A) \ge 0$ under $\alpha < c_0$, $\alpha Z_a \le 2/\pi$, and $q\alpha(\pi\alpha Z_a/2)^2 < c_1$ (refuted for every $\alpha > 0$ via bosonic/multi-flavor paired states, including Lean-verified `pc597_refutation` in `#193`, with the matching weak-coupling threshold $q\alpha^4 \asymp 1$ established in accepted `#1736`). What remains open is determining sharp explicit numerical threshold constants $c, C > 0$ for stability/instability in terms of $\max(q\alpha^4, q\alpha^3 Z^2)$."

This correction retires a provably unprovable Lean checker target, reconciles `PC-597`'s catalog status with the confirmed refutation, and preserves `#1736`'s accepted `AI-checked` Grade-B credit.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-597/` passes all assertions (exit code 0):

1. **Exact finite-mode paired-state Fock algebra (`#193`):** On $\Phi_N = (1+a^2)^{-K/2}\sum_{S\subset\{1,\dots,K\}} (-a)^{|S|}|S;N\rangle$ (totally symmetric spatial state antisymmetrized in spin via $q = N$ distinct flavors), SymPy and exhaustive enumeration over all $2^K$ subsets ($K = 1, \dots, 4$) confirm exact unit norm (error $2.22\times 10^{-16}$), exact mode occupation $\langle n_j \rangle = \frac{2a^2}{1+a^2}$ (error $5.55\times 10^{-17}$), and monotone finite-$N$ convergence of $\frac{1}{N}\langle (a_j^\dagger)^2 a_0^2 \rangle \to -\frac{\sqrt{2}\,a}{1+a^2}$. The resulting indirect-Coulomb coefficient per mode is strictly negative:
   $$c(a) = \frac{2a^2 - \sqrt{2}\,a}{1+a^2}, \qquad c\!\left(\tfrac{1}{2}\right) = \frac{2(1-\sqrt{2})}{5} \approx -0.1656854249 < 0,$$
   with global minimum $c(\sqrt{3}-\sqrt{2}) \approx -0.2247448714 < 0$.
2. **Exact divergent exchange sum vs. $L$-independent kinetic bound:** For the concrete smooth bump $g(x,y,z) = \sin^2(\pi x)\sin^2(\pi y)\sin^2(\pi z)$ on $(0,1)^3$ and $v = (-\Delta g)/\|\Delta g\|_2$, exact 3D SymPy integration verifies $\int v = 0$, $\|\nabla g\|_2^2 = 27\pi^2/128$, $\|\Delta g\|_2^2 = 45\pi^4/32$, and $D(v,v) = 4\pi\|\nabla g\|_2^2/\|\Delta g\|_2^2 = 3/(5\pi) \approx 0.190986 > 0$. Rescaling onto $K = L^3$ subcubes yields $\sum_{j=1}^{L^3} X_j = b^2 L\, D(v,v) \to +\infty$ linearly in $L$, while $\limsup_{N\to\infty}\frac{1}{N}\sum_{i=1}^N \langle |p_i|\rangle \le \|\nabla u\|_2$ is independent of $L$.
3. **Explicit admissible parameter tuples at arbitrarily small $(\alpha, c_1)$:** Setting $q = N$ and equal nuclear charges $Z = N/M$ simultaneously satisfies $\alpha Z \le 2/\pi$ and $q\alpha(\pi\alpha Z/2)^2 = \frac{\pi^2}{4}\alpha^3 N^3 / M^2 < c_1$ while making the continuous-background energy per particle $\le -1.00 < 0$:
   - $(\alpha = 10^{-2}, c_1 = 10^{-3})$: $L = 63{,}205$, $q = N = 2.525\times 10^{16}$, $M = 3.986\times 10^{23}$, $\alpha Z = 6.335\times 10^{-10} \le 2/\pi$, $q\alpha(\pi\alpha Z/2)^2 = 2.500\times 10^{-4} < 10^{-3}$.
   - $(\alpha = 10^{-4}, c_1 = 10^{-10})$: $L = 6{,}320{,}398$, $q = N = 2.525\times 10^{22}$, $M = 1.260\times 10^{33}$, $\alpha Z = 2.003\times 10^{-15} \le 2/\pi$, $q\alpha(\pi\alpha Z/2)^2 = 2.500\times 10^{-11} < 10^{-10}$.

#### 2. Verified primary sources and catalog snapshot

- **Submission `#193`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/193; commit `5c3aa3f13faee4d9bcdb4e8a7ea6572b039c31c9` of `youn34756-ship-it/PC-289-F12`, `PC-000597/submission/Solution.lean` lines 66–78 and 6225–6226, and `PC-000597/PROOF.md`): official checker output `{"valid": false, "level": null, "milestone": null, "score": null}; accepted 0/1: []; rejected ['spin_multiplicity_independent_stability']`; maintainer Comment 4 confirms the Lean 4 counterexample matches `PC-597`'s definitions with no `sorry` or custom axioms.
- **Accepted submission `#1736`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/1736, status `AI-checked`, Grade `B`, `Claim: negative result`): establishes matching $q\alpha^4$ / $q\alpha^3 Z^2$ scaling for relativistic Coulomb instability and cites both Zixuan He (`doi:10.5281/zenodo.24767056`) and `#193`.
- **J. P. Solovej**, *"Upper Bounds to the Ground State Energies of the One- and Two-Component Charged Bose Gases"*, arXiv:math-ph/0406014 (https://arxiv.org/abs/math-ph/0406014, submitted 7 Jun 2004, v2 29 Nov 2005).
- **AIM Problem 1039**, *"A coupling bound independent of spin multiplicity for relativistic matter"* (https://raw.githubusercontent.com/MColbrook/AIM/main/problems/1039-a-coupling-bound-independent-of-spin-multiplicity-for-relativistic-matter.md, posed source cited on `PC-597`).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checker`: `"Lean statement"`
- `verification`: `"lean"`
- `statement`:
  > "For integers N, M, q ≥ 1, distinct nuclear positions R_1, …, R_M ∈ ℝ³, positive real nuclear charges Z_1, …, Z_M > 0, and any real magnetic vector potential A ∈ L²_loc(ℝ³; ℝ³), consider on the fermionic antisymmetric space ⋀^N L²(ℝ³; ℂ^q) (defined via its nonnegative magnetic quadratic form) the massless pseudorelativistic Coulomb Hamiltonian H_{N,M}(α, A) = Σ_{i=1}^N √[(−i∇_{x_i} + A(x_i))²] + α V_C, where V_C = Σ_{1≤i<j≤N} |x_i − x_j|⁻¹ − Σ_{i=1}^N Σ_{a=1}^M Z_a |x_i − R_a|⁻¹ + Σ_{1≤a<b≤M} Z_a Z_b |R_a − R_b|⁻¹. Do there exist universal constants c₀, c₁ > 0, independent of q, N, M, R_a, Z_a, and A, such that 0 < α < c₀, αZ_a ≤ 2/π, and qα(παZ_a/2)² < c₁ for all a = 1, …, M imply H_{N,M}(α, A) ≥ 0? Allowing arbitrarily large internal multiplicity q together with arbitrarily small Z_a > 0 tests whether the separate factor q⁻¹/³ in known TFW stability bounds can be removed at large qα."

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/193 (Lean-verified disproof rejected by the affirmative-only Lean checker) and https://github.com/OpenRSI-Foundation/physics-commons/issues/1736 (accepted `AI-checked` Grade-B credit preserved in full)
