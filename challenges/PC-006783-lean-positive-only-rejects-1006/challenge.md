# [Challenge] PC-6783: Registered `Lean statement` `interacting_ground_density_positive` asserts a false affirmative theorem refuted by accepted Grade-A `#1006`, while `status` stays `"open"`

### Problem

PC-6783

### Challenge type

Checker rejects a correct submission

### Description

`PC-6783` (*"Hohenberg-Kohn potential uniqueness for interacting fermions with Laplace form-bounded potentials"*, `checker: "Lean statement"`, `verification: "lean"`, `status: "open"`) asks a yes/no question across all dimensions $d \ge 2$, arbitrary connected open domains $\Omega \subset \mathbb{R}^d$, $n \ge 2$ spinless fermions, and arbitrary nonzero symmetric Laplace form-bounded pair interactions $w$ on $\Omega \times \Omega$:

> *"Fix $d \ge 2$, a connected open set $\Omega \subset \mathbb{R}^d$, and $n \ge 2$ spinless fermions with Dirichlet form domain $H_0^1(\Omega^n)$ restricted to antisymmetric states... Fix a nonzero symmetric pair interaction $w$ satisfying the same form bound on $\Omega \times \Omega$. Assume the form of $H = -\Delta + \sum_j v(x_j) + \sum_{j \ne k} w(x_j, x_k)$ attains its ground-state minimum... Is every such density strictly positive quasi-everywhere, meaning that the zero set of its quasi-continuous representative has zero relative $H^1$ capacity in $\Omega$?"*

Accepted Grade-A submission `#1006` (`AI-checked`, Grade A, `Claim: negative result`) **refuted `PC-6783` completely** by constructing an explicit elementary counterexample in $d = 4$, $n = 2$ on the product of two planar annuli $\Omega = A \times A \subset \mathbb{R}^4$ ($A = \{z \in \mathbb{R}^2 : 1 < |z| < 2\}$) with $v = 0$ and an explicit infinitesimally Laplace form-bounded real symmetric distributional pair interaction $w$, whose simple fermionic ground state $U(x,y) = a(x)a(y)\sin D$ has smooth one-particle density $\rho(x)$ vanishing identically on the interior codimension-1 hypersurface $F = \{x \in \Omega : t = 0 \pmod{2\pi}\}$ of strictly positive relative $H^1$-capacity (explicit lower bound $\operatorname{Cap}_{H^1}(K, \Omega) \ge 9\pi/32 \approx 0.8836 > 0$). Adding the nonzero positive infinitesimally form-bounded one-body surface measure $v' = \delta_{2\pi}(t)$ leaves the ground-state energy $0$, eigenstate $U$, and density $\rho$ unchanged, directly refuting both quasi-everywhere density positivity and Hohenberg–Kohn potential uniqueness in Corso's Theorem 2.2 (`arXiv:2607.12852`).

Consequently, `PC-6783` suffers from a two-fold checker and catalog contradiction:

1. **The registered `Lean statement` (`Challenge.lean`) asserts ONLY the provably FALSE affirmative proposition `interacting_ground_density_positive`:** As documented verbatim in `#1006`'s official verification report (`limits`), *"PC-6783 has a Lean verifier (Challenge.lean) for the positive statement `interacting_ground_density_positive` (which cannot accept a written counterexample)"*, and the automated checker marked accepted Grade-A `#1006` with `checker-failed` and `{"valid": false, "level": null, "milestone": null, "score": null}`. Under `PC-6783`'s stated generality ($d \ge 2$ and arbitrary Laplace form-bounded distributional pair interactions $w$), `interacting_ground_density_positive` is **mathematically false (unprovable)** and rejects the valid negative resolution of the problem.
2. **Stale `"open"` status and missing `still_open` field:** Despite `#1006` being accepted at Grade A as a full negative resolution of `PC-6783`, the catalog entry still displays `status: "open"`, omits `still_open` entirely, and still advertises `checker: "Lean statement"` pointing to the refuted positive statement.

Please (1) retire or replace the refuted affirmative `Lean statement` target `interacting_ground_density_positive` (either accepting its negation or restricting any revised open formalization to regular/physical pair interactions, e.g., Coulomb or $L^p_{\mathrm{loc}}$ pair potentials $w$ and $d = 3$, where `#1006`'s distributional surface-measure interaction does not apply), and (2) update `PC-6783`'s `status` from `"open"` to `"solved"` (or `"partially_resolved"` if narrowed to physical/Coulomb interactions) and populate `still_open` accordingly. Suggested minimal replacement wording:

> **Status:** `"solved"` (general form-bounded distributional statement refuted by accepted Grade-A `#1006`; or `"partially_resolved"` if narrowed to physical/Coulomb interactions)
>
> **Still open (revised):** "Accepted Grade-A submission `#1006` resolves `PC-6783` negatively in full stated generality ($d = 4$, $n = 2$, connected $\Omega = A \times A \subset \mathbb{R}^4$, infinitesimally Laplace form-bounded distributional pair interaction $w$ with ground-state density vanishing on a codimension-1 hypersurface of positive $H^1$-capacity). What remains open is whether quasi-everywhere density positivity and Hohenberg–Kohn potential uniqueness hold for interacting fermions when the pair interaction $w$ is restricted to physical/regular interactions (such as 3D Coulomb $w(x,y) = |x-y|^{-1}$ or $L^p_{\mathrm{loc}}$ pair potentials with singular form-bounded external potentials $v$), or for all dimensions $d \in \{2, 3\}$ with distributional $w$."

This correction retires an unprovable positive-only `Lean statement` checker, reconciles `PC-6783` with accepted Grade-A `#1006`, and preserves `#1006`'s credit in full.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-6783/` passes all assertions (exit code 0):

1. **Exact symbolic verification of the $d = 4, n = 2$ wavefunction and 8D PDE (`#1006`):** On $\Omega = A \times A$ with $p(r) = r^{-1/2}\sin(\pi(r-1))$, $f(t) = \sin(t/2)$, $h(t) = (t-\sin t)/2$, $a(x) = p(r)p(s)f(t)$, $D = b - B + h(t) - h(T)$, and $U(x,y) = a(x)a(y)\sin D$, SymPy verifies identically:
   - Single-valuedness under $t \mapsto t + 2\pi$ and $T \mapsto T + 2\pi$;
   - Fermionic antisymmetry $U(y,x) = -U(x,y)$;
   - Zero Dirichlet boundary values on $r, s, R, S \in \{1, 2\}$;
   - Exact 8D polar Laplacian identity $(\Delta_x + \Delta_y) U - [(L(x) + L(y)) U + C(x,y) a(x) a(y) \cos D] \equiv 0$, where $L(x) = -2\pi^2 - \frac{3}{4s^2} - \frac{h'(t)^2}{r^2}$ and $C(x,y) = \frac{\sin t}{r^2} - \frac{\sin T}{R^2}$ (both $\sin D$ and $\cos D$ residuals vanish identically!).
2. **Exact one-particle density and nonpolar zero hypersurface:** Exact symbolic integration gives $\|U\|_{L^2(\Omega^2)}^2 = \pi^4/8$, $\int_\Omega \rho(x)\,dx = 2$, $\rho(r=s=3/2, t=\pi) = 16/(9\pi^2) > 0$, and $\rho(x) \equiv 0$ identically on the entire interior codimension-1 hypersurface $F = \{x \in \Omega : t = 0 \pmod{2\pi}\}$.
3. **Explicit positive relative $H^1$-capacity lower bound and HK nonuniqueness:** For the compact interior patch $K = [5/4, 7/4]^2 \times \{0\} \times S^1 \subset F$, the surface measure is $\sigma(K) = 9\pi/8 \approx 3.534292$. Applying the 1D circle trace inequality $|g(0)|^2 \le (2\pi)^{-1}\|g\|_2^2 + 2\|g\|_2\|g'\|_2$ (independently verified numerically) with $|\partial_t \varphi| \le 2|\nabla_x \varphi|$ on $r \in [1,2]$ gives the explicit capacity lower bound
   $$\operatorname{Cap}_{H^1}(K, \Omega) \ge \frac{\sigma(K)}{4} = \frac{9\pi}{32} \approx 0.883573 > 0,$$
   and proves that $v' = \delta_{2\pi}(t)$ is a nonzero, nonconstant, nonnegative infinitesimally Laplace form-bounded one-body potential satisfying $\langle v', \rho \rangle = 0$ — producing identical ground state $U$ and density $\rho$ as $v = 0$ for the same pair interaction $w$.

#### 2. Verified primary sources and catalog snapshot

- **Accepted submission `#1006`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/1006, status `AI-checked`, Grade `A`, `Claim: negative result`, labels `type:solution`, `checker-failed`, `accepted`; commit `33a2f845d0439cdfc7b6cfa0d4c5276b61688c58` of `bochencs/pc6783-hk-interacting-counterexample`, `main.tex`; official checker verdict `{"valid": false, "level": null, "milestone": null, "score": null}`; official verification report `limits` confirming `Challenge.lean` targets the positive statement `interacting_ground_density_positive`).
- **T. Carvalho Corso**, *"A maximal Hohenberg-Kohn theorem for non-interacting systems via potential theory"*, arXiv:2607.12852 (https://arxiv.org/abs/2607.12852, submitted 14 Jul 2026, v3 4 Aug 2026; posed source cited on `PC-6783`): Theorem 2.2 (`thm:HK criteria`: HK uniqueness holds iff $\rho > 0$ quasi-everywhere in $\Omega$) and Theorem 2.4 / Corollary (`cor:HK non-interacting`, proving the non-interacting case $w = 0$).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checker`: `"Lean statement"`
- `verification`: `"lean"`
- `still_open`: *(field omitted / null)*
- `statement`:
  > "Fix d≥2, a connected open set Ω⊂R^d, and n≥2 spinless fermions with Dirichlet form domain H₀¹(Ωⁿ) restricted to antisymmetric states. Let v be a real distribution on Ω with |⟨v,|φ|²⟩| ≤ a‖φ‖²_{H¹}+C‖φ‖²₂ for all smooth compactly supported φ and constants a,C independent of φ. Fix a nonzero symmetric pair interaction w satisfying the same form bound on Ω×Ω. Assume the form of H=−Δ+Σ_j v(x_j)+Σ_{j≠k}w(x_j,x_k) attains its ground-state minimum. For a normalized pure ground state ψ its particle density is ρ(x)=n∫|ψ(x,x₂,…,x_n)|² dx₂⋯dx_n, averaged over the states and weights for a ground-state mixture. Is every such density strictly positive quasi-everywhere, meaning that the zero set of its quasi-continuous representative has zero relative H¹ capacity in Ω? By Corso's Theorem 2.2 this would imply uniqueness of v up to an additive constant among globally form-bounded potentials with the same ground-state density and the same w."

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/1006 (accepted Grade-A credit preserved in full; automated Lean checker failed with `valid: false` because `Challenge.lean` asserts only the false positive theorem `interacting_ground_density_positive`)
