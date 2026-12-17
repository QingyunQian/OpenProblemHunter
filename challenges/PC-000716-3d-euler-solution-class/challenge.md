# [Challenge] PC-716: Specify spatial decay on initial data and a bounded-energy solution class for whole-space 3D Euler

### Problem

PC-716

### Challenge type

Statement is ambiguous or differs from its source

### Description

In both `statement` and `still_open`, the whole-space $\mathbb{R}^3$ formulation imposes finite energy only on the initial datum $u_0$ (*"a smooth divergence-free, finite-energy velocity $u_0$"*) while specifying no bounded-energy, spatial-decay, or Sobolev solution class on $(u(t), p(t))$ for $t > 0$ and no spatial decay or derivative bounds beyond $C^\infty(\mathbb{R}^3) \cap L^2(\mathbb{R}^3)$ on $u_0$. Exactly as in upheld challenge `#1374` (`PC-956`), this omission breaks the literal question in two independent ways: (1) from the compactly supported smooth divergence-free finite-energy datum $u_0 \equiv 0$, every smooth curve $a : [0, T) \to \mathbb{R}^3$ with $a(0) = 0$ defines an exact smooth 3D Euler solution $u(x, t) = a(t)$, $p(x, t) = -a'(t)\cdot x$ on $\mathbb{R}^3 \times [0, T)$, simultaneously destroying uniqueness (presupposed by *"whose smooth solution"*) and yielding a trivial finite-time blow-up at $T = 1$ via $a(t) = (t/(1-t), 0, 0)$; (2) requiring only $u_0 \in C^\infty(\mathbb{R}^3) \cap L^2(\mathbb{R}^3)$ admits divergence-free initial data with $\|\nabla u_0\|_{L^\infty} = \|u_0\|_{H^1} = \infty$, outside the Kato local well-posedness class $H^s(\mathbb{R}^3)$ ($s > 5/2$). This directly departs from the entry's own cited Clay source Fefferman (2000, p. 1, Eqs. (4), (6), (7)), which explicitly requires Schwartz decay $|\partial_x^\alpha u^\circ(x)| \le C_{\alpha K}(1 + |x|)^{-K}$ on $u_0$ and bounded kinetic energy $\int_{\mathbb{R}^3} |u(x,t)|^2\,dx < C$ for all $t \ge 0$ on physically reasonable solutions (clauses retained in sibling catalog entries `PC-724` and `PC-964`).

Please specify both the initial-data regularity/decay class (Schwartz class $\mathcal{S}(\mathbb{R}^3)$ or $C_c^\infty(\mathbb{R}^3) \subset H^s(\mathbb{R}^3)$, $s > 5/2$) and the physically reasonable solution class (finite/bounded kinetic energy $\sup_{t \in [0, T')} \int_{\mathbb{R}^3} |u(x, t)|^2\, dx < \infty$ or $u \in C([0, T'); H^s(\mathbb{R}^3))$ with $\nabla p(\cdot, t) \to 0$ as $|x| \to \infty$, and periodic $(u, p)$ on $\mathbb{T}^3$ in the torus clause) in `statement` and `still_open`. Suggested minimal replacement wording:

> **Statement (revised):** "For an ideal incompressible fluid in $\mathbb{R}^3$, let $u_0$ be a smooth, divergence-free velocity field in the Schwartz class (satisfying $|\partial_x^\alpha u_0(x)| \le C_{\alpha K}(1 + |x|)^{-K}$ for all multi-indices $\alpha$ and $K \ge 0$; in particular including $C_c^\infty(\mathbb{R}^3)$ data), evolving by $\partial_t u + (u\cdot\nabla)u = -\nabla p$ with $\nabla\cdot u = 0$ and $u(\cdot, 0) = u_0$ in the class of smooth finite-energy solutions ($(u, p) \in C^\infty(\mathbb{R}^3 \times [0, T))$ with $\sup_{t \in [0, T')} \int_{\mathbb{R}^3} |u(x, t)|^2\, dx < \infty$ for every $T' < T$, equivalently the unique local $H^s(\mathbb{R}^3)$ strong solution for $s > 5/2$). Does there exist such a datum $u_0$ whose unique maximal smooth finite-energy solution breaks down at a finite positive time $T < \infty$? The analogous periodic version uses smooth divergence-free data on $\mathbb{T}^3$ with smooth spatially periodic solutions $(u, p)$ on $\mathbb{T}^3 \times [0, T)$. Each setting uses zero external force and has no physical wall."
>
> **Still open (revised):** "For an ideal incompressible fluid in $\mathbb{R}^3$ (or $\mathbb{T}^3$), does there exist a smooth, divergence-free, rapidly decaying (Schwartz-class, or $C_c^\infty$) initial velocity $u_0$ whose unique maximal smooth finite-energy solution $(u, p)$ of the unforced 3D Euler equations $\partial_t u + (u\cdot\nabla)u = -\nabla p$, $\nabla\cdot u = 0$, $u(\cdot, 0) = u_0$ develops a finite-time singularity?"

This fix aligns PC-716 with Fefferman (2000) and with sibling catalog entries `PC-724` and `PC-964`, while leaving the intended physical blow-up problem, its `disputed` status, its recorded literature, and any registered Lean formalization unaffected (there are no accepted community solutions on PC-716).

### Evidence and references

#### 1. Explicit counterexamples to the literal whole-space statement (verified in `verify.py`)

- **Counterexample 1 (non-uniqueness and trivial finite-time blow-up from $u_0 \equiv 0$).**
  Take $u_0(x) \equiv 0$ on $\mathbb{R}^3$, which is smooth, compactly supported, divergence-free, and finite-energy ($\|u_0\|_{L^2} = 0$). For any smooth function $a : [0, T) \to \mathbb{R}^3$ with $a(0) = 0$, define
  $$u(x, t) = a(t), \qquad p(x, t) = -a'(t) \cdot x.$$
  Then $u, p \in C^\infty(\mathbb{R}^3 \times [0, T))$, $\nabla \cdot u = 0$, $(u \cdot \nabla)u = 0$, $\partial_t u + \nabla p = a'(t) - a'(t) = 0$, and $u(x, 0) = a(0) = 0 = u_0(x)$.
  - Choosing $a \equiv 0$ vs. $a(t) = (t, 0, 0)$ yields infinitely many distinct global smooth solutions from $u_0 \equiv 0$, refuting the uniqueness presupposed by *"whose smooth solution"*.
  - Choosing $a(t) = \big(\tfrac{t}{1-t}, 0, 0\big)$ on $[0, 1)$ gives $p(x, t) = -\tfrac{x_1}{(1-t)^2}$, an exact smooth 3D Euler solution on $\mathbb{R}^3 \times [0, 1)$ that blows up and ceases to be smooth at $T = 1$, trivially answering the literal existence question *"yes"* without any vorticity ($\omega = \nabla \times u \equiv 0$).
  - Imposing bounded kinetic energy $\int_{\mathbb{R}^3} |u(x, t)|^2\, dx < C$ (Fefferman Eq. (7)) immediately forces $a(t) \equiv 0$ and eliminates this spurious family.

- **Counterexample 2 ($C^\infty \cap L^2$ divergence-free initial data outside $H^1$ and $W^{1,\infty}$).**
  Fix a nontrivial smooth radial function $\psi \in C_c^\infty(B_1(0))$ and set $\Phi(x) = \nabla \times (0, 0, \psi(|x|)) = (\partial_{x_2}\psi, -\partial_{x_1}\psi, 0)$, so $\Phi \in C_c^\infty(B_1(0); \mathbb{R}^3)$ is identically divergence-free ($\nabla \cdot \Phi \equiv 0$) and nonzero. Let $x_n = (3n, 0, 0)$, $c_n = 2^{n/2}$, and $r_n = 2^{-2n/3}$ ($n \ge 1$). Since $r_n < 1$, the balls $B_{r_n}(x_n)$ are pairwise disjoint and locally finite, so
  $$u_0(x) = \sum_{n=1}^\infty c_n\, \Phi\!\left(\frac{x - x_n}{r_n}\right)$$
  lies in $C^\infty(\mathbb{R}^3)$ with $\nabla \cdot u_0 \equiv 0$ and has finite kinetic energy:
  $$\|u_0\|_{L^2(\mathbb{R}^3)}^2 = \sum_{n=1}^\infty c_n^2 r_n^3 \|\Phi\|_{L^2}^2 = \left(\sum_{n=1}^\infty 2^{-n}\right)\|\Phi\|_{L^2}^2 = \|\Phi\|_{L^2}^2 < \infty.$$
  Yet $\|u_0\|_{L^\infty} = \sup_n c_n \|\Phi\|_{L^\infty} = \infty$, $\|\nabla u_0\|_{L^\infty} = \sup_n (c_n/r_n)\|\nabla\Phi\|_{L^\infty} = \sup_n 2^{7n/6}\|\nabla\Phi\|_{L^\infty} = \infty$, and $\|\nabla u_0\|_{L^2}^2 = \sum_{n=1}^\infty 2^{n/3}\|\nabla\Phi\|_{L^2}^2 = \infty$, placing $u_0$ outside Kato's local well-posedness class $H^s(\mathbb{R}^3)$ ($s > 5/2$).

#### 2. Verified primary sources, precedents, and catalog snapshot

- **C. L. Fefferman**, *"Existence and smoothness of the Navier–Stokes equation"*, Clay Mathematics Institute official problem description (2000), https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf (listed as a `posed` source on PC-716):
  - p. 1, Eq. (4): explicitly restricts whole-space initial data to Schwartz decay $|\partial_x^\alpha u^\circ(x)| \le C_{\alpha K}(1 + |x|)^{-K}$ for all $\alpha, K$.
  - p. 1, Eqs. (6)–(7): defines physically reasonable whole-space solutions by $p, u \in C^\infty(\mathbb{R}^n \times [0, \infty))$ **and** bounded energy $\int_{\mathbb{R}^n} |u(x, t)|^2\, dx < C$ for all $t \ge 0$, explicitly stating (p. 2) that the same formulation applies to the Euler equations ($\nu = 0$).
- **Maintainer precedent:** Upheld challenge `#1374` (`PC-956`, https://github.com/OpenRSI-Foundation/physics-commons/issues/1374) on whole-plane Oldroyd-B, where the identical missing solution-class decay allowed $u(x, t) = a(t)$, $p(x, t) = -a'(t)\cdot x$ from trivial initial data.
- **Sibling catalog entries:** `PC-724` (inviscid Boussinesq on $\mathbb{R}^2$) and `PC-964` (unforced 3D Navier–Stokes on $\mathbb{R}^3$) in the same catalog snapshot both explicitly impose Schwartz-class initial data and finite/bounded kinetic energy for $t \ge 0$.
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), [data/commons_founding.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_founding.json) (commit: https://github.com/OpenRSI-Foundation/openrsi-physics/commit/742c28af8d0e150fa3a8535785bf1d32df3d883c).

### Verbatim excerpt from `commons_founding.json`

- `statement`:
  > "For an ideal incompressible fluid in ℝ³, evolve a smooth divergence-free, finite-energy velocity u₀ by ∂ₜu+(u·∇)u=−∇p with ∇·u=0 and u(0)=u₀. Does there exist such a datum whose smooth solution ceases to be smooth after a finite positive time? The question includes compactly supported whole-space data, and the analogous periodic version uses smooth data on the three-torus. Each setting uses zero external force and has no physical wall."
- `still_open`:
  > "For an ideal incompressible fluid in ℝ³, evolve a smooth divergence-free, finite-energy velocity u₀ by ∂ₜu+(u·∇)u=−∇p with ∇·u=0 and u(0)=u₀. Does there exist such a datum whose smooth solution ceases to be smooth after a finite positive time?"
