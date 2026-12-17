# [Challenge] PC-965: Catalog statement and `Challenge.lean` omit the high-vorticity cutoff `|ω| > M`, making the literal problem already implied for every `β > 0` by Lei–Ren–Tian (2025, `arXiv:2501.08976`, Cor. 1.6)

### Problem

PC-965

### Challenge type

Statement is ambiguous or differs from its source

### Description

`PC-965` (*"3D Navier–Stokes regularity via geometric depletion of vortex stretching"*, `verification: "lean"`, `status: "open"`) writes the directional vorticity alignment condition without any high-vorticity magnitude threshold $|\omega| > M$:

> *"Beirao da Veiga and Berselli (2002) lowered the threshold to beta = 1/2: if $|\omega(x, t) \times \omega(y, t)| \le C |x - y|^\beta |\omega(x, t)| |\omega(y, t)|$ holds for $\beta = 1/2$, then $\omega$ lies in $L^\infty(0, T; L^2(\mathbb{R}^3))$ and $u$ is regular. Is $\beta = 1/2$ the sharp critical Holder exponent for directional vorticity regularity—that is, does uniform $\beta$-Holder alignment of the vorticity direction for some fixed exponent $0 < \beta < 1/2$ without extra integrability hypotheses still guarantee smoothness of $u$ on $\mathbb{R}^3 \times (0, T]$, or can a Leray–Hopf solution lose regularity while obeying $\beta$-Holder directional coherence for $\beta < 1/2$?"*

Both this literal catalog `statement` and `PC-965`'s registered Lean formalization (`Challenge.lean`) **omit the high-vorticity magnitude cutoff** $|\omega(x,t)| > M, |\omega(y,t)| > M$ (where Constantin & Fefferman 1993 and Beirão da Veiga & Berselli 2002 restrict directional coherence to intense-vorticity regions), and `PC-965`'s sources omit **Lei, Ren, and Tian (`arXiv:2501.08976`, submitted 15 Jan 2025 — nearly two years prior to the freeze date)**:

1. **Without the high-vorticity cutoff $|\omega| > M$, literal `PC-965` and `Challenge.lean` are ALREADY SOLVED pre-freeze for EVERY $\beta > 0$:**
   In `arXiv:2501.08976`, **Corollary 1.6** (`\label{thm:rot}`) proves that if a suitable weak solution $v$ to the 3D Navier–Stokes equations in $Q(1)$ satisfies $|\xi(x,t) \times \xi(y,t)| < 1 - \delta$ (for some $\delta > 0$, where $\xi = \omega/|\omega|$) for every pair of regular points $(x,t), (y,t) \in Q(1)$ with $|\omega(x,t)|\cdot|\omega(y,t)| \ne 0$, then $v$ is regular at the origin.
   For any Leray–Hopf solution from $u_0 \in H^1(\mathbb{R}^3)$, $u$ is smooth (hence suitable) up to any putative first blow-up time $T^*$. Under the literal global-nonzero condition $|\omega(x,t) \times \omega(y,t)| \le C |x-y|^\beta |\omega(x,t)| |\omega(y,t)|$ with ANY $\beta > 0$ and ANY $C > 0$, parabolic rescaling $v_\lambda(x,t) = \lambda u(x_0 + \lambda x, T^* + \lambda^2 t)$ at scale $\lambda = \frac{1}{4}(2C)^{-1/\beta} > 0$ preserves Navier–Stokes, suitability, and $\xi$, and forces
   $$|\xi_\lambda(x,t) \times \xi_\lambda(y,t)| \le C (2\lambda)^\beta = 2^{-1-\beta} < \frac{1}{2} = 1 - \frac{1}{2}$$
   for all nonzero-vorticity pairs in $Q(1)$. Lei–Ren–Tian Corollary 1.6 immediately implies regularity at $(x_0, T^*)$ for every $x_0 \in \mathbb{R}^3$ and every $\beta > 0$!
2. **Directly confirmed by the official `#665` review:** The official verification report (`LIMITS`) for accepted submission `#665` explicitly flags this exact card-level and formalization-level defect:
   > *"Card-level nuance for the maintainer: PC-965's literal statement and Challenge.lean omit the high-vorticity cutoff |w| > M and are therefore already implied for every beta > 0 by Lei, Ren, and Tian (2025, Corollary 1.6); the genuine novelty of this submission lies in proving regularity with the high-vorticity-only cutoff |w| > W."*
3. **The omitted cutoff $|\omega| > M$ is mathematically essential (not equivalent):** As verified explicitly in `verify.py` via a smooth divergence-free vorticity field $\omega = \nabla \times u$, high-vorticity-only directional coherence ($|\xi(x) \times \xi(y)| = 0$ on $\{|\omega| > M\}$) can coexist with perpendicular vorticity directions ($|\xi(x) \times \xi(y)| = 1$) inside arbitrarily small balls around weak-vorticity zeros ($0 < |\omega| \le M$), completely defeating Lei–Ren–Tian Corollary 1.6.

Please restore the high-vorticity magnitude cutoff $|\omega(x,t)| > M, |\omega(y,t)| > M$ to both `PC-965`'s `statement`/`still_open` and `Challenge.lean`, add Lei, Ren, and Tian (`arXiv:2501.08976`, 2025) to `sources`/`settled`, and update `still_open` to reflect accepted submission `#665` (which proved $\beta = 1/3$ under the high-vorticity cutoff $|\omega| > W$). Suggested minimal replacement wording:

> **Statement (revised high-vorticity condition):** "...if there exist constants $M > 0$ and $C > 0$ such that $|\omega(x, t) \times \omega(y, t)| \le C |x - y|^\beta |\omega(x, t)| |\omega(y, t)|$ whenever $|\omega(x, t)| > M$ and $|\omega(y, t)| > M$ (note: without the high-vorticity cutoff $|\omega| > M$, Lei, Ren, and Tian, `arXiv:2501.08976` (2025), Corollary 1.6 already implies regularity for every $\beta > 0$)."
>
> **Still open (revised):** "Under the high-vorticity-only directional alignment hypothesis $|\omega(x,t) \times \omega(y,t)| \le C|x-y|^\beta |\omega(x,t)||\omega(y,t)|$ restricted to pairs with $|\omega(x,t)|, |\omega(y,t)| > M$ (with no alignment constraint in weak-vorticity regions $|\omega| \le M$, and beyond `#665`'s accepted proof for $\beta = 1/3$), determine the sharp critical exponent $\beta_* \in [0, 1/3)$ below which regularity can fail or prove regularity for all $\beta > 0$."

This correction preserves `#665`'s accepted `AI-checked` Grade-B credit (precisely highlighting why `#665`'s high-vorticity-cutoff theorem is genuinely new beyond Lei–Ren–Tian 2025) and prevents `Challenge.lean` from certifying a pre-freeze solved theorem.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-965/` passes all assertions (exit code 0):

1. **Exact parabolic Navier–Stokes scaling invariance:** SymPy confirms that for $u_\lambda(x,t) = \lambda u(x_0 + \lambda x, t_0 + \lambda^2 t)$, $\omega_\lambda(x,t) = \lambda^2 \omega(x_0 + \lambda x, t_0 + \lambda^2 t)$, so the unit vorticity direction $\xi_\lambda(x,t) = \xi(x_0 + \lambda x, t_0 + \lambda^2 t)$ is exactly scale-invariant.
2. **Exact reduction to Lei–Ren–Tian Corollary 1.6 for all $\beta > 0, C > 0$:** Taking $\lambda = \frac{1}{4}(2C)^{-1/\beta}$ guarantees $\sup_{x,y \in B(0,1)} |\xi_\lambda(x,t) \times \xi_\lambda(y,t)| \le C(2\lambda)^\beta = 2^{-1-\beta} < 1/2 = 1 - \delta$ (verified numerically across $(\beta, C) \in \{(0.49, 10), (0.33, 50), (0.10, 100), (0.01, 10)\}$, giving upper bounds $0.3560$, $0.3978$, $0.4665$, and $0.4965$, all strictly below $1/2$).
3. **Explicit smooth divergence-free separation field:** For $\omega_{\mathrm{weak}} = \nabla \times ((-yz, xz, 0) e^{-r^2})$, SymPy verifies $\nabla \cdot \omega_{\mathrm{weak}} \equiv 0$, $\sup_{\mathbb{R}^3} |\omega_{\mathrm{weak}}| \approx 0.8547 < 2$, and for every $r > 0$, $\omega_{\mathrm{weak}}(r,0,0) = (-r e^{-r^2}, 0, 0)$ and $\omega_{\mathrm{weak}}(0,r,0) = (0, -r e^{-r^2}, 0)$ are nonzero and orthogonal ($|\xi(r,0,0) \times \xi(0,r,0)| = 1$). Adding $\omega_{\mathrm{strong}} = 10 e_3 e^{-((x-5)^2 + y^2)}$ yields a smooth divergence-free field with $|\xi \times \xi'| \equiv 0$ on $\{|\omega| > 2\}$ while violating global $\beta$-Hölder alignment and Lei–Ren–Tian Corollary 1.6 inside every ball centered at $0$.

#### 2. Verified primary sources and catalog snapshot

- **Z. Lei, X. Ren, and G. Tian**, *"A geometric characterization of potential Navier-Stokes singularities"*, arXiv:2501.08976 (https://arxiv.org/abs/2501.08976, submitted 15 Jan 2025): Theorem 1.1 (`thm:main`, fixed double cone for $|\omega| > M$) and **Corollary 1.6** (`thm:rot`, regularity at the origin whenever $|\xi(x,t) \times \xi(y,t)| < 1 - \delta$ for all regular pairs in $Q(1)$ with $|\omega(x,t)|\cdot|\omega(y,t)| \ne 0$).
- **H. Beirão da Veiga**, *"Open problems concerning the Hölder continuity of the direction of vorticity for the Navier-Stokes equations"*, arXiv:1604.08083 (https://arxiv.org/abs/1604.08083, 2016; posed source cited on `PC-965`, Eq. (1.2) and Section 2 reviewing Constantin–Fefferman 1993).
- **Accepted submission `#665`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/665, status `AI-checked`, Grade `B`; commit `0ff6629e16bc90a410290850f4801d78d2a22466` of `DTitovAI/physics-commons-research`, `pc-965-intense-vorticity/README.md`, and official verification report `limits` explicitly documenting the omitted $|\omega| > M$ cutoff in `PC-965` and `Challenge.lean`).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checker`: `"checker for a scoped milestone"`
- `verification`: `"lean"`
- `statement`:
  > "Consider any Leray–Hopf weak solution u in L^infty(0, T; L^2(R^3)) cap L^2(0, T; H^1(R^3)) of the unforced unit-viscosity three-dimensional incompressible Navier–Stokes equations partial_t u + (u . nabla) u - Delta u + nabla p = 0, div u = 0 on R^3 x (0, T] from divergence-free initial data u_0 in H^1(R^3), and let omega = curl u denote its vorticity and theta(x, y, t) the angle between omega(x, t) and omega(y, t). Constantin and Fefferman (1993) proved that Lipschitz coherence of the vorticity direction (beta = 1) in high-vorticity regions depletes the nonlinear vortex-stretching term (omega . nabla) u . omega enough to enforce smoothness on (0, T], and Beirao da Veiga and Berselli (2002) lowered the threshold to beta = 1/2: if |omega(x, t) x omega(y, t)| <= C |x - y|^beta |omega(x, t)| |omega(y, t)| holds for beta = 1/2, then omega lies in L^infty(0, T; L^2(R^3)) and u is regular. Is beta = 1/2 the sharp critical Holder exponent for directional vorticity regularity—that is, does uniform beta-Holder alignment of the vorticity direction for some fixed exponent 0 < beta < 1/2 without extra integrability hypotheses still guarantee smoothness of u on R^3 x (0, T], or can a Leray–Hopf solution lose regularity while obeying beta-Holder directional coherence for beta < 1/2?"

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/665 (accepted `AI-checked` Grade-B credit preserved in full; its genuine contribution proves $\beta = 1/3$ under the restored high-vorticity-only cutoff $|\omega| > W$)
