# PC-14494: Soft-Symmetry Ward Identities for Self-Dual $\mathrm{AdS}_4$ Gravity Correlators

**Contributor:** Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)  
**Problem:** Physics Commons `PC-14494` (`PC-014494`)  
**Result:** **Full solution (Complete classification + Negative verdict with exact obstructions + Exact all-multiplicity Ward identities + Exact boundary-condition / helicity-paired restorations).**

## Overview

We completely resolve **PC-14494** in four parts:

1. **Exact Algebraic Classification (Theorem 1 / Section 2):**
   - **Lipstein–Nagy radially deformed bracket $\{f, g\}_*$** (`arXiv:2304.07141`): Via $\Phi(f) = (u - v)^{-2} f$ and radial inversion $\tilde u = -(u - v)^{-1}$, $\{f, g\}_*$ is isomorphic to the undeformed 2D flat Poisson bracket $\{\cdot, \cdot\}_{(\tilde u, w)}$ with infinite-dimensional center $\{(u-v)^2 c(v, \bar w)\}$. Its mode bracket does not close on $\mathrm{span}\{w^p_m\}$; its closure $\mathfrak{g}_{\mathrm{LN}}$ embeds into $R \otimes \mathfrak{ham}(\mathbb{C}^*_{\tilde u} \times \mathbb{C}_w)$, which admits **no nonzero Lie homomorphism from $\mathfrak{sp}(4, \mathbb{C}) \cong \mathfrak{so}(5, \mathbb{C})$** (every proper subalgebra of $\mathfrak{sp}(4, \mathbb{C})$ has codimension $\ge 3$). Hence $\mathfrak{g}_{\mathrm{LN}} \not\cong \mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0), \mathfrak{g}_P$.
   - **Bittleston Poincaré-patch algebra $\mathfrak{g}_P$ (`arXiv:2403.18011`) $\cong$ Strominger–Wei / Krishna wedge $\mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ (`arXiv:2603.26459`, `arXiv:2609.36764`):** Exact isomorphism for every $\Lambda \neq 0$ via the Darboux coordinate swap $(x_1, x_2, y_1, y_2) = (\mu^0, -\lambda_0, \mu^1, -\Lambda \lambda_1)$.
   - **Taylor–Zhu ball algebra $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$ (`arXiv:2312.00876`) $\not\cong \mathfrak{g}_P$:** Separated intrinsically by the span of locally $\mathrm{ad}$-nilpotent elements $\mathcal{N}_{\mathrm{loc}}(\mathfrak{g})$: in $\mathfrak{g}_P$, the ANEC/supertranslation subalgebra $\mathcal{F}_0 = \mathrm{span}\{\hat w^1_{0,a}\}$ is infinite-dimensional abelian inside $\mathcal{N}_{\mathrm{loc}}(\mathfrak{g}_P)$, whereas in $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$, $\mathrm{span}(\mathcal{N}_{\mathrm{loc}}) = \mathfrak{sl}_2$ is strictly **3-dimensional**. Both have trivial center ($Z = 0$), separating them from flat-space $Lw_{1+\infty} = \mathfrak{g}_{\mathrm{TZ}}(0)$ ($\dim Z = \infty$).

2. **Exact Curved Lax Pair, Complete Lie Point Symmetry Algebra $\mathfrak{g}_{\mathrm{pt}}$, and All-Multiplicity Ward Identities (Theorem 2 / Sections 3–4):**
   - We derive an exact curved twistor Lax pair $[V_1, V_2] = 0$ equivalent to the Lipstein–Nagy $\mathrm{AdS}_4$ self-dual gravity PDE of `arXiv:2610.32957` and establish the exact Dirichlet-to-Neumann identity $\mathcal{M}(1^+, \dots, N^+, (N+1)^-) = \partial_z \Phi_{1\dots N}(0)$ for all $N \ge 2$.
   - We classify the **complete** Lie point symmetry algebra $\mathfrak{g}_{\mathrm{pt}} = \{(X \in \mathfrak{sl}_2(\mathbb{C}), Y(v, \bar w), Z(v, \bar w), f_0(v, \bar w))\}$ (every generator is tangent to $z = 0$ and has identically vanishing linearized Weyl curvature $C^{(1)}[h(F)] \equiv 0$).
   - Its homogeneous sector ($F = 0$) is the **7-dimensional maximal parabolic** $\mathfrak{p}_7 = \mathrm{span}\{P_t, P_w, P_{\bar w}, D, J_{xy}, R_-, K_w\} \subset \mathfrak{so}(5, \mathbb{C})$; its inhomogeneous sector yields exact all-multiplicity ($N \ge 2$), all-order ($d \ge r$) soft Ward identities for $r = 0$ (exact vanishing), $r = 1$ (fixing and generalizing `arXiv:2411.04172`, whose naive external-leg $\partial_{E_a}$ formula fails at 5 points with relative error $\approx 0.325$), and $r = 2$ (exact subleading $\mathcal{O}(\varepsilon^2)$ soft graviton Ward identity and higher moments), plus closed-form **resummed finite-shift Ward identities** as $\omega_s \to 0$ at fixed $\eta = \omega_s \bar z_s$.

3. **Negative Verdict & Three Exact Obstructions (Theorem 3 / Section 5):**
   - **None** of $\mathfrak{g}_{\mathrm{TZ}}(\Lambda \neq 0)$, $\mathfrak{g}_P$, or $\mathfrak{g}_{\mathrm{LN}}$ is realized on the scalar Dirichlet correlators $\mathcal{M}(1^+, \dots, N^+, (N+1)^-)$ of `arXiv:2610.32957`:
     1. **Obstruction 1 ($\mathrm{SO}(3)$ no-go at 3 points):** $L_+ \in \mathfrak{so}(3) \subset \mathfrak{so}(5, \mathbb{C})$ fails on $\mathcal{M}_3$ and **no** single-leg multiplicative dressing $g_1(\vec k_1) g_2(\vec k_2) g_3(\vec k_3)$ can restore it: exact symbolic diagonal obstruction $\left.\partial_a \partial_b(L_+\mathcal{M}_3/\mathcal{M}_3)\right|_{b=a, E_3=2} = \frac{3a^3 - 2a^2 - 11a - 10}{2(3a + 2)^3} \neq \mathrm{const}$ (and $|\Delta(\partial_{k_{1t}}\partial_{k_{2t}} H)| \approx 5.04 \times 10^{-3} \neq 0$ on real Euclidean momenta).
     2. **Obstruction 2 (Termination at $r = 2$):** $\mathfrak{g}_{\mathrm{pt}}$ terminates at degree $r = 2$ in $(u, w)$ (pure residual light-cone diffeomorphisms with $C^{(1)} \equiv 0$, 2-step nilpotent ideal $I_1$, no $\mathfrak{so}(5,\mathbb{C})$); higher-spin $r \ge 3$ symmetries (with $C^{(1)} \neq 0$ turning on at $r \ge 4$) require nonlinear $\mathcal{O}(\phi^2)$ and non-tangential $\partial_v, \partial_\zeta$ terms mixing the Dirichlet source $J$ with $\Pi[J] = \partial_z\phi|_{z=0}$.
     3. **Obstruction 3 (Metric Dirichlet vs. self-duality):** Standard metric Dirichlet ($\delta g_{(0)ij} = 0 \implies \mathcal{B}_{ij} = 0$) annihilates pure self-duality ($C^{(-)} = 0 \implies \mathcal{B}^{(+)} = \pm i \mathcal{E}^{(+)} = 0 \implies C^{(+)} \equiv 0$). Meanwhile, the scalar Dirichlet condition $\Phi_P(0) = 0$ is *not* metric Dirichlet: the $1/z$ pole cancels in $h_{\bar w\bar w}$ leaving $h_{\bar w\bar w}|_{z=0} = -2\partial_z\Phi_P(0) = -2\mathcal{M} \neq 0$.

4. **Exact Restoration of $\mathfrak{g}_P \cong \mathcal{W}(\mathcal{L}_\Lambda w_{1+\infty})$ (Theorem 4 / Section 6):**
   - Realized either under **chiral self-dual boundary conditions** $C^{(-)}|_{z=0} = 0$ ($\mathcal{B}_{ij} = \pm i \mathcal{E}_{ij}$, twistor Poisson-BF on Legendrian boundary lines $\tau_\Lambda|_{L_x} = 0$), or under **standard metric Dirichlet conditions** $\delta g_{(0)ij} = 0$ in parity-invariant $\mathrm{AdS}_4$ gravity on the $\mathfrak{so}(5, \mathbb{C})$-covariant **helicity-paired modes** $W^p_{\bar m, m} = w^p_{\bar m, m} + \Lambda^{3-2p}\bar w^{3-p}_{\bar m, m}$ (`arXiv:2609.36764`, dual to `arXiv:2603.26459`).

## Contents

- [proof.md](proof.md): Complete self-contained mathematical proof (Theorems 1–4 and all derivations).
- [verify_all.py](verify_all.py): Independent 9-module symbolic (SymPy) and 50-digit numerical (`mpmath`) verification suite.
- [verification_output.txt](verification_output.txt): Recorded output from executing `verify_all.py` (all 9 modules passed).
- [log.md](log.md): Chronological research, derivation, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted timestamped session trajectory (`pc-trace/1-redacted`).
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproduction

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
