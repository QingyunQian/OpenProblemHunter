# Hausdorff dimension of power-law Riesz equilibrium supports outside the single-sphere regime

### Field

Mathematical Physics — Potential Theory, Statistical Mechanics & Riesz Gases

### Statement

Fix an ambient dimension $d \ge 2$, a Riesz interaction parameter $s \in (-2, d)$, a coupling constant $\gamma > 0$, and an external-field exponent $\alpha > \max\{0, -s\}$. Define the Riesz $s$-kernel $K_s : \mathbb{R}^d \to (-\infty, +\infty]$ by
$$K_s(x) := \begin{cases} \dfrac{1}{s\|x\|^s}, & s \neq 0, \\[6pt] -\log\|x\|, & s = 0, \end{cases}$$
where $\|x\|$ is the Euclidean norm on $\mathbb{R}^d$, and consider the power-law confining radial external field
$$V(x) := \frac{\gamma}{\alpha}\,\|x\|^\alpha.$$
Over the space $\mathcal{P}(\mathbb{R}^d)$ of Borel probability measures on $\mathbb{R}^d$, define the Riesz $s$-energy functional with external field $V$:
$$I_{s,V}(\mu) := \iint_{\mathbb{R}^d \times \mathbb{R}^d} \bigl(K_s(x - y) + V(x) + V(y)\bigr)\,d\mu(x)\,d\mu(y) \in (-\infty, +\infty].$$
Under the stated parameter hypotheses ($-2 < s < d$, $\gamma > 0$, $\alpha > \max\{0, -s\}$), $I_{s,V}$ admits a unique, compactly supported, rotationally invariant equilibrium probability measure $\mu_{\mathrm{eq}} \in \mathcal{P}(\mathbb{R}^d)$.

For $-2 < s < d - 3$, define the hypergeometric constant $c_{s,d}$ and logarithmic constant $b_d$ (Chafaï–Matzke–Saff–Vu–Womersley, `arXiv:2405.00120`, Eqs. (1.4)–(1.5)):
$$c_{s,d} := \frac{\Gamma\!\left(\frac{d}{2}\right)\Gamma(d - s - 1)}{\Gamma\!\left(\frac{d - s}{2}\right)\Gamma\!\left(d - \frac{s}{2} - 1\right)}, \qquad b_d := -\log 2 + \frac{1}{2}\!\left(\psi_0(d - 1) - \psi_0\!\left(\frac{d - 1}{2}\right)\right),$$
where $\psi_0$ is the digamma function, and define the sharp single-sphere threshold (Eq. (1.6)):
$$\alpha_{s,d} := \begin{cases} \max\!\left\{\dfrac{s\,c_{s,d}}{2 - 2 c_{s,d}},\; 2 - \dfrac{(s + 2)(d - s - 4)}{2(d - s - 3)}\right\}, & s \neq 0, \\[10pt] \max\!\left\{-\dfrac{1}{2 b_d},\; 2 - \dfrac{d - 4}{d - 3}\right\}, & s = 0. \end{cases}$$
By Theorem 1.2 of Chafaï–Matzke–Saff–Vu–Womersley (*Potential Anal.* **63**, 705–738, 2025), the equilibrium measure $\mu_{\mathrm{eq}}$ is supported on a single $(d-1)$-dimensional sphere $\mathbb{S}_{R_*}^{d-1}$ (with uniform measure $\sigma_{R_*}$ and $R_* = (c_{s,d}/(2\gamma))^{1/(\alpha+s)}$) if and only if $(s, \alpha)$ lies in the single-sphere regime
$$\mathcal{R}_{\mathrm{sphere}}(d) := \bigl\{(s, \alpha) : -2 < s < d - 3,\; \alpha \ge \alpha_{s,d}\bigr\}.$$


Outside $\mathcal R_{\mathrm{sphere}}(d)$, with all the strict admissibility inequalities above retained, is
$$\dim_H(\operatorname{supp}\mu_{\rm eq})=d$$
always true, or is there at least one admissible $d,s,\alpha,\gamma$ for which
$$\dim_H(\operatorname{supp}\mu_{\rm eq})<d?$$
Here the set being measured is the closed support of the equilibrium law.

### Best known result

The single-sphere criterion above is from Chafaï et al., Theorem 1.2. Dilating the equilibrium at $\gamma=1$ by $\gamma^{-1/(\alpha+s)}$ gives the case of general $\gamma$, since the two terms then scale by a common positive factor (up to an additive constant for the logarithm).

**Radial reduction.** Let $E$ consist of positive radii in the support of the radial pushforward. Rotational invariance and compactness give the entire sphere at every such radius. On each closed annulus bounded away from zero, polar coordinates have a Lipschitz inverse as well as a Lipschitz forward map. On each of finitely many sphere charts the product with a spherical patch adds $d-1$ to Hausdorff dimension. For the upper estimate, cover the radii by small intervals of lengths $h_i$ and each patch by $O(h_i^{1-d})$ balls at the corresponding scale. For the lower estimate take a Frostman measure of any exponent below the dimension of the compact radial slice times surface area on a smaller patch. A nonempty zero-dimensional slice already gives a sphere. Countable annuli therefore give $\dim_H(\operatorname{supp}\mu_{\rm eq})=d-1+\dim_H E$ when $E$ is nonempty. A possible origin adds only one point. An origin-only law is excluded by infinite energy for $s\ge0$ and by the energy decrease upon spreading to a sufficiently small sphere for $s<0$.

**Exact exclusion of one candidate.** At $(d,s,\alpha,\gamma)=(5,-1,3/2,1)$, $c=48/35$, $\alpha_{s,d}=24/13$ and the stationary single-sphere radius is $R=(24/35)^2$. For its potential $\Phi=K_s*\sigma_R+V$,
$$\Phi(0)-\Phi(R)=R(-1+c-c/3)=-3R/35<0.$$
This permits a strict energy decrease by moving a sufficiently small fraction of the mass to zero. It determines no support dimension of the actual minimizer.

**Numerical calibration.** A fixed 41-point radial grid on $[0,0.8]$ and 400 Frank–Wolfe steps suggest a central core and an outer shell, with about 0.2674 mass at radii up to 0.20 and 0.7318 between 0.50 and 0.66. These are grid-bin totals. They do not establish a continuum core, a spherical component or a dimension. Sampled potential comparisons and finite differences below are also numerical calibration only.

### Why it matters

The number of occupied radii alone cannot distinguish a full-dimensional support from a lower-dimensional family of shells.

### How an answer can be checked

Prove equality of the Hausdorff dimension with d for every admissible choice outside the stated regime, or prove a strict dimension drop for one such choice. A proposed example must identify the continuum equilibrium (for example by sufficient variational conditions) and prove the strict bound on its closed support. The grid experiment only calibrates the computation.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- M. Manskova (ed.), *Open problems UP24*, Section 1 ("When is the equilibrium support a sphere?", Robert Womersley and Edward Saff, Questions 1.1–1.3), https://arxiv.org/abs/2504.04845 (submitted Apr 7, 2025).
- D. Chafaï, R. W. Matzke, E. B. Saff, M. Q. H. Vu, and R. S. Womersley, *Riesz Energy with a Radial External Field: When is the Equilibrium Support a Sphere?*, Potential Analysis **63**, 705–738 (2025), https://doi.org/10.1007/s11118-024-10186-w, https://arxiv.org/abs/2405.00120 (Theorems 1.1–1.2, Section 1.3).
- D. Chafaï, E. B. Saff, and R. S. Womersley, *On the solution of a Riesz equilibrium problem and integral identities for special functions*, Journal of Mathematical Analysis and Applications **515**(1), 126367 (2022), https://doi.org/10.1016/j.jmaa.2022.126367.
- D. Chafaï, E. B. Saff, and R. S. Womersley, *Threshold condensation to singular support for a Riesz equilibrium problem*, Analysis and Mathematical Physics **13** (2023), https://doi.org/10.1007/s13324-023-00779-w.

- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3729#issuecomment-7889098122).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/7cba64d3bc04fb2e6386ffca9a8f7bf3e9604c13/proposals/riesz-power-law-dimension-reduction-dichotomy/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
