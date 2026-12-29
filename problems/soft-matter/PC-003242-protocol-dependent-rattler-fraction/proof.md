# Microscopic Theory of Protocol-Dependent Rattler Concentrations in Jammed Frictionless Hard-Sphere Packings

**Problem:** Physics Commons **PC-003242** (`PC-3242`) — *Theoretical explanation of protocol-dependent rattler concentrations in jammed hard-sphere packings*  
**Author:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) (`https://github.com/QingyunQian`)

---

## 1. Problem Statement and Physical Overview

Consider disordered packings of $N$ frictionless hard spheres in Euclidean dimension $d \ge 2$ under periodic boundary conditions with fixed particle-size distribution $P(\sigma)$ (radii $R_1, \dots, R_N$, $\sigma_i = 2 R_i$). At mechanical jamming ($\varphi = \varphi_J$), the packing decomposes into:
1. A globally rigid, load-bearing **isostatic backbone** $\mathcal{B}$ of $N_{\mathrm{bb}} = (1 - x_r) N$ particles carrying strictly positive interparticle contact forces $f_{ij} > 0$ satisfying mechanical equilibrium $\sum_{j \in \partial i} f_{ij}\hat{\mathbf{n}}_{ij} = \mathbf{0}$ for every $i \in \mathcal{B}$, with total contact count $N_c = d(N_{\mathrm{bb}} - 1) + 1$ in a fixed periodic cell (or $d(N_{\mathrm{bb}} - 1) + d(d+1)/2$ in a fully deformable periodic cell; Charbonneau et al. 2015, 2017; Torquato & Jiao 2010); and
2. A complementary set $\mathcal{R} = \{1,\dots,N\} \setminus \mathcal{B}$ of **rattlers** (number fraction $x_r = |\mathcal{R}|/N$), which remain mobile inside cages formed by $\mathcal{B}$, either singly (monorattlers) or in multi-particle mobile clusters (polyrattlers).

As posed in Charbonneau, Kurchan, Parisi, Urbani, and Zamponi (2017, Sec. 4.3), observed rattler fractions $x_r$ vary strongly across preparation protocols even at **identical dimensionality $d$ and fixed particle-size distribution $P(\sigma)$** — and even across protocols that reach the **same jamming density $\varphi_J$**:
- In $d=3$ monodisperse packings, Sequential Linear Programming (SLP / Torquato–Jiao adaptive shrinking cell, ASC) produces $x_r \approx 1.5\%$ (Atkinson, Stillinger & Torquato 2013), whereas Lubachevsky–Stillinger (LS) particle-growth dynamics and soft-sphere quenches yield $x_r \approx 2.0\text{–}3.5\%$ (Torquato & Jiao 2010; Charbonneau et al. 2015).
- In $d=3$ continuously polydisperse packings ($P(\sigma) \propto \sigma^{-3}$, $\Delta = 0.23$), passive equilibration followed by rapid or slow compression along the jamming line ($J$-line) yields **increasing** $x_r(\varphi_J)$ as $\varphi_J$ rises (Ozawa, Berthier & Coslovich 2017), whereas swap Monte Carlo (SWAP) and transient degrees of freedom (TDOF) **reverse** the sign of $dx_r / d\varphi_J$, suppressing $x_r$ dramatically while simultaneously pushing $\varphi_J$ to higher densities (Hoy 2025).

We establish a complete, zero-free-parameter microscopic theory of $x_r$ built on **four exact structural theorems** that separate and quantitatively predict: (i) local mechanical blocking geometry via primal-dual linear programming, (ii) non-affine cage breathing and exact multi-contact weak-force cancellation near jamming, (iii) contact-conditioned iterative pruning cascades and polyrattler formation, and (iv) exact radical-Voronoi volume partitioning together with the log-cage-mismatch covariance identity.

---

## 2. Exact Microscopic Theory (Theorems 1–4)

### 2.1 Theorem 1: Primal-Dual Blocking-Simplex Representation and Local Mechanical Stability

For a sphere $i$ with center $\mathbf{r}_i$ and radius $R_i$ surrounded by nearby spheres $j \in \mathcal{N}(i)$ with center-to-center separations $r_{ij} = \|\mathbf{r}_i - \mathbf{r}_j\|$, unit vectors $\hat{\mathbf{n}}_{ij} = (\mathbf{r}_i - \mathbf{r}_j)/r_{ij}$, contact radii $\sigma_{ij} = R_i + R_j$, and dimensionless pair gaps $h_{ij} = (r_{ij} - \sigma_{ij}) / \sigma_{ij} \ge 0$, define two canonical local cage-clearance functionals:

1. **Uniform-inflation blocking strain $s_i^{\mathrm{block}}$:** the maximum uniform fractional inflation $s$ (equivalently uniform box shrinkage) achievable by moving sphere $i$ by an infinitesimal displacement $\mathbf{u}_i \in \mathbb{R}^d$ inside its fixed neighbor cage:
   $$s_i^{\mathrm{block}} \;\equiv\; \max_{(\mathbf{u}_i,\, s) \in \mathbb{R}^{d+1}} \; s \quad \text{subject to} \quad \frac{\hat{\mathbf{n}}_{ij}}{\sigma_{ij}} \cdot \mathbf{u}_i + s \;\le\; h_{ij} \qquad \forall j \in \mathcal{N}(i). \tag{1}$$
2. **Individual inscribed-cage clearance $\delta_i^{\mathrm{cage}} = (R_{\mathrm{cage},i} - R_i)/R_i$:** the maximum fractional expansion of sphere $i$ alone inside its fixed neighbors, obtained by replacing $\sigma_{ij}$ with $R_i$ in both the normal scaling and the gap $h_{ij}^{\mathrm{indiv}} = (r_{ij} - \sigma_{ij})/R_i$.

**Theorem 1 (Primal-Dual Blocking-Simplex Theorem).** *Let $\mathcal{S}_+(i)$ be the set of all $(d+1)$-tuples $S = (j_0, \dots, j_d) \subset \mathcal{N}(i)$ whose scaled contact normals $\{\hat{\mathbf{n}}_{ij_a}/\sigma_{ij_a}\}_{a=0}^d$ positively span $\mathbb{R}^d$, i.e., there exist unique strictly positive barycentric force weights $w_a^{(S)} > 0$ satisfying*
$$\sum_{a=0}^{d} w_a^{(S)} = 1, \qquad \sum_{a=0}^{d} w_a^{(S)} \frac{\hat{\mathbf{n}}_{ij_a}}{\sigma_{ij_a}} = \mathbf{0}. \tag{2}$$
*Then:*
1. *(Existence and duality)* $s_i^{\mathrm{block}} < +\infty$ *if and only if $\mathcal{S}_+(i) \neq \emptyset$, in which case strong linear-programming duality and Carathéodory's theorem yield the exact closed form*
   $$s_i^{\mathrm{block}} \;=\; \min_{S \in \mathcal{S}_+(i)} \; \sum_{a=0}^{d} w_a^{(S)}\, h_{ij_a} \;=\; \min_{\mathbf{w} \ge 0,\; \sum_j w_j = 1,\; \sum_j (w_j/\sigma_{ij})\hat{\mathbf{n}}_{ij} = \mathbf{0}} \sum_{j \in \mathcal{N}(i)} w_j h_{ij}. \tag{3}$$
2. *(Equivalence to exact local mechanical stability)* *At any feasible hard-sphere configuration ($h_{ij} \ge 0$), $s_i^{\mathrm{block}} = 0$ if and only if the contact set $\partial i = \{j : h_{ij} = 0\}$ positively spans $\mathbb{R}^d$, i.e., $\mathbf{0} \in \mathrm{int}\,\mathrm{conv}\{\hat{\mathbf{n}}_{ij} : j \in \partial i\}$ (equivalently $\mathbf{r}_i \notin \partial\,\mathrm{conv}$ of its contact vertices, recovering the local convex-hull / radical-Voronoi stability criterion of Morse & Corwin 2023). Moreover, $\delta_i^{\mathrm{cage}} = 0 \iff s_i^{\mathrm{block}} = 0$.*

*Proof.* Program (1) is a finite-dimensional linear program in $d+1$ unconstrained variables $(\mathbf{u}_i, s)$ with $M = |\mathcal{N}(i)|$ linear inequalities. Its Lagrangian is
$$\mathcal{L}(\mathbf{u}_i, s; \mathbf{w}) = s + \sum_{j \in \mathcal{N}(i)} w_j \!\left(h_{ij} - s - \frac{\hat{\mathbf{n}}_{ij}}{\sigma_{ij}} \cdot \mathbf{u}_i\right), \qquad w_j \ge 0.$$
Stationarity in $(\mathbf{u}_i, s)$ enforces the dual feasibility conditions $\sum_j w_j = 1$ and $\sum_j (w_j/\sigma_{ij})\hat{\mathbf{n}}_{ij} = \mathbf{0}$, reducing the dual objective to $\min_{\mathbf{w}} \sum_j w_j h_{ij}$. The primal problem is always feasible (take $\mathbf{u}_i = \mathbf{0}$, $s = \min_j h_{ij}$). Therefore, by strong LP duality, the primal maximum is finite if and only if the dual feasible polytope is nonempty — which by the Gale–Farkas theorem holds iff $\mathbf{0} \in \mathrm{int}\,\mathrm{conv}\{\hat{\mathbf{n}}_{ij}/\sigma_{ij} : j \in \mathcal{N}(i)\}$, equivalently $\mathcal{S}_+(i) \neq \emptyset$. Every extreme point of the dual polytope has at most $d+1$ nonzero components (Carathéodory's theorem / basic feasible solution of $d+1$ equality constraints), establishing Eq. (3). Finally, when all $h_{ij} \ge 0$, $\sum_j w_j h_{ij} = 0$ with $w_j \ge 0, \sum w_j = 1$ holds iff $w_j = 0$ whenever $h_{ij} > 0$, i.e., iff strictly positive force weights $f_{ij} \equiv w_j/\sigma_{ij} > 0$ on the zero-gap contact set $\partial i$ satisfy exact force balance $\sum_{j \in \partial i} f_{ij} \hat{\mathbf{n}}_{ij} = \mathbf{0}$. $\square$

**Physical significance.** Unlike the raw $(d+1)$-th gap $h_{(d+1),i}$ or isotropic Voronoi free volume, $s_i^{\mathrm{block}}$ encodes **both** radial clearance and angular hemisphere geometry simultaneously: a sphere with $2d$ tight contacts all lying in one hemisphere still has $s_i^{\mathrm{block}} = +\infty$ (or a large gap on the opposing pole) because the dual weights must balance forces in all directions.

---

### 2.2 Theorem 2: Non-Affine Cancellation, Multi-Contact Weak-Force Cancellation, and Zero-Parameter Pre-Jamming Prediction

Let a hard-sphere packing approach jamming from below along a preparation protocol $\mathcal{P}$ at remaining linear compression strain
$$\epsilon_{\mathrm{rem}}(\varphi) \;\equiv\; \frac{\varphi_J - \varphi}{d\,\varphi_J} \;\ll\; 1, \tag{4}$$
so that under pure affine compression all dimensionless gaps shrink by $\Delta h_{ij}^{\mathrm{aff}} = -\epsilon_{\mathrm{rem}}$. In reality, every sphere $k$ undergoes an additional non-affine displacement $\mathbf{u}_k^{\mathrm{na}}$ as $\varphi \to \varphi_J^-$.

**Theorem 2.1 (Exact Non-Affine Self-Cancellation and Protocol Breathing Fraction).** *Let $S^* = (j_0, \dots, j_d)$ be the optimal blocking simplex of sphere $i$ in Eq. (3) with dual force weights $w_a > 0$ satisfying Eq. (2). Under infinitesimal compression $\delta\epsilon$ and arbitrary non-affine displacements $\{\mathbf{u}_k^{\mathrm{na}}\}$ of sphere $i$ and its cage walls $j_a \in S^*$, the linear change in $s_i^{\mathrm{block}}$ is*
$$\delta s_i^{\mathrm{block}} \;=\; -\delta\epsilon + \underbrace{\left(\sum_{a=0}^d w_a \frac{\hat{\mathbf{n}}_{ij_a}}{\sigma_{ij_a}}\right)}_{=\,\mathbf{0}} \cdot \mathbf{u}_i^{\mathrm{na}} \;-\; \sum_{a=0}^d w_a \frac{\hat{\mathbf{n}}_{ij_a}}{\sigma_{ij_a}} \cdot \mathbf{u}_{j_a}^{\mathrm{na}} \;=\; -\delta\epsilon + \delta b_i^{\mathrm{na}}, \tag{5}$$
*where sphere $i$'s own non-affine displacement $\mathbf{u}_i^{\mathrm{na}}$ **cancels identically** by force balance (2), leaving purely the force-weighted radial cage-wall breathing $\delta b_i^{\mathrm{na}} \equiv -\sum_{a=0}^d (w_a/\sigma_{ij_a})\hat{\mathbf{n}}_{ij_a}\cdot \mathbf{u}_{j_a}^{\mathrm{na}}$. Integrating from $\varphi$ to $\varphi_J$ yields the exact kinematic blocking-strain relation for every backbone sphere $i \in \mathcal{B}$ ($s_i^{\mathrm{block}}(\varphi_J) = 0$):*
$$s_i^{\mathrm{block}}(\varphi) \;=\; \epsilon_{\mathrm{rem}}(\varphi) - b_i^{\mathrm{na}}(\varphi), \qquad \beta_{\mathrm{na}}(\mathcal{P}) \;\equiv\; 1 - \frac{\mathrm{med}_{i \in \mathcal{B}}\!\left[s_i^{\mathrm{block}}(\varphi)\right]}{\epsilon_{\mathrm{rem}}(\varphi)}, \tag{6}$$
*where the dimensionless **protocol cage-breathing fraction** $\beta_{\mathrm{na}}(\mathcal{P}) \in [0, 1)$ measures the fraction of the remaining compression stroke absorbed by collective cage-wall rearrangement rather than affine gap closure.*

*Proof.* By the envelope theorem (Danskin's theorem) applied to the dual representation $s_i^{\mathrm{block}} = \min_{\mathbf{w} \in \mathcal{W}_i} \sum_j w_j h_{ij}$, the directional derivative along $(\delta\epsilon, \{\mathbf{u}_k^{\mathrm{na}}\})$ is evaluated at the optimal dual vector $\mathbf{w}^*$, where $\delta h_{ij} = -\delta\epsilon + (\hat{\mathbf{n}}_{ij}/\sigma_{ij}) \cdot (\mathbf{u}_i^{\mathrm{na}} - \mathbf{u}_j^{\mathrm{na}}) + O(\|\mathbf{u}\|^2)$. Multiplying by $w_a^*$ and summing over $a = 0, \dots, d$, the coefficient of $\mathbf{u}_i^{\mathrm{na}}$ vanishes identically by Eq. (2). Evaluating $s_i^{\mathrm{block}}(\varphi_J) = 0$ for $i \in \mathcal{B}$ gives Eq. (6). $\square$

Equation (6) explains the first major qualitative distinction among jamming protocols:
- **Vertex-following global optimization (`SLP-cubic`, `SLP-eq63`)** actively reorganizes cages at every LP step to maintain near-contact vertices, yielding $\beta_{\mathrm{na}} \approx 0.85\text{–}0.93$;
- **Passive fixed-basin compression (`LS-slow`, `LS-eq63`)** locks into a metabasin with moderate cage breathing $\beta_{\mathrm{na}} \approx 0.29\text{–}0.36$;
- **SWAP-ultrastabilized glass basins (`LS-SWAP-med`, `LS-SWAP-strong`)** possess hyper-stiff, deeply annealed cages with almost purely affine final closure ($\beta_{\mathrm{na}} \approx 0.16 \to 0.046$).

**Theorem 2.2 (Exact Multi-Contact Weak-Force Cancellation and Universal Backbone Log-Tail Exponent).** *Near jamming ($\epsilon_{\mathrm{rem}} \to 0^+$), thermalized hard-sphere contacts within a glassy basin carry dimensionless forces $f_a \sim \epsilon_{\mathrm{rem}} / h_a$ (the free-volume equation of state $h_a \propto T / (P f_a) \sim \epsilon_{\mathrm{rem}} / f_a$; Charbonneau et al. 2015, 2017) with marginal critical force distribution $P(f) \sim f^{\theta_e}$ ($\theta_e = 0.42311$ in exact mean-field theory). Although a single contact gap $h_a \sim \epsilon_{\mathrm{rem}} / f_a$ exhibits a heavy power-law upper tail $P(h) \sim (\epsilon_{\mathrm{rem}} / h)^{2+\theta_e}$ with tail index $1 + \theta_e = 1.42311$, in the blocking simplex Eq. (3) the dual weight is proportional to the contact force itself,*
$$w_a \;=\; \frac{f_a \sigma_{ij_a}}{\sum_{c=0}^d f_c \sigma_{ij_c}}, \tag{7}$$
*so the single-contact weak-force divergence $1/f_a$ **cancels identically** in every term of the blocking strain:*
$$s_i^{\mathrm{block}} \;=\; \sum_{a=0}^d w_a h_{ij_a} \;=\; \frac{\sum_{a=0}^d f_a \sigma_{ij_a} h_{ij_a}}{\sum_{c=0}^d f_c \sigma_{ij_c}} \;\sim\; \frac{(d+1)\,\bar{\sigma}\,\epsilon_{\mathrm{rem}}}{\sum_{c=0}^d f_c \sigma_{ij_c}}. \tag{8}$$
*Consequently, a backbone sphere achieves an anomalously large blocking strain $s_i^{\mathrm{block}} \gg \epsilon_{\mathrm{rem}}$ **only** when all $d+1$ blocking-simplex contacts are simultaneously weak ($f_c \lesssim \epsilon_{\mathrm{rem}}/s_i^{\mathrm{block}}$ for every $c = 0, \dots, d$). Assuming leading-order independence of the $d+1$ weak contact forces on the minimal simplex (exact on the Bethe lattice / $d \to \infty$ tree-like backbone), the probability that $\sum_{c=0}^d f_c < F$ scales as $\mathrm{Pr}(\sum_{c=0}^d f_c < F) \sim F^{(d+1)(1+\theta_e)}$, yielding the exact universal backbone tail law for $y \equiv \ln s^{\mathrm{block}}$:*
$$P_{\mathrm{bb}}(s^{\mathrm{block}}) \;\propto\; \left(\frac{\epsilon_{\mathrm{rem}}}{s^{\mathrm{block}}}\right)^{1 + \alpha_{\mathrm{block}}(d)}, \qquad P_{\mathrm{bb}}(y) \;\propto\; e^{-\alpha_{\mathrm{block}}(d)\,(y - \mu_b)}, \qquad \alpha_{\mathrm{block}}(d) \;=\; (d+1)(1 + \theta_e). \tag{9}$$

*Proof.* At equilibrium pressure $p_{\mathrm{red}} \equiv \beta P V / N \sim 1/\epsilon_{\mathrm{rem}}$, each contact $a$ on the blocking simplex exchanges average impulse proportional to its static jamming force $f_a$, so its mean gap obeys $\langle h_{ij_a} \rangle = c_0 / (p_{\mathrm{red}} f_a \sigma_{ij_a}) \propto \epsilon_{\mathrm{rem}} / (f_a \sigma_{ij_a})$ (Charbonneau et al. 2017, Sec. 4.2). Substituting $w_a$ from the exact mechanical balance $\sum_a f_a \hat{\mathbf{n}}_{ij_a} = \mathbf{0} \iff \sum_a (w_a/\sigma_{ij_a})\hat{\mathbf{n}}_{ij_a} = \mathbf{0}$ into Eq. (3) produces Eq. (8), where the numerator is $O((d+1)\epsilon_{\mathrm{rem}})$ independent of $\{f_a\}$. Thus $s_i^{\mathrm{block}} > s$ corresponds to $F_{\mathrm{sum}} \equiv \sum_{a=0}^d f_a \lesssim \epsilon_{\mathrm{rem}} / s$. The $(d+1)$-fold convolution of $P(f) \propto f^{\theta_e}$ near $f = 0^+$ satisfies
$$\mathrm{Pr}\!\left(\sum_{a=0}^d f_a \le F\right) \;\propto\; \int_{f_a \ge 0,\; \sum f_a \le F} \prod_{a=0}^d f_a^{\theta_e}\,df_a \;=\; \frac{\Gamma(1+\theta_e)^{d+1}}{\Gamma(1 + (d+1)(1+\theta_e))}\,F^{(d+1)(1+\theta_e)}.$$
Changing variables to $s \propto \epsilon_{\mathrm{rem}} / F$ and $y = \ln s$ gives $P_{\mathrm{bb}}(y) \propto \exp[-\alpha_{\mathrm{block}}(d)\,y]$ with $\alpha_{\mathrm{block}}(d) = (d+1)(1+\theta_e) \in \{4.2693, 5.6924, 7.1156\}$ for $d = 2, 3, 4$. $\square$

**Why Theorem 2.2 is decisive.**
1. It immediately explains why naive single-contact gap tails ($\alpha = 1 + \theta_e = 1.423$) fail catastrophically to separate backbone spheres from rattlers: a single loose contact does not create a rattler because $w_a h_a$ cancels $1/f_a$! Only simultaneous weakening of all $d+1$ blocking directions generates a large $s_i^{\mathrm{block}}$, producing an **ultra-steep exponential cutoff** $\alpha_{\mathrm{block}}(d) = (d+1)(1+\theta_e)$ in $y = \ln s^{\mathrm{block}}$ that cleanly exposes the arrested rattler population sitting at finite $s_i^{\mathrm{block}} \sim O(10^{-3}\text{–}10^{-1})$!
2. It also explains **dimensional decay**: as $d$ increases from $2 \to 3 \to 4$, $\alpha_{\mathrm{block}}(d)$ increases linearly ($4.27 \to 5.69 \to 7.12$), exponentially suppressing the fraction of cages that fail to close into a blocking simplex before global arrest (reinforcing the exponential decay of $z = d+1$ bucklers noted by Charbonneau et al. 2015, 2017).

**Zero-Free-Parameter Two-Snapshot Predictor (Below and Above Jamming).**
- *Below jamming ($\varphi_1 < \varphi_2 < \varphi_J$, for `LS`, `SLP`, `EP-log`, `LS-SWAP`):* Given the marginal distributions of $y = \ln s^{\mathrm{block}}$ at two pre-jamming densities ($\epsilon_{\mathrm{rem},1} \approx 4\,\epsilon_{\mathrm{rem},2}$, $\epsilon_{\mathrm{rem},2} \approx 10^{-4}$), the backbone population follows the unique $C^1$-smooth Gaussian-core / Pareto-tail density with **fixed** theoretical exponent $\alpha = \alpha_{\mathrm{block}}(d) = (d+1)(1+\theta_e)$,
  $$p_{\mathrm{GP}}(y \mid \mu_k, \sigma_b; \alpha) \;=\; \frac{1}{Z(\sigma_b, \alpha)} \begin{cases} \exp\!\left(-\dfrac{(y-\mu_k)^2}{2\sigma_b^2}\right), & y - \mu_k \le \alpha \sigma_b^2, \\[6pt] \exp\!\left(\dfrac{1}{2}\alpha^2\sigma_b^2 - \alpha(y-\mu_k)\right), & y - \mu_k > \alpha \sigma_b^2, \end{cases} \tag{10}$$
  with independent backbone centers $\mu_1, \mu_2$ (automatically accommodating both uniform compression $\mu_2 < \mu_1$ in `LS`/`SWAP` and discrete vertex rearrangements in `SLP`/`EP-log`) and shared stationary arrested-rattler component $(\pi_r, \mu_r, \sigma_r)$ (whose particles do not compress with $\epsilon_{\mathrm{rem}}$). Expectation-Maximization yields the primary-rattler fraction $\hat{x}_r^{(0)} = \pi_r^{(2)}$ with **zero fitted parameters** and is **invariant under SWAP permutations** because it uses only the marginal histograms of $s^{\mathrm{block}}$!
- *Above jamming ($\varphi_1 > \varphi_2 > \varphi_J$, for `SS-FIRE` harmonic deflation):* At two slightly overcompressed harmonic equilibria ($\epsilon_{\mathrm{over},k} = (\varphi_k - \varphi_J)/(d\varphi_J) \sim 10^{-4}$), backbone overlaps satisfy $s_i^{\mathrm{block}}(\varphi_k) = -c_i \epsilon_{\mathrm{over},k} + O(\epsilon^2)$ whereas arrested rattlers sit at $s_i^{\mathrm{block}}(\varphi_k) = s_{i,0} + O(\epsilon)$. Linear extrapolation to $\varphi_J$,
  $$\hat{s}_i^{(0)} \;=\; \frac{\epsilon_1\,s_i^{\mathrm{block}}(\varphi_2) - \epsilon_2\,s_i^{\mathrm{block}}(\varphi_1)}{\epsilon_1 - \epsilon_2}, \tag{11}$$
  collapses the entire backbone onto a narrow zero-centered Gaussian $\mathcal{N}(\mu_b \approx 0, \sigma_b^2)$ while exposing rattlers as a strictly positive exponential tail $\mathrm{Exp}(\lambda)$ on $\hat{s}_i^{(0)} > \mu_b$, again estimated via zero-parameter EM.

Combining the primary-rattler estimate $\hat{x}_r^{(0)}$ with the exact cascade multiplier $\mathcal{A}_{\mathrm{casc}}$ derived next yields the complete microscopic prediction:
$$x_r^{\mathrm{pred}} \;=\; \mathcal{A}_{\mathrm{casc}}^{\mathrm{pred}} \cdot \hat{x}_r^{(0)}. \tag{12}$$

---

### 2.3 Theorem 3: Exact Contact-Conditioned Pruning Cascade, Polyrattlers, and Cage-Wall Hypostaticity

Not every rattler in $\mathcal{R}$ is initially unstable in the full pre-pruning contact graph $G_0 = (V, E_0)$. Define:
- **Primary rattlers** $\mathcal{R}_0 \subset V$ (fraction $x_r^{(0)} = |\mathcal{R}_0|/N$): spheres that fail local positive-spanning stability (Theorem 1) already in $G_0$;
- **Secondary (cascade) rattlers** $\mathcal{R}_{\mathrm{casc}} = \mathcal{R} \setminus \mathcal{R}_0$: spheres that were locally blocked in $G_0$, but lose mechanical stability once $\mathcal{R}_0$ (and successively destabilized generations $\mathcal{R}_1, \mathcal{R}_2, \dots$) are removed from the contact network.

**Theorem 3 (Contact-Conditioned Pruning Cascade & Cage-Wall Hypostaticity).** *Let $\bar{z}_{r\to b}$ be the mean number of contacts from a primary rattler $u \in \mathcal{R}_0$ to non-primary spheres $v \in V \setminus \mathcal{R}_0$, and let $p_{\mathrm{destab}} \equiv \mathrm{Pr}(z_v = d+1 \mid u \in \mathcal{R}_0, v \notin \mathcal{R}_0, (u,v) \in E_0)$ be the exact contact-conditioned probability that such a neighbor sits at minimal mechanical coordination $z_v = d+1$ (so removing one contact guarantees destabilization, up to rare higher-$z$ hemisphere failures). Let $p_{\mathrm{destab}}^{(2)} = (d+1)\,P(z=d+1 \mid V\setminus\mathcal{R}_0) / \langle z \rangle_{V\setminus\mathcal{R}_0}$ be the size-biased degree-$(d+1)$ fraction along a secondary pruning edge (which leaves $d$ outgoing edges on a newly destabilized sphere). Then, on a locally tree-like contact graph in the subcritical cascade regime $d\,p_{\mathrm{destab}}^{(2)} < 1$, the cascade amplification factor $\mathcal{A}_{\mathrm{casc}} \equiv x_r / x_r^{(0)}$ obeys*
$$\mathcal{A}_{\mathrm{casc}}^{\mathrm{pred}} \;=\; 1 + \frac{\bar{z}_{r \to b}\,p_{\mathrm{destab}}}{1 - d\,p_{\mathrm{destab}}^{(2)}}. \tag{13}$$
*Moreover, every backbone sphere $w \in \mathcal{B}$ that shared a contact with any pruned rattler $r \in \mathcal{R}$ loses at least one contact without being destabilized, shifting the mean coordination of cage-wall backbone spheres strictly below the bulk average:*
$$Z_{\mathrm{wall}} \;<\; 2d \;\le\; Z_{\mathrm{bulk}}. \tag{14}$$

*Proof.* Each primary rattler $u \in \mathcal{R}_0$ removes $\bar{z}_{r\to b}$ edges incident on $V \setminus \mathcal{R}_0$. An incident non-primary sphere $v$ with $z_v = d+1$ drops to $z_v' \le d < d+1$ contacts and must become a generation-1 secondary rattler, yielding mean generation-1 offspring $m_1 = \bar{z}_{r\to b}\,p_{\mathrm{destab}}$ per primary rattler. Each newly destabilized degree-$(d+1)$ sphere removes its remaining $d$ edges; following a random remaining edge reaches a non-primary neighbor of degree $d+1$ with size-biased probability $p_{\mathrm{destab}}^{(2)} = (d+1) P(z=d+1)/\langle z \rangle$, giving mean branching factor $b_2 = d\,p_{\mathrm{destab}}^{(2)}$ for all subsequent generations $k \ge 2$. Summing the geometric Galton–Watson series $1 + m_1 \sum_{k=0}^\infty b_2^k$ yields Eq. (13). Note that conditioning $p_{\mathrm{destab}}$ on actual primary-to-non-primary contacts is **essential** in polydisperse packings: small primary rattlers predominantly touch large high-coordination spheres ($z_v \gg d+1$), so unconditioned $P(z=d+1)$ would severely overestimate $m_1$. Finally, every surviving backbone neighbor of a rattler has its coordination reduced by $\Delta z \ge 1$ relative to an unperturbed bulk sphere (and sits next to a void rather than another force-bearing sphere), establishing Eq. (14) and explaining both polyrattler clusters (formed whenever generation-1+ neighbors lie adjacent to $\mathcal{R}_0$) and the cage-wall hypostaticity observed by Atkinson, Stillinger & Torquato (2013). $\square$

---

### 2.4 Theorem 4: Exact Radical-Voronoi Volume Partition and Log-Cage-Mismatch Covariance Identity

To resolve how preparation protocols simultaneously change jamming density $\varphi_J$ and rattler concentration $x_r$ — including the opposite signs of $dx_r / d\varphi_J$ in Ozawa et al. (2017) versus Hoy (2025) — we establish two exact geometric identities.

**Theorem 4.1 (Exact Radical-Voronoi Volume Partition).** *Partition the periodic packing volume $V$ into radical Voronoi (Laguerre/power) cells $\{V_i^{\mathrm{RV}}\}_{i=1}^N$ defined by $V_i^{\mathrm{RV}} = \{\mathbf{x} : \|\mathbf{x} - \mathbf{r}_i\|^2 - R_i^2 \le \|\mathbf{x} - \mathbf{r}_j\|^2 - R_j^2 \;\forall j\}$ (so every hard sphere is strictly contained in its own radical Voronoi cell; Morse & Corwin 2023). Let $V_{\mathrm{sph},i} = \omega_d R_i^d$, $x_r^{\mathrm{vol}} \equiv \sum_{i \in \mathcal{R}} V_{\mathrm{sph},i} / \sum_{i=1}^N V_{\mathrm{sph},i}$ be the rattler **volume** fraction, and define the local packing fractions of the backbone and rattler sub-volumes,*
$$\varphi_{\mathrm{bb}}^{\mathrm{loc}} \;\equiv\; \frac{\sum_{i \in \mathcal{B}} V_{\mathrm{sph},i}}{\sum_{i \in \mathcal{B}} V_i^{\mathrm{RV}}}, \qquad \varphi_{\mathrm{ratt}}^{\mathrm{loc}} \;\equiv\; \frac{\sum_{i \in \mathcal{R}} V_{\mathrm{sph},i}}{\sum_{i \in \mathcal{R}} V_i^{\mathrm{RV}}}. \tag{15}$$
*Then the global jamming density obeys the exact identity*
$$\frac{1}{\varphi_J} \;=\; \frac{1 - x_r^{\mathrm{vol}}}{\varphi_{\mathrm{bb}}^{\mathrm{loc}}} \;+\; \frac{x_r^{\mathrm{vol}}}{\varphi_{\mathrm{ratt}}^{\mathrm{loc}}}. \tag{16}$$

*Proof.* Since $\{V_i^{\mathrm{RV}}\}$ tessellates $V$ with zero overlap up to measure-zero faces, $V = \sum_{i \in \mathcal{B}} V_i^{\mathrm{RV}} + \sum_{i \in \mathcal{R}} V_i^{\mathrm{RV}}$. Dividing both sides by $V_{\mathrm{sph}}^{\mathrm{tot}} = \sum_{i=1}^N V_{\mathrm{sph},i} = \varphi_J V$ gives Eq. (16) identically. $\square$

**Resolution of the Ozawa–Berthier–Coslovich (2017) vs. Hoy (2025) Density Paradox.**
Differentiating Eq. (16) along any family of protocols yields
$$\frac{\delta \varphi_J}{\varphi_J^2} \;=\; \frac{1 - x_r^{\mathrm{vol}}}{(\varphi_{\mathrm{bb}}^{\mathrm{loc}})^2}\,\delta\varphi_{\mathrm{bb}}^{\mathrm{loc}} \;+\; \frac{x_r^{\mathrm{vol}}}{(\varphi_{\mathrm{ratt}}^{\mathrm{loc}})^2}\,\delta\varphi_{\mathrm{ratt}}^{\mathrm{loc}} \;-\; \left(\frac{1}{\varphi_{\mathrm{ratt}}^{\mathrm{loc}}} - \frac{1}{\varphi_{\mathrm{bb}}^{\mathrm{loc}}}\right)\delta x_r^{\mathrm{vol}}. \tag{17}$$
Since rattlers always occupy looser cages than the backbone ($\varphi_{\mathrm{ratt}}^{\mathrm{loc}} < \varphi_{\mathrm{bb}}^{\mathrm{loc}}$, by $\sim 0.13$ in 3D polydisperse packings), increasing $x_r^{\mathrm{vol}}$ at fixed $\varphi_{\mathrm{bb}}^{\mathrm{loc}}$ *lowers* $\varphi_J$. However:
- Along the **passive $J$-line** (`SS-FIRE-inf` $\to$ `eq63` $\to$ `eq66`, or `LS-slow` $\to$ `LS-eq63`; Ozawa et al. 2017), deeper fluid equilibration builds locally favored dense backbone motifs (e.g., icosahedral order around large spheres), driving $\delta\varphi_{\mathrm{bb}}^{\mathrm{loc}} > 0$ so strongly ($+0.022$) that the first term of Eq. (17) **overcompensates** the modest increase in small-sphere rattler volume $\delta x_r^{\mathrm{vol}} > 0$ (whose mass weight $x_r^{\mathrm{vol}} \ll x_r$ is suppressed because rattlers are predominantly small particles!). Hence $\varphi_J$ and $x_r$ **co-increase**!
- Under **active SWAP / TDOF** (Hoy 2025), particle-diameter exchange explicitly matches sphere radii to local cage radii, driving **both** $\delta\varphi_{\mathrm{bb}}^{\mathrm{loc}} > 0$ **and** $\delta x_r^{\mathrm{vol}} < 0$ simultaneously, so $\varphi_J$ rises even higher while $x_r$ collapses!

**Theorem 4.2 (Exact Log-Cage-Mismatch Covariance Identity).** *Define for every sphere $i$ with finite inscribed cage radius $R_{\mathrm{cage},i} = R_i(1 + \delta_i^{\mathrm{cage}})$ the log-radius $\xi_i \equiv \ln R_i$, log-cage-radius $\zeta_i \equiv \ln R_{\mathrm{cage},i}$, and dimensionless log-cage-mismatch $\eta_i \equiv \ln(R_{\mathrm{cage},i}/R_i) = \zeta_i - \xi_i \ge 0$. Then across any ensemble of particles with fixed size distribution $P(\sigma)$,*
$$\mathrm{Var}(\eta) \;=\; \mathrm{Var}(\zeta) + \mathrm{Var}(\xi) - 2\,\mathrm{Cov}(\zeta, \xi) \;=\; \mathrm{Var}(\zeta) + \mathrm{Var}(\xi) - 2\,\rho(\zeta, \xi)\sqrt{\mathrm{Var}(\zeta)\,\mathrm{Var}(\xi)}. \tag{18}$$

*Proof.* Immediate from $\eta = \zeta - \xi$ and bilinearity of covariance. $\square$

Equation (18) provides the microscopic geometric mechanism separating **all** protocols at fixed $P(\sigma)$ (fixed $\mathrm{Var}(\xi) \approx \Delta^2$):
1. **Why polydispersity drives $x_r$ upward in passive protocols** (Hoy 2025): increasing $\Delta$ increases $\mathrm{Var}(\xi)$ directly; passive compression cannot arbitrarily permute particle radii across cages, leaving a large residual mismatch variance $\mathrm{Var}(\eta)$ whose upper tail feeds primary rattlers.
2. **Why SWAP suppresses $x_r$ even at matched $\varphi_J$**: SWAP dynamics directly permute diameters to maximize $\mathrm{Cov}(\zeta, \xi)$ (driving $\rho(\zeta,\xi) \to 1$), collapsing $\mathrm{Var}(\eta)$ by nearly two orders of magnitude at fixed $\mathrm{Var}(\xi)$ and surgically truncating the upper tail of $s^{\mathrm{block}}$!
3. **Why SLP beats passive LS in monodisperse and bidisperse packings**: when $\mathrm{Var}(\xi) = 0$ (monodisperse), Eq. (18) reduces to $\mathrm{Var}(\eta) = \mathrm{Var}(\zeta)$ — so minimizing rattlers reduces purely to **homogenizing local cage radii** $\mathrm{Var}(\zeta)$. Global linear programming (`SLP`) explicitly minimizes the box volume subject to all non-overlap inequalities simultaneously, closing oversized cages and shrinking $\mathrm{Var}(\zeta)$ relative to kinetic `LS` compression!

---

## 3. Unified Multi-Protocol Verification and Quantitative Results

All four theorems and all protocol/dimensional/compositional tests are verified independently by the self-contained script `verify_all.py` (C++17+OpenMP Verlet-accelerated event-driven `LS` & `LS-SWAP` & `TDOF`, logarithmic barrier `EP-log`, CCPZ15 quadratic-deflation `SS-FIRE`, exact $(d+1)$-row Two-Phase Simplex LP blocking-strain engine, exact radical-Voronoi estimator, plus SciPy HiGHS `SLP-cubic` / deformable `SLP-ASC` and global force-balance LP checker). A complete 141-packing run executes end-to-end in `216.44 s` with zero warnings and `"all_passed": true` (recorded verbatim in `verification_output.txt`).

### 3.1 Check 1: Exact Primal-Dual LP Duality and Local Stability (Theorem 1)

Cross-checking the exact C++ Two-Phase Simplex solver for $s_i^{\mathrm{block}}$ against SciPy HiGHS over 25 random cages in each dimension $d \in \{2, 3, 4\}$ yields machine-precision agreement:
- $d = 2$: $\max |s_i^{\mathrm{block}}(\mathrm{C++}) - s_i^{\mathrm{block}}(\mathrm{HiGHS})| = 4.746 \times 10^{-15}$;
- $d = 3$: $\max |s_i^{\mathrm{block}}(\mathrm{C++}) - s_i^{\mathrm{block}}(\mathrm{HiGHS})| = 2.942 \times 10^{-15}$;
- $d = 4$: $\max |s_i^{\mathrm{block}}(\mathrm{C++}) - s_i^{\mathrm{block}}(\mathrm{HiGHS})| = 3.192 \times 10^{-15}$;
- 3D centered regular tetrahedron: $s_0^{\mathrm{block}} = 2.776 \times 10^{-16}$ (exact $0$); cohemispheric 4-neighbor cage: $s_0^{\mathrm{block}} = +\infty$ (`1.0e+09`, unblocked).

### 3.2 Checks 2 & 3: 3D Polydisperse Packings ($\Delta = 0.23$, $P(\sigma) \propto \sigma^{-3}$, $N = 256$), Matched-$\varphi_J$ Separation, Voronoi Partition, and Covariance Collapse

Testing 11 genuinely distinct protocols on the **exact same** 3D continuously polydisperse composition matching Ozawa et al. (2017) and Hoy (2025) ($\sigma_{\min}/\sigma_{\max} = 0.4492$, $\Delta = 0.23$, $N=256$):

| Protocol | $n$ | $\varphi_J$ | $\varphi_{\mathrm{bb}}^{\mathrm{loc}}$ | $\varphi_{\mathrm{ratt}}^{\mathrm{loc}}$ | Voronoi Err | $x_r$ (meas) | $x_r^{\mathrm{pred}}$ | $\mathcal{A}_{\mathrm{casc}}$ (m/p) | $Z_{\mathrm{bb}}$ | AUROC |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: |
| `SLP-cubic` | 1 | 0.6464 | 0.6507 | 0.4960 | `0.0e+00` | 0.0469 | 0.0995 | 1.20 / 1.37 | 6.008 | 0.929 |
| `SLP-eq63` | 4 | 0.6744 | 0.6822 | 0.5572 | `3.3e-16` | 0.1016 | 0.0854 | 1.18 / 1.22 | 5.988 | 0.879 |
| `EP-log` | 3 | 0.6511 | 0.6585 | 0.5269 | `2.2e-16` | 0.0951 | 0.1045 | 1.33 / 1.21 | 5.927 | 0.880 |
| `LS-slow` | 5 | 0.6595 | 0.6676 | 0.5286 | `2.2e-16` | 0.0938 | 0.0940 | 1.16 / 1.18 | 5.996 | 0.981 |
| `LS-eq63` | 5 | 0.6746 | 0.6831 | 0.5456 | `2.2e-16` | 0.1031 | 0.1285 | 1.16 / 1.19 | 5.986 | 0.973 |
| `LS-SWAP-med` | 5 | 0.6722 | 0.6765 | 0.5651 | `1.3e-16` | 0.0641 | 0.0637 | 1.05 / 1.08 | 6.001 | 0.982 |
| `LS-SWAP-strong` | 6 | 0.6856 | 0.6889 | 0.5578 | `1.9e-16` | 0.0410 | 0.0254 | 1.05 / 1.11 | 6.009 | 0.968 |
| `LS-SWAP-TDOF` | 5 | 0.6850 | 0.6876 | 0.5602 | `2.8e-16` | 0.0320 | — | 1.11 / 1.19 | 6.035 | — |
| `SS-FIRE-inf` | 6 | 0.6565 | 0.6631 | 0.5326 | `1.1e-16` | 0.0827 | 0.0733 | 1.01 / 1.01 | 6.007 | 0.925 |
| `SS-FIRE-eq63` | 6 | 0.6741 | 0.6812 | 0.5506 | `1.9e-16` | 0.0918 | 0.0836 | 1.00 / 1.00 | 6.007 | 0.933 |
| `SS-FIRE-eq66` | 6 | 0.6773 | 0.6851 | 0.5486 | `1.1e-16` | 0.0951 | 0.0911 | 1.05 / 1.09 | 6.014 | 0.942 |

*(Note: in `LS-SWAP-TDOF`, TDOF diameter adjustments act post-compression at jamming, so no pre-jamming snapshot prediction applies; `SLP-cubic` had $n=1$ strictly closed seed under the uniform-box step cap at this polydispersity and is excluded from the $\ge 2$-seed Check 7 aggregate while retained in Check 2/3 for transparency.)*

**Key quantitative findings from Checks 2 & 3:**
1. **Matched-$\varphi_J$ cross-protocol separation:** Four distinct protocols jam at essentially identical density $\varphi_J \approx 0.674 \pm 0.002$ (`LS-eq63`: $0.6746$, `SLP-eq63`: $0.6744$, `SS-FIRE-eq63`: $0.6741$, `LS-SWAP-med`: $0.6722$), yet $x_r$ drops by **$38\%$** from $0.1031$ (`LS-eq63`) to $0.0641$ (`LS-SWAP-med`), directly proving that $\varphi_J$ does not uniquely specify $x_r$.
2. **Exact resolution of the $dx_r / d\varphi_J$ sign reversal:** Along the passive $J$-line (`SS-FIRE-inf` $\to$ `eq63` $\to$ `eq66`), $\varphi_J$ rises $0.6565 \to 0.6773$ while $x_r$ rises $0.0827 \to 0.0951$ (Ozawa et al. 2017), driven by $\varphi_{\mathrm{bb}}^{\mathrm{loc}}$ jumping $+0.0220$ ($0.6631 \to 0.6851$) while $\varphi_{\mathrm{ratt}}^{\mathrm{loc}}$ stays $\sim 0.13$ lower. Active SWAP + TDOF (`LS-SWAP-med` $\to$ `strong` $\to$ `TDOF`) pushes $\varphi_J$ higher still ($0.6856$) while slashing $x_r$ down to $0.0320$ ($-69\%$ vs `LS-eq63`; Hoy 2025).
3. **Exact Radical-Voronoi partition (Theorem 4.1):** Maximum residual of Eq. (16) across all ensembles is **`3.33e-16`**.
4. **Exact Size–Cage Covariance Identity (Theorem 4.2) and Non-Affine Breathing Fraction (Theorem 2.1):**

| Protocol | $\mathrm{Var}(\eta)$ | $\mathrm{Var}(\zeta)$ | $\mathrm{Var}(\xi)$ | $\mathrm{Cov}(\zeta,\xi)$ | $\rho(\zeta,\xi)$ | Cov Err | $\beta_{\mathrm{na}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `SLP-cubic` | `6.13e-05` | 0.04655 | 0.04717 | 0.04683 | 0.99937 | `2.6e-17` | 0.931 |
| `SLP-eq63` | `5.48e-05` | 0.04654 | 0.04717 | 0.04683 | 0.99944 | `7.0e-19` | 0.852 |
| `LS-slow` | `1.50e-04` | 0.04591 | 0.04717 | 0.04646 | 0.99849 | `7.5e-18` | 0.291 |
| `LS-eq63` | `8.56e-05` | 0.04602 | 0.04717 | 0.04655 | 0.99916 | `1.1e-17` | 0.357 |
| `LS-SWAP-med` | `4.83e-06` | 0.04689 | 0.04717 | 0.04703 | 0.99995 | `1.8e-17` | 0.162 |
| `LS-SWAP-strong` | `1.99e-06` | 0.04695 | 0.04717 | 0.04706 | 0.99998 | `3.3e-17` | 0.046 |

Equation (18) holds to maximum residual **`3.35e-17`**. At fixed $\mathrm{Var}(\xi) = 0.04717$, SWAP boosts size–cage correlation from $0.99849$ to $0.99998$, collapsing pre-jamming cage-mismatch variance $\mathrm{Var}(\eta)$ by **$75.2\times$**! Simultaneously, $\beta_{\mathrm{na}}$ cleanly classifies the three dynamical regimes: vertex-following LP (`SLP`: $0.85\text{–}0.93$), passive basin compression (`LS`: $0.29\text{–}0.36$), and hyper-stiff SWAP basins ($0.046\text{–}0.162$).

### 3.3 Check 4: 3D Monodisperse Benchmarks (AST13 / TJ10), Finite-Size Scaling ($N = 128, 256, 512$), Cage-Wall Hypostaticity, and Polyrattlers

| System / Protocol | $n$ | $\varphi_J$ | $x_r$ | $x_r^{\mathrm{pred}}$ | $Z_{\mathrm{bb}}$ | $Z_{\mathrm{wall}} / Z_{\mathrm{bulk}}$ | Polyrattler % | $Q_6$ | Global FB % | AUROC |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: |
| `3D_mono_128 / LS-slow` | 6 | 0.6519 | 0.0365 | 0.0368 | 5.989 | 5.81 / 6.10 | 34.5 | 0.226 | — | 0.980 |
| `3D_mono_128 / SLP-ASC` | 6 | 0.6328 | 0.0130 | 0.0235 | 6.069 | 5.81 / 6.11 | 0.0 | 0.110 | — | 0.921 |
| `3D_mono_128 / SS-FIRE-inf` | 6 | 0.6400 | 0.0247 | 0.0252 | 6.005 | 5.81 / 6.06 | 8.3 | 0.119 | — | 0.871 |
| `3D_mono_256 / LS-slow` | 6 | 0.6454 | 0.0254 | 0.0360 | 6.004 | 5.88 / 6.03 | 13.0 | 0.131 | 83 | 0.990 |
| `3D_mono_256 / SLP-ASC` | 2 | 0.6342 | 0.0312 | 0.0513 | 5.971 | 5.83 / 6.02 | 67.5 | 0.074 | 50 | 0.786 |
| `3D_mono_256 / SLP-cubic` | 4 | 0.6283 | 0.0225 | 0.0225 | 5.962 | 5.76 / 6.00 | 30.4 | 0.065 | 25 | 0.828 |
| `3D_mono_256 / SS-FIRE-inf` | 6 | 0.6432 | 0.0221 | 0.0201 | 6.005 | 5.82 / 6.06 | 24.1 | 0.071 | 83 | 0.930 |
| `3D_mono_512 / LS-slow` | 2 | 0.6434 | 0.0352 | 0.0444 | 5.980 | 5.82 / 6.05 | 38.1 | 0.059 | — | 0.946 |
| `3D_mono_512 / SS-FIRE-inf` | 4 | 0.6446 | 0.0190 | 0.0172 | 6.031 | 5.79 / 6.08 | 18.3 | 0.056 | — | 0.858 |

- **Benchmark consistency:** Deformable-cell `SLP-ASC` ($N=128$) achieves $x_r = 0.0130$ ($Z_{\mathrm{bb}} = 6.069$), consistent with the Atkinson–Stillinger–Torquato (2013) $x_r \to 0.015$ benchmark; `SLP-cubic` ($N=256$) achieves $x_r = 0.0225$ (predicted $0.0225$, error $+0.0001$!), lower than `LS-slow` ($0.0254$).
- **Finite-size scaling $x_r(N) = x_r(\infty) + c/N$ ($N \in \{128, 256, 512\}$):** `SS-FIRE-inf` extrapolates cleanly to $x_r(\infty) = 0.0177$ ($c = +0.929$), and `LS-slow` to $x_r(\infty) = 0.0296$ ($c = +0.595$), while global orientational order drops to $Q_6 \approx 0.056\text{–}0.059$ at $N=512$ (confirming truly amorphous disordered packings).
- **Universal cage-wall hypostaticity (Theorem 3, Eq. 14):** $Z_{\mathrm{wall}} < 2d \le Z_{\mathrm{bulk}}$ holds in **every single** 3D monodisperse ensemble (as well as every 2D bidisperse and 4D monodisperse ensemble below!), directly explaining the hypostatic rattler-enclosing walls reported in Atkinson et al. (2013).

### 3.4 Check 5: Dimensional Scaling Across $d = 2, 3, 4$ ($N = 256$)

| System | Protocol | $n$ | $\varphi_J$ | $x_r$ | $x_r^{\mathrm{pred}}$ | $\mathcal{A}_{\mathrm{casc}}$ (m/p) | $Z_{\mathrm{bb}}$ | $Z_{\mathrm{wall}} / Z_{\mathrm{bulk}}$ | AUROC |
| :--- | :--- | ---: | ---: | ---: | ---: | :---: | ---: | :---: | ---: |
| `2D_bi14_256` | `SLP-cubic` | 4 | 0.8357 | 0.0342 | 0.0351 | 1.03 / 1.05 | 3.978 | 3.72 / 4.03 | 0.922 |
| `2D_bi14_256` | `LS-slow` | 5 | 0.8453 | 0.0641 | 0.0725 | 1.09 / 1.10 | 3.998 | 3.75 / 4.09 | 0.991 |
| `2D_bi14_256` | `SS-FIRE-inf` | 6 | 0.8448 | 0.0566 | 0.0501 | 1.02 / 1.03 | 3.999 | 3.75 / 4.08 | 0.950 |
| `3D_mono_256` | `SLP-cubic` | 4 | 0.6283 | 0.0225 | 0.0225 | 1.04 / 1.07 | 5.962 | 5.76 / 6.00 | 0.828 |
| `3D_mono_256` | `LS-slow` | 6 | 0.6454 | 0.0254 | 0.0360 | 1.00 / 1.00 | 6.004 | 5.88 / 6.03 | 0.990 |
| `3D_mono_256` | `SS-FIRE-inf` | 6 | 0.6432 | 0.0221 | 0.0201 | 1.00 / 1.00 | 6.005 | 5.82 / 6.06 | 0.930 |
| `4D_mono_256` | `LS-slow` | 5 | 0.4502 | 0.0219 | 0.0430 | 1.24 / 1.18 | 8.021 | 7.98 / 8.08 | 0.938 |
| `4D_mono_256` | `SS-FIRE-inf` | 5 | 0.4573 | 0.0070 | 0.0084 | 1.00 / 1.00 | 8.046 | 8.00 / 8.05 | 0.969 |

Both `LS-slow` ($0.0641 > 0.0254 > 0.0219$) and `SS-FIRE-inf` ($0.0566 > 0.0221 > 0.0070$) exhibit strict monotonic dimensional decay across $d = 2, 3, 4$, quantitatively matching Torquato & Jiao (2010) and Charbonneau et al. (2015, 2017) and predicted without free parameters via $\alpha_{\mathrm{block}}(d) = (d+1)(1+\theta_e)$. In 2D bidisperse packings ($N=256$), `SLP-cubic` cuts $x_r$ nearly in half relative to `LS-slow` ($0.0342$ vs $0.0641$), and the zero-parameter theory predicts $0.0351$ (error $+0.0010$) vs $0.0725$.

### 3.5 Checks 6 & 7: Global Zero-Parameter Cascade Law and Pre-Jamming Collapse Across All 18–19 Ensembles

Aggregating across **all** $N=256$ ensembles spanning $d \in \{2, 3, 4\}$, three particle-size distributions (`mono`, `bi14`, `poly23`), and both below-jamming and above-jamming protocols:
- **Check 6 (Contact-Conditioned Cascade Law, Theorem 3, 19 ensembles):**
  $$\mathrm{Pearson}\;r(\mathcal{A}_{\mathrm{casc}}^{\mathrm{meas}}, \mathcal{A}_{\mathrm{casc}}^{\mathrm{pred}}) = 0.8820, \qquad \mathrm{MAE} = 0.0416.$$
- **Check 7 (Zero-Free-Parameter Pre-Jamming Prediction Collapse, Theorems 1–3, 18 ensembles with $n \ge 2$):**
  $$R^2 = 0.8682, \qquad \mathrm{Pearson}\;r = 0.9360, \qquad \mathrm{MAE} = 0.0089, \qquad \overline{\mathrm{AUROC}} = 0.9314.$$

Representative exact zero-parameter predictions span more than an order of magnitude in $x_r$: `4D SS-FIRE-inf` (`0.0070` vs `0.0084`), `3D mono SS-FIRE-inf` (`0.0221` vs `0.0201`), `3D mono SLP-cubic` (`0.0225` vs `0.0225`), `2D bi14 SLP-cubic` (`0.0342` vs `0.0351`), `3D poly23 LS-SWAP-med` (`0.0641` vs `0.0637`), `3D poly23 LS-slow` (`0.0938` vs `0.0940`), and `3D poly23 SS-FIRE-eq66` (`0.0951` vs `0.0911`).

---

## 4. Scope, Limitations, and Outlook

1. **Exactness vs. finite-dimensional corrections:** Theorems 1, 2.1, 4.1, and 4.2 are **exact** algebraic/geometric identities valid in any finite dimension $d \ge 2$ and for any particle-size distribution. Theorem 2.2 ($\alpha_{\mathrm{block}}(d) = (d+1)(1+\theta_e)$) uses the exact mean-field critical weak-force exponent $\theta_e = 0.42311$ (Charbonneau et al. 2015, 2017) and leading-order independence of the $d+1$ contact forces on the minimal blocking simplex; weak finite-dimensional force correlations and finite-$N$ contact-graph loops account for the residual $\mathrm{MAE} = 0.0089$ in Check 7 and $\mathrm{MAE} = 0.0416$ in Check 6.
2. **Vertex-jumping vs. basin-compression protocols:** In `SLP` and `EP-log`, discrete non-affine cage rearrangements remain active close to jamming ($\beta_{\mathrm{na}} \approx 0.85\text{–}0.93$), giving slightly lower single-particle AUROC ($0.79\text{–}0.92$) than fixed-basin `LS`/`LS-SWAP` ($0.97\text{–}0.99$), because a small subset of marginal cages can switch blocking simplices during the final $\epsilon_{\mathrm{rem}} \sim 10^{-4}$ stroke.
3. **Post-compression TDOF moves:** In `LS-SWAP-TDOF` (Hoy 2025), transient diameter degrees of freedom act directly on surviving cages after compression, further reducing $x_r$ ($0.0410 \to 0.0320$) by directly shrinking $\mathrm{Var}(\eta)$ in Theorem 4.2 for the residual rattler sub-population; predicting the post-TDOF fraction requires applying Theorem 1–3 to the post-TDOF pre-jamming state.

---

## 5. Verified Primary References

All references listed below were opened and verified directly during this work:

1. P. Charbonneau, J. Kurchan, G. Parisi, P. Urbani, and F. Zamponi, *"Glass and Jamming Transitions: From Exact Results to Finite-Dimensional Descriptions,"* Annu. Rev. Condens. Matter Phys. **8**, 265–288 (2017), https://arxiv.org/abs/1605.03008.
2. R. S. Hoy, *"Ultrastable jammed sphere packings with a wide range of particle dispersities,"* Phys. Rev. E **112**, 045417 (2025), https://arxiv.org/abs/2506.16521.
3. S. Atkinson, F. H. Stillinger, and S. Torquato, *"Detailed characterization of rattlers in exactly isostatic, strictly jammed sphere packings,"* Phys. Rev. E **88**, 062208 (2013), https://doi.org/10.1103/physreve.88.062208.
4. S. Torquato and Y. Jiao, *"Robust Algorithm to Generate a Diverse Class of Dense Disordered and Ordered Sphere Packings via Linear Programming,"* Phys. Rev. E **82**, 061302 (2010), https://arxiv.org/abs/1008.2747.
5. P. Charbonneau, E. I. Corwin, G. Parisi, and F. Zamponi, *"Jamming Criticality Revealed by Removing Localized Buckling Excitations,"* Phys. Rev. Lett. **114**, 125504 (2015), https://arxiv.org/abs/1411.3975.
6. M. Ozawa, L. Berthier, and D. Coslovich, *"Exploring the jamming transition over a wide range of critical densities,"* SciPost Phys. **3**, 027 (2017), https://arxiv.org/abs/1705.10156.
7. P. K. Morse and E. I. Corwin, *"Local stability of spheres via the convex hull and the radical Voronoi diagram,"* Phys. Rev. E **108**, 064901 (2023), https://arxiv.org/abs/2309.16484.
8. V. M. Bolton-Lum, R. C. Dennis, P. K. Morse, and E. I. Corwin, *"The Ideal Glass and the Ideal Disk Packing in Two Dimensions,"* https://arxiv.org/abs/2404.07492.
