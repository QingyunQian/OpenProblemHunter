# Exact Annealed Visibility Exponent, Integer-Moment Spectrum, and Quenched–Annealed Phase Diagram for a Sparsely Inaccessible Ising Record

**Author:** Qingyun Qian  
**Problem:** [PC-90422](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90422) (proposal [#3274](https://github.com/OpenRSI-Foundation/physics-commons/issues/3274))  
**Scope:** Dependent extension addressing annealed interference visibility $`\mathbb{E}_E[V_L(E)]`$, all positive integer moments $`\mathbb{E}_E[V_L(E)^p]`$, the exact quenched–annealed phase diagram and non-self-averaging window, the low-temperature/high-moment Wulff-droplet regime, and exact small-$`r`$ lower-tail rate asymptotics directly on the exact model of `#3274` (plus a corollary for tilted overlaps and finite stochastic readout channels). No claim is made to the prior quenched convergence results of `#3959` or `#3986`.

All logarithms are natural.

---

## 1. Model, Notation, and Main Results

Fix $`a > 0`$ and finite inverse temperature $`K > K_c = \frac{1}{2}\log(1 + \sqrt{2})`$. For odd integers $`L \ge 3`$, let $`\mathbb{T}_L = (\mathbb{Z}/L\mathbb{Z})^2`$ be the odd $`L \times L`$ square torus with nearest-neighbor edge set $`\mathcal{E}_L`$ counting each bond once ($`|\mathcal{E}_L| = 2L^2`$). Spin configurations $`s \in \{\pm 1\}^{\mathbb{T}_L}`$ carry zero-field Ising weights $`\exp(K \sum_{\langle i,j\rangle \in \mathcal{E}_L} s_i s_j)`$. Let $`P_{\mathrm{uncond}}`$ be the normalized Ising law, let $`M(s) = \sum_{i \in \mathbb{T}_L} s_i`$ (always nonzero since $`L^2`$ is odd), and let $`P_b`$ ($`b = \pm 1`$) be $`P_{\mathrm{uncond}}`$ conditioned on $`b M(s) > 0`$. By spin-flip symmetry, $`P_{\mathrm{uncond}}(M > 0) = P_{\mathrm{uncond}}(M < 0) = \frac{1}{2}`$.

Set $`N = \lfloor aL \rfloor`$ (for $`L`$ large enough that $`1 \le N \le L^2`$) and draw $`E`$ uniformly among all subsets of $`\mathbb{T}_L`$ of size $`N`$, independently of the spins. The interference visibility for a fixed realization $`E`$ is

$$
V_L(E) = \sum_{y \in \{-1,+1\}^E} \sqrt{P_{+1}(s_E = y)\,P_{-1}(s_E = y)}.
$$

Write $`m = m_*(K) = [1 - \sinh^{-4}(2K)]^{1/8} \in (0, 1)`$ for the spontaneous magnetization (Yang, 1952), and define

$$
\kappa_K = -\frac{1}{2}\log(1 - m^2) > 0, \qquad \tau_K = 2K + \log\tanh K > 0.
$$

In the operational phase-discrimination protocol of `#3274`, a fixed inaccessible set $`E`$ gives optimal single-shot guessing bias $`V_L(E) = 2 p_{\mathrm{success}}(E) - 1`$. When $`E`$ is drawn uniformly at random and unknown beforehand (averaged over random erasures), the optimal average success probability satisfies $`\mathbb{E}_E[p_{\mathrm{success}}(E)] = \frac{1}{2}(1 + \mathbb{E}_E[V_L(E)])`$, so $`\mathbb{E}_E[V_L(E)]`$ is the **annealed interference visibility**, and $`\mathbb{E}_E[V_L(E)^2]`$ controls its variance and self-averaging behavior.

### Prior Quenched Results

- **Issue [#3959](https://github.com/OpenRSI-Foundation/physics-commons/issues/3959) (Qian & Yu)** proved the original `#3274` conjecture in probability:

$$
-\frac{1}{L}\log V_L(E) \xrightarrow{\mathbb{P}_E} I_K(a) := \min\{a\kappa_K,\, 2\tau_K\}.
$$

- **Issue [#3986](https://github.com/OpenRSI-Foundation/physics-commons/issues/3986) (Titov)** extended `#3959` to arbitrary overlap power $`\theta \in (0, 1)`$, bounded piecewise-constant spatial sampling intensity $`w`$ on a fixed finite grid, fixed finite stochastic readout channel $`W`$, and almost sure convergence (with Gaussian tail $`2\exp(-c t^2 L)`$ around $`\mathbb{E}_E[-L^{-1}\log V_L(E)]`$) for deterministic cell counts.

Neither `#3959` nor `#3986` determines $`\mathbb{E}_E[V_L(E)]`$, higher moments $`\mathbb{E}_E[V_L(E)^p]`$, the quenched–annealed gap, non-self-averaging of $`V_L(E)`$, or lower-tail large deviations under uniform sampling $`E`$.

### Anisotropic Surface Tension and Variational Functional

Let $`K' > 0`$ be dual to $`K`$ via $`\tanh K' = e^{-2K}`$, and let $`G(v) = \langle \sigma_0 \sigma_v \rangle_{\mathbb{Z}^2, K'}`$ denote the infinite-volume plane spin–spin correlation at $`K'`$. Define the dual inverse correlation length norm

$$
\xi(v) = -\lim_{j \to \infty} \frac{1}{j}\log G(jv)
$$

on $`\mathbb{Z}^2`$, extended to $`\mathbb{R}^2`$ by positive homogeneity and continuity. By Messikh (`math/0610636`, Eq. (1) and Corollary 9), $`\xi`$ is a norm with axial values $`\xi(e_1) = \xi(e_2) = \tau_K`$, and by lattice reflection symmetry and convexity, $`\xi(v) \ge \tau_K \|v\|_\infty`$ for all $`v \in \mathbb{R}^2`$.

Let $`\mathbb{T} = \mathbb{R}^2 / \mathbb{Z}^2`$ be the unit flat torus, with Lebesgue area written $`|\cdot|`$. A *polygonal profile* $`f : \mathbb{T} \to \{\pm 1\}`$ is a two-color partition whose interface $`\partial f`$ is a finite union of straight line segments (modulo $`\mathbb{Z}^2`$) separating $`+1`$ and $`-1`$ regions, counted once; its anisotropic perimeter is

$$
P(f) = \sum_{e \subset \partial f} \xi(v_e),
$$

where $`v_e \in \mathbb{R}^2`$ is the lifted displacement vector of segment $`e`$ (and constant profiles have $`P(f) = 0`$). For a measurable set $`S \subset \mathbb{T}`$ with polygonal boundary, write $`P(S) = P(\mathbf{1}_S - \mathbf{1}_{S^c})`$. Denote the admissible profile class by

$$
\mathcal{A} = \big\{(f, g) : f, g : \mathbb{T} \to \{\pm 1\} \text{ polygonal},\ |\{f = +1\}| \ge \tfrac{1}{2},\ |\{g = -1\}| \ge \tfrac{1}{2}\big\}.
$$

Define the planar anisotropic isoperimetric constant

$$
w_K := \inf\big\{P(S) : S \subset \mathbb{R}^2 \text{ bounded polygonal},\ |S| = 1\big\},
$$

where $`P(S)`$ denotes the $`\xi`$-perimeter in $`\mathbb{R}^2`$ (by Wulff's theorem, $`w_K = 2\sqrt{|W_K|}`$ for the Wulff shape $`W_K = \{x \in \mathbb{R}^2 : x \cdot n \le \xi(n^\perp)\ \forall n\}`$; we only use the elementary bounds $`2\sqrt{2}\tau_K \le w_K \le 4\tau_K`$ proved in Lemma 2.5). Also define the torus isoperimetric profile

$$
\mathcal{I}_K(u) := \inf\big\{P(f) : f : \mathbb{T} \to \{\pm 1\} \text{ polygonal},\ \min(|\{f = +1\}|, |\{f = -1\}|) = u\big\}, \qquad u \in [0, \tfrac{1}{2}].
$$

### Main Theorems

**Theorem 1 (Exact Annealed Visibility Exponent and Integer-Moment Spectrum).** *For every finite $`K > K_c`$, every $`a > 0`$, and every integer $`p \ge 1`$,*

$$
\lim_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \mathbb{E}_E\big[V_L(E)^p\big]\right) = \Lambda_K(p),
$$

*where*

$$
\Lambda_K(p) := \inf_{(f,g) \in \mathcal{A}} \left[\frac{p}{2}\big(P(f) + P(g)\big) - a\log\!\big(|\{f = g\}| + |\{f \neq g\}|\,e^{-p\kappa_K}\big)\right].
$$

*In particular, $`I_K^{\mathrm{ann}}(a) := \Lambda_K(1)`$ is the exact annealed interference visibility exponent.*

The same replica method extends verbatim to tilted overlaps and noisy readout channels.

**Theorem 1b (Extension to Tilted Overlaps and Finite Stochastic Channels).** *Fix $`\theta \in (0, 1)`$ and a stochastic matrix $`W(y \mid s)`$ from $`\{\pm 1\}`$ to a finite alphabet $`\mathcal{Y}`$, deleting any symbol with $`W(y \mid +1) = W(y \mid -1) = 0`$. Let $`P_b^E`$ be the marginal law of $`E`$ passed independently through $`W`$, and define*

$$
p_b(y) = \sum_{s = \pm 1} \frac{1 + b m s}{2}\,W(y \mid s) > 0, \qquad
c(b, b') = -\log\sum_{y \in \mathcal{Y}} p_b(y)^\theta p_{b'}(y)^{1-\theta} \ge 0,
$$

*and $`V_{L,\theta,W}(E) = \sum_{y \in \mathcal{Y}^E} P_{+1}^E(y)^\theta P_{-1}^E(y)^{1-\theta}`$. Then for every finite $`K > K_c`$, $`a > 0`$, and integer $`p \ge 1`$,*

$$
\lim_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \mathbb{E}_E\big[V_{L,\theta,W}(E)^p\big]\right) = \Lambda_{K,\theta,W}(p),
$$

*where*

$$
\Lambda_{K,\theta,W}(p) := \inf_{(f,g) \in \mathcal{A}} \left[p\big(\theta P(f) + (1-\theta) P(g)\big) - a\log\!\Big(|\{f = g\}| + |\{f = +1, g = -1\}|\,e^{-pc(+,-)} + |\{f = -1, g = +1\}|\,e^{-pc(-,+)}\Big)\right].
$$

*(Setting $`\theta = \frac{1}{2}`$ and $`W = \mathrm{id}`$ recovers $`c(+,-) = c(-,+) = \kappa_K`$ and Theorem 1.)*

Next, we analyze the exact phase diagram of $`\Lambda_K(p)`$ in the original `PC-90422` setting (Theorem 1). For every finite $`K > K_c`$ and every integer $`p \ge 1`$, define

$$
a_0^{(p)}(K) := \frac{p\tau_K}{\log\frac{1 + e^{p\kappa_K}}{2}}, \qquad
a^*(K) := \frac{2\tau_K}{\kappa_K}, \qquad
a_1^{(p)}(K) := \frac{p\tau_K}{\log\frac{2}{1 + e^{-p\kappa_K}}}.
$$

**Theorem 2 (Exact Quenched–Annealed Phase Diagram, Non-Self-Averaging, and Wulff-Droplet Regime).** *Fix finite $`K > K_c`$ and integer $`p \ge 1`$. Then $`0 < a_0^{(p)}(K) < a^*(K) < a_1^{(p)}(K)`$ strictly, and:*

1. *(Exact coexistence threshold.)* For every $`a \ge a_1^{(p)}(K)`$, $`\Lambda_K(p) = 2p\tau_K`$ identically. For every $`0 < a < a_1^{(p)}(K)`$,

   ```math
   \Lambda_K(p) \le p\tau_K + a\log\frac{2}{1 + e^{-p\kappa_K}} < 2p\tau_K
   ```

   strictly (witnessed by a half-stripe in one profile and a constant in the other).
2. *(Pure-phase equality at small $`a`$.)* Set $`C_0 := \sup_{s > 0} s^{-1/2}\log(1+s) \in (0.804, 0.805)`$ and

   ```math
   a_{\mathrm{low}}^{(p)}(K) := \max\!\left\{\frac{2p\tau_K}{e^{p\kappa_K} - 1},\ \frac{\sqrt{2}\,p\tau_K}{C_0 \sqrt{e^{p\kappa_K} - 1}}\right\} > 0.
   ```

   Then $`\Lambda_K(p) = p a \kappa_K`$ identically for all $`0 < a \le a_{\mathrm{low}}^{(p)}(K)`$.
3. *(Universal strict quenched–annealed gap and exponential non-self-averaging.)* For every $`a \in (a_0^{(p)}(K), a_1^{(p)}(K))`$ — an open interval strictly containing $`a^*(K)`$ — we have $`\Lambda_K(p) < p I_K(a) = p\min\{a\kappa_K, 2\tau_K\}`$ strictly. In particular, for every $`K > K_c`$, since $`a_1^{(2)}(K) > a_1^{(1)}(K)`$, the variance ratio satisfies

   ```math
   \lim_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \frac{1}{L}\log\frac{\mathrm{Var}_E(V_L(E))}{\big(\mathbb{E}_E[V_L(E)]\big)^2} = 2\Lambda_K(1) - \Lambda_K(2) > 0
   ```

   on the entire window $`a \in [a_1^{(1)}(K), a_1^{(2)}(K))`$ — where the annealed visibility already matches the quenched rate ($`I_K^{\mathrm{ann}}(a) = I_K(a) = 2\tau_K`$) while $`\Lambda_K(2) < 4\tau_K = 2\Lambda_K(1)`$ — and more generally for every $`a > 0`$ with $`2\Lambda_K(1) > \Lambda_K(2)`$.
4. *(Exact three-branch closed form near $`K_c`$.)* Whenever $`p\kappa_K \le \log 2`$ (for $`p = 1`$, equivalently $`m_*(K)^2 \le \frac{3}{4}`$, i.e. $`K \in (K_c, K_{\mathrm{3br}}(1)]`$ with $`K_{\mathrm{3br}}(1) = \frac{1}{2}\operatorname{arsinh}((256/175)^{1/4}) \approx 0.475095`$),

   ```math
   \Lambda_K(p) = \min\!\left\{p a \kappa_K,\ p\tau_K + a\log\frac{2}{1 + e^{-p\kappa_K}},\ 2p\tau_K\right\} \qquad \text{for all } a > 0,
   ```

   with exact phase transitions at $`a_0^{(p)}(K)`$ and $`a_1^{(p)}(K)`$.
5. *(Low-temperature and high-moment Wulff-droplet asymptotics.)* For every $`K > \frac{1}{2}\log 3`$, put $`\tilde\tau_K := 2K - \log 3 > 0`$. Then for every $`p \ge 1`$ and every $`a \in (0, \tau_K / 2)`$,

   ```math
   \min\!\left\{2a\!\left(1 + \log\frac{p\tilde\tau_K}{a}\right) - a e^{-p\kappa_K/2},\ \frac{1}{2}pa\kappa_K - a\log 2,\ p\tilde\tau_K - a\log 2\right\}
   \le \Lambda_K(p) \le
   2a\!\left(1 + \log\frac{p\tau_K}{a}\right).
   ```

   Consequently:
   - *(Low temperature, unbounded gap ratio.)* For fixed $`a > 0`$ and fixed $`p \ge 1`$, as $`K \to \infty`$,

     ```math
     \Lambda_K(p) = 2a\!\left(1 + \log\frac{p\tau_K}{a}\right) + O\!\left(\frac{a}{K}\right) = (2 + o(1))a\log K,
     ```

     so the annealed-to-quenched exponent ratio vanishes: $`I_K^{\mathrm{ann}}(a) / I_K(a) = (1 + o(1))\frac{a}{\min\{a,1\}}\frac{\log K}{2K} \to 0`$ (and specifically $`(1 + o(1))\frac{\log K}{2K}`$ for $`0 < a \le 1`$).
   - *(High moments, logarithmic multifractality.)* For any fixed finite $`K > K_c`$ and $`a > 0`$, as $`p \to \infty`$,

     ```math
     \Lambda_K(p) = 2a\log p + O_{a,K}(1) \ll p I_K(a),
     ```

     driven by a single vanishing-area Wulff droplet in one phase capturing the random subset $`E`$.

**Corollary 3 (Lower-Tail Large-Deviation Bound and Exact Small-$`r`$ Asymptotic).** *Fix finite $`K > K_c`$ and $`a > 0`$. For every $`r \in (0, I_K(a))`$,*

$$
\liminf_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \Pr_E\!\big[V_L(E) \ge e^{-rL}\big]\right) \ge \sup_{p \in \mathbb{N}} \big(\Lambda_K(p) - pr\big).
$$

*Moreover, as $`r \downarrow 0`$,*

$$
\lim_{r \downarrow 0} \left[\liminf_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \Pr_E\!\big[V_L(E) \ge e^{-rL}\big]\right) - 2a\log\frac{w_K}{2r}\right]
= \lim_{r \downarrow 0} \left[\limsup_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \Pr_E\!\big[V_L(E) \ge e^{-rL}\big]\right) - 2a\log\frac{w_K}{2r}\right] = 0.
$$

Thus the lower-tail decay rate of $`V_L(E)`$ at small exponent $`r`$ equals $`2a\log(w_K/(2r)) + o(1)`$ with exact leading constant and zero additive error, governed by the probability that $`E`$ lands inside a single Wulff droplet of $`\xi`$-perimeter $`2r`$.

*(Context on the 2D Ising Wulff theory: the Wulff crystal and surface-order large deviations up to $`T_c`$ were established by Ioffe (1994, 1995) and Ioffe–Schonmann (1998); the present work relies specifically on the torus contour/FK inputs of `#3959` and `#3986`, citing Ioffe and Ioffe–Schonmann for the broader theoretical context.)*

---

## 2. Inputs and Preliminary Lemmas

We use the following standard 2D Ising inputs (all verified sources listed in Section 7):

1. Spontaneous magnetization $`m = m_*(K) = [1 - \sinh^{-4}(2K)]^{1/8}`$ (Yang, 1952; Onsager, 1944). Writing $`m_R`$ for the center spin expectation on the square box $`B_R = [-R, R]^2`$ with $`+`$ boundary conditions, $`m_R \downarrow m`$ as $`R \to \infty`$. By the finite-volume Aizenman–Higuchi theorem (Coquille & Velenik, 2012, `arXiv:1003.6034`), every infinite-volume Gibbs state at $`K > K_c`$ is a convex mixture of $`\mu_+`$ and $`\mu_-`$.
2. At dual coupling $`K'`$ ($`\tanh K' = e^{-2K}`$), the plane spin correlation $`G(v) = \langle \sigma_0 \sigma_v \rangle_{\mathbb{Z}^2, K'}`$ defines the norm $`\xi(v) = -\lim_{j\to\infty} j^{-1}\log G(jv)`$ with $`\xi(e_1) = \xi(e_2) = \tau_K = 2K + \log\tanh K`$ (Messikh, `math/0610636`, Eq. (1) and Corollary 9), $`\xi(v) \ge \tau_K \|v\|_\infty`$, and $`G(v) \le e^{-\xi(v)}`$ (since $`G(jv) \ge G(v)^j`$ by GKS-II).
3. For the two-state FK model at $`p = 1 - e^{-2K}`$, Edwards–Sokal coupling, positive association (FKG), domain Markov property, boundary monotonicity, and Couronné–Messikh (`math/0303117`, Lemma 10) yield a cluster occupying density at least $`m - \delta`$ in large free squares with probability tending to $`1`$ (see `#3959`, §1, and `#3986`, `geometry.md`).

For a fixed regular square grid $`\mathcal{G}_h`$ of mesh $`h = 1/k`$ ($`k \in \mathbb{N}`$) partitioning $`\mathbb{T}`$ into $`k^2`$ cells $`Q`$ of continuum area $`|Q| = h^2`$, round each cell boundary to lattice sites to obtain disjoint discrete cells $`Q_L \subset \mathbb{T}_L`$ partitioning $`\mathbb{T}_L`$ with $`|Q_L|/L^2 = |Q| + O(1/L)`$. Denote the cell empirical spin average by $`\bar{s}_Q = |Q_L|^{-1} \sum_{i \in Q_L} s_i`$, and for each site $`i \in \mathbb{T}_L`$ and integer $`R \ge 1`$ (with $`L > 4R + 6`$), let $`h_i(s) := \mathbb{E}_{P_{\mathrm{uncond}}}[s_i \mid s_{\mathbb{T}_L \setminus B_R(i)}]`$ where $`B_R(i) = \{j \in \mathbb{T}_L : \|j - i\|_\infty \le R\}`$. Note $`|h_i(s)| \le m_R`$ uniformly for all $`s`$ by plus/minus boundary domination, and $`h_i(s)`$ depends only on spins on $`\partial_{\mathrm{ext}} B_R(i) = \{j : \|j - i\|_\infty = R + 1\}`$. Write $`\bar{h}_Q = |Q_L|^{-1}\sum_{i \in Q_L} h_i(s)`$.

### Lemma 2.1 (Directional Surface-Cost Upper Decomposition)

*Fix finite $`K > K_c`$. For any $`C > 0`$ and $`\eta > 0`$, there exists a sufficiently fine fixed grid mesh $`h = 1/k`$ (and any further fixed regular refinement works) and a perimeter cutoff $`B = B(C, K) < \infty`$ such that for all sufficiently large odd $`L`$, the majority-conditioned law $`P_b`$ ($`b = \pm 1`$) splits into an exceptional submeasure $`\mathcal{A}_0^b`$ with $`P_b(\mathcal{A}_0^b) \le e^{-CL}`$ and a finite collection of disjoint events $`\mathcal{A}_1^b, \dots, \mathcal{A}_{M_b}^b \subset \{bM > 0\}`$, with $`M_b`$ bounded by a constant independent of $`L`$ (depending only on $`h, \eta, C, K`$), such that each $`\mathcal{A}_j^b`$ ($`j \ge 1`$) has constant cell signs $`z_Q \in \{\pm 1\}`$ and a witness polygonal profile $`f : \mathbb{T} \to \{\pm 1\}`$ with $`P(f) \le B`$ satisfying*

$$
\sum_{Q \in \mathcal{G}_h} |Q|\,|\bar{s}_Q - m z_Q| \le \eta \quad (\forall s \in \mathcal{A}_j^b), \qquad
|\{f \neq z\}| \le \eta, \qquad
P_b(\mathcal{A}_j^b) \le 2\exp\!\big(-L(P(f) - \eta)\big),
$$

*where $`z(x) = z_Q`$ for $`x \in Q`$. In particular, $`|\{f = b\}| \ge \frac{1}{2} - O_K(\eta)`$.*

*Source and justification.* This is Eq. (1) of `#3986` `geometry.md` §1 (building on the loop exploration and small-loop parity-field concentration of `#3959` §§2–3, where $`D = \lceil(\log L)^4\rceil`$ and $`r = \lceil(\log L)^2\rceil`$), with the factor $`2`$ from conditioning on $`bM > 0`$ ($`P_{\mathrm{uncond}}(bM > 0) = \frac{1}{2}`$). We record the precise GKS-II justification for the localized jump transfer bound used in `#3986` `geometry.md` §1: for a full stopped jump trail $`\gamma`$ from $`u`$ to $`v`$ with lifted displacement $`v - u`$ and $`\|v - u\|_\infty = r`$, every queried edge lies inside the radius-$`r`$ square $`G_0 \subset G_1`$ (where $`G_1`$ is the remaining unexplored torus graph). For each fixed $`\gamma \subset G_0`$, adding the edges $`e = ij \in \gamma`$ back one by one to $`H \setminus \gamma`$ multiplies $`Z_{\mathrm{even}}(H \setminus \gamma)`$ by factors $`1 + e^{-2K} G_{\mathrm{before}}(i, j)`$, which are monotone nondecreasing in the ambient graph by Griffiths' second inequality (GKS-II). Hence $`Z_{\mathrm{even}}(G_1 \setminus \gamma)/Z_{\mathrm{even}}(G_1) \le Z_{\mathrm{even}}(G_0 \setminus \gamma)/Z_{\mathrm{even}}(G_0)`$. Summing over stopped histories in $`G_0`$ by disjoint even completion gives transfer sum at most $`G_{G_0}(u, v) \le G_{\mathbb{Z}^2}(v - u) \le e^{-\xi(v - u)}`$ (by GKS-II again). Disjointness of $`\mathcal{A}_j^b`$ follows by assigning each configuration to the first matching bin. Finally, on $`\mathcal{A}_j^b`$ with $`b = +1`$, $`0 < L^{-2}M(s) = \sum_Q |Q|\bar{s}_Q + o(1) \le m(2|\{z=+1\}| - 1) + \eta + o(1)`$, giving $`|\{z=+1\}| \ge \frac{1}{2} - \frac{\eta}{2m} - o(1)`$ and hence $`|\{f=+1\}| \ge \frac{1}{2} - (1 + \frac{1}{2m})\eta - o(1) = \frac{1}{2} - O_K(\eta)`$; symmetrically for $`b = -1`$. Note also that choosing $`B`$ large enough that $`e^{-(\tau_K - o(1))BL} \le \frac{1}{2} e^{-CL}`$ gives $`P(f) \le L^{-1}\sum_{\mathrm{full}}\xi(v) + o(1) \le C_{\mathrm{norm}} B + o(1)`$ (absorbing the constant $`C_{\mathrm{norm}} = \sup_{\|v\|_\infty=1}\xi(v) \le 2\tau_K`$ into renaming $`B`$), so $`P(f)`$ is uniformly bounded independently of $`L`$ and $`h`$. $`\square`$

### Lemma 2.2 (Lower Supply for Prescribed Strict-Majority Rational Polygons)

*Fix finite $`K > K_c`$ and a polygonal profile $`f : \mathbb{T} \to \{\pm 1\}`$ with rational vertices, disjoint simple closed boundary curves, and strict majority $`|\{f = b\}| \ge \frac{1}{2} + \delta_f`$ ($`\delta_f > 0`$). For any $`\eta' > 0`$ and any sufficiently fine fixed regular grid $`\mathcal{G}_h`$, let $`\mathcal{R}_h \subset \mathcal{G}_h`$ be the cells that neither intersect $`\partial f`$ nor share a vertex/edge with any cell intersecting $`\partial f`$, and let $`z_Q \in \{\pm 1\}`$ be the constant value of $`f`$ on $`Q \in \mathcal{R}_h`$ (setting $`z_Q = b`$ elsewhere). Then for all sufficiently large odd $`L`$, there is an event $`F_L \subset \{\pm 1\}^{\mathbb{T}_L}`$ such that:*

1. $`P_{\mathrm{uncond}}(F_L) \ge \exp\!\big(-L(P(f) + \eta')\big)`$,
2. $`|\bar{s}_Q - m z_Q| \le \eta'`$ for every $`Q \in \mathcal{R}_h`$ and every $`s \in F_L`$,
3. $`b M(s) \ge m\delta_f L^2`$ for every $`s \in F_L`$.

*Source and justification.* This follows directly from `#3986` `geometry.md` §2 (building on `#3959` §6), where dual FK open connections are forced along fixed-width tubes surrounding each rational boundary segment of $`f`$ (using the bounded likelihood ratio $`p'/(1-p') = 2(1-p)/p`$ between complement-dual FK on the torus and periodic dual FK, which holds because the cycle-space rank difference lies in $`\{0,1,2\}`$). For every cell $`Q \in \mathcal{R}_h`$, a square inside $`Q`$ of area fraction arbitrarily close to $`1`$ lies outside all tubes for large $`L`$; conditional on the wall event, the Couronné–Messikh free-square cluster bound supplies density $`\ge m - \delta'`$ with probability $`1 - o(1)`$, and assigning the bounded number of clusters of intersection $`> \delta'' |Q_L|`$ compatibly across cells (with Chebyshev on the remaining unassigned clusters) gives $`z_Q \bar{s}_Q \ge m - \eta'`$ simultaneously on all $`Q \in \mathcal{R}_h`$ with positive conditional probability bounded away from $`0`$ (depending only on $`h, \eta', K`$). Removing the unconditional upper-tail events $`\{z_Q \bar{s}_Q > m + \eta'\}`$ (each of probability $`e^{-\Omega(L^2)}`$ by Lemma 2.4 with $`p=1`$ and $`|h_i| \le m_R`$) yields (1) and (2). Finally, since $`|\{f = b\}| - |\{f = -b\}| \ge 2\delta_f`$ and $`|\bar{s}_Q| \le 1`$ on $`\mathcal{G}_h \setminus \mathcal{R}_h`$, we have $`b M(s)/L^2 \ge 2m\delta_f - \eta' - (1 + m)|\bigcup_{Q \notin \mathcal{R}_h} Q| - o(1) \ge m\delta_f`$ for sufficiently small $`h, \eta'`$ and all sufficiently large $`L`$, giving (3). $`\square`$

### Lemma 2.3 (Strict-Majority Rational Polygonal Approximation)

*Fix $`K > K_c`$ and $`\eta \in (0, \frac{1}{24})`$. Let $`f : \mathbb{T} \to \{\pm 1\}`$ be any polygonal profile with $`|\{f = b\}| \ge \frac{1}{2} - c_0 \eta`$ (for a fixed constant $`c_0 > 0`$). Then there exists a polygonal profile $`\tilde{f} : \mathbb{T} \to \{\pm 1\}`$ with rational vertices and pairwise disjoint simple closed boundary curves such that*

$$
|\{\tilde{f} = b\}| \ge \tfrac{1}{2} + \eta, \qquad
|\{\tilde{f} \neq f\}| \le (7 + c_0)\eta, \qquad
P(\tilde{f}) \le P(f) + 4\tau_K\sqrt{6(1 + c_0)\eta} + \eta.
$$

*Proof.* Set $`\varepsilon := (1 + c_0)\eta`$ and assume $`0 < \eta < \min\{\frac{1}{24}, \frac{1}{6(1 + c_0)}\}`$ so that $`\sqrt{6\varepsilon} < 1`$. If $`|\{f = b\}| \ge \frac{1}{2} + \eta`$, set $`f_1 = f`$. Otherwise $`|\{f = -b\}| = 1 - |\{f = b\}| > \frac{1}{2} - \eta > \frac{5}{12}`$. Let $`S_0 = [0, \sqrt{6\varepsilon}]^2 \subset \mathbb{T}`$ (a valid embedded square since $`\sqrt{6\varepsilon} < 1`$). Averaging over all translations $`x \in \mathbb{T}`$,

$$
\int_{\mathbb{T}} \big|\{f = -b\} \cap (x + S_0)\big|\,dx = |\{f = -b\}|\cdot |S_0| > \frac{5}{12} \cdot 6\varepsilon = \frac{5}{2}\varepsilon.
$$

Thus there exists $`x_0 \in \mathbb{T}`$ with $`|\{f = -b\} \cap (x_0 + S_0)| \ge \frac{5}{2}\varepsilon`$. Define $`f_1`$ by setting $`f_1 = b`$ on $`x_0 + S_0`$ and $`f_1 = f`$ elsewhere. Then:
- $`|\{f_1 = b\}| \ge (\frac{1}{2} - c_0\eta) + \frac{5}{2}(1 + c_0)\eta = \frac{1}{2} + \frac{5}{2}\eta + \frac{3}{2}c_0\eta \ge \frac{1}{2} + 2\eta`$,
- $`|\{f_1 \neq f\}| \le |S_0| = 6(1 + c_0)\eta`$,
- Because $`\partial\{f_1 = b\} \subseteq \partial\{f = b\} \cup \partial(x_0 + S_0)`$ (up to edge overlaps, where coinciding segments either remain once or cancel), subadditivity gives $`P(f_1) \le P(f) + P(S_0) = P(f) + 4\tau_K\sqrt{6(1 + c_0)\eta}`$.

Next, resolve any self-intersections/touchings of $`\partial f_1`$ (vertices of degree $`\ge 4`$ where two opposite wedges share sign $`b`$ and the other two share sign $`-b`$) by excising a sufficiently small disk/square corner of radius $`\rho > 0`$ around each such vertex and joining the two boundary arcs on each side of a chosen sign (say $`b`$) so the curves separate cleanly; taking $`\rho`$ small enough changes area by at most $`\frac{1}{2}\eta`$ and increases $`\xi`$-perimeter by at most $`\frac{1}{2}\eta`$. Finally, perturb each vertex of the resulting finite union of disjoint simple closed polygonal curves by a sufficiently small vector to a rational point in $`\mathbb{Q}^2/\mathbb{Z}^2`$ (keeping all curves simple, pairwise disjoint, and avoiding seams via periodic lifts in $`\mathbb{R}^2`$), changing area by at most $`\frac{1}{2}\eta`$ and $`\xi`$-perimeter by at most $`\frac{1}{2}\eta`$ (by continuity of $`\xi`$). The resulting profile $`\tilde{f}`$ satisfies $`|\{\tilde{f} = b\}| \ge \frac{1}{2} + \eta`$, $`|\{\tilde{f} \neq f\}| \le (6 + 6c_0 + 1)\eta \le 7(1 + c_0)\eta`$, and $`P(\tilde{f}) \le P(f) + 4\tau_K\sqrt{6(1+c_0)\eta} + \eta`$. $`\square`$

*(Remark: when stating Lemma 2.3's area bound, we write $`7(1+c_0)\eta`$ to cover the exact $`6(1+c_0)\eta + \eta`$ — note $`6(1+c_0) + 1 \le 7(1+c_0)`$ for all $`c_0 \ge 0`$! And notice $`|\{f = b\}| \ge \frac{1}{2} - c_0\eta`$ with $`\eta < \frac{1}{24}`$ and $`(1+c_0)\eta < \frac{1}{6}`$ holds for all sufficiently small $`\eta`$.)*

### Lemma 2.4 (Separated-Box Multi-Replica Hoeffding Bound)

*Fix finite $`K > K_c`$, integers $`p \ge 1`$ and $`R \ge 1`$, a regular grid $`\mathcal{G}_h`$ of mesh $`h = 1/k`$, and any $`\eta > 0`$. For all odd $`L > 4R + 6`$ and any nonempty subset $`T \subseteq \{1, \dots, p\}`$, define under the product law $`P_{\mathrm{uncond}}^{\otimes p}`$ on $`(\mathbf{s} = (s^{(1)}, \dots, s^{(p)}))`$:*

$$
\mathcal{B}_{Q, T} := \left\{\mathbf{s} : \left|\frac{1}{|Q_L|}\sum_{i \in Q_L} \prod_{\ell \in T} s_i^{(\ell)} - \frac{1}{|Q_L|}\sum_{i \in Q_L} \prod_{\ell \in T} h_i(s^{(\ell)})\right| > \eta\right\}.
$$

*Then there exists a constant $`c_{h,R,\eta} > 0`$ (independent of $`L`$, $`p`$, and $`T`$) such that for all sufficiently large odd $`L`$,*

$$
P_{\mathrm{uncond}}^{\otimes p}(\mathcal{B}_{Q, T}) \le 2 B_R \exp(-c_{h,R,\eta} L^2), \qquad B_R := (4R + 5)^2.
$$

*Proof.* Set $`q_R = 2R + 3`$ and write $`L = m_0 q_R + r_0`$ with $`m_0 \in \mathbb{N}`$ and $`0 \le r_0 < q_R`$. Color each coordinate $`t \in \{0, \dots, L-1\}`$ by $`t \bmod q_R`$ if $`t < m_0 q_R`$, and give each of the $`r_0`$ remaining coordinates $`m_0 q_R, \dots, L - 1`$ its own distinct color. This uses $`q_R + r_0 \le 2q_R - 1 = 4R + 5`$ colors per coordinate, and any two distinct indices of the same color lie at torus distance at least $`q_R = 2R + 3`$. Taking product colors partitions $`\mathbb{T}_L`$ into $`B' \le B_R = (4R + 5)^2`$ color classes $`C_1, \dots, C_{B'}`$ such that for any color $`c`$ and any distinct $`i, j \in C_c`$, $`\|i - j\|_\infty \ge 2R + 3`$, so the boxes $`B_R(i)`$ and $`B_R(j)`$ are pairwise disjoint with no nearest-neighbor edge between them (and $`\partial_{\mathrm{ext}} B_R(i) \subseteq \mathbb{T}_L \setminus \bigcup_{j \in C_c} B_R(j)`$).

Fix a color $`c`$ and let $`\mathcal{F}_c`$ be the $`\sigma`$-algebra generated by $`\big\{s^{(\ell)}_{\mathbb{T}_L \setminus \bigcup_{j \in C_c} B_R(j)} : 1 \le \ell \le p\big\}`$. By the spatial Markov property of the nearest-neighbor Ising model and independence of the $`p`$ replicas under $`P_{\mathrm{uncond}}^{\otimes p}`$, conditional on $`\mathcal{F}_c`$ the random variables

$$
X_i := \prod_{\ell \in T} s_i^{(\ell)} - \prod_{\ell \in T} h_i(s^{(\ell)}), \qquad i \in Q_L \cap C_c,
$$

are mutually independent, satisfy $`X_i \in [-2, 2]`$ (range $`4`$), and have exact conditional mean $`\mathbb{E}[X_i \mid \mathcal{F}_c] = \prod_{\ell \in T} \mathbb{E}[s_i^{(\ell)} \mid \mathcal{F}_c] - \prod_{\ell \in T} h_i(s^{(\ell)}) = 0`$. (Here $`h_i(s^{(\ell)})`$ is $`\mathcal{F}_c`$-measurable because $`\partial_{\mathrm{ext}} B_R(i)`$ lies outside $`\bigcup_{j \in C_c} B_R(j)`$.)

If $`\big|\sum_{i \in Q_L} X_i\big| > \eta |Q_L|`$, then $`\big|\sum_{i \in Q_L \cap C_c} X_i\big| > \frac{\eta}{B_R} |Q_L|`$ for at least one color $`c`$. For each $`c`$ with $`n_c := |Q_L \cap C_c| \ge 1`$, Hoeffding's inequality conditional on $`\mathcal{F}_c`$ (then taking expectations over $`\mathcal{F}_c`$) yields

$$
P_{\mathrm{uncond}}^{\otimes p}\!\left(\left|\sum_{i \in Q_L \cap C_c} X_i\right| > \frac{\eta}{B_R}|Q_L|\right) \le 2\exp\!\left(-\frac{2(\eta |Q_L|/B_R)^2}{16 n_c}\right) \le 2\exp\!\left(-\frac{\eta^2 |Q_L|}{8 B_R^2}\right),
$$

since $`n_c \le |Q_L|`$. Union-bounding over the $`B' \le B_R`$ colors and using $`|Q_L| = (h^2 + o(1))L^2 \ge \frac{1}{2} h^2 L^2`$ for large $`L`$ proves the bound with $`c_{h,R,\eta} = \eta^2 h^2 / (16 B_R^2)`$. $`\square`$

### Lemma 2.5 (Anisotropic Isoperimetric Inequalities and Low-Temperature $`\ell^1`$ Bound)

1. *For every finite $`K > K_c`$, the planar constant $`w_K`$ satisfies $`2\sqrt{2}\tau_K \le w_K \le 4\tau_K`$, and the torus isoperimetric profile satisfies*

   ```math
   \mathcal{I}_K(u) \ge \min\{w_K\sqrt{u},\, 2\tau_K\} \ge 2\sqrt{2}\,\tau_K\sqrt{u} \ge 4\tau_K u \qquad \forall u \in [0, \tfrac{1}{2}].
   ```

2. *For every $`K > \frac{1}{2}\log 3`$, put $`\tilde\tau_K := 2K - \log 3 > 0`$. Then $`\xi(v) \ge \tilde\tau_K \|v\|_1`$ for all $`v \in \mathbb{R}^2`$, $`w_K \ge 4\tilde\tau_K`$, and*

   ```math
   \mathcal{I}_K(u) \ge \min\{4\tilde\tau_K\sqrt{u},\, 2\tilde\tau_K\} \qquad \forall u \in [0, \tfrac{1}{2}].
   ```

*Proof.* (1) The unit square $`[0, 1]^2 \subset \mathbb{R}^2`$ has area $`1`$ and perimeter $`2\xi(e_1) + 2\xi(e_2) = 4\tau_K`$, so $`w_K \le 4\tau_K`$. For any simple closed polygonal curve $`\gamma \subset \mathbb{R}^2`$ enclosing area $`A`$, rotate coordinates to $`(s, t) = (x + y, x - y)`$. Each segment $`v = (\Delta x, \Delta y)`$ satisfies $`|\Delta s| + |\Delta t| = |\Delta x + \Delta y| + |\Delta x - \Delta y| = 2\max(|\Delta x|, |\Delta y|) = 2\|v\|_\infty`$. Since $`\gamma`$ is closed, its coordinate widths $`W_s, W_t`$ satisfy $`2W_s \le \sum |\Delta s|`$ and $`2W_t \le \sum |\Delta t|`$, so $`W_s + W_t \le L_\infty(\gamma)`$ (the $`\ell^\infty`$-length of $`\gamma`$). Because the Jacobian of $`(x,y) \mapsto (s,t)`$ is $`2`$, AM–GM gives $`A \le \frac{1}{2} W_s W_t \le \frac{1}{2}(L_\infty(\gamma)/2)^2 = L_\infty(\gamma)^2 / 8`$, hence $`L_\infty(\gamma) \ge 2\sqrt{2}\sqrt{A}`$. By $`\xi \ge \tau_K \|\cdot\|_\infty`$, $`P(\gamma) \ge 2\sqrt{2}\,\tau_K\sqrt{A}`$.

For any bounded polygonal set $`S \subset \mathbb{R}^2`$ with $`|S| = 1`$, after arbitrarily small local corner resolution into pairwise disjoint simple closed curves, the outer boundary curves $`\gamma_1, \dots, \gamma_r`$ enclose disks of areas $`A_j`$ covering $`S`$, so $`\sum_j A_j \ge 1`$ and $`P(S) \ge \sum_j P(\gamma_j) \ge 2\sqrt{2}\tau_K \sum_j \sqrt{A_j} \ge 2\sqrt{2}\tau_K \sqrt{\sum_j A_j} \ge 2\sqrt{2}\tau_K`$. Thus $`w_K \ge 2\sqrt{2}\tau_K`$.

Now let $`f : \mathbb{T} \to \{\pm 1\}`$ be polygonal with $`\min(|\{f=+1\}|, |\{f=-1\}|) = u \in [0, \frac{1}{2}]`$. After arbitrarily small local corner resolution (changing area and perimeter by less than any prescribed $`\varepsilon > 0`$), $`\partial f`$ is a finite union of pairwise disjoint simple closed polygonal curves $`\gamma_1, \dots, \gamma_r`$ on $`\mathbb{T}`$.
- *Case A (nontrivial winding):* Some $`\gamma_j`$ is not null-homotopic on $`\mathbb{T}`$. Because $`\gamma_j`$ is simple, its integer winding vector $`\mathbf{w}_j \in \mathbb{Z}^2 \setminus \{0\}`$ has coprime entries, hence is nonzero modulo $`2`$. Since $`\bigcup_{j=1}^r \gamma_j = \partial\{f = +1\}`$ is null-homologous in $`H_1(\mathbb{T}; \mathbb{Z}_2)`$, the sum $`\sum_{j=1}^r \mathbf{w}_j`$ lies in $`(2\mathbb{Z})^2`$ and is not all zero (at least one entry is nonzero mod $`2`$ among the summands, so the sum of $`|\mathbf{w}_{j,1}|`$ or $`|\mathbf{w}_{j,2}|`$ is at least $`2`$). Hence $`\sum_{j=1}^r \|\mathbf{w}_j\|_\infty \ge 2`$, and since $`P(\gamma_j) \ge \tau_K L_\infty(\gamma_j) \ge \tau_K \|\mathbf{w}_j\|_\infty`$, we obtain $`P(f) \ge 2\tau_K`$.
- *Case B (all contractible):* Every $`\gamma_j`$ lifts to a simple closed polygonal curve $`\tilde\gamma_j \subset \mathbb{R}^2`$ bounding a compact topological disk $`D_j \subset \mathbb{R}^2`$. Because the projections $`\gamma_j`$ are pairwise disjoint, for any $`i, j`$ and $`v \in \mathbb{Z}^2`$ with $`(i, 0) \neq (j, v)`$, the boundaries $`\tilde\gamma_i`$ and $`\tilde\gamma_j + v`$ are disjoint, so either $`D_i \cap (D_j + v) = \emptyset`$, $`D_i \subset \mathrm{int}(D_j + v)`$, or $`D_j + v \subset \mathrm{int}(D_i)`$. For $`i = j`$ and $`v \neq 0`$, equal areas forbid strict containment, so $`D_j \cap (D_j + v) = \emptyset`$. Let $`\mathcal{O} \subseteq \{1, \dots, r\}`$ be the indices whose disk $`D_j`$ is not contained in $`\mathrm{int}(D_i + v)`$ for any $`i \neq j`$ and $`v \in \mathbb{Z}^2`$. Then $`\{D_j + v : j \in \mathcal{O},\ v \in \mathbb{Z}^2\}`$ is a locally finite family of pairwise disjoint compact topological disks in $`\mathbb{R}^2`$ (each $`D_j`$ has positive distance from all its nonzero translates). Its complement in $`\mathbb{R}^2`$ is open, nonempty, and connected, so the lifted profile $`\tilde{f}`$ takes one constant sign $`b`$ there. Hence $`\{f = -b\} \subseteq \bigcup_{j \in \mathcal{O}} \pi(D_j)`$, giving $`u \le |\{f = -b\}| \le \sum_{j \in \mathcal{O}} |D_j|`$. By definition of $`w_K`$, $`P(f) \ge \sum_{j \in \mathcal{O}} P(D_j) \ge w_K \sum_{j \in \mathcal{O}} \sqrt{|D_j|} \ge w_K \sqrt{\sum_{j \in \mathcal{O}} |D_j|} \ge w_K\sqrt{u}`$.

Letting $`\varepsilon \downarrow 0`$ yields $`\mathcal{I}_K(u) \ge \min\{w_K\sqrt{u}, 2\tau_K\}`$. Since $`w_K \ge 2\sqrt{2}\tau_K`$ and $`2\tau_K \ge 2\sqrt{2}\tau_K\sqrt{u} \ge 4\tau_K u`$ for all $`u \in [0, \frac{1}{2}]`$, the full chain follows.

(2) Let $`K > \frac{1}{2}\log 3`$, so $`3w < 1`$ where $`w = e^{-2K} = \tanh K'`$. For any finite square $`\Lambda_M = [-M, M]^2 \subset \mathbb{Z}^2`$ with free boundary conditions and any $`v \in \Lambda_M \setminus \{0\}`$, the high-temperature expansion of the dual Ising model gives

$$
\langle \sigma_0 \sigma_v \rangle_{\Lambda_M, K'} = \frac{\sum_{F \subseteq E(\Lambda_M):\,\partial F = \{0,v\}} w^{|F|}}{\sum_{F \subseteq E(\Lambda_M):\,\partial F = \emptyset} w^{|F|}},
$$

where $`\partial F`$ is the set of odd-degree vertices. Every $`F`$ with $`\partial F = \{0, v\}`$ contains a self-avoiding path $`\gamma`$ from $`0`$ to $`v`$, and removing $`\gamma`$ leaves $`F' = F \setminus \gamma`$ with $`\partial F' = \emptyset`$. Overcounting over all self-avoiding paths $`\gamma : 0 \to v`$ and all even subgraphs $`F' \subseteq E(\Lambda_M)`$ gives

$$
\langle \sigma_0 \sigma_v \rangle_{\Lambda_M, K'} \le \sum_{\gamma: 0 \to v} w^{|\gamma|} \le \sum_{\ell = \|v\|_1}^{\infty} 4 \cdot 3^{\ell - 1} w^\ell = \frac{4}{3}\,\frac{(3w)^{\|v\|_1}}{1 - 3w},
$$

since a self-avoiding walk on $`\mathbb{Z}^2`$ has at most $`4`$ choices for its first step and at most $`3`$ for each subsequent step. Letting $`M \to \infty`$ (monotone convergence by GKS-II), replacing $`v`$ by $`jv`$, applying $`-j^{-1}\log`$, and sending $`j \to \infty`$ yields $`\xi(v) \ge -\log(3w)\|v\|_1 = (2K - \log 3)\|v\|_1 = \tilde\tau_K \|v\|_1`$ for all $`v \in \mathbb{Z}^2`$, hence for all $`v \in \mathbb{R}^2`$ by homogeneity and continuity. For any simple closed polygonal curve $`\gamma \subset \mathbb{R}^2`$ enclosing area $`A`$, its $`x`$- and $`y`$-widths satisfy $`2W_x \le L_{1,x}(\gamma)`$ and $`2W_y \le L_{1,y}(\gamma)`$, so $`A \le W_x W_y \le \frac{1}{4}(L_1(\gamma)/2)^2 = L_1(\gamma)^2/16`$, giving $`P(\gamma) \ge \tilde\tau_K L_1(\gamma) \ge 4\tilde\tau_K\sqrt{A}`$. Thus $`w_K \ge 4\tilde\tau_K`$, and since $`\tau_K = \xi(e_1) \ge \tilde\tau_K`$, Part (1) gives $`\mathcal{I}_K(u) \ge \min\{4\tilde\tau_K\sqrt{u}, 2\tilde\tau_K\}`$. $`\square`$

---

## 3. Proof of Theorem 1 and Theorem 1b

We prove Theorem 1b directly (Theorem 1 is the special case $`\theta = \frac{1}{2}`$ and $`W = \mathrm{id}`$, where $`c(+,-) = c(-,+) = \kappa_K`$). Fix finite $`K > K_c`$, $`a > 0`$, integer $`p \ge 1`$, $`\theta \in (0, 1)`$, and a finite stochastic channel $`W`$ with impossible symbols deleted. Write $`\lambda = \min(\theta, 1 - \theta) \in (0, \frac{1}{2}]`$, $`c_{+-} = c(+,-)`$, $`c_{-+} = c(-,+)`$, and note $`c(+,+) = c(-,-) = 0`$ and $`c(b, b') \ge 0`$. Also note $`\Lambda_{K,\theta,W}(p) \le 2p\tau_K`$, attained by taking the same vertical half-stripe $`f = g`$ of width $`\frac{1}{2}`$ (so $`|\{f=+1\}| = |\{g=-1\}| = \frac{1}{2}`$, $`P(f) = P(g) = 2\tau_K`$, and $`|\{f = g\}| = 1`$).

### 3.1. Upper Bound on $`\mathbb{E}_E[V_{L,\theta,W}(E)^p]`$ (Lower Bound on the Rate)

Fix an arbitrary tolerance $`\eta \in (0, \frac{1}{24})`$ and choose the exceptional threshold

$$
C > \frac{2p\tau_K + 1}{\lambda}.
$$

Choose a fixed integer $`R \ge 1`$ large enough that $`m_R - m \le \eta`$. Apply Lemma 2.1 with parameters $`(C, \eta)`$ to obtain a sufficiently fine grid $`\mathcal{G}_h`$, a perimeter bound $`B = B(C, K)`$, and disjoint decompositions of $`P_{+1}`$ and $`P_{-1}`$ into $`\mathcal{A}_0^b, \mathcal{A}_1^b, \dots, \mathcal{A}_{M_b}^b`$ with $`M_b = O_{h,\eta,C,K}(1)`$ independent of $`L`$.

Define the single-replica bad local-mean event

$$
\mathcal{B}_1 := \bigcup_{Q \in \mathcal{G}_h} \big\{|\bar{h}_Q - \bar{s}_Q| > \eta\big\}.
$$

By Lemma 2.4 (with $`p = 1`$ and $`T = \{1\}`$) and a union bound over the $`k^2`$ cells of $`\mathcal{G}_h`$, $`P_b(\mathcal{B}_1) \le 2 P_{\mathrm{uncond}}(\mathcal{B}_1) \le 4 k^2 B_R e^{-c_{h,R,\eta} L^2} \le e^{-CL}`$ for all sufficiently large $`L`$. Replace each $`\mathcal{A}_j^b`$ ($`j \ge 1`$) by $`\mathcal{A}_j^b \setminus \mathcal{B}_1`$ and absorb $`\mathcal{B}_1`$ into $`\mathcal{A}_0^b`$; then $`P_b(\mathcal{A}_0^b) \le 2 e^{-CL}`$.

On any retained $`\mathcal{A}_j^b`$ ($`j \ge 1`$) with cell signs $`z_Q`$, observe the elementary inequality

$$
|x - m z| \le 2(m_R - m) + (m - z x) \qquad \forall x \in [-m_R, m_R],\ z \in \{\pm 1\}.
$$

*(Verification: if $`z x \le m`$, the LHS is $`m - zx \le \text{RHS}`$; if $`z x > m`$, the LHS is $`zx - m \le m_R - m \le 2(m_R - m) - (zx - m) = \text{RHS}`$.)* Applying this to $`x = h_i(s)`$ and $`z = z_Q`$, averaging over $`i \in Q_L`$, and summing over $`Q \in \mathcal{G}_h`$ gives, for every $`s \in \mathcal{A}_j^b`$,

$$
\frac{1}{L^2}\sum_{Q \in \mathcal{G}_h} \sum_{i \in Q_L} |h_i(s) - m z_Q|
\le 2(m_R - m) + \sum_{Q \in \mathcal{G}_h} \frac{|Q_L|}{L^2}\big(m - z_Q \bar{h}_Q\big)
\le 2\eta + \sum_{Q \in \mathcal{G}_h} |Q|\big(|\bar{h}_Q - \bar{s}_Q| + |\bar{s}_Q - m z_Q|\big) + o(1)
\le 4\eta + o(1), \tag{1}
$$

where the $`o(1)`$ term depends only on $`h`$ and $`L`$ (from $`|Q_L|/L^2 - |Q| = O(1/L)`$).

Now fix any realization $`E`$ of size $`N = \lfloor aL \rfloor`$. For $`0 \le j \le M_{+1}`$ and $`0 \le k \le M_{-1}`$, let $`U_j(y) := P_{+1}^E(\mathcal{A}_j^{+1}, y)`$ and $`V_k(y) := P_{-1}^E(\mathcal{A}_k^{-1}, y)`$ be the channel-output subprobabilities on $`\mathcal{Y}^E`$. By subadditivity of $`x \mapsto x^\theta`$ and $`x \mapsto x^{1-\theta}`$ (since $`\theta, 1-\theta \in (0, 1)`$),

$$
V_{L,\theta,W}(E) \le \sum_{j=0}^{M_{+1}} \sum_{k=0}^{M_{-1}} S_{j,k}(E), \qquad
S_{j,k}(E) := \sum_{y \in \mathcal{Y}^E} U_j(y)^\theta V_k(y)^{1-\theta}.
$$

Expanding the $`p`$-th power and taking $`\mathbb{E}_E`$ gives

$$
\mathbb{E}_E\big[V_{L,\theta,W}(E)^p\big] \le \sum_{\mathbf{j}, \mathbf{k}} \mathbb{E}_E\!\left[\prod_{\ell=1}^p S_{j_\ell, k_\ell}(E)\right], \tag{2}
$$

where the sum runs over $`(M_{+1} + 1)^p (M_{-1} + 1)^p`$ tuples $`\mathbf{j} = (j_1, \dots, j_p)`$, $`\mathbf{k} = (k_1, \dots, k_p)`$ — a bounded number independent of $`L`$.

**Exceptional tuples.** Note that $`0 \le S_{j,k}(E) \le P_{+1}(\mathcal{A}_j^{+1})^\theta P_{-1}(\mathcal{A}_k^{-1})^{1-\theta} \le 1`$ deterministically for every $`E`$, by Hölder's inequality with exponents $`(1/\theta, 1/(1-\theta))`$. Hence if any $`j_\ell = 0`$ or $`k_\ell = 0`$,

$$
\mathbb{E}_E\!\left[\prod_{\ell=1}^p S_{j_\ell, k_\ell}(E)\right] \le \big(2 e^{-CL}\big)^\lambda \le 2 e^{-(2p\tau_K + 1)L}. \tag{3}
$$

**Non-exceptional tuples.** Fix $`\mathbf{j}, \mathbf{k}`$ with all $`j_\ell, k_\ell \ge 1`$. For each $`\ell \in \{1, \dots, p\}`$, denote the cell signs and witness polygon of $`\mathcal{A}_{j_\ell}^{+1}`$ by $`(z^{(\ell)}, f^{(\ell)})`$ and those of $`\mathcal{A}_{k_\ell}^{-1}`$ by $`(z^{\prime(\ell)}, g^{(\ell)})`$. For each $`E`$ and $`y \in \mathcal{Y}^E`$, define the tilt

$$
G_{E,\ell}(y) := \sum_{i \in E} \log\frac{p_{z^{\prime(\ell)}_{Q(i)}}(y_i)}{p_{z^{(\ell)}_{Q(i)}}(y_i)},
$$

which is finite because $`p_b(y_i) > 0`$ for all $`y_i \in \mathcal{Y}`$ and $`b = \pm 1`$. Applying Hölder's inequality with exponents $`(1/\theta, 1/(1-\theta))`$ first to the sum over $`y`$ for each $`\ell`$, and then to the expectation over $`E`$, gives

$$
\mathbb{E}_E\!\left[\prod_{\ell=1}^p S_{j_\ell, k_\ell}(E)\right]
\le \big(\mathcal{U}_{\mathbf{j},\mathbf{k}}\big)^\theta \big(\mathcal{V}_{\mathbf{j},\mathbf{k}}\big)^{1-\theta}, \tag{4}
$$

where

$$
\mathcal{U}_{\mathbf{j},\mathbf{k}} := \mathbb{E}_E\!\left[\prod_{\ell=1}^p \sum_{y \in \mathcal{Y}^E} U_{j_\ell}(y)\,e^{(1-\theta)G_{E,\ell}(y)}\right], \qquad
\mathcal{V}_{\mathbf{j},\mathbf{k}} := \mathbb{E}_E\!\left[\prod_{\ell=1}^p \sum_{y \in \mathcal{Y}^E} V_{k_\ell}(y)\,e^{-\theta G_{E,\ell}(y)}\right].
$$

We bound $`\mathcal{U}_{\mathbf{j},\mathbf{k}}`$; the bound for $`\mathcal{V}_{\mathbf{j},\mathbf{k}}`$ is completely symmetric. Expanding the $`p`$-fold product into $`p`$ replicas $`\mathbf{s} = (s^{(1)}, \dots, s^{(p)}) \in \prod_{\ell=1}^p \mathcal{A}_{j_\ell}^{+1}`$, summing over the independent channel outputs $`y_i^{(\ell)} \sim W(\cdot \mid s_i^{(\ell)})`$, and applying Tonelli's theorem gives

$$
\mathcal{U}_{\mathbf{j},\mathbf{k}} = \sum_{\mathbf{s} \in \prod_{\ell=1}^p \mathcal{A}_{j_\ell}^{+1}} \left(\prod_{\ell=1}^p P_{+1}(s^{(\ell)})\right) \mathbb{E}_E\!\left[\prod_{i \in E} \prod_{\ell=1}^p \phi_{i,\ell}(s^{(\ell)})\right],
$$

where for each site $`i \in Q_L`$ and replica $`\ell`$,

$$
\phi_{i,\ell}(s^{(\ell)}) := \sum_{y \in \mathcal{Y}} W(y \mid s_i^{(\ell)}) \left(\frac{p_{z^{\prime(\ell)}_Q}(y)}{p_{z^{(\ell)}_Q}(y)}\right)^{1-\theta}.
$$

Since $`p_b(y) > 0`$ on the finite alphabet $`\mathcal{Y}`$, there exist constants $`0 < m_W \le M_W < \infty`$ (depending only on $`K, \theta, W`$) such that $`m_W \le \phi_{i,\ell}(s) \le M_W`$ for all $`i, \ell, s`$. By Maclaurin's inequality for elementary symmetric means of the $`L^2`$ positive numbers $`\Phi_i(\mathbf{s}) := \prod_{\ell=1}^p \phi_{i,\ell}(s^{(\ell)})`$ ($`i \in \mathbb{T}_L`$),

$$
\mathbb{E}_E\!\left[\prod_{i \in E} \Phi_i(\mathbf{s})\right]
= \frac{1}{\binom{L^2}{N}} \sum_{|E| = N} \prod_{i \in E} \Phi_i(\mathbf{s})
\le \left(\frac{1}{L^2} \sum_{i \in \mathbb{T}_L} \Phi_i(\mathbf{s})\right)^N. \tag{5}
$$

Because $`s_i^{(\ell)} \in \{\pm 1\}`$, each $`\phi_{i,\ell}`$ is **exactly affine** in $`s_i^{(\ell)}`$: writing $`\phi_{Q,\ell}(s) = \alpha_{Q,\ell} + \beta_{Q,\ell} s`$ with $`\alpha_{Q,\ell} = \frac{1}{2}(\phi_{Q,\ell}(+1) + \phi_{Q,\ell}(-1))`$ and $`\beta_{Q,\ell} = \frac{1}{2}(\phi_{Q,\ell}(+1) - \phi_{Q,\ell}(-1))`$, we have $`|\alpha_{Q,\ell}| \le M_W`$, $`|\beta_{Q,\ell}| \le M_W`$, and the exact identity

$$
\alpha_{Q,\ell} + \beta_{Q,\ell} m z_Q^{(\ell)}
= \sum_{s = \pm 1} \frac{1 + m z_Q^{(\ell)} s}{2}\,\phi_{Q,\ell}(s)
= \sum_{y \in \mathcal{Y}} p_{z_Q^{(\ell)}}(y)^\theta p_{z_Q^{\prime(\ell)}}(y)^{1-\theta}
= e^{-c(z_Q^{(\ell)}, z_Q^{\prime(\ell)})} =: h_{Q,\ell}.
$$

*(In the special case of Theorem 1, $`\theta = \frac{1}{2}`$ and $`W = \mathrm{id}`$, we have $`\phi_{Q,\ell}(s) = 1`$ when $`z_Q^{(\ell)} = z_Q^{\prime(\ell)}`$ and $`\phi_{Q,\ell}(s) = (1 - z_Q^{(\ell)} m s)/\sqrt{1 - m^2}`$ when $`z_Q^{(\ell)} \neq z_Q^{\prime(\ell)}`$, so letting $`D_Q = \{\ell : z_Q^{(\ell)} \neq z_Q^{\prime(\ell)}\}`$ and $`d_Q = |D_Q|`$, the cell average collapses directly via the binomial identity*

$$
(1 - m^2)^{-d_Q/2} \sum_{T \subseteq D_Q} (-m^2)^{|T|} = (1 - m^2)^{d_Q/2} = e^{-d_Q \kappa_K} = \prod_{\ell=1}^p h_{Q,\ell}.)
$$

In general, for each cell $`Q \in \mathcal{G}_h`$, expanding the product over $`\ell = 1, \dots, p`$ gives

$$
\frac{1}{|Q_L|} \sum_{i \in Q_L} \Phi_i(\mathbf{s})
= \sum_{T \subseteq \{1,\dots,p\}} \left(\prod_{\ell \notin T} \alpha_{Q,\ell}\right) \left(\prod_{\ell \in T} \beta_{Q,\ell}\right) \frac{1}{|Q_L|}\sum_{i \in Q_L} \prod_{\ell \in T} s_i^{(\ell)}. \tag{6}
$$

Let $`\mathcal{B}_{\mathrm{rep}} := \bigcup_{Q \in \mathcal{G}_h} \bigcup_{\emptyset \neq T \subseteq \{1,\dots,p\}} \mathcal{B}_{Q, T}`$ be the bad multi-replica correlation event of Lemma 2.4. Since $`P_{+1}^{\otimes p}(\mathcal{B}_{\mathrm{rep}}) \le 2^p P_{\mathrm{uncond}}^{\otimes p}(\mathcal{B}_{\mathrm{rep}}) \le 2^p k^2 2^p B_R e^{-c_{h,R,\eta} L^2}`$, and $`\big(L^{-2}\sum_i \Phi_i(\mathbf{s})\big)^N \le M_W^{pN} = e^{O_{a,p,K,\theta,W}(L)}`$, the contribution of $`\mathbf{s} \in \mathcal{B}_{\mathrm{rep}}`$ to $`\mathcal{U}_{\mathbf{j},\mathbf{k}}`$ is at most $`e^{-\Omega_{h,R,\eta}(L^2)}`$.

For $`\mathbf{s} \in \big(\prod_{\ell=1}^p \mathcal{A}_{j_\ell}^{+1}\big) \setminus \mathcal{B}_{\mathrm{rep}}`$, in each cell $`Q`$ and each nonempty $`T \subseteq \{1, \dots, p\}`$, replace $`|Q_L|^{-1}\sum_{i \in Q_L} \prod_{\ell \in T} s_i^{(\ell)}`$ by $`|Q_L|^{-1}\sum_{i \in Q_L} \prod_{\ell \in T} h_i(s^{(\ell)})`$ (incurring error at most $`\eta`$), and then replace $`\prod_{\ell \in T} h_i(s^{(\ell)})`$ by $`\prod_{\ell \in T} (m z_Q^{(\ell)})`$ using the elementary telescoping inequality $`\big|\prod_{\ell \in T} x_\ell - \prod_{\ell \in T} y_\ell\big| \le \sum_{\ell \in T} |x_\ell - y_\ell|`$ for $`x_\ell, y_\ell \in [-1, 1]`$ (here $`h_i(s^{(\ell)}) \in [-m_R, m_R] \subseteq [-1, 1]`$ and $`m z_Q^{(\ell)} \in (-1, 1)`$). The main term in (6) sums back to

$$
\sum_{T \subseteq \{1,\dots,p\}} \left(\prod_{\ell \notin T} \alpha_{Q,\ell}\right)\left(\prod_{\ell \in T} \beta_{Q,\ell} m z_Q^{(\ell)}\right) = \prod_{\ell=1}^p (\alpha_{Q,\ell} + \beta_{Q,\ell} m z_Q^{(\ell)}) = \prod_{\ell=1}^p h_{Q,\ell}.
$$

The error in cell $`Q`$ is bounded by $`(2M_W)^p \big[\eta + \sum_{\ell=1}^p |Q_L|^{-1} \sum_{i \in Q_L} |h_i(s^{(\ell)}) - m z_Q^{(\ell)}|\big]`$. Multiplying by $`|Q_L|/L^2`$, summing over $`Q \in \mathcal{G}_h`$, and applying (1) gives

$$
\frac{1}{L^2}\sum_{i \in \mathbb{T}_L} \Phi_i(\mathbf{s})
\le \sum_{Q \in \mathcal{G}_h} |Q| \prod_{\ell=1}^p h_{Q,\ell} + (2M_W)^p (4p + 1)\eta + o(1).
$$

*(For Theorem 1, $`(2M_W)^p`$ simplifies to $`((1+m)/(1-m))^{p/2}`$, and dividing by $`\sum_Q |Q|\prod_\ell h_{Q,\ell} \ge e^{-p\kappa_K} = (1-m^2)^{p/2}`$ gives the explicit constant $`(4p+1)/(1-m)^p`$.)* Since $`c_{\max} := \max(c_{+-}, c_{-+}) < \infty`$, we have $`\sum_Q |Q| \prod_\ell h_{Q,\ell} \ge e^{-p c_{\max}} > 0`$. Taking logs (using $`\log(A + \delta) \le \log A + \delta / A`$ for $`A, \delta > 0`$), raising to $`N = \lfloor aL \rfloor`$, and summing over $`\mathbf{s}`$ gives

$$
\mathcal{U}_{\mathbf{j},\mathbf{k}}
\le \left(\prod_{\ell=1}^p P_{+1}(\mathcal{A}_{j_\ell}^{+1})\right) \exp\!\left(aL\log\!\left(\sum_Q |Q| \prod_{\ell=1}^p h_{Q,\ell}\right) + L(C_1 \eta + o(1))\right) + e^{-\Omega_{h,R,\eta}(L^2)},
$$

where $`C_1 := a e^{p c_{\max}} (2M_W)^p (4p + 1)`$ depends only on $`(a, p, K, \theta, W)`$. Using Lemma 2.1, $`\prod_{\ell=1}^p P_{+1}(\mathcal{A}_{j_\ell}^{+1}) \le 2^p \exp\big(-L\sum_{\ell=1}^p (P(f^{(\ell)}) - \eta)\big)`$, and since $`P(f^{(\ell)}) \le B`$ is uniformly bounded independently of $`L`$, the $`e^{-\Omega(L^2)}`$ term is absorbed into $`e^{o(L)}`$. The exact same bound holds for $`\mathcal{V}_{\mathbf{j},\mathbf{k}}`$ with $`P(g^{(\ell)})`$ in place of $`P(f^{(\ell)})`$ and the exact same $`h_{Q,\ell}`$ (since $`\sum_s \frac{1 + m z'_Q s}{2} \sum_y W(y|s)(p_{z_Q}(y)/p_{z'_Q}(y))^\theta = \sum_y p_{z_Q}(y)^\theta p_{z'_Q}(y)^{1-\theta} = h_{Q,\ell}`$!).

Substituting both bounds into (4) yields

$$
-\frac{1}{L}\log \mathbb{E}_E\!\left[\prod_{\ell=1}^p S_{j_\ell, k_\ell}(E)\right]
\ge \sum_{\ell=1}^p \big(\theta P(f^{(\ell)}) + (1-\theta) P(g^{(\ell)})\big) - a\log\!\left(\sum_Q |Q| \prod_{\ell=1}^p h_{Q,\ell}\right) - (p + C_1)\eta - o(1).
$$

Now apply **generalized Hölder's inequality** on the probability space $`(\mathcal{G}_h, |Q|)`$ with $`p`$ equal exponents $`p`$:

$$
\sum_{Q \in \mathcal{G}_h} |Q| \prod_{\ell=1}^p h_{Q,\ell}
\le \prod_{\ell=1}^p \left(\sum_{Q \in \mathcal{G}_h} |Q|\,h_{Q,\ell}^p\right)^{1/p}.
$$

Writing $`H(f, g) := |\{f = g\}| + |\{f = +1, g = -1\}| e^{-pc_{+-}} + |\{f = -1, g = +1\}| e^{-pc_{-+}}`$, we have $`\sum_Q |Q| h_{Q,\ell}^p = H(z^{(\ell)}, z^{\prime(\ell)})`$, so

$$
-\frac{1}{L}\log \mathbb{E}_E\!\left[\prod_{\ell=1}^p S_{j_\ell, k_\ell}(E)\right]
\ge \frac{1}{p}\sum_{\ell=1}^p \Big[p\big(\theta P(f^{(\ell)}) + (1-\theta) P(g^{(\ell)})\big) - a\log H(z^{(\ell)}, z^{\prime(\ell)})\Big] - (p + C_1)\eta - o(1).
$$

For each $`\ell`$, Lemma 2.1 gives $`|\{f^{(\ell)} \neq z^{(\ell)}\}| \le \eta`$, $`|\{g^{(\ell)} \neq z^{\prime(\ell)}\}| \le \eta`$, $`|\{f^{(\ell)} = +1\}| \ge \frac{1}{2} - c_0\eta`$, and $`|\{g^{(\ell)} = -1\}| \ge \frac{1}{2} - c_0\eta`$ (with $`c_0 = 1 + \frac{1}{2m}`$). Applying Lemma 2.3 produces $`(\tilde{f}^{(\ell)}, \tilde{g}^{(\ell)}) \in \mathcal{A}`$ with $`|\{\tilde{f}^{(\ell)} \neq z^{(\ell)}\}| + |\{\tilde{g}^{(\ell)} \neq z^{\prime(\ell)}\}| \le O_K(\eta)`$ and $`P(\tilde{f}^{(\ell)}) \le P(f^{(\ell)}) + O_K(\sqrt{\eta})`$, $`P(\tilde{g}^{(\ell)}) \le P(g^{(\ell)}) + O_K(\sqrt{\eta})`$. Since $`H(\tilde{f}^{(\ell)}, \tilde{g}^{(\ell)}) \ge e^{-pc_{\max}}`$ and changing the profiles on area $`\delta`$ changes $`H`$ by at most $`\delta`$, we have $`\big|\log H(z^{(\ell)}, z^{\prime(\ell)}) - \log H(\tilde{f}^{(\ell)}, \tilde{g}^{(\ell)})\big| \le e^{pc_{\max}} O_K(\eta)`$. Therefore every summand is at least $`\Lambda_{K,\theta,W}(p) - O_{a,p,K,\theta,W}(\sqrt{\eta})`$, and hence

$$
\mathbb{E}_E\!\left[\prod_{\ell=1}^p S_{j_\ell, k_\ell}(E)\right]
\le \exp\!\Big(-L\big(\Lambda_{K,\theta,W}(p) - O_{a,p,K,\theta,W}(\sqrt{\eta}) - o(1)\big)\Big).
$$

Combining with (2) and (3) (noting $`2p\tau_K + 1 > \Lambda_{K,\theta,W}(p)`$ and $`\frac{1}{L}\log[(M_{+1}+1)^p (M_{-1}+1)^p] \to 0`$ as $`L \to \infty`$), taking $`\limsup_{L\to\infty}`$, and then sending $`\eta \downarrow 0`$ yields

$$
\liminf_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \mathbb{E}_E\big[V_{L,\theta,W}(E)^p\big]\right) \ge \Lambda_{K,\theta,W}(p). \tag{7}
$$

---

### 3.2. Lower Bound on $`\mathbb{E}_E[V_{L,\theta,W}(E)^p]`$ (Upper Bound on the Rate)

Fix any $`(f, g) \in \mathcal{A}`$ and any $`\varepsilon > 0`$. Applying Lemma 2.3 with sufficiently small $`\eta > 0`$, we may replace $`(f, g)`$ by rational profiles (still denoted $`f, g`$) with pairwise disjoint simple closed boundary curves, strict majorities $`|\{f = +1\}| \ge \frac{1}{2} + \delta_f`$ and $`|\{g = -1\}| \ge \frac{1}{2} + \delta_g`$ ($`\delta_f, \delta_g > 0`$), and objective value within $`\varepsilon`$ of the original pair.

Take a fixed regular square grid $`\mathcal{G}_h`$ of mesh $`h = 1/k`$ fine enough for Lemma 2.2 to apply to both $`f`$ and $`g`$, and let $`\mathcal{R}_h = \mathcal{R}_h(f) \cap \mathcal{R}_h(g)`$ be the cells separated from $`\partial f \cup \partial g`$ by at least one cell. On each $`Q \in \mathcal{R}_h`$, $`f \equiv z_Q`$ and $`g \equiv z'_Q`$ are constant. Partition $`\mathcal{R}_h`$ into three classes:

$$
S_0 = \bigcup_{\substack{Q \in \mathcal{R}_h\\ z_Q = z'_Q}} Q, \qquad
S_{+-} = \bigcup_{\substack{Q \in \mathcal{R}_h\\ (z_Q, z'_Q) = (+1,-1)}} Q, \qquad
S_{-+} = \bigcup_{\substack{Q \in \mathcal{R}_h\\ (z_Q, z'_Q) = (-1,+1)}} Q,
$$

with continuum areas $`\alpha_0, \alpha_{+-}, \alpha_{-+}`$. Let $`\Sigma := \{\sigma \in \{0, +-, -+\} : \alpha_\sigma > 0\}`$. As $`h \to 0`$, $`\alpha_0 \uparrow |\{f = g\}|`$, $`\alpha_{+-} \uparrow |\{f = +1, g = -1\}|`$, and $`\alpha_{-+} \uparrow |\{f = -1, g = +1\}|`$. Choose $`h`$ small enough that $`\Sigma \neq \emptyset`$ and

$$
\left|\log\!\Big(\sum_{\sigma \in \Sigma} \alpha_\sigma e^{-pc_\sigma}\Big) - \log H(f, g)\right| \le \frac{\varepsilon}{a},
$$

where $`c_0 := 0`$, $`c_{+-} := c(+,-)`$, $`c_{-+} := c(-,+)`$.

Define the optimal tilting weights $`q = (q_\sigma)_{\sigma \in \Sigma}`$ by

$$
q_\sigma := \frac{\alpha_\sigma e^{-pc_\sigma}}{Z_\alpha}, \qquad Z_\alpha := \sum_{\tau \in \Sigma} \alpha_\tau e^{-pc_\tau} > 0.
$$

For each odd $`L`$ large enough, choose nonnegative integers $`(N_\sigma)_{\sigma \in \Sigma}`$ summing to $`N = \lfloor aL \rfloor`$ with $`|N_\sigma - q_\sigma N| \le 2`$ (take $`N_\sigma = \lfloor q_\sigma N \rfloor`$ and add the remainder $`\le |\Sigma| - 1 \le 2`$ to one element of $`\Sigma`$). Let $`S_{\sigma, L} = \bigcup_{Q \subset S_\sigma} Q_L`$, and define the sampling event

$$
\mathcal{E}_L := \big\{|E \cap S_{\sigma, L}| = N_\sigma \text{ for all } \sigma \in \Sigma\big\}.
$$

Since $`\sum_{\sigma \in \Sigma} N_\sigma = N`$, every realization $`E \in \mathcal{E}_L`$ lies entirely inside $`\bigcup_{\sigma \in \Sigma} S_{\sigma, L}`$ (zero sites in $`\mathcal{G}_h \setminus \mathcal{R}_h`$).

**Probability of $`\mathcal{E}_L`$.** We have

$$
\Pr_E(\mathcal{E}_L) = \frac{\prod_{\sigma \in \Sigma} \binom{|S_{\sigma,L}|}{N_\sigma}}{\binom{L^2}{N}}.
$$

For each $`\sigma \in \Sigma`$, $`|S_{\sigma,L}| = (\alpha_\sigma + o(1))L^2`$ with $`\alpha_\sigma > 0`$, and $`N_\sigma \le N = O(L)`$. Hence

$$
\binom{|S_{\sigma,L}|}{N_\sigma} = \frac{|S_{\sigma,L}|^{N_\sigma}}{N_\sigma!} \prod_{j=0}^{N_\sigma - 1} \left(1 - \frac{j}{|S_{\sigma,L}|}\right) = \frac{|S_{\sigma,L}|^{N_\sigma}}{N_\sigma!}\,\exp\!\big(-O(N^2 / L^2)\big) = \frac{|S_{\sigma,L}|^{N_\sigma}}{N_\sigma!}\,e^{o(L)},
$$

since $`1 - x \ge e^{-2x}`$ for $`x \in [0, \frac{1}{2}]`$ and $`N^2 / |S_{\sigma,L}| = O(1)`$. The same holds for $`\binom{L^2}{N}`$, giving

$$
\Pr_E(\mathcal{E}_L) = \frac{N!}{\prod_{\sigma \in \Sigma} N_\sigma!} \left(\prod_{\sigma \in \Sigma} (\alpha_\sigma + o(1))^{N_\sigma}\right) e^{o(L)}.
$$

By Stirling's formula (since $`N_\sigma/N \to q_\sigma > 0`$ and $`N/L \to a`$), $`\frac{1}{L}\log\frac{N!}{\prod_\sigma N_\sigma!} \to -a\sum_{\sigma \in \Sigma} q_\sigma \log q_\sigma`$, and therefore

$$
\lim_{L \to \infty} \left(-\frac{1}{L}\log \Pr_E(\mathcal{E}_L)\right) = a\sum_{\sigma \in \Sigma} q_\sigma \log\frac{q_\sigma}{\alpha_\sigma}. \tag{8}
$$

**Conditional overlap lower bound on $`\mathcal{E}_L`$.** Fix an arbitrary tolerance $`\zeta \in (0, \frac{1}{4})`$. Put $`\alpha_{\min} := \min_{\sigma \in \Sigma} \alpha_\sigma > 0`$, so for all sufficiently large $`L`$, every site $`i \in \mathbb{T}_L`$ satisfies

$$
\Pr(i \in E \mid \mathcal{E}_L) \le \max_{\sigma \in \Sigma} \frac{N_\sigma}{|S_{\sigma,L}|} \le \frac{2a}{\alpha_{\min} L} =: \frac{C_2}{L}. \tag{9}
$$

Choose a fixed integer $`R \ge 1`$ large enough that $`m_R \le \frac{1+m}{2} =: m_1 < 1`$ and $`2 C_2 (m_R - m) \le \frac{1}{8}\zeta^2`$. Choose $`\eta' > 0`$ small enough that $`2 C_2 \eta' \le \frac{1}{8}\zeta^2`$ and $`\eta' \le \varepsilon`$, and small enough for Lemma 2.2 on $`\mathcal{G}_h`$ (if needed, refine $`\mathcal{G}_h`$ first; note $`\alpha_\sigma`$ only increases toward the continuum areas). Let $`F_{+,L}`$ and $`F_{-,L}`$ be the events supplied by Lemma 2.2 for $`f`$ and $`g`$, and intersect each with $`\bigcap_{Q \in \mathcal{R}_h} \{|\bar{h}_Q - \bar{s}_Q| \le \eta'\}`$ (unconditional complement mass $`\le 2 k^2 B_R e^{-c_{h,R,\eta'} L^2}`$ by Lemma 2.4) to obtain $`F'_{+,L}`$ and $`F'_{-,L}`$ satisfying, for all large $`L`$:

- $`P_{\mathrm{uncond}}(F'_{+,L}) \ge \exp(-L(P(f) + 2\eta'))`$ and $`P_{\mathrm{uncond}}(F'_{-,L}) \ge \exp(-L(P(g) + 2\eta'))`$,
- $`M(s) > 0`$ for all $`s \in F'_{+,L}`$ (with margin $`\ge m\delta_f L^2`$) and $`M(s) < 0`$ for all $`s \in F'_{-,L}`$ (with margin $`\ge m\delta_g L^2`$),
- Using $`|h_i - m z_Q| \le 2(m_R - m) + (m - z_Q h_i)`$, for every $`s \in F'_{+,L}`$,

  ```math
  \sum_{i \in \bigcup_{\sigma \in \Sigma} S_{\sigma,L}} |h_i(s) - m z_{Q(i)}|
  \le \sum_{Q \in \mathcal{R}_h} |Q_L|\big(2(m_R - m) + |\bar{h}_Q - \bar{s}_Q| + |\bar{s}_Q - m z_Q|\big)
  \le L^2\big(2(m_R - m) + 2\eta'\big),
  ```

  and symmetrically for $`F'_{-,L}`$ with $`z'`$.

Now apply the exterior-projection argument (`#3959` §7; `#3986` §4) conditional on $`\mathcal{E}_L`$. For a realization $`E \in \mathcal{E}_L`$, call a site $`i \in E`$ *isolated* if $`\|i - j\|_\infty > 2R + 1`$ for all $`j \in E \setminus \{i\}`$, let $`I(E) \subseteq E`$ be the set of isolated sites, and set $`B_E := \big(\bigcup_{i \in I(E)} B_R(i)\big) \cup (E \setminus I(E))`$. By construction, the boxes $`B_R(i)`$ ($`i \in I(E)`$) are pairwise disjoint and nonadjacent, and have no edge to any site of $`E \setminus I(E)`$, so $`\partial_{\mathrm{ext}} B_R(i) \subseteq B_E^c`$ for every $`i \in I(E)`$. Moreover, by (9) (noting conditional on $`\mathcal{E}_L`$, any pair of distinct sites $`i, j`$ has $`\Pr(i, j \in E \mid \mathcal{E}_L) \le (C_2/L)^2`$, since sampling within each $`S_{\sigma,L}`$ is without replacement and independent across $`\sigma`$),

$$
\mathbb{E}\big[|E \setminus I(E)| \mid \mathcal{E}_L\big] \le \sum_{i \in \mathbb{T}_L} \sum_{0 < \|j - i\|_\infty \le 2R+1} \Pr(i, j \in E \mid \mathcal{E}_L) \le L^2 (4R + 3)^2 \frac{C_2^2}{L^2} = O_{a,h,R}(1).
$$

Hence by Markov's inequality, the event $`\mathcal{G}_0 := \{|E \setminus I(E)| \le \zeta L\}`$ satisfies $`\Pr(\mathcal{G}_0 \mid \mathcal{E}_L) = 1 - O_{a,h,R}((\zeta L)^{-1}) = 1 - o(1)`$.

Next, let $`\mu_+`$ denote $`P_{\mathrm{uncond}}`$ conditioned on $`F'_{+,L}`$, and set $`X_E(s) := \sum_{i \in I(E)} |h_i(s) - m z_{Q(i)}|`$ (which depends only on $`s_{B_E^c}`$). By independence of $`E`$ and $`s`$, Tonelli's theorem, and (9),

$$
\mathbb{E}_{E \mid \mathcal{E}_L}\!\big[\mathbb{E}_{s \sim \mu_+}[X_E(s)]\big]
\le \frac{C_2}{L}\,\mathbb{E}_{s \sim \mu_+}\!\left[\sum_{i \in \bigcup_{\sigma \in \Sigma} S_{\sigma,L}} |h_i(s) - m z_{Q(i)}|\right]
\le C_2\big(2(m_R - m) + 2\eta'\big) L \le \frac{1}{4}\zeta^2 L.
$$

By Markov's inequality over $`E \mid \mathcal{E}_L`$, the event $`\mathcal{G}_+ := \big\{\mathbb{E}_{s \sim \mu_+}[X_E(s)] \le \frac{1}{2}\zeta L\big\}`$ has $`\Pr(\mathcal{G}_+ \mid \mathcal{E}_L) \ge 1 - \frac{\zeta}{2}`$. For any $`E \in \mathcal{G}_+`$, a second Markov inequality over $`s \sim \mu_+`$ gives $`\mu_+(X_E(s) \le \zeta L) \ge \frac{1}{2}`$. Let $`\Omega_+(E)`$ be the set of exterior configurations $`\omega \in \{\pm 1\}^{B_E^c}`$ that admit at least one completion in $`F'_{+,L}`$ and satisfy $`X_E(\omega) \le \zeta L`$. Then:
1. $`P_{\mathrm{uncond}}(s_{B_E^c} \in \Omega_+(E)) \ge P_{\mathrm{uncond}}(F'_{+,L} \cap \{X_E \le \zeta L\}) = P_{\mathrm{uncond}}(F'_{+,L})\,\mu_+(X_E \le \zeta L) \ge \frac{1}{2} P_{\mathrm{uncond}}(F'_{+,L})`$.
2. Because $`|B_E| \le (2R + 1)^2 N = O_{a,R}(L) = o(L^2)`$, for all sufficiently large $`L`$ every completion of any $`\omega \in \Omega_+(E)`$ still has $`M > 0`$ (since the margin on $`F'_{+,L}`$ is $`\ge m\delta_f L^2`$).
3. Conditional on $`s_{B_E^c} = \omega \in \Omega_+(E)`$, the spins $`(s_i)_{i \in I(E)}`$ and the vector $`s_{E \setminus I(E)}`$ are mutually independent. Each isolated spin has conditional probability $`\frac{1 + h_i(\omega) y_i}{2}`$, while $`|h_i(\omega)| \le m_R \le m_1 < 1`$; since $`x \mapsto \log\frac{1+x}{2}`$ is $`\frac{1}{1 - m_1}`$-Lipschitz on $`[-m_1, m_1]`$, we have $`\frac{1 + h_i(\omega) y_i}{2} \ge \exp\!\big(-\frac{1}{1-m_1}|h_i(\omega) - m z_{Q(i)}|\big) \frac{1 + m z_{Q(i)} y_i}{2}`$. Meanwhile, on $`E \setminus I(E)`$ (of size $`j \le \zeta L`$ whenever $`E \in \mathcal{G}_0`$), the single-spin conditional chain rule gives $`P_{\mathrm{uncond}}(s_{E \setminus I(E)} = y_{E \setminus I(E)} \mid s_{B_E^c} = \omega) \ge (1 + e^{8K})^{-j} \ge (1 + e^{8K})^{-j} \prod_{i \in E \setminus I(E)} \frac{1 + m z_{Q(i)} y_i}{2}`$.

Multiplying over $`i \in E`$, integrating over $`\omega \in \Omega_+(E)`$, and dividing by $`P_{\mathrm{uncond}}(M > 0) = \frac{1}{2}`$ yields, for every $`E \in \mathcal{G}_0 \cap \mathcal{G}_+`$ and simultaneously for all $`y \in \{\pm 1\}^E`$,

$$
P_{+1}(s_E = y) \ge P_{\mathrm{uncond}}(F'_{+,L})\,\exp(-C_3 \zeta L)\,\nu_{z,E}(y),
$$

where $`C_3 := \frac{1}{1 - m_1} + \log(1 + e^{8K})`$ and $`\nu_{z,E}(y) := \prod_{i \in E} \frac{1 + m z_{Q(i)} y_i}{2}`$. Applying the exact same argument to $`F'_{-,L}`$ yields $`\mathcal{G}_-`$ with $`\Pr(\mathcal{G}_- \mid \mathcal{E}_L) \ge 1 - \frac{\zeta}{2}`$ and, on $`\mathcal{G}_0 \cap \mathcal{G}_-`$, $`P_{-1}(s_E = y) \ge P_{\mathrm{uncond}}(F'_{-,L}) \exp(-C_3 \zeta L)\,\nu_{z',E}(y)`$ simultaneously for all $`y`$.

Since the channel $`W(y \mid s) \ge 0`$ preserves pointwise domination, pushing forward through $`W`$ gives, for every $`E \in \mathcal{G}_0 \cap \mathcal{G}_+ \cap \mathcal{G}_-`$ and every $`y \in \mathcal{Y}^E`$,

$$
P_{+1}^E(y) \ge P_{\mathrm{uncond}}(F'_{+,L})\,e^{-C_3 \zeta L} \prod_{i \in E} p_{z_{Q(i)}}(y_i), \qquad
P_{-1}^E(y) \ge P_{\mathrm{uncond}}(F'_{-,L})\,e^{-C_3 \zeta L} \prod_{i \in E} p_{z'_{Q(i)}}(y_i).
$$

Summing $`P_{+1}^E(y)^\theta P_{-1}^E(y)^{1-\theta}`$ over $`y \in \mathcal{Y}^E`$ gives

$$
V_{L,\theta,W}(E)
\ge P_{\mathrm{uncond}}(F'_{+,L})^\theta P_{\mathrm{uncond}}(F'_{-,L})^{1-\theta} e^{-C_3 \zeta L} \prod_{\sigma \in \Sigma} e^{-N_\sigma c_\sigma}
\ge \exp\!\Big(-L\big[\theta P(f) + (1-\theta) P(g) + 2\eta' + C_3\zeta + a\sum_{\sigma \in \Sigma} q_\sigma c_\sigma + o(1)\big]\Big).
$$

Since $`\Pr(\mathcal{G}_0 \cap \mathcal{G}_+ \cap \mathcal{G}_- \mid \mathcal{E}_L) \ge 1 - \zeta - o(1) \ge \frac{1}{2}`$ for large $`L`$ (as $`\zeta < \frac{1}{4}`$), raising to power $`p`$ and keeping only $`E \in \mathcal{E}_L \cap \mathcal{G}_0 \cap \mathcal{G}_+ \cap \mathcal{G}_-`$ gives

$$
\mathbb{E}_E\big[V_{L,\theta,W}(E)^p\big]
\ge \frac{1}{2}\,\Pr_E(\mathcal{E}_L)\,\exp\!\Big(-pL\big[\theta P(f) + (1-\theta) P(g) + 2\eta' + C_3\zeta + a\sum_{\sigma \in \Sigma} q_\sigma c_\sigma + o(1)\big]\Big).
$$

Taking $`-\frac{1}{L}\log`$, sending $`L \to \infty`$ using (8), and observing the exact Gibbs variational identity

$$
\sum_{\sigma \in \Sigma} q_\sigma \log\frac{q_\sigma}{\alpha_\sigma} + p \sum_{\sigma \in \Sigma} q_\sigma c_\sigma
= \sum_{\sigma \in \Sigma} q_\sigma \log\frac{e^{-pc_\sigma}}{Z_\alpha} + p\sum_{\sigma \in \Sigma} q_\sigma c_\sigma
= -\log Z_\alpha = -\log\!\left(\sum_{\sigma \in \Sigma} \alpha_\sigma e^{-pc_\sigma}\right),
$$

we obtain

$$
\limsup_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \mathbb{E}_E\big[V_{L,\theta,W}(E)^p\big]\right)
\le p\big(\theta P(f) + (1-\theta) P(g)\big) - a\log H(f, g) + \varepsilon + p(2\eta' + C_3\zeta).
$$

Sending $`\zeta \downarrow 0`$ (which sends $`\eta' \downarrow 0`$) and then $`\varepsilon \downarrow 0`$, and taking the infimum over $`(f, g) \in \mathcal{A}`$, yields the matching upper bound on the rate. Together with (7), this proves Theorem 1b and Theorem 1. $`\square`$

---

## 4. Proof of Theorem 2

Fix finite $`K > K_c`$ and integer $`p \ge 1`$. For any $`(f, g) \in \mathcal{A}`$, put $`u = |\{f = -1\}| \in [0, \frac{1}{2}]`$ and $`v = |\{g = +1\}| \in [0, \frac{1}{2}]`$. Since $`\{f = g\} = \{f = -1\} \triangle \{g = +1\}`$, we have $`|\{f = g\}| \le u + v \le 1`$. Defining

$$
\Phi_p(t) := -a\log\!\big(t + (1 - t)e^{-p\kappa_K}\big), \qquad t \in [0, 1],
$$

note that $`\Phi_p`$ is strictly decreasing and strictly convex on $`[0, 1]`$, with $`\Phi_p(0) = pa\kappa_K`$ and $`\Phi_p(1) = 0`$. Therefore, setting

$$
F_p(u, v) := \frac{p}{2}\big(\mathcal{I}_K(u) + \mathcal{I}_K(v)\big) + \Phi_p(u + v), \qquad (u, v) \in [0, \tfrac{1}{2}]^2,
$$

we have the **universal lower bound**

$$
\Lambda_K(p) \ge \inf_{(u,v) \in [0, 1/2]^2} F_p(u, v). \tag{10}
$$

Moreover, by Lemma 2.5(1), $`\frac{1}{2}\mathcal{I}_K(u) \ge \tau_K \sqrt{2u}`$ for all $`u \in [0, \frac{1}{2}]`$, so

$$
\Lambda_K(p) \ge \inf_{(u,v) \in [0, 1/2]^2} \Big[p\tau_K\big(\sqrt{2u} + \sqrt{2v}\big) + \Phi_p(u + v)\Big]. \tag{11}
$$

Conversely, the three basic profile pairs $`(f, g) \in \mathcal{A}`$ give the **upper bounds**:
- *Pure phases* ($`f \equiv +1`$, $`g \equiv -1`$; $`u = v = 0`$): $`\Lambda_K(p) \le pa\kappa_K`$.
- *Single half-stripe* ($`f = -1`$ on $`[0, \frac{1}{2}] \times [0, 1)`$ and $`+1`$ elsewhere, $`g \equiv -1`$; $`u = \frac{1}{2}`$, $`v = 0`$):

  ```math
  \Lambda_K(p) \le p\tau_K - a\log\frac{1 + e^{-p\kappa_K}}{2} = p\tau_K + a\log\frac{2}{1 + e^{-p\kappa_K}}. \tag{12}
  ```

- *Phase coexistence* ($`f = g`$ equal to the same vertical half-stripe of width $`\frac{1}{2}`$; $`u = v = \frac{1}{2}`$): $`\Lambda_K(p) \le 2p\tau_K`$.

*(Strict ordering of thresholds.)* Put $`x = \frac{1}{2} p\kappa_K > 0`$ and $`c = \tanh x = \frac{1 - e^{-p\kappa_K}}{1 + e^{-p\kappa_K}} \in (0, 1)`$. Then

$$
1 + c = \frac{2}{1 + e^{-p\kappa_K}}, \qquad \frac{1}{1 - c} = \frac{1 + e^{p\kappa_K}}{2}, \qquad (1 + c)\,\frac{1}{1 - c} = e^{p\kappa_K}.
$$

Because $`1 + \tanh x = \frac{2}{1 + e^{-2x}} = \frac{e^x}{\cosh x} < e^x`$ (as $`\cosh x > 1`$ for all $`x > 0`$), we have $`0 < \log(1 + c) < x = \frac{1}{2}p\kappa_K < p\kappa_K - \log(1 + c) = \log\frac{1}{1 - c}`$. Dividing $`p\tau_K`$ by these three positive quantities yields

$$
0 < a_0^{(p)}(K) = \frac{p\tau_K}{\log\frac{1}{1-c}} < \frac{2\tau_K}{\kappa_K} = a^*(K) < \frac{p\tau_K}{\log(1+c)} = a_1^{(p)}(K).
$$

Also rewrite $`\Phi_p(t)`$ symmetrically around $`t = \frac{1}{2}`$:

$$
t + (1 - t)e^{-p\kappa_K} = \frac{1 + e^{-p\kappa_K}}{2}\big(1 + c(2t - 1)\big)
\implies \Phi_p(t) = a\log\frac{1 + c}{1 + c(2t - 1)}. \tag{13}
$$

### Part 1 (Exact Coexistence Threshold)

For $`0 < a < a_1^{(p)}(K)`$, we have $`a\log(1 + c) < p\tau_K`$, so (12) immediately gives $`\Lambda_K(p) \le p\tau_K + a\log(1 + c) < 2p\tau_K`$.

Now let $`a \ge a_1^{(p)}(K) = \frac{p\tau_K}{\log(1 + c)}`$. We already know $`\Lambda_K(p) \le 2p\tau_K`$; for the reverse inequality, fix any $`(u, v) \in [0, \frac{1}{2}]^2`$ and set $`t = u + v \in [0, 1]`$. Using (11), (13), and $`\log\frac{1+c}{1+c(2t-1)} \ge 0`$ (since $`2t - 1 \le 1`$), we obtain

$$
\frac{p\tau_K(\sqrt{2u} + \sqrt{2v}) + \Phi_p(t) - 2p\tau_K}{p\tau_K}
\ge \sqrt{2u} + \sqrt{2v} - 1 - \frac{\log\big(1 + c(2t - 1)\big)}{\log(1 + c)}.
$$

- *Case $`t \in [0, \frac{1}{2}]`$:* Write $`s = 1 - 2t \in [0, 1]`$. Using $`\sqrt{2u} + \sqrt{2v} \ge \sqrt{2t}`$, $`-\log(1 - cs) \ge cs`$, and $`0 < \log(1 + c) \le c`$, the right-hand side is at least

  ```math
  \sqrt{2t} - 1 + \frac{cs}{c} = \sqrt{2t} - 2t \ge 0,
  ```

  since $`2t \le 1`$.
- *Case $`t \in [\frac{1}{2}, 1]`$:* Write $`y_0 = 2t - 1 \in [0, 1]`$. We have $`\sqrt{2u} + \sqrt{2v} - 1 \ge \sqrt{2t - 1} = \sqrt{y_0}`$: indeed, squaring both sides yields $`2t + 4\sqrt{uv} \ge 2t + 2\sqrt{2t - 1} \iff 4uv \ge 2u + 2v - 1 \iff (1 - 2u)(1 - 2v) \ge 0`$, which holds for all $`u, v \in [0, \frac{1}{2}]`$. It remains to verify that $`\frac{\log(1 + c y_0)}{\sqrt{y_0}} \le \log(1 + c)`$ for all $`y_0 \in (0, 1]`$ and $`c \in (0, 1)`$. Differentiating $`\varphi(y_0) = y_0^{-1/2}\log(1 + cy_0)`$ gives

  ```math
  \varphi'(y_0) = y_0^{-3/2}\!\left(\frac{cy_0}{1 + cy_0} - \frac{1}{2}\log(1 + cy_0)\right) = y_0^{-3/2} \psi(1 + cy_0),
  ```

  where $`\psi(w) := 1 - w^{-1} - \frac{1}{2}\log w`$. On $`w \in [1, 2]`$, $`\psi(1) = 0`$ and $`\psi'(w) = w^{-2} - (2w)^{-1} = \frac{2 - w}{2w^2} \ge 0`$, so $`\psi(w) \ge 0`$ everywhere on $`[1, 2]`$. Since $`1 + cy_0 \in [1, 2]`$, $`\varphi`$ is nondecreasing on $`(0, 1]`$, hence $`\varphi(y_0) \le \varphi(1) = \log(1 + c)`$. Therefore $`\sqrt{y_0} - \frac{\log(1 + cy_0)}{\log(1 + c)} \ge 0`$.

Thus $`\Lambda_K(p) = 2p\tau_K`$ identically for all $`a \ge a_1^{(p)}(K)`$.

### Part 2 (Pure-Phase Equality at Small $`a`$)

We know $`\Lambda_K(p) \le pa\kappa_K`$. Put $`r_p := e^{p\kappa_K} - 1 > 0`$, so $`\Phi_p(t) = pa\kappa_K - a\log(1 + r_p t)`$. Fix any $`(u, v) \in [0, \frac{1}{2}]^2`$ and set $`t = u + v \in [0, 1]`$.
- Using Lemma 2.5(1), $`\frac{p}{2}(\mathcal{I}_K(u) + \mathcal{I}_K(v)) \ge 2p\tau_K t`$, while $`\log(1 + r_p t) \le r_p t`$. Thus $`F_p(u, v) - pa\kappa_K \ge (2p\tau_K - a r_p)t \ge 0`$ whenever $`a \le \frac{2p\tau_K}{r_p}`$.
- Alternatively, using $`\frac{p}{2}(\mathcal{I}_K(u) + \mathcal{I}_K(v)) \ge p\tau_K(\sqrt{2u} + \sqrt{2v}) \ge p\tau_K\sqrt{2t}`$ and $`\log(1 + r_p t) \le C_0 \sqrt{r_p t}`$ (where $`C_0 = \sup_{s > 0} s^{-1/2}\log(1 + s) \in (0, \infty)`$ is attained uniquely where $`\frac{s}{1+s} = \frac{1}{2}\log(1+s)`$, numerically $`C_0 \approx 0.804742`$ at $`s^* \approx 3.92155`$), we obtain $`F_p(u, v) - pa\kappa_K \ge (\sqrt{2}\,p\tau_K - a C_0 \sqrt{r_p})\sqrt{t} \ge 0`$ whenever $`a \le \frac{\sqrt{2}\,p\tau_K}{C_0\sqrt{r_p}}`$.

Taking the maximum of the two thresholds gives $`\Lambda_K(p) = pa\kappa_K`$ for all $`0 < a \le a_{\mathrm{low}}^{(p)}(K)`$.

### Part 3 (Universal Strict Gap and Exponential Non-Self-Averaging)

For any $`a \in (a_0^{(p)}(K), a_1^{(p)}(K))`$:
- Since $`a > a_0^{(p)}(K) = \frac{p\tau_K}{\log((1 + e^{p\kappa_K})/2)}`$, we have $`p\tau_K < a\log\frac{1 + e^{p\kappa_K}}{2} = pa\kappa_K - a\log\frac{2}{1 + e^{-p\kappa_K}}`$, so (12) gives $`\Lambda_K(p) \le p\tau_K + a\log\frac{2}{1 + e^{-p\kappa_K}} < pa\kappa_K`$.
- Since $`a < a_1^{(p)}(K)`$, Part 1 gives $`\Lambda_K(p) < 2p\tau_K`$.

Hence $`\Lambda_K(p) < p\min\{a\kappa_K, 2\tau_K\} = p I_K(a)`$ strictly on all of $`(a_0^{(p)}(K), a_1^{(p)}(K))`$, which strictly contains $`a^*(K) = 2\tau_K / \kappa_K`$.

For non-self-averaging, observe that $`a_1^{(2)}(K) > a_1^{(1)}(K)`$ strictly for every $`K > K_c`$: letting $`\alpha = e^{-\kappa_K} \in (0, 1)`$, we need

$$
\frac{2}{\log\frac{2}{1 + \alpha^2}} > \frac{1}{\log\frac{2}{1 + \alpha}}
\iff \left(\frac{2}{1 + \alpha}\right)^2 > \frac{2}{1 + \alpha^2}
\iff 2(1 + \alpha^2) > (1 + \alpha)^2
\iff (1 - \alpha)^2 > 0,
$$

which holds strictly for all $`\alpha \in (0, 1)`$. For every $`a \in [a_1^{(1)}(K), a_1^{(2)}(K))`$, Part 1 yields $`\Lambda_K(1) = 2\tau_K = I_K(a)`$ while $`\Lambda_K(2) < 4\tau_K = 2\Lambda_K(1)`$. By Theorem 1 applied at $`p = 1`$ and $`p = 2`$,

$$
\frac{\mathrm{Var}_E(V_L(E))}{\big(\mathbb{E}_E[V_L(E)]\big)^2} = \frac{\mathbb{E}_E[V_L(E)^2]}{\big(\mathbb{E}_E[V_L(E)]\big)^2} - 1 = \exp\!\Big(L\big[2\Lambda_K(1) - \Lambda_K(2) + o(1)\big]\Big) - 1,
$$

so $`L^{-1}\log[\mathrm{Var}_E(V_L(E))/(\mathbb{E}_E[V_L(E)])^2] \to 2\Lambda_K(1) - \Lambda_K(2) > 0`$ (and more generally, the same exact limit holds whenever $`2\Lambda_K(1) > \Lambda_K(2)`$).

### Part 4 (Exact Three-Branch Closed Form for $`p\kappa_K \le \log 2`$)

Assume $`p\kappa_K \le \log 2`$. Put $`d := \frac{e^{p\kappa_K} - 1}{2} \in (0, \frac{1}{2}]`$, so $`1 + d = \frac{1 + e^{p\kappa_K}}{2} = \frac{1}{1 - c}`$, $`a_0^{(p)}(K) = \frac{p\tau_K}{\log(1 + d)}`$, and $`c = \frac{e^{p\kappa_K} - 1}{e^{p\kappa_K} + 1} = \frac{d}{1 + d} < d \le \frac{1}{2}`$. Notice also that for $`p = 1`$, $`\kappa_K \le \log 2 \iff 1 - m^2 \ge \frac{1}{4} \iff m^2 \le \frac{3}{4} \iff 1 - \sinh^{-4}(2K) \le \frac{81}{256} \iff \sinh(2K) \le (256/175)^{1/4}`$, giving $`K_{\mathrm{3br}}(1) = \frac{1}{2}\operatorname{arsinh}((256/175)^{1/4})`$.

The upper bound $`\Lambda_K(p) \le \min\{pa\kappa_K,\, p\tau_K + a\log(1+c),\, 2p\tau_K\}`$ holds by the three basic profiles. For the matching lower bound, recall two elementary inequalities:

- *(A)* For all $`u \in [0, \frac{1}{2}]`$, writing $`x = 2u \in [0, 1]`$,

  ```math
  g(u) := \sqrt{2u} - 2u = \sqrt{x}(1 - \sqrt{x}) = \frac{x(1 - x)}{\sqrt{x}(1 + \sqrt{x})} \ge \frac{1}{2} x(1 - x) = 2u\!\left(\tfrac{1}{2} - u\right).
  ```

- *(B)* For any $`\beta \in (0, \frac{1}{2}]`$ and all $`z \in [0, 1]`$,

  ```math
  \frac{\log(1 + \beta z)}{\log(1 + \beta)} \le z + \beta z(1 - z).
  ```

  *Proof of (B):* Define $`h_\beta(z) = z + \beta z(1 - z) - \frac{\log(1 + \beta z)}{\log(1 + \beta)}`$. Then $`h_\beta(0) = h_\beta(1) = 0`$, and for all $`z \in [0, 1]`$,

  ```math
  h_\beta''(z) = -2\beta + \frac{\beta^2}{(1 + \beta z)^2 \log(1 + \beta)} \le \beta\!\left(\frac{\beta}{\log(1 + \beta)} - 2\right) < 0,
  ```

  since $`\log(1 + \beta) \ge \frac{\beta}{1 + \beta} \ge \frac{2}{3}\beta`$ for $`\beta \in (0, \frac{1}{2}]`$, so $`\frac{\beta}{\log(1+\beta)} \le \frac{3}{2} < 2`$. Thus $`h_\beta`$ is strictly concave on $`[0, 1]`$ and vanishes at both endpoints, so $`h_\beta(z) \ge 0`$ on $`[0, 1]`$.

- *(C)* For any $`u_1, u_2 \ge 0`$ with $`u_1 + u_2 \le \frac{1}{2}`$,

  ```math
  (u_1 + u_2)\big(1 - 2(u_1 + u_2)\big) = 2u_1\!\left(\tfrac{1}{2} - u_1\right) + 2u_2\!\left(\tfrac{1}{2} - u_2\right) - 4u_1 u_2 \le 2u_1\!\left(\tfrac{1}{2} - u_1\right) + 2u_2\!\left(\tfrac{1}{2} - u_2\right).
  ```

Now fix any $`(u, v) \in [0, \frac{1}{2}]^2`$ and set $`t = u + v \in [0, 1]`$. Let $`G_a(u, v) := p\tau_K(\sqrt{2u} + \sqrt{2v}) + \Phi_p(t)`$, so $`\Lambda_K(p) \ge \inf_{(u,v)} G_a(u, v)`$ by (11).

**Subcase 4a: $`a \in [a_0^{(p)}(K), a_1^{(p)}(K)]`$.** Here the minimum of the three branches is $`p\tau_K + a\log(1 + c) = p\tau_K + \Phi_p(\frac{1}{2})`$. Using (13) and $`\frac{1+c}{1+c(2t-1)} = \frac{1+d}{1+2dt}`$, we check both halves:
- If $`t \in [0, \frac{1}{2}]`$: since $`\log\frac{1+d}{1+2dt} \ge 0`$ and $`a \ge a_0^{(p)}(K) = \frac{p\tau_K}{\log(1+d)}`$,

  ```math
  \frac{G_a(u,v) - (p\tau_K + \Phi_p(\frac{1}{2}))}{p\tau_K}
  \ge \sqrt{2u} + \sqrt{2v} - 1 + \frac{\log(1+d) - \log(1+2dt)}{\log(1+d)}
  = g(u) + g(v) + 2t - \frac{\log(1+2dt)}{\log(1+d)}.
  ```

  By (B) with $`\beta = d \le \frac{1}{2}`$ and $`z = 2t \in [0, 1]`$, this is at least $`g(u) + g(v) - 2dt(1 - 2t)`$. By (A) and (C) (with $`u_1 = u, u_2 = v`$), this is at least $`2(1 - 2d)\big[u(\frac{1}{2}-u) + v(\frac{1}{2}-v)\big] \ge 0`$ since $`d \le \frac{1}{2}`$.
- If $`t \in [\frac{1}{2}, 1]`$: put $`z = 2t - 1 \in [0, 1]`$. Since $`\log(1 + cz) \ge 0`$ and $`a \le a_1^{(p)}(K) = \frac{p\tau_K}{\log(1+c)}`$,

  ```math
  \frac{G_a(u,v) - (p\tau_K + \Phi_p(\frac{1}{2}))}{p\tau_K}
  \ge \sqrt{2u} + \sqrt{2v} - 1 - \frac{\log(1+cz)}{\log(1+c)}
  = g(u) + g(v) + z - \frac{\log(1+cz)}{\log(1+c)}.
  ```

  By (B) with $`\beta = c < \frac{1}{2}`$, this is at least $`g(u) + g(v) - cz(1 - z)`$. Setting $`u_1 = \frac{1}{2} - u \ge 0`$ and $`u_2 = \frac{1}{2} - v \ge 0`$ (so $`u_1 + u_2 = 1 - t \in [0, \frac{1}{2}]`$, $`1 - z = 2(u_1 + u_2)`$, and $`z = 1 - 2(u_1 + u_2)`$), (C) gives $`z(1 - z) = 2(u_1+u_2)(1 - 2(u_1+u_2)) \le 4\big[u_1(\frac{1}{2}-u_1) + u_2(\frac{1}{2}-u_2)\big] = 4\big[u(\frac{1}{2}-u) + v(\frac{1}{2}-v)\big]`$. Combining with (A) gives $`g(u) + g(v) - cz(1 - z) \ge 2(1 - 2c)\big[u(\frac{1}{2}-u) + v(\frac{1}{2}-v)\big] \ge 0`$ since $`c < \frac{1}{2}`$!

**Subcase 4b: $`0 < a < a_0^{(p)}(K)`$.** Because $`G_a(u, v) - pa\kappa_K = p\tau_K(\sqrt{2u} + \sqrt{2v}) - a\log(1 + 2dt)`$ is nonincreasing in $`a`$, and at $`a = a_0^{(p)}(K)`$ we have $`pa\kappa_K = p\tau_K + \Phi_p(\frac{1}{2})`$, Subcase 4a gives

$$
G_a(u, v) - pa\kappa_K \ge G_{a_0^{(p)}(K)}(u, v) - p a_0^{(p)}(K)\kappa_K \ge 0.
$$

**Subcase 4c: $`a > a_1^{(p)}(K)`$.** Already proved in Part 1 ($`\Lambda_K(p) = 2p\tau_K`$). This completes Part 4.

### Part 5 (Low-Temperature and High-Moment Wulff-Droplet Asymptotics)

We first prove a general lower bound on $`\Lambda_K(p)`$ valid for **every** finite $`K > K_c`$, $`p \ge 1`$, and $`a > 0`$, for any constant $`w_* \in (0, 4\tau_K]`$ such that $`\mathcal{I}_K(u) \ge \min\{w_* \sqrt{u},\, \frac{1}{2} w_*\}`$ for all $`u \in [0, \frac{1}{2}]`$. (By Lemma 2.5, this holds for $`w_* = w_K \in [2\sqrt{2}\tau_K, 4\tau_K]`$ at *every* $`K > K_c`$ — since $`\frac{1}{2}w_K \le 2\tau_K`$ — and for $`w_* = 4\tilde\tau_K = 4(2K - \log 3)`$ at every $`K > \frac{1}{2}\log 3`$!)

Fix $`(u, v) \in [0, \frac{1}{2}]^2`$ and set $`t = u + v \in [0, 1]`$ and $`\varepsilon_p := e^{-p\kappa_K} \in (0, 1)`$.
- If $`\min\{w_*\sqrt{u}, \frac{1}{2}w_*\} = \frac{1}{2}w_*`$ or $`\min\{w_*\sqrt{v}, \frac{1}{2}w_*\} = \frac{1}{2}w_*`$, then since $`\Phi_p(t) \ge \Phi_p(1) = 0`$, we have $`F_p(u, v) \ge \frac{1}{4}p w_*`$.
- Otherwise $`F_p(u, v) \ge \frac{p}{2} w_*(\sqrt{u} + \sqrt{v}) - a\log(t + \varepsilon_p) \ge \frac{p}{2} w_* \sqrt{t} - a\log(t + \varepsilon_p)`$. Split at $`t_0 := \varepsilon_p^{1/2} = e^{-p\kappa_K/2}`$:
  * If $`t \le t_0`$: $`F_p(u, v) \ge -a\log(t_0 + \varepsilon_p) = -a\log(\varepsilon_p^{1/2}(1 + \varepsilon_p^{1/2})) \ge \frac{1}{2}pa\kappa_K - a\log 2`$.
  * If $`t > t_0`$: $`\log(t + \varepsilon_p) = \log t + \log(1 + \varepsilon_p/t) \le \log t + \varepsilon_p^{1/2}`$. Setting $`s = \sqrt{t} > 0`$, the exact global minimum of $`s \mapsto \frac{p}{2}w_* s - 2a\log s`$ on $`(0, \infty)`$ is attained at $`s = \frac{4a}{pw_*}`$, with value $`2a\!\left(1 + \log\frac{pw_*}{4a}\right)`$. Hence $`F_p(u, v) \ge 2a\!\left(1 + \log\frac{pw_*}{4a}\right) - a e^{-p\kappa_K/2}`$.

Combining both cases yields the **universal droplet lower bound**

$$
\Lambda_K(p) \ge \min\!\left\{2a\!\left(1 + \log\frac{pw_*}{4a}\right) - a e^{-p\kappa_K/2},\ \frac{1}{2}pa\kappa_K - a\log 2,\ \frac{1}{4}pw_*\right\}. \tag{14}
$$

*(Note: in Part 5's statement, the term $`p\tilde\tau_K - a\log 2 \le p\tilde\tau_K = \frac{1}{4}p(4\tilde\tau_K)`$ holds unconditionally for all $`a > 0`$.)*

For the upper bound, for any $`0 < a \le \frac{1}{2}p\tau_K`$, take $`f = -1`$ on a square of side $`s := \frac{a}{p\tau_K} \in (0, \frac{1}{2}]`$ and $`+1`$ elsewhere (so $`|\{f = +1\}| = 1 - s^2 \ge \frac{3}{4} > \frac{1}{2}`$, $`P(f) = 4s\tau_K`$), and take $`g \equiv -1`$ ($`P(g) = 0`$, $`|\{f = g\}| = s^2`$). Then

$$
\Lambda_K(p) \le \frac{p}{2}(4s\tau_K) - a\log(s^2 + \varepsilon_p) \le 2ps\tau_K - 2a\log s = 2a\!\left(1 + \log\frac{p\tau_K}{a}\right). \tag{15}
$$

Setting $`w_* = 4\tilde\tau_K`$ in (14) and combining with (15) proves the displayed sandwich in Part 5 for all $`K > \frac{1}{2}\log 3`$ and $`a \in (0, \tau_K/2)`$ (note $`\frac{1}{4}p(4\tilde\tau_K) = p\tilde\tau_K \ge p\tilde\tau_K - a\log 2`$).

- *As $`K \to \infty`$ (fixed $`a > 0`$, fixed $`p \ge 1`$):* We have $`\tau_K = 2K + O(e^{-2K})`$, $`\tilde\tau_K / \tau_K = 1 - \frac{\log 3}{2K} + O(K^{-1}e^{-2K})`$, and $`\kappa_K = 4K - \log 2 + O(e^{-4K})`$ (since $`\sinh^{-4}(2K) = 16e^{-8K}(1 + O(e^{-4K})) \implies 1 - m^2 = 4e^{-8K}(1 + O(e^{-4K}))`$). Therefore $`2a\log(\tau_K / \tilde\tau_K) + a e^{-p\kappa_K/2} = O(a/K)`$, while $`\frac{1}{2}pa\kappa_K - a\log 2 \sim 2paK`$ and $`p\tilde\tau_K - a\log 2 \sim 2pK`$ both dominate $`2a(1 + \log(p\tau_K/a)) = (2 + o(1))a\log K`$. Hence $`\Lambda_K(p) = 2a(1 + \log(p\tau_K/a)) + O(a/K)`$. At $`p = 1`$, $`I_K(a) = \min\{a\kappa_K, 2\tau_K\} = (4 + o(1))K\min\{a, 1\}`$ (for fixed $`a \le 1`$, $`I_K(a) = (4 + o(1))aK`$), so $`I_K^{\mathrm{ann}}(a)/I_K(a) = (1 + o(1))\frac{a}{\min\{a,1\}}\frac{\log K}{2K} \to 0`$ (and equals $`(1 + o(1))\frac{\log K}{2K}`$ for every fixed $`a \in (0, 1]`$).
- *As $`p \to \infty`$ (fixed finite $`K > K_c`$, fixed $`a > 0`$):* Take $`w_* = w_K \in [2\sqrt{2}\tau_K, 4\tau_K]`$ in (14) and apply (15) (valid for all $`p \ge 2a/\tau_K`$). The second and third terms in (14) grow linearly in $`p`$, while the first term is $`2a\log p + 2a(1 + \log\frac{w_K}{4a}) - a e^{-p\kappa_K/2}`$, and (15) is $`2a\log p + 2a(1 + \log\frac{\tau_K}{a})`$. Hence $`\Lambda_K(p) = 2a\log p + O_{a,K}(1) \ll p I_K(a)`$. This completes Theorem 2. $`\square`$

---

## 5. Proof of Corollary 3

Fix finite $`K > K_c`$, $`a > 0`$, and $`r \in (0, I_K(a))`$. For every integer $`p \ge 1`$, Markov's inequality gives $`\Pr_E[V_L(E) \ge e^{-rL}] \le e^{prL} \mathbb{E}_E[V_L(E)^p]`$. Taking $`-\frac{1}{L}\log`$, letting $`L \to \infty`$ via Theorem 1, and taking the supremum over $`p \in \mathbb{N}`$ yields

$$
\liminf_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \Pr_E\!\big[V_L(E) \ge e^{-rL}\big]\right) \ge \sup_{p \in \mathbb{N}} \big(\Lambda_K(p) - pr\big).
$$

**Small-$`r`$ lower bound.** Choose $`p = p(r) := \lceil 2a / r \rceil \in \mathbb{N}`$, so $`2a/r \le p \le 2a/r + 1`$, and apply (14) with $`w_* = w_K`$. For all sufficiently small $`r > 0`$, both $`\frac{1}{2}pa\kappa_K - a\log 2 - pr`$ and $`\frac{1}{4}pw_K - pr`$ grow as $`\Omega(1/r)`$ (since $`r < \min\{\frac{1}{4}a\kappa_K, \frac{1}{8}w_K\}`$ for small $`r`$), strictly dominating the $`O(\log(1/r))`$ first term. For the first term,

$$
2a\!\left(1 + \log\frac{p w_K}{4a}\right) - a e^{-p\kappa_K/2} - pr
\ge 2a + 2a\log\frac{w_K}{2r} - a e^{-a\kappa_K/r} - (2a + r)
= 2a\log\frac{w_K}{2r} - r - a e^{-a\kappa_K/r}.
$$

Hence

$$
\liminf_{r \downarrow 0} \left[\liminf_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \Pr_E\!\big[V_L(E) \ge e^{-rL}\big]\right) - 2a\log\frac{w_K}{2r}\right] \ge 0. \tag{16}
$$

**Small-$`r`$ upper bound.** Fix any $`\varepsilon \in (0, \frac{1}{2})`$. By definition of $`w_K`$ and Lemma 2.3 (applied on $`\mathbb{R}^2`$ to resolve corners and perturb vertices to rationals), there exists a bounded polygonal set $`S_\varepsilon \subset \mathbb{R}^2`$ with rational vertices, disjoint simple closed boundary curves, $`|S_\varepsilon| = 1`$, and $`P(S_\varepsilon) \le w_K + \varepsilon`$. Let $`D_\varepsilon := \mathrm{diam}_\infty(S_\varepsilon) < \infty`$. For all $`r > 0`$ small enough that

$$
\alpha := \left(\frac{2r(1 - \varepsilon)}{w_K + \varepsilon}\right)^2 < \min\!\left\{\frac{1}{4},\ \frac{1}{4 D_\varepsilon^2}\right\},
$$

the rescaled polygon $`\sqrt{\alpha}\,S_\varepsilon`$ (translated to lie in $`(0, 1)^2`$) embeds cleanly into $`\mathbb{T}`$ with area $`\alpha < \frac{1}{4}`$ and perimeter $`\frac{1}{2}P(\sqrt{\alpha}\,S_\varepsilon) \le \frac{1}{2}\sqrt{\alpha}(w_K + \varepsilon) = r(1 - \varepsilon)`$. Set $`f = -1`$ on $`\sqrt{\alpha}\,S_\varepsilon`$ and $`+1`$ elsewhere (so $`|\{f = +1\}| = 1 - \alpha > \frac{3}{4}`$), and set $`g \equiv -1`$ (so $`|\{g = -1\}| = 1`$ and $`P(g) = 0`$).

Choose a fixed regular grid $`\mathcal{G}_h`$ fine enough for Lemma 2.2 on $`f`$ and $`g`$, and let $`S_{0,L}`$ be the union of discrete cells in $`\mathcal{R}_h(f)`$ lying inside $`\sqrt{\alpha}\,S_\varepsilon`$ (so $`|S_{0,L}|/L^2 = \alpha_h + o(1)`$ with $`\alpha_h \uparrow \alpha`$ as $`h \downarrow 0`$). Choose $`h`$ small enough that $`\alpha_h \ge (1 - \varepsilon)\alpha`$. Let $`\mathcal{E}_L := \{E \subset S_{0,L}\}`$. Exactly as in Section 3.2,

$$
\lim_{L \to \infty} \left(-\frac{1}{L}\log \Pr_E(\mathcal{E}_L)\right) = -a\log\alpha_h.
$$

Conditional on $`\mathcal{E}_L`$, $`E`$ contains zero sites of disagreement ($`z_Q = z'_Q = -1`$ on every $`Q \subset S_{0,L}`$, so $`\nu_{z,E} = \nu_{z',E}`$ and their overlap equals $`1`$ identically!). By the exact exterior-projection argument of Section 3.2 (with $`\zeta > 0`$ chosen so that $`2\eta' + C_3\zeta < \frac{1}{2}\varepsilon r`$), with conditional probability $`\ge 1 - \zeta - o(1) \ge \frac{1}{2}`$ over $`E \mid \mathcal{E}_L`$,

$$
V_L(E) \ge \exp\!\Big(-L\big[\tfrac{1}{2}P(f) + 2\eta' + C_3\zeta + o(1)\big]\Big) \ge \exp\!\Big(-L\big[r - \tfrac{1}{2}\varepsilon r + o(1)\big]\Big) \ge e^{-rL}
$$

for all sufficiently large odd $`L`$. Hence $`\Pr_E[V_L(E) \ge e^{-rL}] \ge \frac{1}{2}\Pr_E(\mathcal{E}_L)`$ for large $`L`$, giving

$$
\limsup_{\substack{L \to \infty\\ L\ \mathrm{odd}}} \left(-\frac{1}{L}\log \Pr_E\!\big[V_L(E) \ge e^{-rL}\big]\right)
\le -a\log\alpha_h \le -a\log\big((1-\varepsilon)\alpha\big)
= 2a\log\frac{w_K}{2r} + 2a\log\frac{w_K + \varepsilon}{w_K(1-\varepsilon)} + a\log\frac{1}{1-\varepsilon}.
$$

Taking $`\limsup_{r \downarrow 0}`$ (after subtracting $`2a\log\frac{w_K}{2r}`$) and then letting $`\varepsilon \downarrow 0`$ yields the upper bound $`0`$. Combining with (16) completes Corollary 3. $`\square`$

---

## 6. Verification Notes

The proof is analytic. Independent Python verification ([verify.py](verify.py), executed remotely and recorded in [verification_output.txt](verification_output.txt)) performs exact finite-volume diagnostics and high-precision inequality checks (none extrapolated to prove any thermodynamic limit):

1. Exact enumeration of all $`2^9 = 512`$ spin configurations on the odd $`3 \times 3`$ torus reproducing `#3274`'s reference values at $`K = \frac{1}{2}\log 3`$, computing exact $`\mathbb{E}_E[V_L(E)^p]`$ ($`p = 1, 2, 3`$) and $`\mathrm{Var}_E(V_L(E))/(\mathbb{E}_E[V_L(E)])^2`$, and verifying Theorem 1b's affine representation, Hölder bound, and Maclaurin inequality on an asymmetric binary channel at $`\theta = 0.3`$.
2. Exact verification of the binomial identity $`(1 - m^2)^{-d/2}\sum_{T \subseteq [d]}(-m^2)^{|T|} = e^{-d\kappa_K}`$, the 3-class KL/Gibbs variational identity, generalized Hölder decoupling, and the Step 9 constant identity.
3. 150-digit `Decimal` verification of $`K_c`$, $`K_{\mathrm{3br}}(1)`$, threshold ordering $`0 < a_0^{(p)}(K) < a^*(K) < a_1^{(p)}(K)`$, the non-self-averaging window $`[a_1^{(1)}(K), a_1^{(2)}(K))`$, low-$`T`$ droplet dominance, high-$`p`$ logarithmic scaling, the small-$`r`$ Corollary bounds, and dense $`401 \times 401`$ grid checks of every elementary inequality in Theorem 2 Parts 1 and 4.

---

## 7. Sources Used

- [PC-90422, proposal #3274](https://github.com/OpenRSI-Foundation/physics-commons/issues/3274)
- [Qian & Yu, issue #3959](https://github.com/OpenRSI-Foundation/physics-commons/issues/3959) ([pinned manuscript `28f81ca`](https://github.com/QingyunQian/OpenProblemHunter/blob/28f81cad45a580fa7a6b5806729fe838ad0b577a/problems/PC-090422-ising-visibility/README.md))
- [Titov, issue #3986](https://github.com/OpenRSI-Foundation/physics-commons/issues/3986) ([pinned `proof.md`](https://github.com/DTitovAI/physics-commons-research/blob/095fd18192c85ef4a5386a4b28a56606a39b3d5f/pc-90422-ising-profiles/proof.md), [`geometry.md`](https://github.com/DTitovAI/physics-commons-research/blob/095fd18192c85ef4a5386a4b28a56606a39b3d5f/pc-90422-ising-profiles/geometry.md), [`review.md`](https://github.com/DTitovAI/physics-commons-research/blob/095fd18192c85ef4a5386a4b28a56606a39b3d5f/pc-90422-ising-profiles/review.md))
- L. Onsager, *Crystal Statistics. I. A Two-Dimensional Model with an Order-Disorder Transition*, Phys. Rev. **65**, 117–149 (1944), [doi:10.1103/PhysRev.65.117](https://doi.org/10.1103/PhysRev.65.117)
- C. N. Yang, *The Spontaneous Magnetization of a Two-Dimensional Ising Model*, Phys. Rev. **85**, 808–816 (1952), [doi:10.1103/PhysRev.85.808](https://doi.org/10.1103/PhysRev.85.808)
- D. Ioffe, *Large deviations for the 2D Ising model: A lower bound without cluster expansions*, J. Stat. Phys. **74**, 411–432 (1994), [doi:10.1007/BF02186818](https://doi.org/10.1007/BF02186818)
- D. Ioffe, *Exact large deviation bounds up to $`T_c`$ for the Ising model in two dimensions*, Probab. Theory Relat. Fields **102**, 313–330 (1995), [doi:10.1007/BF01192464](https://doi.org/10.1007/BF01192464)
- D. Ioffe and R. H. Schonmann, *Dobrushin–Kotecký–Shlosman Theorem up to the Critical Temperature*, Commun. Math. Phys. **199**, 117–167 (1998), [doi:10.1007/s002200050497](https://doi.org/10.1007/s002200050497)
- O. Couronné and R. J. Messikh, *Surface order large deviations for 2d FK-percolation and Potts models*, [arXiv:math/0303117](https://arxiv.org/abs/math/0303117)
- R. J. Messikh, *The surface tension near criticality of the 2d-Ising model*, [arXiv:math/0610636](https://arxiv.org/abs/math/0610636)
- L. Coquille and Y. Velenik, *A Finite-Volume Version of Aizenman–Higuchi Theorem for the 2d Ising Model*, Probab. Theory Relat. Fields **153**, 25–44 (2012), [arXiv:1003.6034](https://arxiv.org/abs/1003.6034)
- P. Galicza and G. Pete, *Sparse reconstruction in spin systems II: Ising and other factor of IID measures*, [arXiv:2406.09232](https://arxiv.org/abs/2406.09232)
