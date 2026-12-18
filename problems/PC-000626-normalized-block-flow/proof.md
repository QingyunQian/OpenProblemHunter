# Partial Result: A compact critical domain, finite-order Banach linearizations, and stability limitations of the normalized block flow (PC-626)

Use the infinite-volume **measure** option in the question. Effective states are laws, with no requirement on their conditional specifications. Blocks sum the actual order parameter and normalize by the block second moment, making the map nonlinear even on laws.

**Relation to classical probabilistic RG (scope note).** The normalized block-sum pushforward on infinite-volume laws, with self-similar fields as fixed points, is the classical probabilistic renormalization group (Jona-Lasinio, `cond-mat/0009219`, Section V and Eq. (34)), which was available before Simon posed BS8A in 1984. Being well defined as a pushforward of laws therefore does **not** by itself resolve BS8A, and this submission is a **partial result**, not a full solution. Relative to that classical framework, what is added here is:
1. isolating an explicit spin-symmetric, GHS-derived sub-Gaussian compact invariant envelope $K$ containing the zero-field critical cubic Ising state;
2. writing the compatible finite-order Banach-space differential hierarchy $DF_j$ on bounded moment arrays without closure approximation; and
3. analyzing the common-mode instability on $K$—explicitly documenting that stability relative to $K$ **fails** to distinguish critical from trivial fixed laws—and passing to the $R$-invariant correlation-decaying subdomain $K_0 \subset K$ (and $K_{\ell^1} \subset K_0$), while stating clearly what remains open.

## State space and compact envelope $K$

Use stationary real fields on $\mathbb Z^d$ with $\mathbb E X_0^2=1$, entrywise nonnegative raw second moments and some two-sided exponential moment at one site. Include any bounded stationary ferromagnetic Ising state with these second moments. For example the zero-field periodic-limit states have nonnegative correlations by Griffiths' inequality at every temperature. In fact the same construction without entrywise positivity works on the forward domain where every iterated block sum has positive second moment. Finite-temperature Ising Gibbs measures in arbitrary phases have this property by finite energy.

Fix an integer $b>1$, $B=[0,b)^d\cap\mathbb Z^d$, $m=b^d$. Put
$$Y_i=\sum_{u\in B}X_{bi+u},\quad q=\mathbb E Y_0^2,\qquad R X=Y/\sqrt q$$
in law. Then $m\le q\le m^2$ on the positive domain, all defining properties persist by positivity and Hölder, and $R^k$ is the one-step rule at size $b^k$ by cancellation of the scalar factors. In particular products of $q$ along an orbit give exactly the second moment of the growing block magnetization. Every finite marginal follows by pushforward, consistently, including when no summable potential exists.

There is a useful compact invariant part $K$. Impose spin inversion symmetry and for every finite nonnegative vector $a$ require
$$\mathbb E\exp(t a\cdot X)\le \exp(t^2\mathbb E(a\cdot X)^2/2),\quad t\in\mathbb R.$$
This includes zero-field finite-volume ferromagnets (periodic or free) in the infinite-volume limit, in particular the cubic nearest-neighbor critical state obtained this way. Indeed the GHS inequality says the third derivative of log partition function along the positive field ray is nonpositive for $t\ge0$. Integrate from zero twice for the bound, using symmetry for the other half. Finite-dimensional limits keep it. The block rule preserves it because the pulled-back coefficients remain nonnegative.

In the topology of finite-dimensional weak convergence, the one-site tail bound gives tightness on the countable product (allocate summable tail budgets), uniform integrability of every local polynomial and, by Hölder, of every fixed exponential of a finite linear combination. Thus all conditions close under limits. This proves compactness and continuity of $R$ on $K$, including at criticality. Each orbit has a nonempty compact omega-limit set mapped onto itself. For instance any subsequential limit of empirical orbit measures is invariant and integrates $\log q$ to the corresponding subsequential limit of the logarithm of the large-block second moment divided by the iteration count. This follows by telescoping and continuity. No uniqueness assumption enters.

## Exact differential

Use symmetric translation-invariant moment arrays $M_j$ on all $j$-tuples including repeats. They separate laws by exponential integrability (finite-dimensional moment generating functions agree near zero). On $K$ their coordinate topology agrees with the preceding compact topology. At each order through $r\ge2$ use the product of sup-norm Banach spaces of bounded arrays. All arrays lie there by Hölder. Write $A_j$ for summing over independent offsets in $B$ on each index after dilation by $b$, of norm at most $m^j$. Set $Q(H)=(A_2 H_2)(0,0)$. On the ambient open half-space $Q(M)>0$ the formula is analytic with
$$F_j=Q(M)^{-j/2}A_j M_j,\qquad
D F_j[H]=Q(M)^{-j/2}A_jH_j-\frac{j Q(H)}{2 Q(M)}F_j.$$
This follows by scalar Taylor expansion with a quadratic remainder on bounded sets away from zero at every finite order. The extensions and derivatives commute with every order projection. Thus they define a smooth map in the sense of continuous iterated directional derivatives on the countable product of these Banach spaces. This stronger topology need not be compact. In the weaker coordinate topology the formulas still have continuous directional derivatives since each coordinate uses finitely many inputs. Neither claim assumes an open ball of realizable moment arrays.

One can now compute Jacobian powers at any order. At a fixed point the iterate derivative is given by the same formula at size $b^k$ with denominator $q^k$. A spectrum on arbitrary signed arrays by itself need not diagnose physical stability.

## Why stability relative to the full domain $K$ is insufficient

Let $X$ be **any** fixed law in $K$ with $q<m^2$. Adjoin an independent standard normal $Z$ shared across all sites and define $X(t)=(X+\sqrt t Z)/\sqrt{1+t}$ for $t\ge0$. These laws are in $K$ by multiplying the bounds. Their moments are analytic at zero at each order in sup norm by the finite binomial expansion with odd Gaussian moments zero. Direct blocking gives
$$R X(t)\ \stackrel{law}= X(m^2 t/q).$$
The tangent is nonzero since at second order it is $1-M_2(i,j)$ and some within-block correlation is below one. It is a one-sided realizable eigenvector of all compatible derivatives with eigenvalue $m^2/q > 1$. More strongly, initial $t=(q/m^2)^k$ tends to zero but lands at the same distinct law $X(1)$ after $k$ steps. Equality $q=m^2$ forces a spatially constant field by equality of all within-block correlations and translation invariance.

**Limitation.** This instability holds for *every* nonconstant fixed law in $K$, including the **iid standard Gaussian law** ($q = m$, amplification factor $m^2/q = m = b^d > 1$), which is the expected attractor of the high-temperature Ising flow. Consequently, Lyapunov stability relative to the full compact domain $K$ **cannot** distinguish the critical fixed point from trivial high-temperature fixed laws or define a critical manifold. Common noise $Z$ is a long-range (zero-decay) perturbation.

## Restricted correlation-decaying subdomain $K_0$ and high-temperature contraction on $K_{\ell^1}$

To exclude the common-mode perturbation, define the correlation-decaying (mixing) subdomain
$$K_0 := \Big\{\mu \in K : \lim_{|i|\to\infty} \mathbb{E}_\mu[X_0 X_i] = 0\Big\}.$$
Four exact properties follow directly:

1. **Excludes the common mode.** For every $X \in K$ and every $t > 0$, $\mathbb{E}[X_0(t) X_i(t)] = \frac{\mathbb{E}[X_0 X_i] + t}{1+t}$, so if $X \in K_0$ then $\lim_{|i|\to\infty} \mathbb{E}[X_0(t) X_i(t)] = \frac{t}{1+t} > 0$. Thus $X(t) \notin K_0$ for all $t > 0$, and the constant field ($q = m^2$) is likewise excluded.
2. **Forward invariance $R(K_0) \subseteq K_0$.** Because $B = [0,b)^d \cap \mathbb{Z}^d$ is finite and $q \ge m > 0$,
   $$M_2^{(RX)}(0, i) = \frac{1}{q}\sum_{u,v\in B} M_2^{(X)}(0, bi + v - u) \xrightarrow[|i|\to\infty]{} 0$$
   whenever $M_2^{(X)}(0, r) \to 0$ as $|r|\to\infty$.
3. **Contains the zero-field critical cubic Ising state.** For nearest-neighbor ferromagnetic Ising models in $d \ge 2$, the spontaneous magnetization vanishes at $T_c$ (Onsager/Yang in $d=2$; Aizenman–Duminil-Copin–Sidoravicius 2015 in $d=3$; Aizenman–Fernández 1986 in $d\ge 4$), so by translation invariance and clustering of the unique zero-field critical Gibbs state, $\lim_{|i|\to\infty} \langle\sigma_0\sigma_i\rangle_{T_c} = 0$. Since the critical state lies in $K$, it belongs to $K_0$.
4. **Contraction at the iid Gaussian fixed point inside $K_{\ell^1} \subset K_0$.** On the $R$-invariant summable-correlation subdomain $K_{\ell^1} := \{\mu \in K : \sum_{i\in\mathbb{Z}^d} M_2(0, i) < \infty\}$ (which contains high-temperature Ising states and the iid Gaussian law), consider a realizable centered Gaussian perturbation with nearest-neighbor covariance $M_2(0, \pm e_\alpha) = \epsilon$ ($0 \le \epsilon < \frac{1}{2d}$) and $M_2(0, r) = 0$ for $\|r\|_1 \ge 2$. Within a block $B = [0,b)^d$ there are $2d b^{d-1}(b-1)$ ordered adjacent pairs, while between adjacent blocks $B$ and $B + b e_\alpha$ there are $b^{d-1}$ ordered adjacent pairs (and zero for all other distinct blocks). Hence $M_2^{(RX)}(0, r) = 0$ for $\|r\|_1 \ge 2$ and
   $$M_2^{(RX)}(0, \pm e_\alpha) = \frac{b^{d-1}\epsilon}{b^d + 2d b^{d-1}(b-1)\epsilon}, \qquad \left.\frac{d}{d\epsilon} M_2^{(RX)}(0, \pm e_\alpha)\right|_{\epsilon=0} = \frac{1}{b} < 1,$$
   strictly contracting in every dimension $d \ge 1$ (in contrast to expansion by $m = b^d$ on the excluded common mode).

**Open limitation.** Unlike $K$, the restricted subdomain $K_0$ is **not** weakly closed/compact (the constant field $q = m^2$ lies in its weak closure, and slowly decaying perturbations inside $K_0$ can still produce arbitrarily long transient amplification in the weak topology). Establishing nontrivial Lyapunov stability / a critical manifold distinguishing the cubic critical fixed point from the iid Gaussian attractor inside $K_0$ (or a suitable compactified/weighted Banach topology on $K_0$) is **not achieved here and remains open**.

## Finite regression

`check.py` verifies with exact `fractions.Fraction` arithmetic:
1. the derivative and two-scale composition on the white-noise to common-mode arc ($d = 1, 2, 3$, $b = 2$), including coincident indices; and
2. the nearest-neighbor contraction map inside $K_{\ell^1} \subset K_0$ for $b \in \{2, 3\}$ and $d \in \{1, 2, 3\}$, verifying exact linearized contraction factor $1/b < 1$ at the iid Gaussian fixed point versus common-mode expansion factor $b^d > 1$.
