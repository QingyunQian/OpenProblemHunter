# PC-4161 | Positivity from finite configuration tilts

**Yes.** Under the all-cluster no-isolated-points hypothesis of PC-4161, almost surely every cluster overlap of two independent pure draws from the same sampled Gibbs state is nonnegative. The overlap spectrum can be arbitrary. In fact indecomposability is unnecessary. **Scope note:** finite-range models, including the nearest-neighbor Edwards–Anderson model, are **not** covered by this result, because the proof requires the marginal coupling law on **every** nonempty finite subset $X\subset\mathbb{Z}^d$ to have support without isolated points.

We use the mixed model of [Read, §II and the positivity question around p. 58](https://arxiv.org/pdf/2406.13071). In particular the coupling law on **each nonempty finite set** has support without isolated points. This matters for symmetric differences of translated clusters. A deterministic zero coupling has singleton support $\{0\}$ (an isolated point), so finite-range models—including the nearest-neighbor Edwards–Anderson model—are excluded from the hypotheses of the theorem.

[PC-4160 #1810](https://github.com/OpenRSI-Foundation/physics-commons/issues/1810) and [review #1818](https://github.com/OpenRSI-Foundation/physics-commons/issues/1818) use finite probes and obtain much more structure under Gaussian-component assumptions. Here we prove the sign assertion under the weaker support assumption, directly from [Panchenko's uniform form of Talagrand positivity, Theorem 1](https://arxiv.org/pdf/0708.2453). The key is to leave the Gaussian perturbation on the **finite configuration vectors**, and transfer only the limiting event. We do not need a Gaussian component in the disorder or a cascade theorem.

## 1. A tail event on actual configurations

Fix a nonempty cluster $X$. Sample $J,\Gamma$ with law $\nu(dJ)\kappa_J(d\Gamma)$, then two independent configurations $\sigma,\tau$ from $\Gamma$. For boxes $\Lambda_L$ centered at zero put

$$
 R_L=\frac1{|\Lambda_L|}\sum_{x\in\Lambda_L}\sigma_{X+x}\tau_{X+x},
 \qquad \sigma_A=\prod_{i\in A}\sigma_i .
$$

The joint law is stationary. By the pointwise ergodic theorem $R_L$ converges almost surely to $R$. Set $R=0$ on nonconvergence. This version is unchanged by translations (boundary fractions vanish) and by changing finitely many spins in either configuration.

Condition also on the two independent pure labels $\Psi,\Phi$ from $w_\Gamma$. Under $\Psi\otimes\Phi$ the joint tail is trivial. Indeed for a product of two bounded cylinder functions the conditional expectation given both exteriors factors and converges to its constant expectation by the two pure-state tail theorems. Density gives the assertion. Consequently $R$ is constant for almost every such pair, and taking conditional expectations of $R_L$ identifies the constant with $q_{[X]}(\Psi,\Phi)$. This also handles repeated pure labels.

## 2. Exact invariance of the averaged limiting event

Fix a positive rational $a$ and $B=\{R\le-2a\}$. By translation covariance and product ergodicity,

$$
 \int \kappa_J(d\Gamma)\,\Gamma^{\otimes2}(B)=c_a
$$

for almost every $J$, with deterministic $c_a$. The product law is ergodic since the independent translates can be grouped by the first site of each shape into iid site bundles.

For any finite list $F$ of coupling coordinates and any real $t$ on that list, write

$$
 \Gamma_t(d\sigma)=\frac{e^{\sum_{Y\in F}t_Y\sigma_Y}}{\Gamma(e^{\sum_{Y\in F}t_Y\sigma_Y})}\,\Gamma(d\sigma).
$$

We claim that for almost every base $J$, simultaneously for all such lists and arguments,

$$
 \int\kappa_J(d\Gamma)\,\Gamma_t^{\otimes2}(B)=c_a. \tag{1}
$$

Replace $J_F$ by an independent redraw. By finite-change covariance and Fubini the equality holds for almost every replacement value, with $t=\beta(J_F'-J_F)$. The event depends only on the configurations. The left side is real analytic in the replacement coordinates. Near a real argument factor out the tilted normalization. The residual complex denominator is uniformly close to one for small increments by boundedness of the finitely many spin products, which justifies integration of the analytic functions. In one coordinate a full marginal measure set is dense in the support and has a finite accumulation point by hypothesis. The identity theorem applies. Iterate with Fubini over the finitely many coordinates (use a countable dense set for previously extended arguments and continuity). Intersect over all lists. This proves (1) without absolute continuity of shifted disorder laws.

In particular (1) holds after tilting by **any function of a fixed finite spin window**. Such a function has a finite Walsh expansion, with its constant canceling in normalization. The window can grow, since (1) is exact at every finite size.

## 3. Apply positivity before taking the limit

Use the unit vector $z_L(\sigma)=(\sigma_{X+x})_{x\in\Lambda_L}/\sqrt{|\Lambda_L|}$. The inner product of two such vectors is $R_L$. By Panchenko's Theorem 1, for any $0<\varepsilon<a$ one can choose a finite $v$ independent of $L$ and the sphere measure such that the random tilt by

$$
 g(z)=v\sum_{p\ge1}2^{-p} x_p
 \sum_{i_1,\ldots,i_p} g_{i_1\ldots i_p} z_{i_1}\cdots z_{i_p}
$$

gives expected two-draw probability at most $\varepsilon$ of inner product $\le-\varepsilon$. Here the $x_p$ are independent uniform on $[0,1]$ and the Gaussian coefficients independent standard normals, independent of the spin system. Apply this to the image of each $\Gamma$ under $z_L$. The tilt pulled back to spins is a function of finitely many spins even though the Gaussian series is infinite. It converges almost surely on the finite image. Thus (1) applies for every realization where it is defined.

One must still compare the finite-window event with the limiting event under the changing tilted laws. Put $G(\sigma)=g(z_L(\sigma))$ and

$$
 D_L(\sigma,\tau)=\frac{e^{G(\sigma)+G(\tau)}}{\Gamma(e^G)^2}.
$$

For fixed $x_p$, $G$ is a centered Gaussian field with point variances bounded by $v^2/3$. Jensen gives $D_L^2\le e^{2G(\sigma)+2G(\tau)-4\Gamma(G)}$. The exponent is centered Gaussian of standard deviation at most $8v/\sqrt3$ by the triangle inequality. Thus $\mathbb E_g D_L^2\le e^{32v^2/3}$ uniformly in the window and the spin laws. By Cauchy–Schwarz the fully averaged tilted probability of $|R_L-R|>a$ is bounded by

$$
 e^{16v^2/3}\,\mathbb P(|R_L-R|>a)^{1/2}=o_L(1)
$$

with **fixed** $v$. On the complement, $B$ forces $R_L\le-a$. Equation (1) and the finite-dimensional positivity bound give $c_a\le\varepsilon+o_L(1)$. Let $L\to\infty$ first and then $\varepsilon\downarrow0$. Hence $c_a=0$.

Take a countable intersection over rational thresholds and clusters and use the identification in Section 1. Nonnegativity of the conditional probabilities gives the requested almost-everywhere statement in the stated order of sampling.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [redacted session record](trace/session_trajectory_redacted.jsonl) and [research log](trace/log.md).
