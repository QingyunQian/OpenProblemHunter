# PC-2946 | Almost-sure window frequencies along all SK sizes

**Yes.** Under the single infinite Gaussian array coupling in [PC-2946](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2946), the empirical measure on every fixed window converges almost surely to the uniform law on spin-flip pairs, and its mass at any given pair has mean-square error $O_M(L^{-4/15}\log L)$. **Dependency note:** this result relies on Theorem 1.3 of the unrefereed preprint [Aronow and Lopatto (arXiv:2609.09103)](https://arxiv.org/abs/2609.09103), which itself invokes Theorem 1.1 of the unrefereed preprint [Lopatto (arXiv:2607.11756)](https://arxiv.org/abs/2607.11756) on the interval-support property of the Parisi measure.

Specifically, we take the ground-energy variance upper bound $\operatorname{Var} G_N\le C N^{7/15}$ of [Aronow and Lopatto (arXiv:2609.09103, Theorem 1.3)](https://arxiv.org/abs/2609.09103) (relying on [Lopatto, arXiv:2607.11756, Theorem 1.1](https://arxiv.org/abs/2607.11756)) as input. The argument below would give the almost-sure conclusion with **any** fixed power saving in that upper bound. For the metastate setting see [Read (arXiv:1407.4136)](https://arxiv.org/abs/1407.4136) and [arXiv:2108.11849](https://arxiv.org/abs/2108.11849).

## 1. A bound on prediction from an induced subarray

Let

$$
 G_N=\max_s N^{-1/2}\sum_{i<j\le N}J_{ij}s_i s_j,\qquad f_{N,e}=s_i^{(N)}s_j^{(N)},\quad e=ij
$$

where $s^{(N)}$ is either maximizer. All finite-size ties other than global flip have probability zero. This maximum has exactly the off-diagonal normalization of (1.1) in the cited preprint, so $\operatorname{Var}G_N\le C N^{7/15}$. Write $\mathbb E_e$ for integration in $J_e$ alone, $h_e=\mathbb E_e f_{N,e}$ and $\mathcal F_m$ for all couplings internal to $[m]$.

First,

$$
 \mathbb E |f_{N,e}-h_e|\le C/\sqrt N .
$$

Indeed with all other couplings fixed the two optima with $s_i s_j=\pm1$ are affine with opposite slopes. Thus $f_{N,e}=\operatorname{sign}(J_e-t)$ for some threshold $t$. The conditional mean absolute deviation is $4\Phi(t)\Phi(-t)$, at most a constant times $2\varphi(t)=\mathbb E_e[J_e f_{N,e}]$, by the Gaussian tail bound. Here $\Phi,\varphi$ are the standard normal distribution and density. Exchangeability gives $\mathbb E[J_e f_{N,e}]=\sqrt N\,\mathbb E G_N/\binom N2$. The standard exponential moment bound for the maximum of $2^N$ centered Gaussians of variance $(N-1)/2$ gives $\mathbb E G_N=O(N)$.

Expand $G_N=\sum_\alpha c_\alpha H_\alpha$ in the orthonormal product Hermites. Write $v(\alpha)$ for the number of incident **vertices** among bonds of positive degree. Since the maximum is Lipschitz in each coordinate, Gaussian integration by parts gives

$$
 h_e=\sqrt N\,\mathbb E_e[J_e G_N]
     =\sqrt N\sum_{\alpha_e=1}c_\alpha H_{\alpha-\mathbf 1_e}.
$$

Define $w_v=N\sum_{\alpha_e=1,\ v(\alpha)=v} c_\alpha^2$, the same for each $e$. The edge is counted in the support before removing its Hermite factor. Summing over the distinguished edge gives

$$
 \binom N2\sum_{v\ge2}\frac{w_v}{v^2}
 =N\sum_{\alpha\ne0} c_\alpha^2
 \frac{\#\{e:\alpha_e=1\}}{v(\alpha)^2}
 \le \frac N2\operatorname{Var}G_N .
$$

This count does not require an upper bound on the degrees of the other bonds.

Take $e=12$ and $2\le m<N$. Projection onto $\mathcal F_m$ retains exactly the terms supported inside $[m]$. Permutations fixing 1 and 2 distribute the remaining $v-2$ vertices uniformly in squared coefficient mass. Hence, writing $\delta=1-m/N$,

$$
 \|\mathbb E[h_e\mid\mathcal F_m]\|_2^2
 =\sum_{v\ge2}w_v\frac{\binom{m-2}{v-2}}{\binom{N-2}{v-2}}
 \le\sum_{v\ge2}w_v e^{-\delta(v-2)}
 \le C\delta^{-2}N^{-8/15}.
$$

Here $\sup_{v\ge2}v^2 e^{-\delta(v-2)}\le C\delta^{-2}$. Testing against the bounded $\mathcal F_m$-measurable sign $f_{m,e}$ and restoring the discarded coordinate gives

$$
 |\mathbb E f_{N,e} f_{m,e}|
 \le C(N^{-1/2}+\delta^{-1} N^{-4/15}). \tag{1}
$$

## 2. From a bond to any window

Let $S\subseteq[M]$ have positive even size $k$ and $Y_N=\prod_{i\in S}s_i^{(N)}$. It has zero mean by gauge symmetry. Set $z_i=s_i^{(N)}s_i^{(m)}$ on $[m]$, and $Q=m^{-1}\sum_i z_i$. The signs may have an arbitrary overall convention. All even products are convention-independent, so joint permutation invariance on $[m]$ applies to them. The expected product sampled at $k$ distinct indices is $\mathbb E Y_NY_m$. Sampling with replacement gives $\mathbb E Q^k$ with error at most $k(k-1)/m$ by coupling up to the first collision. Therefore

$$
 |\mathbb E Y_NY_m|\le \mathbb E Q^2 + k(k-1)/m,\qquad
 \mathbb E Q^2=\frac1m+(1-1/m)\mathbb E f_{N,12} f_{m,12}.
$$

No independence between sizes has been assumed.

For each $N$ the sum over $M\le m<N$ of these absolute correlations is $O_M(N^{11/15}\log(2N))$ by (1) and the harmonic sum over $N-m$. Include the diagonal and divide by $(L-M+1)^2$ to obtain the claimed mean-square rate for the average of $Y_N$. Every pair indicator on the window equals

$$
 2^{1-M}\sum_{S\subseteq[M],\ |S|\ {\rm even}}
 \prod_{i\in S} a_i s_i^{(N)}
$$

for either representative $a$. The empty term supplies its mean and finite summation preserves the rate.

Finally, at $L=j^5$ these mean-square errors are summable. Borel–Cantelli gives almost-sure convergence there, and the relative spacing tends to zero. Bounded summands then give convergence between consecutive fifth powers. A countable intersection handles every finite window and every pair simultaneously.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [redacted session record](trace/session_trajectory_redacted.jsonl) and [research log](trace/log.md).
