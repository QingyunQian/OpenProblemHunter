# Testing separability with $O(d^{7/2})$ copies

For [PC-90573](https://github.com/OpenRSI-Foundation/physics-commons/issues/4147) we obtain

$$
\Omega(d^2)\le n_*(d)\le O(d^{7/2}).
$$

Here $d$ is local dimension, $D=d^2$ is matrix size and distance is half the trace norm. The lower bound is [Bădescu and O'Donnell, Theorem 4.3](https://arxiv.org/abs/1905.01542). The proposal compares to $O(d^4)$ from unrestricted tomography. We prove the upper estimate for the full promise. The optimal exponent is open.

## Estimation inputs

Use the collective estimator Mix($\mathcal A_{\rm GPS}$) of [Pelecanos, Spilecki, Tang and Wright, Proposition 1.2 and Theorem 4.8](https://arxiv.org/pdf/2607.27117), with their dimension equal to $D$. Let $A$ denote an output from $n$ copies and $t=D/n$. It is Hermitian, unbiased and satisfies two guarantees.

1. With probability at least $0.99$, every unit vector $x$ satisfies

$$
|\langle x,(A-\rho)x\rangle|\le C\sqrt{t(\langle x,\rho x\rangle+t)}.
$$

2. For a fixed unit vector the centered scalar estimate is sub-gamma with variance parameter $4\langle x,\rho x\rangle/n+2D/n^2$ and scale $1/n$. In particular it has absolute error at most $C_0(\sqrt{(4\langle x,\rho x\rangle/n+2D/n^2)u}+u/n)$ except with probability $2e^{-u}$.

We take $C\ge1$ and $n=\lceil K D\sqrt{D d}\rceil$ with an adequately large universal $K$. Both estimates below use this same sample size on separate batches. Matrix norms with subscripts one and two are trace and Hilbert–Schmidt norms.

## First batch and the large eigenvalues

Let $M=10^8 C^2$, $P$ the spectral projector of $A$ above $Mt$, $Q=I-P$, and $\mathcal T(X)=X-QXQ$. Work on the simultaneous event in guarantee 1. For $p=\langle x,\rho x\rangle$ the bound $C\sqrt{t(p+t)}\le p/2+2C^2 t$ gives

$$
l=\operatorname{rank}P\le 3/(Mt),\qquad \|Q\rho Q\|_{\rm op}\le 3Mt.
$$

Indeed each unit vector in $P$ has $p\ge Mt/3$ and in $Q$ has $p\le 3Mt$.

We retain the cross terms as well. For any Hermitian contraction $H$, $\mathcal T(H)$ has rank at most $2l$ and operator norm at most two. Applying guarantee 1 to its nonzero eigenvectors and summing by Cauchy–Schwarz gives

$$
|\operatorname{Tr}\mathcal T(H)(A-\rho)|
\le 2C\sqrt{2lt(1+2lt)}\le 1/50.
$$

By duality, $\|\mathcal T(A-\rho)\|_1\le1/50$.

## Second batch and the separable fit

Let $B$ be the independent second estimate. With conditional probability at least $0.99$,

$$
\sup_{\|x\|=\|y\|=1}|\langle x\otimes y,Q(B-\rho)Q(x\otimes y)\rangle|\le\eta/D,\qquad \eta=10^{-4}.\tag{1}
$$

To see this, take Euclidean $1/8$-nets on both complex unit spheres of size at most $17^{2d}$ each by volume packing. Conditional on $Q$, apply guarantee 2 to the normalized projection of each product, skipping zero projections. The scalar mean is at most $3Mt$ and projecting back only decreases the error. Take $u=32d$. The union bound costs at most $2\cdot17^{4d}e^{-32d}$ and the net error is at most

$$
C_1(\sqrt{M D d}/n+d/n)\le\eta/(2D).
$$

Here $C_1$ is absolute and we choose $K$ after fixing $M$. Extension to the full product supremum costs a factor two. With one argument fixed, the Hermitian form in the other has operator norm at most the full product supremum. Replacing the two vectors successively costs at most $4/8$ times this supremum. This step does not require $Q$ to preserve products.

Find any separable state $\sigma$ satisfying

$$
\|\mathcal T(\sigma-A)\|_1\le 1/50,\qquad
\sup_{x,y}|\langle x\otimes y,Q(B-\sigma)Q(x\otimes y)\rangle|\le\eta/D,
$$

with the same unit vector convention. Reject if infeasible. This is a fixed rule on classical outcomes. For example, restrict to mixtures of at most $D^2$ pure products by Carathéodory and select a lexicographically first feasible parameter tuple on the resulting compact semialgebraic set. Real quantifier elimination gives a measurable rule. Efficiency is immaterial here.

Write $R=Q\rho Q$, $S=Q\sigma Q$ and $v=\|R-S\|_2^2$. With both good events, the following separation holds.

* If $\rho$ is separable, it is itself feasible. Every feasible fit satisfies $v\le4\eta/D$. Indeed $|\operatorname{Tr}(R-S)\tau|\le 2\eta/D$ for every separable $\tau$ by (1) and convexity. Apply this to $\rho,\sigma$ and subtract, using $Q(R-S)Q=R-S$.
* On a NO input, every feasible fit has $\|\rho-\sigma\|_1\ge1/5$. The trace norm of the part retained by $\mathcal T$ is at most $2/50$, so $\|R-S\|_1\ge4/25$ and $v\ge16/(625D)$.

## Independent validation

Take $m=10^6 D$ fresh copies. On each unordered pair define the Hermitian kernel

$$
W=(Q\otimes Q)\,\mathrm{SWAP}-S\otimes I-I\otimes S+\operatorname{Tr}(S^2)I\otimes I.
$$

Measure the single observable $U=\binom m2^{-1}\sum_{i<j}W_{ij}$ spectrally and accept for outcome at most $1/(100D)$. The pair terms need not commute. The mean is $v$ and

$$
\operatorname{Var} U\le 64/m^2+4v/m.
$$

Indeed $\|W\|_{\rm op}\le4$, disjoint pairs have zero covariance and for pairs meeting in one slot the covariance is the variance under $\rho$ of $R-S$ (the partial expectation of $W$ differs from this by a scalar). This is at most $\operatorname{Tr}\rho(R-S)^2\le v$. Each pair has $2(m-2)$ others meeting it.

By Chebyshev the conditional error is at most

$$
\frac{64/10^{12}+4x/10^6}{(x-1/100)^2},\quad x=Dv.
$$

This is below $0.001$ at $x=1/2500$ and $16/625$, the worst endpoints by monotonicity on the two ranges. Including both earlier failure probabilities gives error below $0.0211$ on either promise. The sequential operations and classical decision induce a common two-outcome POVM by summing the accept branches. They use $2n+m=O(d^{7/2})$ copies, with no assumptions about spectrum, local access or the rank of either hypothesis.

Run `python3 check.py` for arithmetic checks of the exponents, net and validation constants. The proof uses the cited estimator guarantees, with no simulation of a large collective POVM.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
