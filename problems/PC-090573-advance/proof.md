# Testing separability with adversarial admixture and a Schmidt-number hierarchy

[PC-90573](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90573) · [Prior result #4803](https://github.com/OpenRSI-Foundation/physics-commons/issues/4803) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/95eae0bfb9a9a0f7d0d06dfb78474734addb08a4/problems/PC-090573-separability-testing)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

With O(d^{7/2}) copies at the original fixed separation, the YES state may include an arbitrary admixture of weight c/√d for a universal c>0. More generally Schmidt number ≤k versus trace distance at least ε admits contamination c ε√(k/d) at O(d^{7/2}√k/ε³) copies. This strengthens the promise in #4803. It is a mixture guarantee, not arbitrary trace-ball tolerance or an optimality claim.

## Argument

Let $1\le k\le d$, $0<\epsilon\le1/4$, $D=d^2$, and let K be the convex hull of normalized pure states of Schmidt rank at most k. The two promises are
$$
 \rho=(1-\delta)\sigma_*+\delta\tau,\quad \sigma_*\in K,\quad
 0\le\delta\le c\epsilon\sqrt{k/d},
\qquad\text{or}\qquad
 \inf_{\sigma\in K}\|\rho-\sigma\|_1\ge2\epsilon.
$$
Here $\tau$ is any density, fixed across independent copies. We change [#4803](https://github.com/OpenRSI-Foundation/physics-commons/issues/4803) in two ways. Instead of insisting the good component is feasible in a uniform low-sector moment test, we minimize a quadratic loss. Positivity of contamination then bounds the approximation error in the low sector. A rank-k net avoids an extra logarithm.

### Data bounds

Use the collective estimator of [Pelecanos, Spilecki, Tang and Wright](https://arxiv.org/abs/2607.27117), with the two guarantees stated in #4803. Take two independent estimates A,B, each from $n=\lceil K_0 D\sqrt{Dkd}/\epsilon^3\rceil$ copies. Put $t=D/n$, $M=M_0/\epsilon^2$, with sufficiently large absolute $M_0$ and then $K_0$. With probability at least 0.99, simultaneously on unit vectors x, writing $p=x^*\rho x$,
$$
 |x^*(A-\rho)x|\le C\sqrt{t(p+t)} .
$$
Let P project onto A above Mt, $Q=I-P$ and $\mathcal T(X)=X-QXQ$. As in #4803 the scalar error is at most $p/2+2C^2 t$ for $C\ge1$, so $l=\operatorname{rank}P\le3/(Mt)$ and $\|Q\rho Q\|_\infty\le3Mt$. For any Hermitian contraction H the operator $\mathcal T(H)$ has rank at most $2l$ and norm at most two. Sum over its eigendirections and apply Cauchy–Schwarz to get
$$
 \|\mathcal T(A-\rho)\|_1\le 2C\sqrt{2lt(1+2lt)}\le\epsilon/16 .
$$

Independently, conditional on such A, with probability at least 0.99,
$$
 \sup_{\sigma\in K}|\operatorname{Tr}Q(B-\rho)Q\sigma|
 \le\eta=\epsilon^2/(1000D).
$$
For a fixed unit vector x the sub-gamma guarantee at $Qx$ bounds the absolute quadratic error by a constant times $\sqrt{MDu}/n+u/n$ with failure $2e^{-u}$, using the low-sector mean bound after normalization. To see uniformity, identify k-rank vectors with Frobenius-unit matrices. Write a matrix as $U\Lambda V^*$ with isometries of k columns and a diagonal unit singular-value vector, allowing zeros. Take $1/100$ nets in operator norm on each isometry set and Euclidean norm on the singular values with centers in the sets. Volume comparison in the corresponding normed vector spaces gives total size at most $201^{4dk+k}$. The resulting net has Frobenius error at most $3/100$. For the supremum S of the absolute quadratic form on this set of unit rank-at-most-k vectors **before** discretization, the norm of the form restricted to matrices with any fixed k-dimensional column space is at most S. The same holds for row space. Change U, then the diagonal, then V using the corresponding common row or column space at each step. Each change costs at most $2S/100$. Thus a union bound with $u=40dk$ and increasing $K_0$ proves the claim.

### Robust fit and decision

Among $\sigma\in K$ with $\|\mathcal T(A-\sigma)\|_1\le\epsilon/4$ minimize
$$
 \operatorname{Tr}(Q\sigma Q)^2-2\operatorname{Tr}(QBQ\sigma),
$$
where the first term means the trace of the squared matrix. Reject if empty. A deterministic measurable selection is possible by compact semialgebraic optimization with at most $D^2$ pure terms. Write $R=Q\rho Q$, $S=Q\sigma Q$, $v=\|R-S\|_2^2$. On YES, $\sigma_*$ passes the high constraint because $\|\mathcal T(\rho-\sigma_*)\|_1\le4\delta$. Write $S_*=Q\sigma_*Q$. Since $S_*\le R/(1-\delta)$ and $\delta\le1/2$, we have $\|R-S_*\|_\infty\le6Mt$ and $\|R-S_*\|_1\le2\delta$. The uniform linear error thus implies
$$
 v\le\|R-S_*\|_2^2+4\eta\le12Mt\delta+4\eta\le\epsilon^2/(100D).
$$
The last step uses $D Mt\le(M_0/K_0)\epsilon\sqrt{d/k}$ and a sufficiently small universal c. On NO any fit gives $\|R-S\|_1\ge2\epsilon-\epsilon/4-\epsilon/16>\epsilon$, so $v>\epsilon^2/D$.

Finally validate on $\lceil10^5 D/\epsilon^2\rceil$ fresh copies by measuring the observable averaging over unordered pairs the kernel
$$
 (Q\otimes Q)\mathrm{SWAP}-S\otimes I-I\otimes S+\operatorname{Tr}(S^2)I\otimes I .
$$
Its mean is v and its variance is at most $64/m^2+4v/m$ with m validation copies, as in #4803. Disjoint pairs have zero covariance and the overlap covariance equals the variance of $R-S$ in $\rho$, at most v. Accept below $\epsilon^2/(2D)$. Chebyshev on the two separated ranges gives conditional failure below 0.001. This sequential rule induces one effect independent of the unknown state. All tests allow unbounded classical computation.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
