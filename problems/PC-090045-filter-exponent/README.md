# A sharp fidelity exponent for distillation after local filtering of antisymmetric inputs

For [PC-90045](https://github.com/OpenRSI-Foundation/physics-commons/issues/845) consider a protocol which, before unrestricted joint LOCC, applies a complete instrument whose refined leaves have the form

$$
 \bigotimes_i(A_{ti}\otimes B_{ti}),\qquad
 \operatorname{rank}(A_{ti}B_{ti}^*)\le 2.
$$

The leaf index can be globally correlated. The restriction concerns overlap: both output ranks can exceed two. The instrument can use two-way communication. The converse also allows complete separable instruments with this product structure. The rate lower bound uses ordinary LOCC.

Let $`p_i=1/(d_i-1)`$ and $`C=\sum_i p_i`$. The optimal final Bell overlap $`F^*(m)`$ for $m$ pairs in this class satisfies

$$
 \mathbb E\min(1,2^{S-m})\ \le F^*(m)\le
 \inf_{1\le z\le 2} z^{-m}\prod_i(1+(z-1)p_i), \tag{1}
$$

where $S$ is the sum of independent Bernoulli variables with means $`p_i`$. Hence the fixed-$`d`$ vanishing-error rate in this class is $`1/(d-1)`$ and its large-$`d`$ constant is exactly one. For growing lists with $C\to\infty$, $`\sum_i p_i^2=o(C)`$ and $`m/C\to R>1`$, the exact exponent in natural logs is

$$
 \lim -C^{-1}\log F^*(m)=
 \begin{cases}
 R\log R-R+1&1<R\le2,\\
 R\log 2-1&R\ge2.
 \end{cases} \tag{2}
$$

The second branch accounts for nonzero fidelity even on branches short of the target.

[Submission #1279](https://github.com/OpenRSI-Foundation/physics-commons/issues/1279) obtained the heterogeneous scaling in terms of the unknown unrestricted constant. [#1477](https://github.com/OpenRSI-Foundation/physics-commons/issues/1477) checks finite protocols. We use the matched planes from [Wang's single-copy analysis](https://github.com/vexpaer/justsomepaper/blob/d0d45586d5cf3d025c81f97ce212bde488a5684b/papers/antisymmetric-locc-fidelity-gap/paper.tex). His [two-copy results](https://github.com/vexpaer/justsomepaper/blob/d0d45586d5cf3d025c81f97ce212bde488a5684b/papers/antisymmetric-two-copy-sep/paper.tex) allow joint separable maps. Our related [PC-90578](https://github.com/OpenRSI-Foundation/physics-commons/issues/4155) result is an entropy bound with only one factored side at dimension three. Here multiplicative control on both sides yields an exponent.

## 1. A pure-state moment

Let $0\le\theta\le1$, $`\alpha=1/(1+\theta)`$ and $z=2^\theta$. For an unnormalized pure vector use $`M_\theta=(\operatorname{Tr}\rho^\alpha)^{1/\alpha}`$ on its unnormalized reduced matrix. This is multiplicative and cannot increase on average under LOCC. Indeed the spectral function is concave and homogeneous: on nonnegative vectors the reverse triangle inequality follows by normalizing the two vectors to unit quasi-norm and applying scalar concavity of $x^\alpha$ to the resulting convex combination. For matrices diagonalize their sum, and note each vector of diagonal entries is a doubly stochastic average of its eigenvalues. Thus the sum's functional dominates the sum of the two functionals. Apply this to the unchanged opposite marginal at each branching. We may refine all discarded systems into pure branches.

On $`2^m`$-dimensional outputs the unnormalized Bell overlap is at most $`2^{-m}(\operatorname{Tr}\sqrt\rho)^2\le z^{-m}M_\theta`$ by singular values and Hölder. For Schmidt amplitudes $a,b\ge0$,

$$
 (a^{2\alpha}+b^{2\alpha})^{1/\alpha}
 \le a^2+b^2+2(z-1)ab. \tag{3}
$$

By scaling take $a=e^{x/2}, b=e^{-x/2}$ with $x\ge0$, handling zeros by continuity. The derivative of $`(2\cosh(\alpha x))^{1/\alpha}-2\cosh x`$ is nonpositive because

$$
 \sinh(\beta u)\ge (2\cosh u)^{\beta-1}\sinh u,
 \quad u=\alpha x,\quad \beta=1/\alpha\in[1,2].
$$

This follows by concavity of $`\log\sinh(\beta u)`$ in $\beta$ and its endpoint values. Evaluation at zero gives (3).

## 2. One factor and the swap budget

In one leaf suppress indices and write $`H=A^*A`$, $`K=B^*B`$, $`D=d(d-1)`$, $P$ the support projection of $H$. Choose a basis of $P$ diagonalizing $PKP$ on that space, and complete it in the kernel of $H$. Only two or fewer eigenvalues of the compression can be nonzero since $`\operatorname{rank}(BP)=\operatorname{rank}(BA^*)\le2`$.

Expand the filtered antisymmetric state in the unnormalized images of
$`(e_i\otimes e_j-e_j\otimes e_i)/\sqrt D`$, $`i<j`$. Any pair touching the kernel of $H$ is product after filtering. Inside $P$ at most one pair can remain entangled. If its compression eigenvalues are $`k_1,k_2`$, the product of its two Schmidt amplitudes is

$$
 ab=\frac{\sqrt{k_1k_2\det H_{\{1,2\}}}}{D}
 \le \frac{k_1 H_{11}+k_2 H_{22}}{2D}
 \le \frac{\operatorname{Tr}(HK)}{2D},
$$

by the two-column Gram determinant and arithmetic mean. Thus (3) summed over this pure ensemble is at most

$$
 \operatorname{Tr}\big[(H\otimes K)(\rho_d+(z-1)F_d/D)\big].
$$

All these scalars are nonnegative. Expand each leaf using the tensor product of its chosen ensembles. Multiply the bounds and sum over leaves. Completeness replaces the summed tensor effects by identity. The trace of each remaining factor is $`1+(z-1)/(d-1)`$, proving the upper bound in (1) after the final joint LOCC. This use of completeness requires no independence of the transcript.

## 3. Attainment of the exponent

Alice uses all coordinate planes with Kraus operators $`P_{ij}/\sqrt{d-1}`$ and Bob tests the same plane. A success is an exact singlet, with total probability $`1/(d-1)`$. The failure branches give product inputs for further use or may be discarded. Every branch meets the overlap restriction. Independently on the list this produces $S$ singlets. When short, use local zeros in the remaining slots, which gives exactly the left score in (1). Concentration gives every rate below the fixed-$`d`$ threshold. A fixed $`z>1`$ sufficiently close to one in (1) excludes every larger rate with exponentially decaying overlap.

For (2), the log generating function is $`C(z-1)+o(C)`$ uniformly on $`[1,2]`$ by the square-sum hypothesis. Choose $`z=\min(R,2)`$. Under reweighting by $z^S/\mathbb E z^S$, the indicators remain independent with means $`zp_i/(1+(z-1)p_i)`$. Their sum has mean $`zC+o(C)`$ and variance $`O(C)`$. Thus with tilted probability tending to one, $`S=zC+o(C)`$, using a shrinking relative tolerance larger than the mean error and $C^{-1/2}$. On this event undoing the tilt in the lower score costs

$$
 \exp\{ C[(z-1)-z\log z-(R-z)_+\log2]+o(C)\}.
$$

This matches the optimized upper exponent in both regimes and proves (2). No restriction on post-filter joint LOCC was used. The unrestricted constant can still be larger through other initial processing.

Run `python3 check.py` to verify the Poisson-binomial identities and finite lower versus upper comparisons with exact rationals.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
