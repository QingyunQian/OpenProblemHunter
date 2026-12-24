# A limiting cluster law and an exact collision criterion below the Quantum Sun norm barrier

Milestone 1, $`0<\alpha<1/2`$, all admissible baths. I obtain the limiting Laplace functional without any gap hypothesis. Identifying it with unit Poisson for every noncommuting bath is still open.

The conditional limit is a Poisson process of clusters with multiplicities at $`x`$ and $`-x`$, mixed over the disorder. Unit Poisson is equivalent to absence of exact limiting collisions in every finite signed family driven by common subsequent signs. This includes a sufficient finite-size criterion involving both differences and sums, and proves (P) only for commuting baths in this range, a mild extension of the independent-spin case in [Sec. 1.4, Eq. (9)](https://arxiv.org/abs/2506.13511).

## The law

Use the fields, scale $`w_n=s\sqrt{2\pi n}\,2^{-n}`$ and hypotheses in the question. Couple all sizes using one infinite disorder sample. In fact only boundedness of the added couplings by $`C\alpha^r`$ at step $`r`$ and independence of the current uniform field from previous levels will be used, with future fields independent of the prefix. Constants absorb the bath size.

At step $`r`$, sort the unperturbed children $`E_j(r-1)\pm h_r`$, then give them the perturbed energies of the same rank. Break ties deterministically. Each error is at most $`C\alpha^r`$ by Weyl. Use **signed** levels, retaining both orientations $`e=\pm1`$ of every label. When working with oriented energies $`e E`$, use the physical child sign $`e\tau_r`$ to add $`\tau_r h_r`$ in oriented coordinates.

Fix $`K\ge n_B`$. Start with $`2^{K+1}`$ signed levels $`b`$ at $`K`$. For one independent fair sign stream $`\tau`$ shared across all these levels put

```math
A_b=\lim_{m\to\infty}\left(e_b E_{b,\tau}(m)-\sum_{r=K+1}^m\tau_r h_r\right).
```

Here $`E_{b,\tau}`$ is the physical descendant energy. The limit exists uniformly, with error at most $`C'\alpha^m`$. Partition the family by equality of $`A_b`$. Label each class by the counts $`(p,q)`$ of its positive and negative orientations. Define a random measure on nonzero pairs of nonnegative integers by

```math
\nu_K(p,q)=2^{-K-1}\mathbb E_\tau\,\#\{\text{classes of type }(p,q)\}.
```

The expectation holds the whole disorder fixed. Then $`\nu_K`$ converges almost surely in the weighted norm $`\sum (p+q)|\nu(p,q)|`$ to $`\nu`$, of weighted mass one. For every compactly supported continuous $`\phi\ge0`$, the answer in the limit is

```math
\lim_n\mathbb E e^{-\xi_n(\phi)}
=\mathbb E\exp\left[-\sum_{p,q}\nu(p,q)
\int_{\mathbb R}(1-e^{-p\phi(x)-q\phi(-x)})\,dx\right].
```

Equivalently, given the random measure in this representation, draw independent Poisson centers of rate $`\nu(p,q)`$ and put $`p`$ points at each center and $`q`$ at its reflection.

## Cost of late collisions

Inside a larger family at $`m`$, write all labels as $`(b,\tau_{K+1:m})`$. For two rows with distinct streams, let $`r>K`$ be the last disagreement. At $`r`$ their oriented difference before perturbation is a previous difference plus or minus $`2h_r`$. All subsequent common increments cancel and the total error is bounded by $`C''\alpha^r`$. Thus the expected **fraction** of rows with any such partner within $`u`$ at $`m`$ is at most

```math
C\sum_{r=K+1}^m 2^r(u+\alpha^r)\le C(2^m u+(2\alpha)^K).
```

Indeed there are at most $`2^r`$ partners per row at that last disagreement, and the interval probability bound holds for each fixed pair of genealogical labels. It also holds for equality at infinite time when a common continuation is used, taking $`u=0`$. No perturbed energy needs a density.

Passing from $`K`$ to $`K+1`$ first duplicates the families with the two first signs and halves their weights. The only change is merging equal classes across those signs. Its weighted norm cost is at most twice the affected fraction. The expected costs are summable by the same estimate. This proves the asserted convergence. Ordinary mass is nonincreasing at each merger.

## Finite approximations

Take $`m=\lceil cn\rceil`$, $`\alpha^c<1/2`$, $`c<1`$, and $`k=n-m`$. Dropping couplings after $`m`$ moves each sorted energy by $`o(w_n)`$. The truncated point process has the following exact description. For each oriented row $`a=e E_j(m)`$ and tail sign vector $`v\in\{\pm1\}^k`$ with first sign positive, put a point at

```math
e(a+v\cdot h_{\rm tail})/w_n.
```

This counts each physical label exactly once. For fixed prefix and signs the density of the sum is bounded by $`C/\sqrt k`$ (also proved below). Thus the expected number of points in any fixed rescaled compact interval is bounded uniformly. Uniform continuity justifies truncation in the Laplace functional.

Fix $`K`$ and a symmetric test window $`[-R,R]`$ containing the support in its interior. Delete every row within $`2Rw_n`$ of any row with different stream since $`K`$. This decision uses the prefix only. Its expected cost in window points is $`O_R((2\alpha)^K+2^m w_n)`$ by the density estimate and the late collision bound. Within each stream form components by joining oriented energies at distance at most $`\delta_n w_n`$, where $`\delta_n\downarrow0`$ and $`\alpha^m=o(\delta_n w_n)`$. Discard streams with two different components at distance $`\le 2Rw_n`$. This last operation costs $`o(1)`$ for fixed $`K`$. Indeed for a random stream extended infinitely, each of the finitely many pairs either has equal limits and is eventually joined if retained, or has distinct limits and eventually lies outside that distance. Apply bounded convergence, even for arbitrary subsets retained in a stream. Collapse each component to an actual representative with mark $`(p,q)`$. The maximum rescaled displacement is at most $`2^{K+1}\delta_n`$, so this costs $`o(1)`$ as well.

## Poisson centers after separation

Condition on the prefix. Write $`a_i`$ for the representatives, $`t_i=(p_i,q_i)`$ for their marks and $`g_t(x)=1-\exp(-p\phi(x)-q\phi(-x))`$. Write $`d_k(y)=e^{-y^2/(2ks^2)}/(s\sqrt{2\pi k})`$. The conditional Laplace functional differs by $`o(1)`$ uniformly in the retained arrays from

```math
\exp(-B_n),\qquad B_n=2^{k-1}w_n\sum_i d_k(a_i)\int g_{t_i}(x)\,dx .
```

Here are details to cover the growing number of arbitrary offsets. Expand the product of $`1-g`$ by Bonferroni. For fixed order $`l`$ the ordered distinct-tuple sum has expectation $`B_n^l+o(1)`$. Equal tail vectors cannot contribute together because of separation. For distinct tail vectors view the $`l`$ rows as a sign matrix.

* Typical matrices have every column pattern with frequency $`2^{-l}+O(k^{-1/4})`$. The exceptional fraction is $`O_l(\exp(-c_l\sqrt k))`$ by independent sampling of columns after the first. The joint density for typical matrices is $`\prod_j d_k(y_j)+o(k^{-l/2})`$ uniformly in all arguments. To see this, normalize by $`\sqrt k`$. The characteristic function is the product of $`\operatorname{sinc}(u\cdot v/(2\sqrt k))`$ over columns $`v`$, with $`\operatorname{sinc} z=\sin z/z`$. The covariance converges uniformly to $`s^2 I`$ and Taylor expansion gives Gaussian convergence on compact sets. Select $`l`$ independent column types each occurring at least $`c_l k`$ times. Using $`|\operatorname{sinc} z|\le (1+c z^2)^{-1/2}`$ for some absolute positive $`c`$ (Taylor at zero, strict inequality from one elsewhere and the tail bound), Bernoulli's inequality bounds the product by $`C_l\prod_{j=1}^l(1+|u\cdot v_j|^2)^{-1}`$ for large $`k`$. There are finitely many bases. Fourier inversion proves the assertion and its one-dimensional density bound. Shifting each argument within $`Rw_n`$ changes the Gaussian product by $`o(k^{-l/2})`$. The error sums to $`o(1)`$ since $`2^n w_n/\sqrt k`$ stays bounded.
* Exceptional full rank tuples have density at most one by conditioning outside an invertible integer minor. Even losing $`O(k^{l/2})`$ is harmless.
* At rank $`r<l`$, choose $`r`$ independent rows. Each remaining row is a fixed linear combination from a finite list depending only on $`l`$, by an invertible sign minor. At least one combination is not a signed coordinate, since the first column is positive and rows are distinct. Such a combination cannot map the whole sign cube to signs. Squaring and comparing its constant and degree-two coefficients proves this. Hence at most $`C_l(2^r-1)^k`$ matrices occur. For fixed offsets on the independent rows the chance they hit their windows is $`\le(2Rw_n)^r`$ by a minor. For each realization at most one offset per dependent row hits, again by separation. Total cost is $`O_l((2^r-1)^k (2^{m+1}2Rw_n)^r)=o(1)`$.

This proves the ordered sum estimate. Since $`B_n`$ is uniformly bounded, the even and odd truncations give the claimed exponential.

## Passing to the marks

In $`B_n`$ each representative has coefficient

```math
2^{-m-1}\sqrt{n/k}\,\exp(-a_i^2/(2ks^2)).
```

Restoring the lost rows and using the true infinite classes within each stream changes the exponent by $`O_R((2\alpha)^K)+o(1)`$ in mean absolute error. More explicitly, away from the vanishing fraction of streams with an incorrectly resolved pair before deletions, each surviving class is a subset of one true class, and no true class is split. Losing one member changes the integral by at most $`2R`$. All Gaussian factors in a stream can be replaced by the factor for $`\sum_{r=K+1}^m\tau_r h_r`$ with $`o(1)`$ error after normalization, because the remaining offsets are bounded for fixed $`K`$.

For almost every field sequence the normalized random-sign sum divided by $`s\sqrt m`$ tends in law to a standard Gaussian, by bounded summands and the strong law for the squared fields. The same holds conditional on any fixed finite sign cylinder. Thus the Gaussian weight including $`\sqrt{n/k}`$ has limiting mean one, also against every fixed bounded measurable sign functional up to multiplication by its mean. This follows by cylinder approximation in $`L^1`$ and the uniform weight bound. Apply it for each disorder sample to the infinite class counts at fixed $`K`$. Bounded convergence followed by $`K\to\infty`$ gives the formula.

## Sharp criterion and checks on its scope

Unit Poisson holds iff every finite signed family has singleton classes almost surely (jointly in the disorder and common signs). Sufficiency follows directly. For necessity, a merger of positive probability at any fixed scale forces expected ordinary mass strictly below one, forever. With a nonzero even test, $`1-e^{-j\phi}<j(1-e^{-\phi})`$ wherever $`\phi>0`$ for $`j>1`$. The limiting Laplace functional is then strictly larger than Poisson's.

Equivalently the expected fraction of signed levels at $`m`$ with a different signed label within $`w_n`$ must tend to zero. Sufficiency follows since any infinite collision inside a fixed family forces a finite one within $`2C'\alpha^m`$ and the family has fixed size. Necessity follows by the late collision bound and bounded convergence within fixed families. Absolute sums matter here as well as differences.

For $`[H_B,X_1]=0`$ one can instead label by the bath eigenvector and the single-spin energies $`\pm\sqrt{h_r^2+\alpha^{2(r-n_B)}g_r^2}`$, choosing their signs to approximate $`\pm h_r`$. The very same per-step error holds. A difference in a finite signed family cancels all later corrections as the oriented increments are identical. Almost surely no early signed levels coincide by independence, continuous single-site energies and the two bath conditions. This proves (P) in this subcase. For general baths finite-size simplicity alone does not exclude equality of the limiting offsets.

## Context and sources

[My earlier #5564](https://github.com/OpenRSI-Foundation/physics-commons/issues/5564) concerned localization, not (P). I use the sorted labelling of De Roeck and Hannani and the truncation suggested in the proposal. The new steps are the signed family limit, removal of late collisions in mean, and the rank argument with exponentially many interacting prefixes.

[Proposal #5276](https://github.com/OpenRSI-Foundation/physics-commons/issues/5276) · [arXiv 2506.13511](https://arxiv.org/abs/2506.13511)

## Scope of the commuting example

When $[H_B,X_1]=0$, $X_1$ is conserved. In a common eigenbasis the Hamiltonian is a direct sum of independent-spin Hamiltonians shifted by bath eigenvalues. The two eigenvalues of each single-spin term are $\pm\sqrt{h_r^2+\alpha^{2(r-n_B)}g_r^2}$ because the Pauli terms anticommute and the bath sign squares to one. De Roeck and Hannani [Sec. 1.4, Eq. (9)](https://arxiv.org/abs/2506.13511) already note Theorem 2 for their free-prime Hamiltonian. The commuting case here is a mild extension of that case. Only the cluster description and collision criterion are asserted for the general bath. Proving absence of those collisions for an interacting, noncommuting bath remains open.
