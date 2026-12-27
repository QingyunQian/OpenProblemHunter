# Exact compression and a gap algorithm for entanglement from spectrum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## PC-016113 · Partial answer for the explicit rational encoding

Let $B$ be the largest local factor, of dimension $n$, and let $A$ consist of all other factors, of dimensions $d_1,\ldots,d_\ell$ and product $m$. Write $D=mn$. Throughout, separability is **full** separability, including across the individual factors of $A$. One-dimensional parties may be deleted. Consider a rational list $\lambda$ of all $D$ eigenvalues and write
$$r=D-\max_b\#\{j:\lambda_j=b\}.$$

**Theorem 1.** Existence of an entangled state with spectrum $\lambda$ can be decided exactly in $f(m,r)L^{O(1)}$ bit operations for a computable $f$ and total input bit length $L$. In fact the instance reduces to at most $m^2r$ eigenvalues for $r>0$. Arbitrary outliers on either side of the modal value are allowed, including zeros. The reduction preserves the entire signed margin defined below. It covers, for example, every $2\otimes 3\otimes n$ system with a background eigenvalue and any fixed number of exceptions, with no bound on $n$.

**Theorem 2.** For possibly all-distinct eigenvalues define
$$V=D^2\sum_j(\lambda_j-1/D)^2=D^2\operatorname{Tr}\rho^2-D.$$
The promise problem of distinguishing absolute full separability from entanglement surviving an additive white background $\epsilon I/D$ in some basis is fixed-parameter tractable in $(m,\lceil V\rceil,\lceil 1/\epsilon\rceil)$ for rational $\epsilon>0$. The gap refers to adding this positive matrix before renormalizing. Equivalently the final white-noise fraction is $\epsilon/(1+\epsilon)$.

Both algorithms are uniform in the remaining dimensions. They leave unrestricted NP-hardness undecided.

## Exact reduction

Allow unnormalized real spectra. Let $C$ be the closed cone of fully separable positive operators, including zero, and set
$$h(\lambda)=\max\{t\in\mathbb R:\ U\operatorname{diag}(\lambda)U^\dagger-tI\in C\text{ for all }U\}.$$
The feasible set is a lower ray, closed and bounded above by $\min\lambda$. It is nonempty since $I$ is interior to $C$. For example, on each factor use the standard basis projectors together with the projectors onto normalized sums and differences of pairs of basis vectors, also with relative phases $\pm i$. They span Hermitians and sum to a multiple of $I$. Their tensor products have the same two properties, placing $I$ in the interior. Closure follows by compactness of the trace-one section. The requested answer is yes exactly when $h<0$.

If $r=0$, $h=b$ for the common eigenvalue. For $m=1$ a single minimum eigenvalue represents the entire margin. Otherwise take $r>0$, $m\ge 2$, choose a mode $b$, let $n'=\min(n,mr)$ and discard $m(n-n')$ occurrences of $b$ to obtain $\lambda'$. The key identity is
$$h_{d_1,\ldots,d_\ell,n}(\lambda)=h_{d_1,\ldots,d_\ell,n'}(\lambda').$$

It suffices to consider $n>mr$. Every orbit member on $A\otimes B$ has form
$$bI+\sum_{i=1}^{r}(\lambda_i-b)|v_i\rangle\langle v_i|,$$
where the exceptional eigenvalues come first and the $v_i$ are orthonormal. Expand each vector in a fixed basis of the $m$-dimensional $A$. The at most $mr$ coefficient vectors in $B$ lie in some $n'$-dimensional subspace $B'$. Thus on $A\otimes B'$ we have an orbit member for $\lambda'$, and on $A\otimes(B')^\perp$ just the scalar background. Conversely **every** smaller orbit member can be extended by the background. After subtracting $tI$, separability passes to the first block by a local projection on $B$. In the other direction the second block is fully separable whenever $b-t\ge0$, as its operator is $(b-t)I_A\otimes P_{(B')^\perp}$. This inequality follows from feasibility in the smaller instance since $\lambda'$ still contains $b$ when $m\ge2$. If $m=1$ there is only one nontrivial party and directly $h=\min\lambda$ without compression. In the following take $m\ge2$. The equality follows for all shifts simultaneously. The smaller spectrum can be normalized by its trace for a conventional density-operator query, rescaling the margin back afterwards.

## Bit complexity and the unrestricted upper bound

For dimension $s=mn'$ a failure of the test at rational $t$ has a real first-order formula
$$
\exists U,W\ \forall z_1,\ldots,z_{\ell+1}:\quad
U^\dagger U=I,\quad W=W^\dagger,\quad \operatorname{Tr}W=1,\quad
\operatorname{Tr}[W(U\operatorname{diag}(\lambda')U^\dagger-tI)]<0,\quad
\langle\otimes z_i|W|\otimes z_i\rangle\ge0.
$$
The $z_i$ are arbitrary local complex vectors, with all variables split into real and imaginary parts. The last condition is membership in $C^*$ because pure product projectors generate $C$. Separation of a point from the closed cone proves equivalence, with normalization allowed by interiority of $I$. Even on the original list this yields a polynomial-size $\exists\forall\mathbb R$ upper bound under the explicit encoding. There are $O(D^2)$ real coordinates, and expanding each product-vector term costs at most $2^{O(\ell)}$ per matrix entry, polynomial since $\ell\le\log_2 D$ after trivial parties are deleted.

After reduction, $s\le m^2r$. Treat $\lambda'$ and $t$ as **free variables** and eliminate $U,W,z_i$ once for that dimension tuple by effective real quantifier elimination. Both the effort and the resulting finite polynomial description depend only on the tuple. All tuples and their formula sizes for these parameters are bounded by computable functions of $m,r$. This avoids absorbing an input-length exponent depending on the parameters. Rational substitution in that fixed description takes $f(m,r)L^{O(1)}$ bit operations, since degrees, coefficient lengths and term counts are parameter-bounded and the substituted integers after clearing denominators have at most a parameter-dependent multiple of $L+1$ bits. Counting multiplicities and selecting the smaller list are polynomial in $L$. This proves Theorem 1. No efficient practical dependence on $m,r$ is claimed.

## Stability at the scale of a single eigenvalue

Write $K=\prod_i(2d_i-1)\le m^2$. Every $W\in C^*$ with trace one obeys $\|W\|_1\le K$. To see this, integrate over independent Haar rank-one projectors $P_i$ on the factors of $A$ and write $P=\otimes_i P_i$. Then
$$W=m\int\bigotimes_i ((d_i+1)P_i-I_i)\ \otimes\ \operatorname{Tr}_A[(P\otimes I)W]\ dP.$$
This follows by iteration from $d\int ((d+1)P-I)\operatorname{Tr}(PX)\,dP=X$, itself immediate from $\int P^{\otimes 2}dP=(I+F)/(d(d+1))$ with $F$ swap. The last factor is positive by block positivity on fully product vectors. Its integrated trace is $1/m$, and $\|(d_i+1)P_i-I_i\|_1=2d_i-1$, proving the claim.

As a result,
$$|h(\lambda)-h(\mu)|\le K\|\lambda-\mu\|_\infty.$$
Indeed $h$ is the infimum over $U$ and normalized dual $W$ of $\operatorname{Tr}[WU\operatorname{diag}(\lambda)U^\dagger]$. Apply trace-norm duality at fixed $U,W$ and take infima.

Replace each $\lambda_j$ within $\epsilon/(4KD)$ of $1/D$ by $1/D$, without renormalizing, to get $\mu$. At most $16K^2 V/\epsilon^2$ entries escape rounding by the sum of squares. The exact comparison of $h(\mu)$ to $-\epsilon/(2D)$ therefore uses Theorem 1 with bounded parameters. The error is at most $\epsilon/(4D)$. Absolute separability gives $h(\lambda)\ge0$ and surviving entanglement gives $h(\lambda)<-\epsilon/D$, so these promised answers separate strictly. This proves Theorem 2. It also yields a test on all inputs with an explicit inconclusive band by comparing the rounded margin to both signs of $\epsilon/(4D)$.

## Context

[Gurvits and Barnum](https://arxiv.org/abs/quant-ph/0302102) posed the hardness conjecture. [Johnston](https://arxiv.org/abs/1309.2006) gave a stronger closed test for the entire bipartite qubit slice. The [semialgebraicity theorem for absolute matrix properties](https://arxiv.org/abs/2608.03390) gives fixed-dimension descriptions. Here the size bound comes from compression of the whole global orbit using only one *local* subspace. It applies to multipartite full separability even with unbounded total dimension and has a gap extension with no degeneracy requirement.
