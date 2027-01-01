# PC-1374 · Matched-pair rigidity for a large irreducible parent block

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[State-space criteria for exact quantum many-body scar realizability](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/)

**Partial result**

For long matched pairs of local dimension q and full Schmidt rank, a single nonflat Schmidt spectrum bounds the largest irreducible parent block fraction by 1−1/q, however small the splitting. The flat branch uses the component criterion of #6438. For arbitrary families the rank calculation only reformulates the algebra test.

The general test uses exponentially large state-independent multiplication tables. It characterizes the specified algebraic criterion. It does not infer thermalization of an individual Hamiltonian or efficient computation in the chain length.

## Algebraic preliminaries for the matched-pair theorem

The local covariance kernel is the reconstruction observation of Qi and Ranard. Evaluating (1) below still generates the parent algebra in coordinates. Access to two-interval data is sufficient to perform this computation, but the rank does not classify general state families independently of that algebra. The structural result comes from the matched-pair argument that follows.

Let $D=q^L$. Fix an integer diameter $r$ and choose a real Hermitian string basis $F_i$ of all nonidentity terms of that diameter or smaller, taking each string once. Center by the state means and form
$$
 V_{ij}=\tfrac12\langle\{\Delta F_i,\Delta F_j\}\rangle .
$$
Only reductions on unions of two length-$(r+1)$ intervals are used, including arbitrarily distant intervals. Let $P$ be the real orthogonal projector onto $\ker V$, and $G_i=\sum_j P_{ji}F_j$. Define the positive matrix on the $D^2$-dimensional Hilbert–Schmidt space
$$
 R_0=|I)(I|,\qquad R_{k+1}=R_k+\sum_i L_{G_i}R_k L_{G_i}^\dagger ,
$$
where $L$ is left matrix multiplication. A condition expressed entirely in the specified correlations and fixed tables is
$$
 \boxed{\quad\exists r<\infty\quad
 \lim_{L\to\infty} D^{-2}\operatorname{rank}R_{D^2-1}=1 .\quad} \tag{1}
$$
It involves neither a search for irreducible sectors nor eigenvectors of a proposed scar Hamiltonian.

Indeed $a^\top Va$ is the squared norm of $(\sum a_i\Delta F_i)|\psi\rangle$ for real $a$. Thus the $G_i$ span all Hermitian parents modulo scalars, including cancellations between distant terms. Positive sums give precisely the span of words of length at most $k$ as the range of $R_k$. Once unchanged, the span is stable forever, so $D^2-1$ steps suffice starting with dimension one. The limit span is the complex unital star algebra. Write its finite-dimensional representation as $\bigoplus_j M_{d_j}\otimes I_{m_j}$. Its dimension is $\sum_j d_j^2$, whereas $D=\sum_j d_jm_j$. With $d_*=\max_j d_j$,
$$
 (d_*/D)^2\le D^{-2}\operatorname{rank}R_{D^2-1}\le d_*/D .
$$
This proves necessity and sufficiency with an explicit finite-size comparison. In particular the covariance **kernel** suffices, not the full values of the nonzero eigenvalues. Small nonzero eigenvalues cannot simply be declared zero.

## A sharp qualitative distinction for volume-law states

Pair the sites of an open chain in any matching whose minimum separation tends to infinity. On each pair $e$ place
$$
 |\phi_e\rangle=\sum_{a=1}^q\sqrt{p_{ea}}\,|a,a\rangle,\qquad p_{ea}>0.
$$
Local Schmidt bases can be changed freely. Let $\rho_i$ be the one-site reduction and $K=\sum_i\log \rho_i$ with the summands acting at their own sites. I claim **every** range-$r$ Hermitian parent commutes with $K$ once all separations exceed $2r$.

At each site use a Hermitian basis consisting of identity and functions centered in $\rho_i$. Expand the full parent in this product basis. No nonconstant string hits both ends of a pair. Group its strings by the exact nonempty set $E$ of pairs they hit. Acting on the input, those strings land in the subspace orthogonal to $|\phi_e\rangle$ on each $e\in E$ and parallel to it elsewhere. Hence the terms for each $E$ annihilate the state separately.

There are at most two possible lifts of $E$ to site supports of diameter at most $r$. Fixing one endpoint of one pair forces the choice in every other pair, since both candidates cannot lie within distance $r$ of that endpoint. Two distinct lifts therefore differ at every pair, and are complementary. Designate one lift as left and the complementary endpoints as right, even if the latter are not themselves local. The grouped equation is
$$
 A D_E + D_E B^\top=0,\qquad
 D_E=\bigotimes_{e\in E}\operatorname{diag}(\sqrt{p_{ea}}).
$$
Here $A,B$ are Hermitian since the product basis has real coefficients. An absent lift means zero. Multiplication on the right by $D_E$ and the adjoint imply $[A,D_E^2]=0$ since $D_E B^\top D_E$ is Hermitian. Likewise $[B,D_E^2]=0$ in the paired basis. Functional calculus gives commutation with the sum of logarithms on each lift. This proves the claim for the entire parent and hence its algebra, without assuming additivity of parent eigenstate equations term by term.

If even one site is nonflat, hold all other labels fixed in the eigenbasis of $K$. Any one eigenvalue can use at most $q-1$ labels at that site. Thus in fact
$$
 d_*/D\le 1-1/q ,
$$
by invariance of every eigenspace of $K$. For a common nonflat qubit spectrum the sectors have binomial multiplicities, hence $d_*/D=O(L^{-1/2})$. No lower bound on Schmidt splitting was used.

## Complete matching rule in this class

Consequently (1) requires **eventual exact flatness on every pair**. After that, for fixed $r$, connect two pairs if their endpoints admit a bijection with both distances at most $r$. If the component sizes are $s_j$, the flat-pair theorem of [Kuang](https://github.com/fykuang02/PC-1374/tree/v1) gives $d_*/D=\prod_j(1-q^{-2s_j})$. This tends to one exactly when $\sum_j q^{-2s_j}\to0$, by the union bound and the exponential upper bound on the product. Existence of one fixed such $r$, together with eventual flatness, is the desired condition for this family.

For example match $i$ to $i+L/2$ for $i\le L/2$. At flat weights diameter one suffices. Change only the first qubit pair to weights $1/2\pm e^{-L}$ and keep every other pair flat. The middle-cut Schmidt rank stays $2^{L/2}$ and the two normalized vectors have distance $O(e^{-L})$, yet the modified family fails at every fixed range. This gives a discontinuity of the exact criterion even at volume law.

## Sources

- [Qi and Ranard, local Hamiltonian reconstruction](https://arxiv.org/abs/1712.01850)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001374/)

- [Original scar question](https://arxiv.org/abs/2011.09486)
- [Commutant-algebra framework](https://arxiv.org/abs/2209.03377)
- [Earlier flat-pair theorem](https://github.com/fykuang02/PC-1374/tree/v1)
- [Submission and scope of #6438](https://github.com/OpenRSI-Foundation/physics-commons/issues/6438)

## Prior work on this problem

Kuang [#6438](https://github.com/OpenRSI-Foundation/physics-commons/issues/6438) proved the exact formula for flat separated pairs. I use that theorem only for the flat branch. The new structural obstruction concerns nonflat pairs. The general kernel construction uses the covariance method of Qi and Ranard.
