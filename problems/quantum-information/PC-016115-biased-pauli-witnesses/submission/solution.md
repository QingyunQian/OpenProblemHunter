# PC-16115 · Improving the exponential upper bound on the white-noise threshold for full separability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Worst-case full-separability threshold for multiqubit pseudopure states](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/)

**Partial result**

The worst-case full-separability threshold satisfies limsup ε*(m)^(1/m) ≤ 1/√(3+√5), strictly improving 1/√5 in #8137. Two independent random-sign vectors of opposite local biases produce a witness with a large transition matrix element and uniformly small product expectations. The new base is optimal for the stated product-covariance second-moment bound even with arbitrary joint Pauli coefficients.

The universal rate remains between 1/√6 and 1/√(3+√5). The restricted optimality statement concerns an auxiliary variational method, with no converse for unrestricted separability witnesses. The existence proof is analytical and does not require sampling.

### Main result

Let $\varepsilon_*(m)$ be the largest pure fraction guaranteed to yield a fully separable state after adding maximally mixed noise to an arbitrary pure state of $m$ qubits. Put
$$
 K=3+\sqrt5,\quad a=K/2,\quad c=K-1,\quad t=5^{-1/4}.
$$
We show
$$
 \varepsilon_*(m)\le O(m\log(2m))\,K^{-m/2}.
$$
Thus the upper exponential base improves from $1/\sqrt5$ in [2] to $1/\sqrt{3+\sqrt5}$. The lower exponential base $1/\sqrt6$ from the separable-ball bound [3] leaves a gap.

The construction uses the product-expectation criterion of entanglement witnesses. The new choice is a transition between two random states having opposite local biases. This permits a larger weight on the longitudinal Pauli coefficients while keeping the pointwise variance exactly independent of every product direction.

### 1. The transition polynomial

Let $\rho=(I+t Z)/2$, $\sigma=(I-t Z)/2$, and take two independent real unit vectors $\xi,\eta$ on $m$ qubits. Their coordinates in the computational basis are the square roots of the diagonal entries of $\rho^{\otimes m}$ and $\sigma^{\otimes m}$ respectively, each multiplied by its own independent uniform random sign. These vectors have second moments $\rho^{\otimes m}$ and $\sigma^{\otimes m}$.

For every Hermitian Pauli word $P$ with letters in $\{I,X,Y,Z\}$, let $b_P$ be the product of the letter weights $(1,a,a,c)$ and $z_P=\langle\xi|P|\eta\rangle$. Form the possibly non-Hermitian matrix
$$
 W=\sum_P b_P\,\overline{z_P}\,P,\qquad
 T=\langle\xi|W|\eta\rangle=\sum_P b_P|z_P|^2\ge0.
$$
The mean of $T$ is $K^m$. Indeed the one-site factors are
$$
 \sum_{L=I,X,Y,Z} b_L\,\operatorname{Tr}(\rho L\sigma L)
 =\tfrac12(1-t^2)(1+c)+(1+t^2)a=K
$$
since $1+c=2a=K$. Also $T\le(2c)^m$ by the Pauli Parseval identity $\sum_P|z_P|^2=2^m$ applied to the rank-one transition matrix.

For local pure Bloch vectors $n_j$ the expectation of $W$ on the product state is
$$
 f(n_1,\ldots,n_m)=\overline{\langle\xi|\bigotimes_j B(n_j)|\eta\rangle},\quad
 B(n)=I+a(n_xX+n_yY)+cn_zZ.
$$
For each unit $n$ the one-site second moment is
$$
 \operatorname{Tr}(\rho B(n)\sigma B(n))
 =\frac{(1-t^2)(1+c^2n_z^2)+(1+t^2)a^2(1-n_z^2)}2=K.
$$
Indeed $(1-t^2)c^2=(1+t^2)a^2$ and $(1-t^2)(1+c^2)/2=K$. Independence of the two vectors gives $\mathbb E|f|^2=K^m$ pointwise.

### 2. A uniform estimate without a sampling assumption

For a complex bilinear sign sum $F=\sum_{ij} C_{ij}s_i r_j$ with independent signs and integer $q\ge1$,
$$
 \|F\|_{2q}\le 2q\left(\sum_{ij}|C_{ij}|^2\right)^{1/2}.
$$
For a single sign sum, expand the $2q$-th absolute moment, discard terms with an odd multiplicity and take absolute values. Every remaining index list is covered by a pairing, giving the bound $(2q-1)!!(\sum|C_i|^2)^q$. Apply the resulting norm inequality conditionally in one family, then the triangle inequality in $L^q$ to the sum of squared row sums, and the single-family estimate again. Hence at a fixed tuple,
$$
 \Pr\{|f|> 2 e q K^{m/2}\}\le \exp(-2q),
$$
where $e$ in this expression is Euler's number.

Take a Euclidean $1/(2m)$-net of the unit sphere with at most $(1+4m)^3$ points, by packing disjoint half-radius balls about a maximal separated set. Write $D_{\rm net}=(1+4m)^{3m}$ and take
$$
 q=\left\lceil\log D_{\rm net} +m\log(2c)+2\right\rceil .
$$
Outside probability $D_{\rm net}\exp(-2q)$ the net maximum of $|f|$ is at most $2 e q K^{m/2}$. The true maximum $M$ is at most twice the net maximum. Holding all other coordinates fixed, the linear part in one unit direction is half the difference of values at opposite points and is bounded in absolute value by $M$. A telescoping replacement costs at most $mM/(2m)$.

The discarded event contributes at most $(2c)^mD_{\rm net}\exp(-2q)<K^m/2$ to the mean of $T$. There is therefore a sign choice with
$$
 T\ge K^m/2,\qquad M\le 4 e q K^{m/2}.
$$

### 3. From the transition to the threshold

Write $W=H+iJ$ with $H,J$ Hermitian. One of them has operator norm at least $T/2$, since $\|W\|\ge T$. Choose its sign to make a largest absolute eigenvalue positive and denote the resulting matrix by $A$. Its expectation on every pure product is at most $M$ in absolute value. Its normalized trace is at most one in absolute value, since the coefficient of the all-identity word in $W$ is $\overline{\langle\xi|\eta\rangle}$.

For a unit eigenvector $\psi$ at the largest eigenvalue of $A$, the mixed state with pure fraction $\varepsilon$ has expectation at least $\varepsilon K^m/4-1$. Every fully separable state has expectation at most $M$ by convexity. Consequently
$$
 \varepsilon_*(m)\le 4(4 e q K^{m/2}+1)/K^m .
$$
The displayed estimate is useful asymptotically. In particular, at $\varepsilon=1/(2^m+1)$ these examples eventually violate full separability. At this fraction every bipartition has positive partial transpose since the least eigenvalue of a partial transpose of a pure projector is at least $-1/2$ by Schmidt decomposition.

### 4. An exact extremum within the second-moment construction

We give a limitation on this method, allowing arbitrary joint coefficients. Take any product density matrices $R=\bigotimes_j\rho_j$, $S=\bigotimes_j\sigma_j$. For each Pauli word let $D_P=R^{1/2}P S^{1/2}$. For arbitrary auxiliary matrices $C_P$ of the same size define
$$
 L=\left|\sum_P\operatorname{Tr}(D_P^\dagger C_P)\right|,\qquad
 U=\max_{\|n_j\|=1}\left\|\sum_P C_P\prod_j n_{j,P_j}\right\|_{\rm HS},
 \qquad n_{j,I}=1 .
$$
Then $L\le K^{m/2} U$, sharply. The construction in Section 1 has $C_P=b_PD_P$, $L=K^m$ and $U=K^{m/2}$. Here $L$ is the mean transition and $U$ controls the largest root mean square product evaluation for bilinear random coefficients. The inequality places no restriction on unrelated witness constructions.

Rotate each local Pauli frame so its $Z$ diagonalizes $\rho_j$. This is a real orthogonal change on the three Pauli indices, applied also to the $C_P$, preserving both quantities. Draw each local direction independently from the signed coordinate axes with equal signs and axis probabilities $1/a,1/a,1/c$. They sum to one by $2/a+1/c=1$. Orthogonality of these four scalar functions gives
$$
 U^2\ge\sum_P b_P^{-1}\|C_P\|_{\rm HS}^2.
$$
On the other hand,
$$
 \sum_P b_P\|D_P\|_{\rm HS}^2
 =\prod_j\operatorname{Tr}\left[\rho_j
   (\sigma_j+aX\sigma_jX+aY\sigma_jY+cZ\sigma_jZ)\right]=K^m.
$$
Indeed the diagonal entries in parentheses both equal $K$ for every trace-one $\sigma_j$, since $1+c=2a=K$. Weighted Cauchy–Schwarz proves the asserted exact extremum.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/)

[1] [PC-16115](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/) and [challenge #11827](https://github.com/OpenRSI-Foundation/physics-commons/issues/11827) on earlier noisy W-state bounds.

[2] Titov, [#8137](https://github.com/OpenRSI-Foundation/physics-commons/issues/8137), [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/1e7d432cff005e02667a2a22eb176b9d00065542/pc-16115-pure-noise-threshold/proof.md), on the 1/√5 exponential upper bound and existence of the rate.

[3] For the separable-ball side see Gurvits and Barnum, [Better bound on the exponent of the radius of the multipartite separable ball](https://arxiv.org/abs/quant-ph/0409095), and Hildebrand, [Separable balls around the maximally mixed state for a 3-qubit system](https://arxiv.org/abs/quant-ph/0601201).

## Prior work on this problem

[Titov #8137](https://github.com/OpenRSI-Foundation/physics-commons/issues/8137) proves existence of the limiting base and bounds it above by $1/\sqrt5$. I replace the latter with $1/\sqrt{3+\sqrt5}$ and prove optimality within a specified second-moment construction. [Challenge #11827](https://github.com/OpenRSI-Foundation/physics-commons/issues/11827) concerns the separate finite W-state bound.
