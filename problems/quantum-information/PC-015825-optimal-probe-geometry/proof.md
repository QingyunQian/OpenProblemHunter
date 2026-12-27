# Which pure probe geometries attain the subquadratic certification bound?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## PC-015825 · the equality case

Use $d\ge3$ and $N<d^2$. Write $\mathbb E$ for averaging over the $N$ probes, with equal weights as in the problem, or more generally any strictly positive weights. Put $P=|\psi\rangle\langle\psi|$, $S=\mathbb E P$, and
$$ F(X)=\mathbb E\,[P\operatorname{Tr}(PX)],\qquad Q(X)=XS-F(X).$$
The minimum eigenvalue of $Q$ on traceless matrices in the Hilbert–Schmidt inner product is the variance gap $\mu$. It controls the leading process-infidelity coefficient $1/(d\mu)$ under the mean-loss promise.

[Jiang Han, #7197](https://github.com/OpenRSI-Foundation/physics-commons/issues/7197) proved $\mu\le(d-1)/d^2$ and constructed optimal probes for several no-ETF pairs including $(3,8)$ and $(d,d^2-1)$ for prime powers $d\ge3$. The classification of optimizers remained open. Here we characterize equality by an orthogonal decomposition and local moment conditions. The decomposition is canonical and gives a complete two-case description at $(3,8)$. In particular not every maximizer there is flat in a common basis.

### Theorem

Equality $\mu=(d-1)/d^2$ holds exactly for the following geometries. There is an orthogonal direct sum $\mathbb C^d=\bigoplus_{a=1}^b V_a$ with dimensions $r_a$ and $b\ge d^2-N+1$. In bases adapted to it, the probes satisfy these rules.

1. Each probe has the form $\psi=\bigoplus_a\sqrt{r_a/d}\,u_a$ with each $u_a$ unit, and $\mathbb E P=I/d$.
2. For the coordinates $i,j$ belonging to different blocks, the functions $d\,\overline{\psi_i}\psi_j$ over the probe list form an orthonormal family in the weighted complex $L^2$ inner product. They are orthogonal to every function $\overline{\psi_k}\psi_l$ with $k,l$ in a common block.
3. In each block, for every nonzero traceless matrix $X$ on $V_a$,
   $$0<\mathbb E\,|\langle u_a|X|u_a\rangle|^2\le \|X\|_F^2/r_a^2.$$

The blocks are the joint eigenspaces of the space of all matrices annihilated by the probe measurements,
$$K=\{X:\operatorname{Tr}(PX)=0\text{ at every probe}\}.$$
In fact $\mathbb C I+K$ is the algebra of all matrices scalar on each block. In the fully split case $b=d$ the rules become the projective toric second-moment conditions. The theorem characterizes all optimizers whenever the stated upper bound is attained. It does not supply the optimum when that bound is unattainable, in particular for $(3,5)$.

## 1. Equality forces a maximally mixed mean

Here are details of the equality step using the weights of [Han's proof, Theorem 1](https://github.com/minalinsky0912/pc-15825-probe-geometry/blob/74ae6db27a6476948126b4b7217764679e4e36e6/README.md). Since $N<d^2$ choose a nonzero Hermitian $H\in K$ with eigenvalues $h_i$ in its eigenbasis. For each probe let $p_i=|\psi_i|^2$. Then $\sum h_i p_i=0$ and the Rayleigh quotient of $Q$ at the matrix unit $E_{ij}$ for $i\ne j$ is $\mathbb E p_j(1-p_i)$.

Let $t=\sum h_i$, $\lambda=-(d-1)t/[d(d-2)]$, $u_i=h_i+\lambda$, $s_i=\operatorname{sign}u_i$. If the signs differ, put
$$c_{ij}=(1-s_i s_j)((d-1)|u_i|+|u_j|).$$
These nonnegative weights vanish on the diagonal. Expanding, using $\sum u_i p_i=\lambda$ and $(d-1)\sum u_i=d\lambda$, gives
$$\sum c_{ij}p_j(1-p_i)=(d-1)\sum|u_i|-\lambda\sum s_i
=\frac{d-1}{d^2}\sum c_{ij}.$$
The sum of weights is positive. Thus at equality every $E_{ij}$ with positive weight is a minimum eigenvector of $Q$ on the traceless space. This is also a full eigenvector because $Q$ is self-adjoint and $Q(I)=0$. The reverse unit $E_{ji}$ has positive weight too. Taking adjoints in $Q(E_{ji})=\mu E_{ji}$ and comparing to $Q(E_{ij})=\mu E_{ij}$ gives $[S,E_{ij}]=0$. All pairs with different signs occur, giving a connected graph, so $S=I/d$.

For completeness the remaining sign case cannot attain equality. All zero signs would force $H=0$. Otherwise change sign to make all $u_i>0$. Then $t<0$, $\lambda=(d-1)\sum u_i/d$, and at most one $h_k$ can be nonnegative. Such an index must exist by $\sum h_i p_i=0$. If $h_k=0$ all rays coincide and the gap vanishes. Otherwise rescale $H$ to $h_k=1$. With $c_{kj}=(d-2)-2(d-1)h_j$ for $j\ne k$ and other weights zero, the weighted sum equals $(1-p_k)(d-2+dp_k)\le(d-1)^2/d$, whereas the total weight is $(d-1)(d-2t)>d(d-1)$. This gives a strict inequality.

## 2. A positive residual and its commutant

With this mean, equality implies $F\preceq d^{-2}\mathrm{Id}$ on traceless matrices. On the whole matrix space form the positive semidefinite operator
$$R(X)=X+\frac{d-1}{d}\operatorname{Tr}(X)I-d^2 F(X).$$
It annihilates $I$. The map preserves Hermiticity, so it has a spectral expansion
$$R(X)=\sum_j H_j\operatorname{Tr}(H_j X)$$
with traceless Hermitian $H_j$, absorbing the positive square roots of eigenvalues. Consider also $\Lambda(X)=\sum_j H_j X H_j$. Reordering matrix entries gives
$$\Lambda(X)=\operatorname{Tr}(X)I+\frac{d-1}{d}X-d^2 F(X)
=R(X)+\frac{\operatorname{Tr}(X)I-X}{d}.$$
Indeed the reordering sends a map $X\mapsto H\operatorname{Tr}(HX)$ to $X\mapsto H X H$, interchanges the identity map and $X\mapsto\operatorname{Tr}(X)I$, and fixes $F$ since $PXP=P\operatorname{Tr}(PX)$.

In particular $\sum H_j^2=(d-1)I/d$. For all $X$ the identity
$$\tfrac12\sum_j\|[H_j,X]\|_F^2=\left\langle X,\big((d-1)\mathrm{Id}/d-\Lambda\big)(X)\right\rangle$$
follows by expansion. For traceless $X$ the right side equals $d^2\langle X,F(X)\rangle$. Hence the common commutant of the $H_j$ is precisely $\mathbb C I+K$ because $K=\ker F$ and every member of $K$ is traceless. For each $X\in K$, $R(X)=X$, so $X$ belongs to the span of the $H_j$ as well. Consequently $\mathbb C I+K$ is an **abelian unital star algebra**.

Simultaneous diagonalization of this algebra gives the claimed blocks. Its minimal projections are their identity projections, since a generic Hermitian element separates the distinct joint eigenvalue lists and polynomial interpolation gives each projection. Therefore $\dim K=b-1\ge d^2-N$. For each block projection $\Pi_a$, $\Pi_a-r_a I/d\in K$, giving the fixed norms of rule 1. Every $H_j$ is block diagonal and $R$ thus annihilates all off-block matrix units. Each such unit is an eigenvector of $F$ of eigenvalue $1/d^2$. This proves rule 2. Rule 3 follows by testing $F$ on a traceless matrix in a single block and using the description of its kernel.

## 3. Sufficiency and uniqueness

Under the three rules, scalar-on-block traceless matrices belong to $K$. The off-block units have eigenvalue $1/d^2$ for $F$. Distinct traceless diagonal-block spaces are mutually orthogonal for the $F$ form as well. Indeed for $i,j$ in one block and $k,l$ in another, rule 2 applied to the cross units gives
$$\mathbb E[\psi_i\overline{\psi_j}\overline{\psi_k}\psi_l]=\delta_{ij}\delta_{kl}/d^2.$$
Thus the joint covariance of the two trace-free blocks vanishes. The form on the remaining single-block summands is positive definite and bounded by $1/d^2$ by rule 3 and the norm weights. The kernel is exactly the traceless part of the block-scalar algebra, proving uniqueness and sufficiency. At least two blocks occur, so the top eigenvalue on the traceless space is attained on a cross unit.

## 4. Complete alternatives at three dimensions and eight probes

Here $b=3$ or $2$. In the first case all coordinates have modulus $1/\sqrt3$ in a common basis and the six ordered phase differences are orthonormal and centered. This includes the cyclic construction in #7197.

In the second case choose the phase so $\psi=(\sqrt{2/3}\,u,1/\sqrt3)$ for a unit qubit spinor $u$. Write $x=(u^\dagger X u,u^\dagger Y u,u^\dagger Z u)$ for its Bloch vector with the Pauli matrices. Equivalently the conditions are
$$
\mathbb E u=0,\quad \mathbb E x=0,\quad \mathbb E uu^T=0,\quad
\mathbb E ux^T=0,\qquad 0\prec\mathbb E xx^T\preceq I_3/2.
$$
Indeed the four cross functions are $\sqrt2$ times the components of $u$ and their conjugates. The qubit traceless basis is the Pauli triple divided by $\sqrt2$. This gives the displayed tests directly including the factor $1/2$.

For an explicit example take a qubit with Bloch vector $(1,1,1)/\sqrt3$ and take the eight spinors obtained by applying $\{\pm I,\pm iX,\pm iY,\pm iZ\}$. All eight are distinct, including opposite spinors because the last coordinate is fixed. Pairing signs kills terms odd in $u$. The four Bloch directions form a tetrahedron, with zero mean and second moment $I_3/3$. The average of $uu^T$ vanishes because a symmetric matrix invariant under congruences by both $iZ$ and $iX$ has zero diagonal and zero off-diagonal respectively. These probes are optimal with $\mu=2/9$. Their projectors span dimension eight, whereas the completely split optimizers have span dimension seven. No global choice of orthonormal basis makes this second example flat.
