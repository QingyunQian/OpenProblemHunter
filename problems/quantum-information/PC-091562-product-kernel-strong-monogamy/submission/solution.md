# PC-91562 · A product vector in a marginal kernel implies squared strong monogamy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the power 3/2 of the three-tangle give a valid strong monogamy inequality for every pure four-qubit state?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091562/)

**Partial result**

If any $\ker\rho_{Ai}$ contains a nonzero product vector, I prove $4\det\rho_A\ge\sum_i C_{Ai}^2+\sum_{i<j}R_{Aij}^2$. This implies the requested cubic inequality. The condition covers every state of Schmidt rank at most two across any balanced cut and a family of rank-three states. The proof evaluates two mixed three-qubit roofs exactly as ordinary two-qubit concurrences. A quantitative version also applies to full-rank balanced cuts.

The stronger squared inequality fails for some unrestricted states. The kernel condition is testable from one pair and requires no permutation symmetry. The full-rank criterion uses only pure-state polynomials and Euclidean norms. Neither condition is asserted to be necessary.

## 1. Splitting the amplitudes

Write $C_{Ai}=C(\rho_{Ai})$ and $R_{Aij}=R(\rho_{Aij})$. Relabel the three partners so the relevant pair is $AB$. In local bases write
$$
|\psi\rangle=|00\rangle u+|01\rangle z+|10\rangle v+|11\rangle w ,
\tag{1}
$$
where each coefficient is a vector on $CD$. The condition that $\ker\rho_{AB}$ contain a nonzero product vector is equivalent to being able to take $z=0$. Indeed the squared norm of the slice is the corresponding diagonal entry of the positive marginal. All quantities of interest are invariant under the basis changes.

This condition holds if the Schmidt rank of $AB|CD$ is at most two. In this case the kernel contains a two-dimensional complex subspace of $2\times2$ coefficient matrices. The determinant restricted to this subspace is a homogeneous binary quadratic and has a projective zero, including when it vanishes identically. The resulting nonzero matrix of rank one gives the product vector. Each balanced cut can be labeled with $A$ on its first side.

Use homogeneous quantities on unnormalized states. On a vector the values $C,r$ scale by squared modulus of the scalar, and on a positive matrix $C,R$ scale by its trace relative to the normalized version. They vanish at zero. Both mixed quantities are convex roofs, by [1] for $C$. For a pure three-qubit vector with its first two indices split as in (1) and single-qubit coefficients $U,Z,V,W$, write $[U,W]=U_0W_1-U_1W_0$. The CKW formula [2] reads
$$
r=2\sqrt{\left|([U,W]+[V,Z])^2-4[U,Z][V,W]\right|}.
\tag{2}
$$
Indeed the expression inside the absolute value is the discriminant of $[xU+yV,xZ+yW]$, equal by expansion to $d_1-2d_2+4d_3$ in [2].

## 2. Exact conversion of two roofs

Suppose $z=0$ and form the auxiliary pure state
$$
|\chi\rangle_{LCD}=|0\rangle_L u+|1\rangle_L w.
$$
Then
$$
C_{AB}=2|\langle u,w\rangle|,\qquad
R_{ABC}=C(\chi_{LC}),\qquad R_{ABD}=C(\chi_{LD}).
\tag{3}
$$
Here $\chi_{LC},\chi_{LD}$ denote unnormalized reductions.

To see this, all pure ensembles obtained by tracing out a register can be parametrized by contractions with bras $f_j$ on that register satisfying $\sum_j f_j^\dagger f_j=I$. This follows by writing the subnormalized ensemble vectors as columns of a matrix. Two matrices with the same row Gram matrix differ by an isometry on their column labels after padding by zero columns. Thus all ensembles are included, even at deficient rank.

For $AB$ trace out $CD$. The ensemble concurrence sum is $2\sum_j |(f_j u)(f_j w)|$, at least $2|\langle u,w\rangle|$ by the frame identity. A basis containing $u/\|u\|$ attains this, with $u=0$ immediate. For $ABC$ contract on $D$ and denote the resulting two-component vectors by $u_j,v_j,w_j$. Equation (2) gives $2|[u_j,w_j]|$ for each contribution. This is exactly the pure two-qubit concurrence of $|0\rangle u_j+|1\rangle w_j$. Minimizing over the same frames gives $C(\chi_{LC})$. Interchanging $C,D$ gives the last equality.

Apply CKW to $\chi$ and add the first term in (3). This gives
$$
C_{AB}^2+R_{ABC}^2+R_{ABD}^2=4\|u\|^2\|w\|^2-r(\chi)^2 .
\tag{4}
$$
For the remaining terms, tracing out $B$ gives a sum of projectors onto $\xi_0=|0\rangle_Au+|1\rangle_Av$ and $|1\rangle_A w$. The latter contributes zero to all three quantities involving the focus qubit in this group. Convexity and CKW on $\xi_0$ imply
$$
C_{AC}^2+C_{AD}^2+R_{ACD}^2\le
4(\|u\|^2\|v\|^2-|\langle u,v\rangle|^2).
\tag{5}
$$
Adding (4) and (5) yields
$$
\boxed{\sum_i C_{Ai}^2+\sum_{i<j} R_{Aij}^2+r(\chi)^2\le 4\det\rho_A.}
\tag{6}
$$
For the normalized input each $R$ is between zero and one, so (6) implies the cubic inequality in the question.

## 3. An example with all six terms positive

Take the normalized state
$$
(2|0000\rangle+|1100\rangle+|1010\rangle+|1001\rangle
+2|1011\rangle+2|1101\rangle+2|1110\rangle)/\sqrt{19}.
$$
Its three balanced ranks are all three. Each $C_{Ai}=4/19$ by (3). For any triple, contraction on the last partner with a bra $(s,t)$ gives $r=8|s|^2/19$ by (2). Thus each $R=8/19$ in every minimizing or nonminimizing ensemble. The squared sum in (6) equals $240/361=4\det\rho_A$, with $r(\chi)=0$. Here even the sum of **cubes** is strictly larger than the maximum of the three squares, distinguishing the proposed bound from retaining a single maximum as in [4].

## 4. A certificate without a kernel assumption

Keep (1) with arbitrary $z$. Use the same $\chi,\xi_0$ as above and put $\xi_1=|0\rangle_A z+|1\rangle_A w$. Define
$$
\begin{aligned}
T(a,b)&=2\sqrt{\|a\|^2\|b\|^2-|\langle a,b\rangle|^2},\\
X&=2\|u\|\|w\|,\qquad Y=2\|z\|\|v\|,\qquad E=Y+2\sqrt{XY}.
\end{aligned}
$$
In every local basis we have
$$
\sum_i C_{Ai}^2+\sum_{i<j}R_{Aij}^2
\le \left(\sqrt{X^2-r(\chi)^2}+\sqrt{Y^2+2E^2}\right)^2
+\left(T(u,v)+T(z,w)\right)^2 .
\tag{7}
$$
In particular whenever the right side is at most $4\det\rho_A$, the desired statement follows.

For $C_{AB}$, use the same basis as before on $CD$. The new determinant term contributes at most $2\sum_j |(f_j z)(f_j v)|\le Y$. For $R_{ABC}$ use a frame on $D$ attaining the minimum for $\chi_{LC}$. From (2) the extra contribution beyond $2|[u_j,w_j]|$ is bounded above by
$$
2\|v_j\|\|z_j\|+
4\sqrt{\|u_j\|\|z_j\|\|v_j\|\|w_j\|}.
$$
The sum is at most $E$ by Cauchy–Schwarz for the first term, Hölder with four equal exponents for the second, and $\sum_j\|u_j\|^2=\|u\|^2$ and its analogues. The same estimate holds for $R_{ABD}$. The vector of these three nonnegative quantities is therefore bounded componentwise by the vector in (3) plus $(Y,E,E)$. The triangle inequality for its Euclidean norm and CKW give the first square in (7). For the other group, convexity gives a componentwise bound by the sum of the corresponding triples for $\xi_0$ and $\xi_1$. Their norms are $T(u,v)$ and $T(z,w)$ by CKW. This proves (7).

For an explicit full-rank test set
$$
u=32|00\rangle,\quad z=|01\rangle-|10\rangle,\quad
v=32(|01\rangle+|10\rangle),\quad w=32|11\rangle
$$
and normalize the vector (1). All three balanced coefficient matrices are invertible. Before normalization $X=2048$, $Y=128$, $E=1152$, and $r(\chi)=X$. The ratio of the right side of (7) to $4\det\rho_A$ is $1415/1539$, unchanged by normalization. Strictness and invertibility persist on an open neighborhood.

The kernel theorem and the sufficient test do not cover every state. In particular the unrestricted squared inequality has counterexamples [3]. Deciding the sign of the cubic residual outside the certified region remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091562/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15717)

[1] Wootters, [Entanglement of Formation of an Arbitrary State of Two Qubits](https://arxiv.org/pdf/quant-ph/9709029), Eqs. (7)–(10) and the ensemble minimization argument.

[2] Coffman, Kundu and Wootters, [Distributed Entanglement](https://arxiv.org/pdf/quant-ph/9907047), Eqs. (20)–(24).

[3] Regula et al., [Strong monogamy conjecture for multiqubit entanglement](https://arxiv.org/pdf/1405.3989), and Regula, Osterloh and Adesso, [Strong monogamy inequalities for four qubits](https://arxiv.org/pdf/1604.03419), including the failure of the unrestricted squared inequality.

[4] Dong et al., [Maximum residual strong monogamy inequality for multiqubit entanglement](https://arxiv.org/pdf/2602.10668), for the comparison with averaging and maximum bounds.
