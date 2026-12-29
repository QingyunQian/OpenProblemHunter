# Balanced XYZ products with distance approaching the square root

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result on [PC-90195](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001).** For every fixed $\epsilon>0$ there are binary XYZ product codes with bounded input row and column weights, with all six input dimensions of order $N^{1/3}$, and with

$$
N=656 S^6,\qquad K=16 S^6,\qquad
D=\Omega_\epsilon(N^{1/2-\epsilon}).
$$

Here $S=16r\,2^r$ for every sufficiently large integer $r$. The rate is exactly $1/41$. The degree bound can depend on $\epsilon$. The target $D=\Omega(N^{2/3})$ remains open. In fact the family below has an upper bound $O(N^{2/3}/\log^2 N)$.

[Zhang and Cui, #2423](https://github.com/OpenRSI-Foundation/physics-commons/issues/2423) obtained exponent $4/9-\epsilon$ for balanced axes. We use their [quotient tests, polynomial inverses, ball argument and socket graphs](https://github.com/DelicateNorman/pc-90195/blob/0ab93f3e339882b1e52479d2c93bbeeae5ffd73b/submission/proof.md), with proofs included for clarity. The key change is to arrange that **two** quotient tests detect all logical classes. This lets one graph serve only as a fast test in both estimates. A sparse symmetric matrix of logarithmic order separates the spectra without increasing the maximum degree by more than a constant factor. Section 7 explains why unequal axes require a separate comparison.

## 1. Two tests under spectral separation

Use the convention of [Leverrier, Apers and Vuillot, §3](https://arxiv.org/abs/2011.09746). Let $V_i$ be the binary coordinate space on the bit and check sites of $H_i$ and let

$$
A_i=\begin{pmatrix}0&H_i^\mathsf T\\H_i&0\end{pmatrix}.
$$

On $V_1\otimes V_2\otimes V_3$ we use $A_i$ for its extension acting in factor $i$. Even check parity indexes physical qubits and odd parity indexes generators. The three edges out of a generator, grouped by direction, apply $X,Y,Z$ respectively. Write $x_i$ for an error's anticommutation indicator with the Pauli assigned to direction $i$ on each even site. The union of the three supports has size equal to the Pauli weight. Commuting errors satisfy

$$
x_1+x_2+x_3=0,\qquad A_1 x_1+A_2 x_2+A_3 x_3=0.
\tag{1}
$$

Generator products have $x_i=(A_j+A_k)w$ for the complementary pair $j,k$ and a common odd vector $w$. In particular, setting $P=A_1+A_3$, $Q=A_2+A_3$, equation (1) gives $P x_1=Q x_2$ and generator products have $(x_1,x_2)=(Qw,Pw)$.

For each $i$ write $q_i$ for the image of $x_i$ in

$$
V_i\otimes W_{jk},\qquad W_{jk}=(V_j\otimes V_k)/\operatorname{im}(A_j+A_k).
$$

The common action of $A_j,A_k$ on this quotient is denoted by $T$. Equation (1) implies $(A_i+T)q_i=0$.

**Lemma 1.** Suppose $V_3=\ker A_3\oplus\operatorname{im} A_3$ and $A_1,A_3$ have no common nonzero eigenvalue over $\overline{\mathbb F}_2$. A commuting error is a generator product if and only if $q_1=q_2=0$.

**Proof.** Generator products pass both zero tests. For the converse, ignore parity temporarily and split factor 3 according to the displayed sum. The tests split as well. On the image summand $P$ is invertible, since triangularization over the algebraic closure gives diagonal entries equal to sums of different eigenvalues. Take $w=P^{-1}x_2$ there. Commutation with $Q$ gives $Qw=x_1$.

On the kernel summand the tests give $x_1=A_2 u$ and $x_2=A_1 v$. Then $A_1 A_2(u+v)=0$. Since the two maps act on separate factors, $\ker(A_1A_2)=\ker A_1+\ker A_2$, as seen by choosing a complement to each kernel. Write $u+v=u_1+u_2$ with $A_i u_i=0$. Take $w=u+u_2=v+u_1$. This proves both required equations. In the total solution retaining only the odd part of $w$ still gives all the prescribed even components, since $P,Q$ reverse parity. $\square$

We will use the following further consequence. If $H_1,H_2,H_3$ all have full row rank under the hypotheses of Lemma 1, the generator map is injective on odd sites. Indeed a relation satisfies $Pw=Qw=0$. It vanishes on the image summand, and on the kernel summand it belongs to $\ker A_1\otimes\ker A_2\otimes\ker A_3$. All three kernels are supported on bits, so this tensor product has even parity. Thus $K=N-M=\prod_i(n_i-m_i)$ for $M$ generator indices.

## 2. Two elementary tools from the polynomial method

Call a matrix $A$ recoverable with parameters $(s,h)$ if for every allowed coordinate set $U$ of size at most $s$ there is a polynomial matrix $L_U(t)$ over $\mathbb F_2$ of degree less than $h$ with

$$
L_U(t)(A+tI)\iota_U=I_U .
\tag{2}
$$

Here $\iota_U$ includes the coordinate subspace in the full space. The formal polynomial identity allows substitution of any operator acting in an auxiliary factor.

**Recovery from a graph.** Suppose that in each nonempty set of at most $s$ vertices, all except at most a fraction $1/b$ have a neighbor outside the set adjacent to just that one member, with $b>1$. Replace each vertex by a block of any common size, and each edge by an invertible binary block in one direction and its transpose in the other. The resulting adjacency is recoverable with

$$
h=1+\lceil\log_b s\rceil .
$$

Indeed enlarge the support to whole blocks at the at most $s$ vertices touched. For unknown $z$ supported there, read $(A+tI)z$ at the private outside neighbors. Their own unknowns vanish and the incident block can be inverted. Remove all recovered vertices and subtract their contributions from the data. Each successive round increases polynomial degree by at most one. The remaining set shrinks by a factor at least $b$, so this terminates in at most $h$ rounds. Restrict the result to the original coordinates. This argument charges a single supported binary coordinate as a whole vertex, so the threshold is $s$ even when blocks grow with the family.

Write $C\boxplus B=C\otimes I+I\otimes B$. If $B$ has parameters $(s,h)$, then $C\boxplus B$ has the same parameters. Project an allowed support to the $B$ coordinate, use (2) with $tI+C$ in place of $t$, then restrict back.

**Distance estimate.** Suppose $q_i\ne0$ and $A_i=C\boxplus B$, allowing $B$ of order one and equal to zero. Let $C$ have row weight at most $\Delta$ and recovery parameters $(s_0,h_0)$. Let $A_j,A_k$ have parameters $(s_j,h_j),(s_k,h_k)$. For symmetric adjacencies, the error weight obeys

$$
|x|\ \ge\ \frac{s_0\min(s_j,s_k)}{(1+\Delta)^{h_j+h_k+1}} .
\tag{3}
$$

To see this, view $q_i$ as indexed by vertices of $C$. It is nonzero at more than $s_0$ vertices by (2) applied to $(C+B+T)q_i=0$. Fix any such vertex $v$ and write $R=h_j+h_k+1$. If the radius $R$ ball around $v$ contains at most $\min(s_j,s_k)$ error sites over all other coordinates, project their union onto the two test axes to obtain allowed sets $U_j,U_k$. Define

$$
F_a(t)=I+(A_a+tI)\iota_{U_a}L_{U_a}(t)\qquad (a=j,k).
$$

For an empty set take $F_a=I$. Then $F_a(t)(A_a+tI)\iota_{U_a}=0$ and $\deg F_a\le h_a$. For $X(t)=F_j(t)F_k(t)x_i$, projection to $V_i\otimes W_{jk}$ followed by evaluation at $t=T$ returns $q_i$, since each added term is a multiple of $A_j+tI$ or $A_k+tI$.

Throughout the ball,

$$
t X(t)=(C+B) X(t).
$$

Indeed apply $F_jF_k$ to $(A_i+A_k)x_i=(A_j+A_k)x_j$ from (1). On the inputs at each such center the maps $A_j,A_k$ can be replaced by $t$ after applying the corresponding $F$. The maps $F$ commute with $C+B$. It follows that $t^R X_v(t)=((C+B)^R X(t))_v$ using only equations at distance less than $R$. The right side has degree less than $R$, so $X_v(t)=0$, contradicting the nonzero projection. Thus each detected center has more than $\min(s_j,s_k)$ error sites above its ball. Each site belongs to at most $(1+\Delta)^R$ such balls. This proves (3).

## 3. Binary rectangular graphs with nonsingular check Gram matrix

For each fixed integer $d>5$ and every sufficiently large integer $u$ we construct a bit/check adjacency $G_d(u)$ with $4u$ bits and $2u$ checks. Its maximum degree is at most $4d$. Its check matrix $H$ satisfies $HH^\mathsf T$ invertible. Its recovery parameters are

$$
s_d(u)=\lfloor\alpha_d u\rfloor,\qquad
h_d(u)=1+\lceil\log_{d/5} s_d(u)\rceil
\tag{4}
$$

for a constant $\alpha_d>0$.

Start with a uniform matching of sockets at $2u$ left and $u$ right vertices, with degrees $d$ and $2d$. Consider $v\le u/2$ vertices on one side and expose their sockets. At each step the conditional probability of hitting a previously reached opposite vertex is at most $4dv/u$, since at most $2dv$ vertices have been hit, each with at most $2d$ sockets, and at least $du$ sockets remain available. A union bound on the probability of $2v$ or more repeated hits among any $v$ vertices on that side is

$$
\binom{2u}{v}\binom{2dv}{2v}(4dv/u)^{2v}
\le (C_d v/u)^v
$$

for some fixed $C_d$. Take $\alpha_d<\min(1/2,1/(2C_d))$. Summing over $v\le\alpha_d u$ and both sides gives $o(1)$ by domination by $2^{-v}$ on each side. For any mixed set of the allowed size, fewer than four times its size in sockets go to nonsingleton hits, since a group of multiplicity $a\ge2$ costs $a-1$ repeated hits. At most its size in additional singleton hits land inside the set. Thus all except at most $5/d$ of the vertices, as a fraction of the set, have private outside neighbors.

Collapse parallel edges to a single edge, retaining all adjacencies. The private neighbors remain private. There is a matching covering all right vertices, since counting the original sockets gives at least $2v$ left neighbors of every $v$ right vertices. Put an independent variable at each edge of the right-by-left matrix $U$. By Cauchy–Binet in characteristic two,

$$
\det(UU^\mathsf T)=\sum_{|J|=u}\det(U_{:,J})^2.
$$

Each full matching yields a distinct squared monomial, so this polynomial is nonzero. The individual degrees are at most two. It cannot vanish on the entire grid of the three nonzero elements of $\mathbb F_4$ in each variable, by univariate interpolation successively in the variables. Choose nonzero weights giving an invertible Gram matrix.

Use the field representation $1\mapsto I_2$, $\omega\mapsto\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$, with $\omega^2+\omega+1=0$. Every represented element is symmetric. Hence replacing scalar entries by these blocks respects transpose and multiplication, and gives $HH^\mathsf T$ invertible over $\mathbb F_2$. All edge blocks are invertible, so Section 2 proves (4). If $H$ is further tensored with any invertible binary matrix, the same recovery parameters hold by grouping the enlarged blocks.

For any full-row rectangular $H$ with $HH^\mathsf T$ invertible the associated adjacency has kernel $\ker H$ on bits, and its image intersects this kernel trivially. In particular zero is semisimple, meaning the adjacency splits as zero on its kernel and invertible on its image.

## 4. A bounded-weight symmetric spectral multiplier

For every even $k=2p$ and monic $f(x)=x^k+\sum_{\ell=1}^k a_\ell x^{k-\ell}$ over $\mathbb F_2$, there is a symmetric binary matrix $R$ of order $2k$, row weight at most 24, with characteristic polynomial $f(x)^2$.

Index a $k$ by $k$ matrix $C$ from 1. Put ones on the superdiagonal and $a_\ell$ at

$$
(i_\ell,j_\ell)=\big(p+\lceil \ell/2\rceil,\ p+1-\lfloor\ell/2\rfloor\big).
$$

Each row and column has weight at most three. Regard an entry as an arc from row to column. Every directed simple cycle uses precisely one return arc and the consecutive forward path completing it. In fact, starting from its smallest vertex a cycle must follow forward steps until the first return, which must close at the start. All these cycles contain vertex $p+1$, including the possible loop. Thus no two can occur together in a determinant term, and the characteristic polynomial is $f$.

Set

$$
D_0=\begin{pmatrix} C&C^\mathsf T\\0&C^\mathsf T\end{pmatrix},
\qquad J=\begin{pmatrix}0&I\\I&I\end{pmatrix},
\qquad U=\begin{pmatrix}I&0\\I&I\end{pmatrix}.
$$

Then $J D_0$ is symmetric, $U^\mathsf T J U=I$, $U^{-1}=U$, and $R=U^{-1}D_0U$ is symmetric. The row weight bound follows from $2\cdot6\cdot2=24$. The two diagonal blocks of $D_0$ give the stated characteristic polynomial. When $f(0)=1$, $R$ is invertible.

If $\mathcal F$ is a Frobenius-stable finite set of forbidden ratios in $\overline{\mathbb F}_2^\times$, and $|\mathcal F|<2^k-1$, choose $\lambda\in\mathbb F_{2^k}^\times\setminus\mathcal F$ and use

$$
f(x)=\prod_{a=0}^{k-1}(x+\lambda^{2^a}).
$$

It has binary coefficients and all roots avoid $\mathcal F$, even if some roots repeat. No diagonalizability away from zero is needed. For a bipartite adjacency $G$, $G\otimes R$ is the adjacency with check matrix $H\otimes R$, up to ordering. Its eigenvalues are the pairwise products by triangularization. Its check Gram is invertible if that of $H$ is.

## 5. Construction, rate and distance

Choose fixed degrees $d_c,d_1,d_f>5$ in that order, each successive degree large enough that

$$
\frac{\log(1+4d_c)}{\log(d_1/5)}\le\epsilon,\qquad
\frac{\log(1+4d_1)}{\log(d_f/5)}\le\epsilon,\qquad d_f>d_1>d_c .
$$

For instance one can take $d_c=6$ and each next degree to be $5(1+4d_{\rm prev})^{\lceil1/\epsilon\rceil}$. Let $L=2^r$, $k=8r$, $S=2kL$, and choose independent instances of the following four adjacencies from Section 3.

$$
A_1=G_{d_1}(S^2),\quad C=G_{d_c}(S),\quad
B_0=G_{d_f}(L),\quad E_0=G_{d_f}(SL).
$$

Take as the forbidden set all ratios of a nonzero eigenvalue of $A_1$ to one of $E_0$, and all ratios of a nonzero eigenvalue of $C$ to one of $B_0$, always with nonzero denominator. The set is Frobenius-stable and its size is at most

$$
36(S^3 L+SL)=O(r^3 2^{4r})<2^{8r}-1
$$

for all sufficiently large $r$. Choose $R$ as in Section 4 and put

$$
B=B_0\otimes R,\qquad A_2=C\boxplus B,\qquad A_3=E_0\otimes R.
$$

For $A_2$, use even and odd total check parity of its two subfactors for bits and checks. This defines one ordinary binary check matrix for axis 2. The weights are uniformly bounded since the block multiplier has bounded weight. The pair $A_1,A_3$ has disjoint nonzero spectra and $A_3$ has semisimple zero. For $A_2$, the pair $C,B$ likewise has disjoint nonzero spectra, both with semisimple zero. Splitting each space into kernel and image shows

$$
\ker A_2=\ker C\otimes\ker B,
$$

because on the other summands all eigenvalue sums are nonzero. This kernel lies on bits. Therefore $H_2$ has full row rank. The three pairs $(n_i,m_i)$ are

$$
(4,2)S^2,\qquad (20,16)S^2,\qquad(4,2)S^2.
$$

Counting even and odd triples yields $N=656S^6$, $M=640S^6$. The injectivity statement after Lemma 1 gives $K=16S^6$.

For any nontrivial logical operator Lemma 1 gives at least one of the following two cases.

* If $q_1\ne0$, take all of $A_1$ as center. Test axis 2 using only $B$ and test axis 3 using $A_3$. The numerator of (3) is $\Omega(S^2 L)$ by (4). The denominator is at most a constant times $S^{3\epsilon}$, since the two test heights have sum at most $(\log L+\log(SL))/\log(d_f/5)+4$.
* If $q_2\ne0$, take $C$ as center and test with $A_1$ and $A_3$. The numerator is $\Omega(S\min(S^2,SL))=\Omega(S^2L)$. The test heights have sum at most $2\log S/\log(d_1/5)+2\log S/\log(d_f/5)+4$. The denominator is $O(S^{4\epsilon})$.

All hidden constants may depend on the chosen degrees. Consequently

$$
D=\Omega_\epsilon(S^{3-4\epsilon}/k)
=\Omega_\epsilon(N^{1/2-\epsilon}),
$$

using $k=O(\log S)=O_\epsilon(S^{2\epsilon})$. This proves the lower bound.

## 6. Limit of this family

Choose a bit coordinate $e$ on axis 1 outside $\operatorname{im} A_1$ and nonzero bit vectors $c,b,z$ in the kernels of $C,B_0,E_0$, respectively. Such choices exist by the rectangular shapes. For any standard unit vectors $a,a'$ in the multiplier space put

$$
y=e\otimes(c\otimes b\otimes a)\otimes(z\otimes a'),\qquad
(x_1,x_2,x_3)=(0,y,y).
$$

This is a commuting error since $A_2 y=A_3 y=0$. It has $q_2\ne0$, since on the $\ker A_3$ summand the quotient on axes 1 and 3 reduces to the quotient by $A_1$, and $e$ survives there. Its weight is at most $(4S)(4L)(4SL)=64S^2L^2=O(N^{2/3}/\log^2 N)$. Thus the logarithmic auxiliary spaces give a concrete obstruction to reaching the full target with this construction.

## 7. Why fixed third axes give a different baseline

For arbitrary $A_3$, if $A_1,A_2$ admit (2) with respective thresholds $s_1,s_2$, then

$$
D>\min(s_1,s_2)
$$

whenever the code encodes a qubit. To prove this directly, assume a commuting error has weight at most that minimum and let $U_1,U_2$ be the projections of its support onto these axes. Define $J_a=\iota_{U_a}L_{U_a}(A_3)$ for $a=1,2$. Then $J_1 P$ acts as identity on vectors supported over $U_1$ and $J_2 Q$ acts as identity over $U_2$. Set $w=J_1 x_2$. Since $J_1$ commutes with $Q$,

$$
Qw=J_1 Q x_2=J_1 P x_1=x_1.
$$

Now $Q(Pw+x_2)=0$, and $Pw+x_2$ is supported over $U_2$. Applying $J_2$ gives $Pw=x_2$. Keeping the odd part of $w$ proves triviality. This proof allows an arbitrary kernel in axis 3.

For example take $A_1=A_2=G_6(u)$ and $H_3=(1\ 1\ 1)$. The code has $N=76u^2$, $K\ge8u^2$ and $D=\Omega(u)$. For the upper bound take $y=e\otimes b\otimes(1,1,0)$ on bits with $e$ a bit unit outside $\operatorname{im} A_1$ and $b$ a nonzero bit vector in $\ker A_2$. Then $(0,y,y)$ commutes. Since $H_3 H_3^\mathsf T=1$, axis 3 has semisimple zero and $q_2\ne0$ by the kernel-summand argument of Section 6. It gives $D\le8u$. Thus the unrestricted aspect of the question permits $\Theta(\sqrt N)$ by fixing one axis. The exponent improvement in Section 5 concerns three balanced, growing axes.
