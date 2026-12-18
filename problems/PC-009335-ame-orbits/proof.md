# Real orbit coordinates for labelled four-party perfect tensors

Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)

## 1. Answer to PC-9335

I use the **finite generators and exact realized values** option. The formulas below index a finite basic closed semialgebraic set by $d$ alone. All its entries can be specified by integer polynomial arithmetic and rational linear algebra. There is no input representative in its membership test. Its points are in bijection with the LU classes, including classes with extra symmetries. The bounds are very large. This is a classification in the precise invariant sense of the question, with no claim of a practical enumeration at the general bound.

Here are the parameters. The cap $D$ counts total polynomial degree, including conjugates.

$$
N=2d^4,\quad S=d^{4d^2+3}4^{4d^2-3},\quad
D=N S^2,\qquad B=D^N.
$$

In particular the prescriptions for the two requested dimensions start with

| $d$ | $N$ | $S$ | $D$ | $B$ |
|---|---:|---|---|---|
| 4 | 512 | $4^{128}$ | $512\cdot4^{256}$ | $D^{512}$ |
| 6 | 2592 | $6^{147}4^{141}$ | $2592\cdot6^{294}4^{282}$ | $D^{2592}$ |

A diagram has $m$ white and $m$ black vertices and four **labelled** colors. Each color is a perfect matching between the two sides. Equivalently take four permutations in $S_m$, up to independent vertex renumbering on each side. A diagram evaluates to $F_G$ by putting $T_{i_1 i_2 i_3 i_4}$ at each white vertex, its complex conjugate at each black vertex, using the same index on the two ends of each edge, and summing every edge index independently from $1$ to $d$. Colors are never permuted. The empty diagram gives 1.

**Coordinates $u$.** For every connected *simple* diagram with $4\le m\le D/2$ take the real and imaginary parts of $F_G$. Simple means no two colors join the same pair. One can use the lexicographically first matching tuple for each diagram. Redundancy among these real coordinates is harmless.

**Realization conditions.** The following three prescriptions specify polynomials in just those coordinates.

1. Build the ambient list $p$ of real and imaginary parts for **all connected** diagrams $1\le m\le D/2$, including multiple edges. Let $Y$ be the corresponding formal real variables. Construct $Y=R(u)$ by the deletion rule of §3.
2. Form the matrix $C$ with columns indexed by $Y^\alpha$, $|\alpha|\le B$. A column is the coefficient vector of $p^\alpha$ in ordinary real monomials of degree at most $DB$ in the $N$ real amplitude coordinates. Include the constant. For every vector $b$ in a rational nullspace basis of $C$, impose
$$
\sum_\alpha b_\alpha R(u)^\alpha=0.
$$
3. Give $Y_i$ the weight $\deg p_i=2m_i$ of its diagram (also for identically zero components). For each $i\le j$, expand the following polynomial using columns $p^\alpha$ of weight $2m_i+2m_j-2$ by coefficient matching:
$$
\sum_{a=1}^{N}(\partial_a p_i)(\partial_a p_j)=
\sum_\alpha h_{ij,\alpha} p^\alpha.
$$
Use any rational solution, e.g. row reduction with free variables zero. Define the symmetric matrix $H_{ij}(Y)=\sum_\alpha h_{ij,\alpha}Y^\alpha$. Impose
$$
H(R(u))\succeq 0
$$
by nonnegativity of all principal minors.

These finite index rules give the equations and inequalities directly. For example a coefficient in step 2 can be obtained by enumerating edge assignments on a disjoint union, expanding each entry as $x+iy$ or $x-iy$, and taking the prescribed real or imaginary part for each factor. The large matrices in steps 2 and 3 are independent of the candidate point. One can also generate the relation ideal by elimination instead of using the redundant degree cap $B$.

## 2. Why the ambient list generates

Put $W=(\mathbb C^d)^{\otimes4}$. Complexifying its underlying real representation gives $W\oplus W^*$ with independent tensor and dual coordinates. The complexified action is that of $GL_d^4$, since $U(d)^4$ is Zariski dense in it. Invariants are balanced in the two types by scalar matrices. Polarize a bidegree $(m,m)$ polynomial separately in each type. By Schur–Weyl duality applied separately on each of the four legs, the invariant multilinear forms are spanned by the four independent matchings. Depolarizing gives exactly the diagrams, including at $m>d$ where there may be relations. Taking real parts after returning to real coordinates suffices once both real and imaginary components are included.

For an explicit cutoff apply [Derksen, Theorem 1.1 and Proposition 1.2](https://bpb-us-e1.wpmucdn.com/sites.northeastern.edu/dist/7/497/files/2020/12/A.I.a.7.pdf). One must account for the finite-kernel hypothesis. Use
$GL_d\times SL_d^3$, with the same image as $GL_d^4$ by moving three scalar factors into the first matrix. An element acting trivially on $W$ has all factors scalar (test decomposable tensors). The last three scalars are $d$th roots of unity and the first is fixed by their product. This is a reductive group with finite action kernel.

Use four pairs of matrices $A_i,B_i$ satisfying $A_i B_i=I$ and $\det A_i=1$ for the last three. Thus $t=8d^2$ ambient variables, group dimension $g=4d^2-3$, defining degrees at most $d$, and representation degrees at most 4 using $A_i$ and $B_i^{\mathsf T}$. The null-cone bound is $d^{t-g}4^g=S$. The generator bound is at most $\max(2,3NS^2/8)\le D$. Disconnected diagrams multiply, so $p$ generates the real polynomial invariant algebra. In particular the homogeneous linear systems for $H$ are consistent, and rational coefficients suffice by row reduction.

Restriction generates the invariant polynomial functions on the AME set as well. Average any polynomial extension of such a function over the compact group to get an invariant extension without changing the restriction. Invariant polynomials separate two disjoint compact orbits by polynomial approximation on their union followed by the same averaging.

## 3. Eliminate all repeated edges

Whenever a white and black vertex share two or more colors, choose two shared colors and sum them out. By the AME identity, the two tensors are replaced by $d^{-2}$ times the two Kronecker deltas matching the two remaining legs by color. Delete the two vertices, splicing each of those remaining colors through the deleted pair. A remaining color that already joined that pair contributes a closed loop of value $d$. Factor disconnected components and repeat until only simple components remain. On a simple component use its coordinate pair $u_\mathrm{Re}+i u_\mathrm{Im}$. Standardize vertex order at each step, choosing the first available pair and colors lexicographically, to fix a polynomial $R$ regardless of the candidate input. On actual AME tensors every choice gives the same result.

Each deletion lowers $m$. A nonempty simple component needs at least four vertices on each side. This proves generation by the stated smaller list on the AME locus. It also pins down the one-copy diagram to 1 and all two-copy subsystem-swap diagrams on pairs to $1/d^2$. Indeed the first deletion of a pair-swap leaves the one-copy diagram with multiplier $d^{-2}$. In particular every invariant polynomial of total degree below eight is constant here.

## 4. Why there are no spurious real points

For clarity, the cap on **relations** in step 2 need only cut out a variety set-theoretically. The following elementary degree argument explains why the ambient number of generators need not appear in this cap.

Let $X$ be the complex Zariski closure of the image of the complexified list $p:\mathbb C^N\to\mathbb C^s$, of dimension $r$. It is irreducible of degree at most $D^r$. Indeed take a generic affine linear section of codimension $r$ in the target. It meets $X$ in $\deg X$ distinct points in the dense open subset of the image with fibers of dimension $N-r$ (constructibility and the fiber dimension theorem). A generic affine $r$-plane in the source meets each of these finitely many fibers in a nonempty finite set, by projective linear section avoiding their sections at infinity. On that plane the $r$ pulled-back equations have degrees at most $D$, so Bézout gives the bound. For $r=0$ the image is one point.

If $X$ is proper and $z\notin X$, a homogeneous equation of degree at most $\deg X$ on the projective closure separates $z$ from that closure in the sense of vanishing on the closure but not at $z$. For codimension one use the hypersurface equation. Otherwise take a general projective $(s-r-1)$-plane through $z$ missing the closure (the directions towards it have dimension at most $r$). Project to $\mathbb P^{r+1}$ from a hyperplane of this plane avoiding $z$. The center is disjoint from the closure. Fibers on the closure are finite since any positive-dimensional projective part of a fiber would meet the center hyperplane in the linear fiber. Thus the image is a closed hypersurface excluding the projected $z$, of degree at most $\deg X$ by lifting a general line section. Pull back its equation. Dehomogenizing proves the stated separation. For $X=\mathbb C^s$ there is nothing to separate.

It follows that testing the kernel through ordinary degree $B$ is enough. Its rational basis spans the complex kernel too. The real points passing that test are exactly the real zeros of all polynomial relations. The [Procesi–Schwarz orbit-space theorem, stated here as Theorem 1](https://www.math.ru.nl/~bosma/pubs/rwca04.pdf#page=105) applies to our real orthogonal compact group representation and generating list. It says that these relations together with the gradient Gram condition in step 3 are necessary and sufficient to be in $p(\mathbb R^N)$. It is important that we differentiated **before** deletion, on the ambient space.

Consequently any passing $u$ has $R(u)=p(T)$ for a real amplitude vector, i.e. a genuine complex tensor. Its squared norm is 1 by §3. For each pair $J$ the swap diagram computes $\mathrm{tr}(\rho_J^2)$ by expanding the partial trace. Thus
$$
\|\rho_J-I/d^2\|_F^2=\mathrm{tr}(\rho_J^2)-1/d^2=0.
$$
All six pairs are maximally mixed. Since $R$ retains the simple entries verbatim, this tensor realizes the given $u$. Conversely every AME tensor passes by construction. Separation from §2 gives the claimed bijection. It is also a homeomorphism by compactness of the normalized AME locus and continuity.

This solves the invariant-image problem without assuming a support pattern, a real tensor, a generic stabilizer, or equivalence under party permutations. The next calculation addresses the scale of the description on a specific family.

## 5. A small coordinate with exact image on a four-dimensional family

Write $F=\mathbb F_4$. Index the four parties in a fixed order by $a\in F$, and choose arbitrary $z_{xy}$ on the unit circle for $x,y\in F$. Set
$$
T(z)=\frac14\sum_{x,y\in F}z_{xy}\bigotimes_{a\in F}|y+ax\rangle,\qquad R_x=\prod_{y\in F}z_{xy}.
$$
Any two labels determine the point, so every flattening across a pair is a scaled permutation with phases, as required.

For the simple diagram with colors matching white $s$ to black $s+a$ for all $s,a\in F$, the coordinate has **exact range** $[192,256]/4^8$ on this entire phase torus. In fact
$$
4^8 F_G=192+4\left|\sum_{x\in F}R_x\right|^2.
$$
The one-entry deformation gives $232+24\cos\theta$, consistent with [Rather et al., Eq. (22)](https://arxiv.org/pdf/2212.06737) in their matrix normalization.

To see this directly, denote the white and black assigned points by $(x_s,y_s)$ and $(x'_t,y'_t)$. Color zero forces $y'=y$. For $s\ne t$,
$$
x_s+x'_t=(y_s+y_t)/(s+t).
$$
Interchanging the two gives $x'_s+x_s$ constant. Write $y_s=U+V s+W s^2+L s^3$ by interpolation. The sum of the three divided differences on a triple of different indices must be constant across triples, since the $x$ terms cancel apart from the common shift. The cubic contribution is $L(st+tu+us)$ on $\{s,t,u\}$, which varies for $L\ne0$ (the coefficient of $L$ is the square of the omitted field element). Thus $L=0$ and all solutions are
$$
y_s=U+Vs+Ws^2,\quad x_s=Z+Ws,\quad x'_s=Z+V+Ws.
$$
For $W\ne0$ the two sides enumerate the same graph $y=U+(x-Z)(x-Z+V)/W$, contributing $3\cdot4^3=192$. For $W=0$ and $V\ne0$ the two sides run through vertical lines, contributing $R_Z/R_{Z+V}$. The same expression equals 1 when $V=0$. Summation gives the formula. Taking two line products equal to 1 and the other two equal to $e^{i\theta}$ attains every value in the interval. Together with §3 this proves the minimal total degree of a nonconstant invariant for AME(4,4) is eight.

## 6. A short exact LU rule on the nonzero-sum stratum

Let $E=\sum_x R_x$. For two members $T(z), T(\tilde z)$ of §5 with $E\ne0$, **arbitrary labelled local unitaries identify them if and only if**
$$
\tilde R_{c x+b}=\lambda R_x\quad(x\in F)
$$
for some $c\in F^\times$, $b\in F$ and a single phase $\lambda$. This uses only twelve permutations. It includes repeated products. No zero-sum point can be equivalent to a nonzero-sum point by §5. Section 7 treats two zero-sum points.

**Sufficiency.** The relabeling $y+ax\mapsto c(y+ax)+ab$ acts on points by $(x,y)\mapsto(cx+b,cy)$. Local diagonal gates multiply all four $R_x$ by the same phase. Conversely they realize every phase pattern with this property. In fact the patterns with equal line products form a connected torus of dimension 13 (choose their common product and three entries per line freely). The diagonal image lies in this torus. Its Lie algebra spans the constant function and the four three-dimensional spaces of zero-mean real functions of $y+ax$, one for each $a$. These spaces are mutually orthogonal for uniform points, since different labels are independent. Thus the image is a closed subgroup of full dimension and equals the torus. Apply this to the ratio of the two arrays after relabeling.

**Necessity.** Open the black vertex $t=0$ of the §5 contraction, dropping its conjugate entry and leaving the four incident indices free. This gives a tensor $C(T)$ transforming exactly like $T$ under arbitrary LU by cancellation of the other matched factors. It is supported on the same code as $T$ for the phase family. Indeed the code is a binary linear subspace of $F^4$. Every binary character trivial on the code acts by a product of diagonal sign matrices fixing $T$, hence also fixing $C(T)$. These characters separate all points outside the code from the code.

At a code point $(x,y)$ the opened contraction is
$$
C(T)_{(x,y)}=4^{-7} z_{xy}\big(12+E/R_x\big).
$$
To verify the coefficient, fix $Z+V=x,\ U=y$ in the preceding enumeration. The twelve assignments with $W\ne0$ had unit phase weight before opening. For $W=0$ summing the four possible $V$ gives $E/R_x$. Removing the conjugate phase at the fixed vertex multiplies each term by $z_{xy}$.

Flatten across any ordered pair of sites $J$ against its complement. The matrix
$$
4^8 C(T)_{J|J^c} T_{J|J^c}^{\dagger}-12I
$$
transforms by conjugation on $J$ alone. It is diagonal with eigenvalues $E/R_x$, each listed four times as $y$ varies. Thus equivalence implies equality of the multisets of products up to the common factor $\tilde E/E$ of modulus one. The affine permutations of $F$ form $A_4$: translations are double transpositions or identity and multiplication by a nonidentity scalar is a 3-cycle. With repeated products any odd matching can be made even by interchanging equal values.

For distinct products the eigenvalue matching gives the same permutation $\pi$ of the $x$ labels at every pair. Each eigenspace on two sites is spanned by four computational pairs forming the graph of a bijection. Its only product rays are those four rays, since a Cartesian support contained in such a graph is a singleton. Local factors must therefore be monomial. Writing their permutations as $p_a$, for all points we have
$$
p_a(y+ax)=p_0(y)+a\pi(x).
$$
At $x=0$ this gives $p_a(y)=p_0(y)+a\pi(0)$. Substituting back and using $a=1$ gives $A(x)=\pi(x)-\pi(0)=p_0(x)-p_0(0)$ with $A$ additive. The remaining colors force $A(ax)=aA(x)$, so $\pi(x)=cx+b$ as claimed. In particular a single multiset test would lose orientation for distinct products.

All steps in §§5–6 are analytic. The short test is specific to this support. The general classification uses the full simple-diagram coordinates and their real image conditions.

## 7. The exceptional stratum and the classification of the whole phase family

**The same twelve-permutation rule holds when $E=0$.** This closes the short classification for the entire family of §5. The two small linear rank certificates below concern this extra result alone.

Order $F$ as $0,1,b,b+1$, with $b^2=b+1$. For each of the weights
$$
w=(1,1,-1,-1),\qquad v=(2,1,-1,-2)
$$
take one of the following diagrams with $m=8,12$ respectively. Each row lists the zero-based black endpoints in white order for one color, in field order.

```python
check_witness((1,1,-1,-1), [
    [0,5,2,7,4,1,6,3],
    [2,3,5,1,6,7,4,0],
    [5,4,7,6,1,0,3,2],
    [1,7,3,5,2,4,0,6]])
check_witness((2,1,-1,-2), [
    [8,5,2,3,0,1,10,11,4,9,6,7],
    [11,10,9,8,7,6,0,4,3,2,1,5],
    [9,2,11,6,5,4,1,0,7,10,3,8],
    [1,11,4,2,10,7,8,9,5,3,0,6]])
```

Assign white vertices reference points $(x,y)$, in order of $x$, then copy, then $y$: take $\max(w_x,0)$ copies of the whole vertical line for each $x$. Assign black vertices similarly using $-w$. Use $v$ in place of $w$ for the second diagram. The displayed matchings preserve $y+ax$ at each color $a$ on the reference points. The edge equations for an arbitrary assignment of points to the vertices are linear over $F$. Their binary ranks are 58 and 90 out of $8m$ binary variables, respectively. To reproduce, for an edge of color $a$ from vertex $i$ to $j$ set both bits of
$$
a(x_i+x'_j)+y_i+y'_j
$$
to zero and do binary row reduction. The [checker](check.py) includes these matrices in implicit form. Both solution spaces therefore have size 64. They already contain 64 distinct assignments obtained from the reference points by
$$
(x,y)\longmapsto (c x+h,c y+k),\qquad c,h,k\in F.
$$
Distinctness follows by using two different reference points. For $c=0$ the phase weight is 1. For $c\ne0$ the phase depends only on the line products. Hence, writing $r_i=R_i$ and $q=w$ or $v$, we have
$$
4^{2m}F_{G_q}=16+4\sum_{\pi\in A_4}\prod_{i=0}^3 r_{\pi(i)}^{q_i}.
$$

Let $e_j$ denote elementary symmetric functions of $r$. As the entries are unit phases, $e_1=0$ implies $e_3=e_4\overline{e_1}=0$. Thus the multiset consists of opposite pairs $p,-p,q,-q$, by the even root polynomial. The first orbit sum gives twice $\sum_{|I|=2}(\prod_{i\in I}r_i)^2/e_4$. On this stratum,
$$
e_2^2/e_4=\sum_{|I|=2}(\prod_{i\in I}r_i)^2/e_4-2 .
$$
Indeed the complementary ordered pairs contribute 6 and the overlapping distinct pairs give $2\sum_{i\ne j}r_i/r_j=-8$. So the invariant fixes $2+(p/q)^2+(q/p)^2$, determining the multiset up to a common phase. The only ambiguities for the ratio are sign and inversion, both allowed in an unordered pair of opposite pairs.

An odd permutation is immaterial if entries repeat. If $e_2=0$ the roots form a regular square and multiplying by $i$ supplies an odd permutation. In all other cases the second orbit sum distinguishes even and odd orderings. Their difference, after multiplication by $e_4^2$, is up to sign the alternant with exponents $0,1,3,4$, equal to
$$
e_2 \prod_{i<j}(r_j-r_i).
$$
This identity follows by multiplying the Vandermonde determinant by $e_2$ and cancelling terms with repeated exponents. It is nonzero in the remaining case. Thus only an even matching is possible up to global phase. Sufficiency was proved in §6.

In particular this family has the explicit orbit parameter space $(S^1)^4/(S^1\times A_4)$ with the common phase and the indicated even permutations. Every parameter is realized by putting the desired product on one entry of each vertical line. This family is an illustration in addition to the unrestricted answer of §§1–4.
