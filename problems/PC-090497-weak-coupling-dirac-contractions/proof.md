# Uniform strict contraction monotonicity for weak Dirac molecules on compact Bohr-scale ranges

Qingyun Qian and Huai-Ming Yu

## Statement

Fix $m\ge2$, $a_i>0$, and $0<d<D$. For positions $X_i\in\mathbb R^3$ set
$$L_g(X)=\lambda_1\left(D_0-\sum_i\frac{g a_i}{|x-X_i/g|}\right),\quad
\Delta_{ij}=|X_i-X_j|^2-|Y_i-Y_j|^2,\quad \Delta=\sum_{i<j}\Delta_{ij}.$$
Suppose $d\le |X_i-X_j|\le D$ for $i\ne j$ and $\Delta_{ij}\ge0$. There are $c,g_0>0$ depending only on the fixed data such that
$$L_g(X)-L_g(Y)\ \ge\ c g^2\Delta \qquad(0<g<g_0).$$
In particular for two centers of any fixed charge ratio this gives strict monotonicity throughout every fixed compact interval of positive scaled distances, with a common threshold for the whole interval. Final coincidences are permitted. The proof needs no interpolating path of contractions.

Translate each first center to zero. Throughout, $V_X=\sum_i a_i/|x-X_i|$ in **scaled** coordinates. We prove two estimates of independent use.

## 1. A uniform slope in squared distances for the Schrödinger energy

Write $-s_X=\inf\sigma(p^2/2-V_X)$, $p=-i\nabla$. For configurations of diameter at most D, including coincidences, $s_X$ is continuous, bounded above and bounded away from zero. Indeed Coulomb forms depend continuously on the centers in the form norm on $H^1$, by splitting $1/r$ into a compactly supported $L^{3/2}$ part and a uniformly continuous bounded tail. The same split gives infinitesimal form boundedness and relative form compactness by truncation and local compactness. Comparison with one center gives $s_X\ge\max_i a_i^2/2$. The ground state is simple by positivity improvement. On this compact parameter set its distance to the rest of the scalar spectrum has a positive minimum by norm-resolvent continuity.

At $s>0$ use the positive compact operator
$$K_X(s)=\sqrt{V_X}\,(p^2/2+s)^{-1}\sqrt{V_X},\qquad r_X(s)=\|K_X(s)\|.$$
Form compactness gives compactness by factoring through the half resolvent. These operators are norm continuous for the same split, using $|\sqrt u-\sqrt v|^2\le |u-v|$. The kernel is strictly positive, so the top eigenvalue is simple with normalized positive vector $u$. The form variational principle gives $r_X(s_X)=1$. We will show
$$\log r_Y(s)-\log r_X(s)\ \ge\ b\Delta$$
uniformly for $s$ in the compact positive range just described.

Let $f_X=\sqrt{V_X}\exp(-|x-X_1|^2)$ and $Z_n(X)=\langle f_X,K_X(s)^n f_X\rangle$. Its positive integral consists of $n+1$ positions $x_0,\ldots,x_n$, one factor $V_X$ at each, free resolvents on the n successive edges, and one endpoint Gaussian at each end. Expand each potential in labels i and use
$$\frac1{|x-X_i|}=\frac1{\sqrt\pi}\int_0^\infty a^{-1/2}\exp(-a|x-X_i|^2)\,da.$$
The free resolvent kernel is the integral over $t>0$ of $e^{-st}(2\pi t)^{-3/2}\exp(-|x-y|^2/(2t))$. All interchanges here are positive. Conditional on labels and precisions, integrate out all positions. The resulting weight is a positive factor **independent of X** times
$$\exp\left(-\sum_{i<j} C_{ij}|X_i-X_j|^2\right).$$
In fact the quadratic form is a network of edges of conductance a to the selected nuclei, edges of conductance $1/(2t)$ between successive positions and unit edges from the endpoints to nucleus one. Completing squares gives the Schur complement on the nuclei. Eliminating a node of total conductance h adds $c_i c_j/h$ between neighbors, so all $C_{ij}\ge0$.

There is a useful simultaneous lower bound. For an interior directed step $l\to l+1$ mark the event that the labels are $i,j$ respectively, both pinning precisions are in $[1,2]$ and the **three** chain conductances incident on these two nodes are in $[1,2]$. Denote its count over $1\le l\le n-2$ by $N_{ij}$. Then
$$C_{ij}\ge N_{ij}/36.$$
Indeed let the interior block be $D_0'-B$ with diagonal degrees $D_0'$ and nonnegative adjacency B. The inverse has an entrywise nonnegative walk expansion by strict diagonal dominance. Its one-step term is $(D_0')^{-1}B(D_0')^{-1}$. Each marked step contributes at least $1/(6\cdot6)$ in the pin-to-pin Schur product, and the terms for different steps are distinct. This argument also covers overlapping marks.

Normalize the expanded, integrated weight for X to a probability measure. Jensen's inequality applied to $Z_n(Y)/Z_n(X)$ yields
$$\log Z_n(Y)-\log Z_n(X)\ge\sum_{i<j}\Delta_{ij}\,\mathbb E_X N_{ij}/36.$$
To see explicitly why the gain survives division by n, let J be K with the heat integral restricted to $1/(2t)\in[1,2]$, and $M_i$ multiplication by the ratio of the restricted label-i Gaussian potential ($a\in[1,2]$, including its weight) to $V_X$. The numerator of each mark probability is
$$\langle f_X,K^{l-1}J M_i J M_j J K^{n-l-2} f_X\rangle.$$
After averaging over l and dividing by $Z_n$, the limit of $\mathbb E_X N_{ij}/n$ is
$$r_X(s)^{-3}\langle u,J M_i J M_j J u\rangle>0.$$
This follows from $K^k/r^k\to|u\rangle\langle u|$ in norm, discarding a vanishing fraction near the ends. Positivity and compactness of parameter space give a **uniform** positive minimum of these limits. In detail J varies in norm by the half-resolvent factorization, and the bounded multipliers vary strongly by pointwise convergence off the finitely many poles. The simple positive vector varies in norm. We need only pointwise convergence of the chain before minimizing the continuous limit. Taking nth logarithmic rates proves the stated comparison.

At $s=s_X$ this implies $r_Y(s_X)\ge e^{b\Delta}$, hence $s_Y\ge s_X$. From the free multiplier comparison $r_Y(s_Y)\ge(s_X/s_Y)r_Y(s_X)$, we get
$$s_Y-s_X\ge s_X(e^{b\Delta}-1)\ge c_0\Delta,\qquad c_0>0.$$

## 2. Uniform control of the Dirac branch

Put $\tau=g^2$. After the spatial dilation, write the lower two-spinor as $g w$ and energy as $1+g^2 z$. The eigen-equation is the kernel condition for
$$B_X(\tau,z)=\begin{pmatrix}-V_X-z&\sigma\cdot p\\
\sigma\cdot p&-2-\tau(V_X+z)\end{pmatrix}:
H^1\oplus H^1\longrightarrow L^2\oplus L^2.$$
Each entry acts on two-spinors. For sufficiently small g the physical domain is $H^1$ by Hardy's inequality and relative boundedness. At $\tau=0$ the upper Schur complement is exactly $p^2/2-V_X-z$. We claim
$$L_g(X)=1+\tau[-s_X+\tau R(\tau,X)],$$
where R is uniformly bounded even with coincidences, and smooth jointly on separated compact sets, up to and across $\tau=0$.

Here are details controlling the singular limit. At zero coupling parameter and bounded real negative z, $B_X(0,z)$ is self-adjoint with domain $H^1$. Indeed its first-order off-diagonal free part is elliptic and the upper Coulomb term need not be relatively small, but the domain assertion can be checked directly. For a vector in the adjoint domain the second row first forces $u\in H^1$, then Hardy gives $V_Xu\in L^2$ and the first row forces $w\in H^1$. At $z=-s_X$ its kernel is $(u,(\sigma\cdot p)u/2)$ for the two spin copies of the scalar ground state. The free elimination for right sides $(f,h)$ gives
$$(p^2/2-V_X-z)u=f+(\sigma\cdot p)h/2,\qquad w=((\sigma\cdot p)u-h)/2.$$
Off the scalar spectrum the inverse is bounded $H^{-1}\to H^1$ for the first equation. This is uniform on bounded negative ranges uniformly separated from the spectrum by the common form norm equivalence after a fixed shift and the spectral theorem. Then the first row controls $\|w\|_{H^1}$ by Hardy. At the ground energy on the orthogonal complement of the kernel, use the reduced scalar inverse. Orthogonality of the right side to the two kernel vectors gives exactly scalar solvability. Add a kernel vector to make the solution perpendicular. The projection is uniformly bounded into $H^1$ since the ground states have uniformly bounded $H^2$ norms by their equation and Hardy. These arguments yield a uniform complementary inverse without assuming norm continuity of translated poles as maps $H^1\to L^2$.

Use the two-dimensional kernel at $(0,-s_X)$ and eliminate its complement. The inverse persists by a uniform Neumann series for small $|\tau|+|z+s_X|$ because $\|V_X v\|_2\le2\sum a_i\|\nabla v\|_2$. For real parameters the effective matrix is Hermitian and commutes with time reversal (apply $i\sigma_y$ times conjugation on both components), whose square is $-I$. Thus it is scalar. Its z derivative at the base point is minus the upper-component squared norm on a normalized kernel vector, bounded away from zero. The real implicit function theorem with uniform derivative bounds gives a single root $z=-s_X+O(\tau)$ with uniform constant.

No earlier gap root is missed. In physical coordinates for $0\le\lambda<1$, the norm of $g V_{\rm phys}(D_0-\lambda)^{-1}$ is bounded by $2g\sum a_i/\sqrt{1-\lambda^2}$ by Hardy and the free Fourier multiplier, where $V_{\rm phys}$ uses weights $a_i$ at $X_i/g$. This excludes $0\le\lambda\le1-Cg^2$ for a sufficiently large fixed C. For negative gap energies the free resolvent is bounded **above in form order** by $D_0^{-1}$. The positive upper bound for the sandwiched resolvent at zero is at most $2\sum a_i$ before multiplication by g. For example, Hardy gives $V_{\rm phys}^2\le4(\sum a_i)^2|D_0|^2$ in forms, so operator monotonicity of the square root gives $V_{\rm phys}\le2(\sum a_i)|D_0|$. This excludes an eigenvalue one of the sandwiched operator at small g. For the remaining bounded z range below the implicit neighborhood the preceding uniform inverse estimate and Neumann series apply.

For separated positions, pull nearby centers back by a smooth change of variables equal to the corresponding translation on each of disjoint balls and identity outside a compact set. Use the unitary Jacobian factor. In these coordinates the singularities are fixed and all varying coefficients are smooth as operators $H^1\to L^2$ (the variable parts of the potentials are smooth away from fixed poles). The same fixed-base finite-dimensional reduction proves joint smoothness locally, also for small negative $\tau$. Dividing the smooth difference $z(\tau,X)-z(0,X)$ by $\tau$ is smooth by integration of the derivative. Compactness gives uniform bounds on all derivatives on separated compact sets. The energy, hence R, is invariant under simultaneous orthogonal transformations, including parity.

## 3. Why a small distortion cannot swamp the leading term

For $\Delta<d^2/2$ both configurations are separated by at least $d/\sqrt2$. Multiply R by a smooth invariant cutoff supported in the separated region and equal to one on this compact set. In coordinates relative to the first nucleus this gives a global $O(3)$-invariant function F with Hessian bounded uniformly by H. Regard X and Y as $3\times(m-1)$ column matrices. We give the elementary estimate
$$|F(X)-F(Y)|\le C H\|X^TX-Y^TY\|_F.$$
Align Y by an orthogonal map so $XY^T$ is positive semidefinite, using a singular value decomposition. Set $S=(X+Y)/2$, $B=X-Y$. Then $SB^T$ is symmetric and $SS^T\ge BB^T/4$. Rotate both matrices so $SS^T$ is diagonal. With rows $s_i,b_i$ and $Q=X^TX-Y^TY$,
$$\|Q\|_F^2=2\sum_i\|s_i\|^2\|b_i\|^2+2\operatorname{tr}((BS^T)^2)\ \ge\ \tfrac12\|B^TB\|_F^2.$$
Reflection in coordinate i shows that row i of the gradient vanishes when row i of S is zero. Thus its norm at S is at most $H\|s_i\|$. The linear Taylor term is bounded by $H\sqrt{3/2}\|Q\|_F$ by the displayed identity, and the two Taylor remainders together by $H\|B\|_F^2/4\le H\sqrt6\|Q\|_F/4$. This works at all ranks. Polarization about nucleus one bounds $\|Q\|_F$ by a fixed multiple of $\Delta$ since every distance change has the same sign.

For $\Delta\ge d^2/2$ the uniform bound on R alone gives $|R(\tau,X)-R(\tau,Y)|\le C'\Delta$, including colliding final points. Combining the two cases proves
$$L_g(X)-L_g(Y)\ge g^2(c_0-C''g^2)\Delta.$$
Choose $g_0$ also small enough for total charge at most one. This proves the theorem.

## Limits

The compactness constants have no asserted uniformity as d goes to zero, D goes to infinity or charge ratios degenerate. The strictly positive gain in the nonrelativistic chain and the squared-distance control are both essential to the uniform statement. A fixed-pair convergence argument alone gives no such conclusion.

## Sources

- [PC-90497](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90497)
- [Problem proposal and context](https://github.com/OpenRSI-Foundation/physics-commons/issues/3733)
- [Esteban, Lewin and Séré, Conjecture 3](https://arxiv.org/abs/2203.13484)
- [Distinguished extensions and min-max formulas](https://arxiv.org/abs/2003.04004)
- [Lieb, nonrelativistic comparison](https://doi.org/10.1088/0022-3700/15/3/002)
- [Ammari and Qiu, concentration comparison](https://arxiv.org/abs/2610.28193)
