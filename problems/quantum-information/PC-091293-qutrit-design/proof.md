# The minimum is 21

**Theorem.** A positive weighted complex projective 3-design in dimension three has at least 21 distinct rays. Equality occurs. Consequently the optimal three-copy measurement in [PC-91293](https://openrsi.foundation/openrsi-physics/commons/p/PC-091293/) cannot have only 20 outcomes.

## 1. A real Gram matrix from a two-dimensional complement

Use unit representatives $x_i$ with weights $w_i$ of sum one. Suppose $n\le20$. Write $V$ for polynomials homogeneous of degrees $(2,1)$ in $x,\bar x$, restricted to the unit sphere. Its dimension is $6\cdot3=18$. Homogeneity extends identities from the sphere to all vectors, and the change from real and imaginary parts to $x,\bar x$ is invertible over $\mathbb C$.

The design integrates $\bar f g$ exactly for $f,g\in V$, so evaluation with factors $\sqrt{w_i}$ is an isometry for the Haar norm. The reproducing kernel, also used in [Huai-Ming Yu's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/11306), is

$$K(x,y)=30(y^*x)(|y^*x|^2-2/5).$$

Indeed by covariance take $y=e_1$. Coordinate phase integration in $\int\overline{K(x,e_1)}x_i x_j\bar x_k$ leaves only $x_1|x_j|^2$. For $j=1$ the value is $30/10-12/6=1$. For $j\ne1$ it is $30/30-12/12=0$. Here the three squared moduli are uniform on the probability simplex, as follows by normalizing independent standard complex Gaussians.

Thus $n\ge18$. The conjugate of the evaluation range projection has entries

$$P_{ij}=\sqrt{w_iw_j}K(x_j,x_i).$$

Choose $b_i\in\mathbb C^2$ with $b_i^*b_j=(I-P)_{ij}$, possible since the rank is $n-18\le2$. Call a ray saturated if $b_i=0$, equivalently $w_i=1/18$. All weights are at most $1/18$.

The key observation is that the vectors $r_i=b_i\otimes\bar x_i$ have **real** Gram matrix. For distinct indices its entries are
$-30\sqrt{w_iw_j}|x_i^*x_j|^2(|x_i^*x_j|^2-2/5)$.
Gram–Schmidt with real coefficients on an independent subset, extended to a complex orthonormal basis, puts all the $r_i$ in real coordinates. Conjugation in that basis fixes them, so for some unitary $U$ on $\mathbb C^2\otimes\mathbb C^3$,

$$U(\bar b_i\otimes x_i)=b_i\otimes\bar x_i. \tag{1}$$

## 2. Saturated rays are mutually orthogonal

For a saturated ray $z$, every other squared overlap $t=|z^*x|^2$ is zero or $2/5$, by the zero row of $I-P$. Let $H=z^\perp$. For any polynomial $g$ of bidegree $(2,2)$ on $H$, apply the design to $(1-5t/2)g(\Pi_H x)$, homogenizing the constant on the sphere. Only the nodes in $H$ contribute. Haar disintegration gives

$$\sum_{x_i\in H}w_i g(x_i)
=\left[\int_0^1 2(1-t)^3(1-5t/2)\,dt\right]\int_{S(H)}g
=\frac14\int_{S(H)}g.$$

In particular $H$ has mass $1/4$ and conditional first moment $I_H/2$. If a second saturated ray $z'$ has $|z^*z'|^2=2/5$, write $u=\Pi_H z'/\sqrt{3/5}$. All nodes in $H$ have $|u^*x_i|^2$ either zero or $2/3$. Conditional mean $1/2$ forces conditional mass $1/4$ at zero. That is a single ray in $H$ of weight $1/16>1/18$, impossible.

There are at most two saturated rays. Three would be a basis, and the overlaps of a fourth ray would have to sum to one using only zeros and $2/5$. Choose coordinates making any saturated rays the first coordinate axes, among $e_1,e_2$, before forming (1).

## 3. Cubic interpolation and a block obstruction

For any linear functional $\ell$ on $\mathbb C^2$ write $(\ell\otimes I)U=[A\ B]$ in $3$ by $3$ blocks. Equation (1) implies

$$f(x)=\det[\bar x,Ax,Bx]=0$$

at every unsaturated node. In fact the first column there is dependent on the other two, or the latter two have a nontrivial relation if the right side vanishes. Since $f\in V$, the identity $f(x)=\sum_i w_i f(x_i)K(x,x_i)$ expresses it entirely by saturated kernels. Homogenize and compare coefficients of the formal variables $\bar x$ to get, for $x=(a,b,c)^T$,

$$Ax\times Bx=u a(5a e_1-2x)+v b(5b e_2-2x)=F(x). \tag{2}$$

The products and transpose in this section are bilinear. Constants are absorbed in $u,v$, each zero if the corresponding axis is unsaturated.

**Both coefficients cannot be nonzero.** If $uv\ne0$, a matrix $M=(m_{ij})$ with $F(x)^T Mx=0$ satisfies

$$m_{11}=m_{22}=m_{33}=m_{12}=m_{21}=0,\quad
2m_{31}=3m_{13},\quad 2m_{32}=3m_{23},\quad
v m_{13}+u m_{23}=0.$$

Indeed the pure $a^3,b^3$ and the $ac^2$ terms give the diagonal zeros. The $a^2 b,ab^2$ terms give $3m_{12}=2m_{21}$ and $3m_{21}=2m_{12}$. The three remaining equations follow from $a^2 c,b^2 c,abc$. Thus this matrix space is one-dimensional. Both $A,B$ belong to it, contradicting (2).

**A single coefficient is impossible too.** The coefficients are quadratic polynomials of $\ell$ by (2), so $uv\equiv0$ implies at least one vanishes identically. Exchange axes if needed. Suppose $u$ is not identically zero and take any $\ell$ with $u\ne0$. Now $F(x)=uaDx$ for $D=\operatorname{diag}(3,-2,-2)$. Thus $DA,DB$ are skew-symmetric by $x^T DAx=x^T DBx=0$. Write $DAx=p\times x$, $DBx=q\times x$. Transforming the cross product gives

$$x((p\times q)^Tx)=(DAx)\times(DBx)
=\det(D)D^{-T}F(x)=u\det(D)a x.$$

Hence $p\times q$ is a nonzero multiple of $e_1$, and $p,q$ both lie in $e_1^\perp$. It follows that $A,B$ send $e_1^\perp$ into $\mathbb C e_1$. This holds on a dense set of $\ell$, thus for all $\ell$. It would send the four-dimensional space $\mathbb C^2\otimes e_1^\perp$ by $U$ into a two-dimensional space, impossible.

## 4. The remaining unitary is a product

Consequently $Ax\times Bx$ vanishes identically for every $\ell$. For $\ell\ne0$, the row $[A\ B]$ has rank three. The two matrices must be proportional in the sense that they span a line. If one has rank at least two, apply collinearity to two arguments with independent images and to their sum. The proportionality constants agree, then comparison with either image gives the same scalar on all arguments outside the kernel. Adding a kernel vector to each argument shows that the other map kills the kernel. If neither has rank two or more, the row cannot have rank three.

Write the two block rows of $U$ as $(s_{i1}T_i,s_{i2}T_i)$ with $T_i$ invertible. The two scalar rows must be independent by invertibility of $U$. Their block-row sum therefore spans the same matrix space as $T_1,T_2$, which must be one-dimensional by the preceding paragraph. Thus $U=S\otimes T$ with $T$ unitary after rescaling (use $U^*U=I$).

For unsaturated $i$, (1) now forces $Tx_i$ proportional to $\bar x_i$, so $|x_i^T T x_i|=1$. Their total weight is at least $1-2/18=8/9$. Yet the second moment gives

$$\sum_i w_i |x_i^T T x_i|^2
=\frac{2\|(T+T^T)/2\|_F^2}{3\cdot4}\le\frac12.$$

This contradiction proves the lower bound, including complements of rank zero or one.

## 5. Attainment

Use the 21-ray rule of [Bilyk et al., §5.2.11](https://arxiv.org/pdf/1908.00885), in the coordinates of the question. Put $\omega=e^{2\pi i/3}$. Take the nine cyclic shifts of $(0,1,-\omega^j)/\sqrt2$ of weight $2/45$ each, the three coordinate rays and the nine $(1,\omega^j,\omega^k)/\sqrt3$ of weight $1/20$ each, with $j,k$ modulo three.

For degree-three monomials the phase sums kill all off-diagonal moments except possible pairs of different pure cubes, for which the two non-coordinate groups give $-3(2/45)/8+9(1/20)/27=0$. The diagonal entries for exponent types $(3,0,0),(2,1,0),(1,1,1)$ are respectively $1/10,1/30,1/60$, exactly the Haar values. This proves attainment. By the equivalence in the problem the minimum number of optimal guesses is 21.
