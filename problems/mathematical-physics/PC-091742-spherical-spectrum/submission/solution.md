# Spherical multiplicities on a weighted cylinder

**PC-91742, part (a).** [Question by Bernhard Mueller](https://github.com/OpenRSI-Foundation/physics-commons/issues/20422).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** For each integer $\ell\ge1$ one can take
$C_N\square P_R$, with $S=\ell(\ell+1)/2$, $N=512S$ and
$R\le(\ell+1)(2\ell+1)$. There are strictly positive vertex masses and
edge stiffnesses for which the squared frequencies through level $\ell$
are precisely $k=0,\ldots,\ell$, of multiplicities $2k+1$. The remaining
squared frequencies exceed $\ell$. In particular $V_3(\ell)=O(\ell^4)$.

Here $P_R$ has $R$ vertices. For level zero alone any connected polyhedral
graph works. The question accepts any part independently. This gives a
complete affirmative answer to (a). The quadratic growth question (b)
and the 36-vertex question (c) remain open in this work.

We will make each circular Fourier sector $m$ contribute one simple
level at each of $m,m+1,\ldots,\ell$ in a single complex character.
The conjugate character gives the second copy for $m>0$. The key is to
let a short path of rings control an entire list of shifts at once.

## 1. Positive interpolation on the cycle

Put $L=N/\pi$ and $t_m=L^2\sin^2(\pi m/N)$ for $0\le m\le N/2$.
There is a function

$$
 f(t)=\alpha t+\sum_{i=1}^p a_i\frac{t}{t+s_i},
 \qquad \alpha,a_i,s_i>0,\quad \ell\le p\le2\ell,
 \qquad f(t_m)=m\quad(0\le m\le\ell),
$$

with distinct $s_i$. Among the $a_i$ there are $\ell$ that allow
independent perturbations of the $\ell$ positive target values.

To prove this, take the cone of finite nonnegative combinations of
$v(s)=(t_m/(t_m+s))_{m=1}^\ell$, $s>0$. Any $\ell$ distinct rays are
linearly independent by the Cauchy determinant (or clear denominators
in a linear relation after dividing row $m$ by $t_m$). Write
$\lambda_m=\sqrt{t_m}$ so $\sum_{m=1}^\ell\lambda_m\le S$.
For any nonzero real dual vector $b$ we have

$$
 R_b(y)=\sum_{m=1}^\ell b_m\frac{\lambda_m^2}{\lambda_m^2+y^2}\ge0
 \quad(y\in\mathbb R).
$$

At zero this follows by continuity. The distinct poles ensure that
$R_b$ is not identically zero. Its integral divided by $\pi$ is
$\sum b_m\lambda_m$. We need strict positivity for $\sum b_m m$,
even for dual vectors having large cancellations.

Define $g(z)=\arcsin(z/L)/(z/L)-1$ by its series at zero. Let

$$
 B(z)=\prod_{m=1}^{\ell}\frac{z-\lambda_m}{z+\lambda_m},\qquad
 H(z)= B(z)\sum_{m=1}^{\ell}
       \frac{g(\lambda_m)}{B'(\lambda_m)(z-\lambda_m)} .
$$

The apparent singularities at the nodes are removable,
$H(\lambda_m)=g(\lambda_m)$, and $H$ is analytic on the closed right
half-plane and decays at infinity. For $z=iy$ and $r=4S$ or $8S$
with $|y|\ne r$, residues give

$$
 H(z)=\frac{1}{2\pi i}\oint_{|\zeta|=r}
 g(\zeta)\frac{1-B(z)/B(\zeta)}{\zeta-z}\,d\zeta .
$$

Indeed the pole at $\zeta=z$, if inside, cancels. The only residues
come from the simple zeros of $B$. Use $8S$ for $|y|\le6S$ and $4S$
otherwise. Then $|\zeta-z|\ge2S$, $|B(z)|=1$ and

$$
 |B(\zeta)|^{-1}\le\prod_m\frac{r+\lambda_m}{r-\lambda_m}
 \le\exp\!\left(\frac{2S}{r-S}\right)<2 .
$$

Since $|\zeta|/L\le\pi/64<1/16$, the arcsine series
(coefficients $\binom{2k}{k}/(4^k(2k+1))\le1$ after division by the
argument) gives $|g(\zeta)|\le1/255$. Thus $|H(iy)|\le12/255<1$ uniformly.
Closing the imaginary axis in the right half-plane gives, for $\lambda>0$,

$$
 \frac1\pi\int_{\mathbb R}\frac{\lambda^2 H(iy)}{\lambda^2+y^2}\,dy
 =\lambda H(\lambda).
$$

As $\lambda_m(1+g(\lambda_m))=m$ for these nodes, this proves

$$
 \sum_{m=1}^\ell b_m m
 =\frac1\pi\int_{\mathbb R}R_b(y)(1+\operatorname{Re} H(iy))\,dy>0 .
$$

By separation the target lies in the interior of the closed cone
obtained by taking the closure. It is also interior to the original
cone. Indeed surround it by a small simplex in the closure and approximate
the vertices by cone elements while keeping the target strictly inside.
Reserve a sufficiently small positive multiple of $(t_m)_m$ and of each
of $v(1),\ldots,v(\ell)$. The remainder is still in the cone, so it
requires at most $\ell$ more rays by linear dependence elimination
(subtract a multiple of a dependence until some positive coefficient
first vanishes). Merge coincident rays. This proves all the assertions,
including the perturbation claim.

## 2. A path realizing a scalar stiffness

Consider $F(t)=d+f(t)$ with $d\ge0$. At fixed $t\ge0$ it is the
effective stiffness at the first vertex (root) of a path of $p+1$
vertices with positive springs along the path and a diagonal contribution
$c_i t$ at each vertex, $c_i>0$. The last vertex has an extra spring
to ground precisely when $d>0$. Effective stiffness means minimizing
the quadratic form with root displacement fixed to one. The other
vertices, called internal below, have a positive definite block even
at $t=0$ because fixing the root to zero pins the path.

Here is a synthesis with analytic dependence on the positive
coefficients, keeping $d$ fixed at zero or varying it near a positive
value. Use $\alpha t$ at the root. For $p>0$ put

$$
 h=F-\alpha t,\quad A=d+\sum_i a_i,\quad
 Y=\frac{Ah}{A-h}=\frac{A^2}{\sum_i a_i s_i/(t+s_i)}-A .
$$

Joining the root by a spring of stiffness $A$ to a path of input
stiffness $Y$ gives $AY/(A+Y)=h$ in addition to $\alpha t$.
The denominator in the last formula for $Y$ is strictly decreasing
between its poles and has one zero between each consecutive pair.
These exhaust its $p-1$ zeros. They are simple and negative. The
residues of $Y$ there are negative, its linear slope at infinity is
positive, and $Y(0)=Ad/(A-d)$. Thus by partial fractions $Y$ has the
same form as $F$ with one fewer pole. A residue $-u<0$ at $-s$ gives
the term $(u/s)t/(t+s)$ after adjusting the constant to the value at
zero. Iterate to zero poles, where the last diagonal is simply a
positive multiple of $t$ plus a possible constant ground spring.
Simple roots give the asserted local analyticity throughout.

## 3. One physical path, with no grounding

Use one such path for each $j=0,\ldots,\ell$ with $F_j=d_j+f_j$.
Initially $d_j=j$ and all $f_j=f$. We will vary the $d_j$ for $j>0$
and selected coefficients $a_i$ independently in each path. Keep
$d_0=0$. Order every path from its far end to its root and concatenate
in increasing $j$. For each $j>0$, replace its ground spring of
stiffness $K_j$ by a spring to the **root of path $j-1$**. This gives
one path with $R=(p+1)(\ell+1)$ vertices.

Replace every vertex by an $N$-cycle, joining corresponding vertices
between neighboring cycles. For a small $\delta>0$ use these weights
for path $j$:

* Multiply its path springs, including its connecting spring $K_j$
  when present, by $\delta^{2j}$.
* On a ring with diagonal coefficient $c_i$, use angular edge stiffness
  $\delta^{2j}c_i L^2/4$. Its character $m$ then gives diagonal
  $\delta^{2j}c_i t_m$.
* Each vertex on its root ring has mass $\delta^{2j}$ and each
  other vertex has mass $\delta^{2j+2}$.

All weights are strictly positive. Concentric polygons with radial
connections give a planar embedding. Deleting at most two vertices on
different rings leaves each ring connected and leaves a common
surviving column. If both are deleted on one ring, the other rings
connect through a surviving column and each remaining vertex on the
damaged ring has a neighbor on an intact ring. This proves
3-connectivity.

## 4. Exact tuning at positive mass

In one character with parameter $t$, write the stiffness minus
$\lambda$ times mass in coordinates $x_j=\delta^{-j}z_j$ on path $j$.
The connecting spring contributes

$$
 K_j |z_{\mathrm{far},j}-\delta z_{\mathrm{root},j-1}|^2 .
$$

All other stiffnesses in these coordinates are unscaled, and the
masses are one at roots and $\delta^2$ elsewhere. The congruent pencil
extends analytically to $\delta=0$. There it is a direct sum with
exactly the grounded ends of Section 2. The zero internal masses at
this auxiliary limit make the internal block positive definite for
every finite $\lambda$. Its Schur complement on the roots is

$$
 \operatorname{diag}_{0\le j\le\ell}(d_j+f_j(t)-\lambda).
$$

For each $m=0,\ldots,\ell$, at the initial parameters its determinant
has simple roots $j+m$. In neighborhoods of these finitely many
points elimination remains analytic. The simple-root implicit function
theorem therefore gives analytic eigenvalue branches. At zero scale
the branch labeled $(j,m)$ is exactly $d_j+f_j(t_m)$ under small
coefficient changes.

Impose the equations $\lambda_{jm}=j+m$ for $j+m\le\ell$ except
$(0,0)$. For every $j>0$ the $m=0$ equation has derivative one in
$d_j$ and zero in all residues. Use also $\ell-j$ distinct reserved
coefficients for the positive modes in this path. For $j=0$ use all
$\ell$ reserved coefficients and no constant. In each block the
positive-mode submatrix is a square Cauchy matrix times an invertible
row scaling. Cross-path derivatives vanish at zero scale. Hence the
entire square Jacobian is nonsingular. A second application of the
implicit function theorem solves all the equations together for
sufficiently small positive $\delta$. Positivity persists, and the
omitted zero eigenvalue is exact by connectedness and the constant
displacement.

To exclude extra modes, take the inertia at $\lambda=\ell+1/2$.
At zero scale the internal block is positive and the Schur complement
has precisely $\ell-m+1$ negative entries and no zero for
$0\le m\le\ell$. This inertia persists for our small positive scale.
Since the mass matrix is now positive definite, the prescribed levels
already exhaust that count. For $\ell<m\le N/2$, the stiffness strictly
increases in positive definite order from sector $\ell$, because all
$c_i$ are positive and $t_m>t_\ell$. The mass matrix is unchanged, so
even the lowest eigenvalue exceeds $\ell$.

Finally each $k\le\ell$ occurs once at $m=0$ and once in each of the
two conjugate characters for every $1\le m\le k$. There is no Nyquist
exception since $\ell<N/2$. This gives exactly $1+2k$ and proves the
theorem. All singular limits were used only to obtain an invertible
local system and a spectral count. The resulting graph is finite
with strictly positive masses and springs.
