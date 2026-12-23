# PC-6588 | A residue geometry for Einstein trees

We use a complex polar geometry, with a specified volume and helicity grading. Positivity of a real region is unnecessary for this version of the question. The boundary prescription is a system of linear equations on a **single** space for each multiplicity. There is no triangulation choice or distinguished momentum shift in that system.

## Space and form

Let $X_n$ be the affine complete intersection $L R^t=0$, where $L,R$ are the two $2\times n$ spinor matrices. Use the Gorenstein volume

$$
 \omega_n=\mathop{\rm Res}_{P=0}
 \frac{\bigwedge_i(d^2\lambda_i\wedge d^2\tilde\lambda_i)}
 {\prod_{\alpha,\dot\alpha}P_{\alpha\dot\alpha}},\qquad P=LR^t ,
$$

with fixed ordering of the four equations. Under $(\lambda_i,\tilde\lambda_i)\mapsto(t_i\lambda_i,t_i^{-1}\tilde\lambda_i)$ it is invariant. Work equivariantly, retaining the frames. The polar arrangement consists of the zeros of $s_I=(\sum_{i\in I}p_i)^2$ for distinct unordered stable splits. Add the blowups of $\lambda_i=0$ for positive helicity and $\tilde\lambda_i=0$ for negative helicity, in label order using proper transforms. Only generic exceptional divisors are needed. One may further resolve intersections and pull the form back without new choices of data.

On $X_n$ for $n\ge5$ prescribe $\Omega_n=f_n\omega_n$ as follows.

1. $f_n$ is Lorentz invariant, weight $-2h_i$ at leg $i$ with $h_i=\pm2$, and of degree four under simultaneous unit-degree scaling of **all spinors**. Remove powers of the gravitational coupling.
2. Only simple poles along the reduced arrangement are allowed. At a generic component use the local channel coordinate $s_I$. The coefficient of the pole, in the trivialization $\omega_n$, is

$$
 (s_I f_n)|_{s_I=0}=\sum_{h=\pm2} f_{I\cup\{P^h\}}\,
 f_{I^c\cup\{(-P)^{-h}\}},\qquad P=-\sum_{i\in I}p_i .
$$

Here and below use the stripped convention with positive propagator residue. Equivalently the top-form residue is this product times the Gelfand–Leray volume $\omega_n/ds_I$. The internal frame cancels. Use the appropriate three-point branch on collinear components.
3. Use the three-point seed $\langle12\rangle^6/(\langle23\rangle^2\langle31\rangle^2)$ for $--+$ and its parity and label images, zero otherwise. To avoid any extra rank-one divisors at four points use the following finite seed rule. For two minus and two plus choose a minus $i$ and plus $j$, shift $\tilde\lambda_i\to\tilde\lambda_i-z\tilde\lambda_j,\ \lambda_j\to\lambda_j+z\lambda_i$. For each split separating them evaluate the two three-point seeds at the root of $s_I(z)=0$, sum the internal helicities and divide by **unshifted** $s_I$. Sum the splits. Other four-point helicities vanish. This is the four-point residue theorem using the [Einstein large-shift falloff](https://arxiv.org/abs/hep-th/0702032).

The output on the blown-up space is the pullback. Reading its coefficient in the pulled-back volume gives the stripped amplitude.

## Why the prescription determines a form

On rank-two $L$ the space is a vector bundle of fiber dimension $2(n-2)$. Rank-one $L$ gives dimension $(n+1)+2(n-1)=3n-1$ and rank zero gives $2n$. For $n\ge5$ the boundary of this chart has codimension at least two in expected dimension $4n-4$. No further component can live there, by the four-equation dimension bound. Thus the equations form a complete intersection, generically reduced, without embedded components. The full-rank chart is smooth and the complete intersection is Cohen–Macaulay, so Serre's criterion gives normality. The same dimension estimate holds for $R$.

On the generic channel the partial momentum is a nonzero rank-one matrix. The simple transverse coordinate follows by varying the partial momentum freely with the other side compensating, since the differential of a spinor product sum is onto if either spinor matrix on that side has rank two. For a two-leg collinear split one of the two matrices still has rank two generically. More explicitly the two sides at fixed null momentum are products of spinor-sum fibers. For a side of $m\ge3$ the full left rank fiber has dimension $4m-4$, and rank one at **fixed nonzero** momentum has dimension $3m-2$ (the column line is fixed). At $m=2$ the two branches have equal dimension. Zero partial momentum has smaller total dimension, since a zero fiber has dimension $4m-4$ for $m\ge3$ and five for $m=2$. At $n\ge5$ at most one side has size two. This also explains why separate generic collinear branches suffice. Distinct splits are independent as divisors since the two subconfigurations can vary freely subject to their own momentum sums, with the two-leg branch already fixed.

Two answers differ by a function regular in codimension one and hence polynomial on $X_n$. Each monomial in this weight space needs at least four spinors **per leg**, whereas total degree is four. The multigraded quotient cannot create such a monomial. This kills all contact ambiguity. Existence follows independently from local Einstein trees. Two derivatives per vertex and one inverse square per internal edge give the stated degree. A polarization reference can be chosen nonsingular at any generic divisor and changed by a Ward identity. Only physical propagators can give poles and their residues are the transverse helicity sums. Thus the local existence argument and the uniqueness argument together identify the output without using any higher-point amplitude as input.

For direct evaluation set $Q=\prod_I s_I$. Solve for a polynomial $N=Qf_n$ of degree $4+4\#\{I\}$, imposing the weights and reducing by the four momentum equations. On each branch impose $N=(Q/s_I)\sum f_L f_R$ by clearing lower denominators on a dense chart. These are finite linear conditions. No numerator interpolation at collinear zeroes alone is invoked.

## Exceptional order

At a generic positive-helicity soft center use $\lambda_s=\tau(1,z)$, solve momentum conservation for two hard dotted spinors with nonzero angle bracket, and keep the other spinors fixed. The volume has a factor $\tau\,d\tau\wedge dz$ times a nonsingular hard volume. In the coefficient the two-particle boundaries through this center yield the leading soft factor

$$
 f_n=\tau^{-3}\left(\sum_{a\ne s}
 \frac{[sa]\langle xa\rangle\langle ya\rangle}
 {\langle sa\rangle\langle xs\rangle\langle ys\rangle}\right) f_{n-1}
 +O(\tau^{-2})
$$

in standard soft spinor conventions with undeformed soft spinor $(1,z)$ inside the sum. The overall sign tracks the convention for the three-point seeds and $s_{ij}$. This is the [tree soft theorem](https://arxiv.org/abs/1404.4091), also obtained by attaching the soft leg to each hard external line. The polarization scales as $\tau^{-2}$ and the propagator supplies one more inverse power. Internal attachments have no such generic propagator. Thus the **form** has a double exceptional pole when the displayed coefficient is nonzero. Its lower terms are determined by the same linear solve. Parity reverses the soft chart. This is a geometric reason to allow more than logarithmic forms.

For context see [Towards the Gravituhedron](https://arxiv.org/abs/2012.15780), [MHV uniqueness](https://arxiv.org/abs/2412.08713) and the [Segre determinant ambiguities](https://arxiv.org/abs/2610.08252). This is a boundary-value characterization on kinematic space with physical sewing data. It does not give a positive Grassmannian region or derive the helicity weights from an unlabelled polytope.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
