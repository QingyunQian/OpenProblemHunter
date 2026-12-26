# The unrestricted uncertainty-stress gauge can approximate any transfer of the correct mean

Consider a periodic three-dimensional snapshot. Write $u$ for the smooth solenoidal ensemble mean, $S=\mathrm{sym}\nabla u$, $\tau=-C$, $p=S:\tau$ and $\bar p$ for its spatial mean. Permit all smooth periodic symmetric divergence-free additions, including constants, without a separate stress-norm penalty. This is a change of representation in the budgets. The modified stress is not required to be a negative covariance. The actual ensemble and $V$ are never changed.

**Result.** Under the snapshot tests below, the $L^2$ closure of the attainable transfers is the entire hyperplane of scalar fields of mean $\bar p$. In particular if $\bar p>0$ one may make both the volume fraction of reverse transfer and its integrated magnitude arbitrarily small. One can equally well prescribe almost any reverse pattern while keeping the stress divergence fixed. No finite-volume reverse set must survive optimization in this class. The statement concerns an infimum, not necessarily a smooth minimizer of bounded norm.

## The adjoint obstruction

Normalize torus volume to one. Let $\mathcal B$ be the closed subspace of symmetric $L^2$ tensors with zero divergence. Smooth members are dense by Fourier truncation. The map $B\mapsto S:B$ has zero spatial mean by integration by parts. If $f\in L^2$ annihilates its range, then
$$
 fS=\mathrm{sym}\nabla v .
$$
Indeed the zero Fourier mode vanishes by the constant tests. At nonzero wavevector $k$ the orthogonal complement of the symmetric matrices killing $k$ consists of $\mathrm{sym}(k\otimes w)$. Inverting gains one derivative, giving periodic $v\in H^1$. The necessary compatibility condition in distributions is
$$
 {\cal I}(f S)_{ij}
 =\epsilon_{iab}\epsilon_{jcd}\partial_a\partial_c(f S_{bd})=0 .
$$
For a constant multiplier this vanishes identically.

Use the following checkable sufficient conditions:

1. The six independent compatibility equations and their 18 first derivatives, expanded by Leibniz, have rank 19 on the 19 formal symmetric first, second and third derivatives of $f$ at a dense set of points.
2. The set $\det S=0$ is empty or a regular surface. On a dense part of that surface the restriction of $S$ to the tangent plane is nonzero as a bilinear form.

No Gaussianity of $C$ or closure of the Navier–Stokes hierarchy is assumed.

## Why these local tests suffice for an L² multiplier

On every open set with a nonzero rank minor we can invert the smooth coefficient matrix locally in distributions. The undifferentiated $f$ drops out because ${\cal I}S=0$ and its derivatives vanish. Thus $\nabla f=0$ there. Density alone would not rule out a singular derivative supported on the exceptional set.

Away from $\det S=0$ the six original equations solve for the full Hessian of $f$ as smooth coefficients times $\nabla f$. To see invertibility diagonalize $S$ at a point with eigenvalues $a,b,c$. The diagonal block on $(f_{11},f_{22},f_{33})$ has rows $(0,c,b),(c,0,a),(b,a,0)$ and the off-diagonal entries multiply $f_{12},f_{13},f_{23}$ by $-c,-b,-a$. The determinant is nonzero. Taking the trace gives a scalar elliptic equation with smooth first-order terms. Interior regularity makes $f$ smooth there. It is therefore constant on every connected component off the surface, by condition 1.

In a patch of the regular surface, the possible jump of these constants multiplies the normal derivative of a surface delta in the compatibility equation. Its coefficient is the jump times
$$
 \epsilon_{iab}\epsilon_{jcd}\,n_a n_c S_{bd}
$$
for unit normal $n$. This vanishes precisely when the tangential restriction vanishes. Lower-order delta terms cannot cancel a normal delta derivative. Condition 2 eliminates any jump on every patch. The surface has zero volume, so $f$ is a single constant. Taking the orthogonal complement proves the result.

## A genericity result for resolved snapshots

These conditions hold for Lebesgue-almost every choice of real solenoidal Fourier coefficients on any finite truncation containing the wavevectors in [the verifier](verify.py) with independent sine and cosine polarizations. The proof has three parts.

* The rank minor is a polynomial in the coefficients at fixed position. The verifier exhibits a divergence-free trigonometric field with **integer** derivative data at zero. For twice the strain it gives a $19\times19$ minor equal to 2537711372650686424514560. It expands each derivative by subsets, checks the constant column vanishes and eliminates over the rationals. Thus the polynomial is nonzero. It suffices that the minor be nonzero at zero for the sampled field, because a nonzero real analytic function has a zero set with empty interior.
* At any point the strain evaluation spans trace-free symmetric matrices. Axis wavevectors with transverse polarizations produce the off-diagonals, and wavevectors $e_i+e_j$ with polarization $e_i-e_j$ give diagonal differences. At each position use translated sine waves. The zero matrix has codimension five, so generic maps from three dimensions avoid it. At every other singular trace-free symmetric matrix the rank is two. The determinant differential there is a nonzero multiple of contraction with $l\otimes l$ for a unit null vector $l$. It is nonzero on trace-free matrices. Parametric transversality therefore gives a regular surface.
* On patches with a smooth choice of null vector consider the second condition $l\cdot\nabla\det S=0$ on that surface. One can vary it without varying $S$ at the point. Add a translated cosine wave of wavevector $k$ and transverse polarization $b$. Its contribution to $\partial_l S_{ll}$ is $-(k\cdot l)^2(b\cdot l)$. Choose $k$ neither perpendicular nor parallel to $l$ and $b$ the projection of $l$ perpendicular to $k$. The listed axes and pair sums suffice, including axial $l$. Thus the two scalar conditions cut out codimension two in parameters and position. For generic coefficients the simultaneous set has dimension at most one, by the regular value theorem and Sard's theorem on the projection to coefficients. Where $l\cdot\nabla\det S\ne0$, the tangent plane projects isomorphically onto $l^\perp$ and the restricted bilinear form is nondegenerate. This proves the required density.

The listed polarizations suffice for the integer example. Genericity allows all transverse polarizations on those wavevectors. A turbulent invariant measure need not be absolutely continuous in coefficient space, so the snapshot tests remain important.

## Optimization and the meaning of recovery

Suppose $\bar p>0$. Fourier-truncate the symmetric divergence-free tensors, retaining increasing cutoffs, and least-squares fit $S:B$ to $\bar p-p$ in physical-space $L^2$ (use dealiased products for spectral data). The residual $\epsilon$ tends to zero by the theorem. For $p'=p+S:B$,
$$
 |\{p'<0\}|\le \epsilon^2/\bar p^2,\qquad
 \|(p')_-\|_2\le\epsilon .
$$
So high-amplitude tails in the original representation near any particular reconstructable scale need not persist. For $\bar p<0$ the infimum of $\|(p')_-\|_2$ is $-\bar p$ by Jensen and constant approximation. At zero mean the magnitude infimum is zero. These statements use the snapshot mean, not just a positive time average.

Neither $W=u_i\partial_j\tau_{ij}$ nor $(\partial_t+u\cdot\nabla)V$ nor the physical variance dissipation changes. In fact $p'=\nabla\cdot[(\tau+B)u]-W$. For any fixed mask $E$ of volume $0<e<1$, including a mask defined by the proposed joint recovery test, target $-a$ on $E$ and $(\bar p+ea)/(1-e)$ outside, $a>0$. For $\bar p>0$ the sign disagreement fraction tends to zero as the squared fitting error divided by the smaller squared margin. The very same argument works for a disjoint mask. Thus even statistical coincidence can be imposed or erased in the unrestricted gauge. A positive-volume persisting event in the vanishing-error limit is excluded, and there is no limiting conditional recovery statistic on such an empty set.

A fixed cutoff, a norm penalty, a demand of covariance realizability, or an exceptional ensemble can leave residual events. This argument does not settle their empirical correlation with recovery. It supplies an analytic unrestricted benchmark and a direct diagnostic for when a constrained measurement is needed. See [the uncertainty cascade](https://doi.org/10.1017/jfm.2025.10685) and [subgrid stress optimization](https://doi.org/10.1017/jfm.2022.123).
