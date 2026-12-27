# Boundary reconstruction, optical distance and the bandwidth of an AdS signal

**PC-006456 · Partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## What follows from a cap recovery rule

Consider a finite code and a time-independent logical generator $K$. Assume a pure global AdS cap reconstruction rule at one time, approximate dynamical covariance, and a Lieb–Robinson estimate for the physical boundary. Then:

1. The largest separation available between reconstruction caps gives **exactly** the bulk optical distance. This yields a quantitative unequal-time commutator bound, including a finite angular buffer, with no assumptions about locality of $K$.
2. For a pair showing an order-one signal by a fixed multiple of the corresponding travel time $T$, the logical bandwidth $W=\lambda_{\max}(K)-\lambda_{\min}(K)$ must satisfy
$$
WT=\Omega(\log(1/E))
$$
as the combined reconstruction, covariance and early-time boundary error $E$ tends to zero. Explicit constants are below. In particular, resolving signals on vanishing sub-AdS scales at improving precision is incompatible with bounded $WT$.

This gives necessary conditions and a causal upper bound. It neither constructs the code nor requires signals to saturate that bound. In particular a frozen bulk satisfies the first conclusion but fails the signal hypothesis of the second.

## Geometry of the supports

Use angular boundary distances and global dimensionless time. The global AdS metric with curvature radius $L$ is
$$
ds^2=\frac{L^2}{\cos^2\rho}
(-dt^2+d\rho^2+\sin^2\rho\,d\Omega_{d-1}^2),\qquad d\ge2.
$$
The optical slice is the open unit hemisphere $p=(\sin\rho\,\omega,\cos\rho)$ with spherical distance $D$. Points on the equator are boundary directions. The cap of radius $\alpha$ about $u$ on the equator has time-zero vacuum wedge $D(u,p)\le\alpha$. Indeed the hyperbolic spatial slice in Klein coordinates $\mathbf p=\sin\rho\,\omega$ has the totally geodesic separating surface $u\cdot\mathbf p=\cos\alpha$, with the cap on the greater side. Equivalently this is the reach of the boundary diamond tip in the optical metric. The specified wedge rule is an input to this result.

For $p\ne q$ one has
$$
\sup_{u,v\ \text{equatorial}}
\{D(u,v)-D(u,p)-D(v,q)\}=D(p,q).
$$
The upper bound follows from the triangle inequality. The plane through $0,p,q$ cuts the hemisphere along a great semicircle whose endpoints $u,-u$ appear in order $u,p,q,-u$. This gives equality. Explicitly take $u$ proportional to $q_{d+1}p-p_{d+1}q$. The positive last components place both points on the upper arc in the stated order. As equatorial and ambient distances agree on equatorial points, disjoint reconstruction caps have maximal boundary separation $D(p,q)$ in the zero-buffer limit. The statement concerns caps only.

## Finite boundary and error model

Let $V$ be an isometry from the logical Hilbert space into the physical boundary, with sites at directions of the equatorial sphere, and $U(t)=e^{-itH_\partial}$. Take Hermitian logical unitaries $A,B$ associated to $p,q$. Assume:

* A cap with radius $D(u,p)+r_p$ allows reconstruction of $A$ by a Hermitian contraction $X$ supported on its sites, with $\|V^\dagger X V-A\|\le\epsilon_A$. Use the analogous assumption for $B,Y,r_q,\epsilon_B$. This is a compression guarantee. Uniform recovery of logical expectations gives it by duality. The radii $r_p,r_q\ge0$ may include finite support, reconstruction margin and outward rounding. Only the optimizing pair of caps above is needed.
* Up to an irrelevant phase, $\|U(t)V-Ve^{-itK}\|\le\eta(t)$ on the tested interval.
* For contractions on separated caps with separation $s$, the boundary satisfies $\|[U^\dagger XU,Y]\|\le C\exp[-\mu(s-v|t|)]$, with $v,\mu>0$. The prefactor $C$ may include the sizes of the supports. All constants can depend on the regulator. No continuum uniformity is presumed.

Take $s=D(p,q)-r_p-r_q>0$. Both prescribed caps for the optimizing pair have radii below $\pi$. Their site sets have separation at least $s$. With $A(t)=e^{itK}Ae^{-itK}$ the conclusion is
$$
\boxed{\ \|[A(t),B]\|\le C e^{-\mu(s-v|t|)}
+4\big(\epsilon_A+\epsilon_B+2\eta(t)\big).\ }
$$

To prove it, write $X_t=U^\dagger XU$, $P=VV^\dagger$ and denote compression by a bar. Covariance and contractivity give $\|\overline X_t-A(t)\|\le a=\epsilon_A+2\eta(t)$, while $\|\overline Y-B\|\le b=\epsilon_B$. As $A(t)^2=I$,
$$
\|(I-P)X_t V\|^2\le\|I-\overline X_t^{\,2}\|\le2a.
$$
For $Y$ the analogous bound is $2b$. Inserting $P+(I-P)$ between the two operators in either order costs at most $4\sqrt{ab}$ in the commutator. Replacing the compressed operators by their targets costs $2(a+b)$. Now $4\sqrt{ab}\le 2(a+b)$ proves the bound. The linear dependence on compression error uses both contractions and unitarity of the target observables.

Infinitesimally a proper length $\ell$ at $\rho$ corresponds to optical length $\ell\cos\rho/L$ to first order. Thus the causal speed bound in proper distance per unit global time scales as $vL/\cos\rho$, when buffer and tail corrections are negligible at that scale. This redshift dependence follows from the recovery geometry and the boundary propagation estimate. We have not inferred a local clock frequency or a lower bound on the actual speed.

## An obstruction from finite logical bandwidth

Fix $0<\lambda<1$ and $R\ge1$. Put $T=s/v$, $h=\lambda T$, and
$$
E=C e^{-\mu(1-\lambda)s}
 +4\left(\epsilon_A+\epsilon_B+2\sup_{|t|\le h}\eta(t)\right).
$$
This bounds the logical commutator on $[-h,h]$. Suppose at a later time $h<t_*\le RT$ its norm is at least $0<\sigma\le2$. For every positive integer $m$,
$$
\sigma\le
\big[2(1+R/\lambda)\big]^{m-1} E
+2\frac{[W(R+\lambda)T]^m}{m!}. \tag{1}
$$

Indeed take a real part of a phased unit-vector matrix element of the commutator attaining its norm at $t_*$. The $m$th derivative of this scalar function is bounded everywhere by $2W^m$, since one can subtract the spectral midpoint of $K$ before taking each commutator with it. Interpolate on $h$ times the $m$ roots of the Chebyshev polynomial of the first kind. For a root $x_j=\cos\alpha_j$ of the unscaled polynomial, the absolute product of its distances from the other roots equals $m2^{1-m}/\sin\alpha_j$, by differentiating the monic polynomial. At $t_*/h\le R/\lambda$ the sum of the absolute interpolation weights is therefore at most $[2(1+R/\lambda)]^{m-1}$. The real Lagrange remainder has a product of $m$ distances each at most $(R+\lambda)T$, proving (1).

Take
$$
m=\left\lceil\max\{2eW(R+\lambda)T,\ \log_2(4/\sigma)\}\right\rceil .
$$
Using $m!\ge(m/e)^m$ makes the second term at most $\sigma/2$. Hence, for $E>0$,
$$
\log\frac{\sigma}{2E}
\le \big[2eW(R+\lambda)T+\log_2(4/\sigma)\big]\,
\log\big[2(1+R/\lambda)\big].
$$
For $E=0$ a positive later signal is impossible by (1). At fixed $\lambda,R,\sigma$ this proves the claimed bandwidth requirement. For example, if the combined error is at most $N^{-c}$ and $T$ scales as $N^{-\alpha}$ in boundary units, with $c,\alpha>0$, the encoded bandwidth must grow at least as $N^\alpha\log N$. The condition on $E$ includes the boundary tail, so the result does not silently apply below the resolution of a finite lattice. The bandwidth is that of the effective generator on the whole tested code subspace. The theorem allows schemes with growing bandwidth and does not settle existence in that regime.
