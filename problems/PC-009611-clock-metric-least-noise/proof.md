# A covariant clock-field metric instrument with an exact least-decoherence limit

Qingyun Qian and Huai-Ming Yu

## Scope and geometry

An existence answer is possible if general covariance is taken to mean covariance of the full equations and probability law under spacetime diffeomorphisms, allowing additional physical fields. Use a hypersurface-orthogonal clock medium with no expansion or shear, a scalar gravitational constraint and a fixed total rest mass. This is a preferred-frame model. It does not derive an invariant noise on a Minkowski vacuum. An elliptic update across a physical leaf is a substantive nonlocal assumption.

Set $\hbar=1$. The classical variables include a scalar T with timelike gradient and metric g. Define the lapse $N=(-c^2g^{-1}(dT,dT))^{-1/2}$ and transport by the future normal vector u with $uT=1$. Impose zero extrinsic curvature of the leaves. Choose any initial smooth compact connected Riemannian three-geometry h without boundary. In labels carried by u these equations give
$$g=-c^2N^2dT^2+h_{ij}(x)dx^i dx^j.$$
The spatial metric is initial data, transported unchanged. The remaining lapse equation below fixes the metric given the record. In particular $R_{TiTj}=c^2N D_iD_jN$ in the convention with positive static tidal Hessian. A spatially varying lapse has invariant curvature, not just a relabelled time. The congruence can be accelerated. Its support and clock switching are idealized, with no Einstein stress constraint.

Use a spectral cutoff of the intrinsic scalar $-D^2$ on a leaf, keeping complete nonzero eigenspaces with eigenvalues $\lambda_j\le\Lambda^2$ and real orthonormal functions $f_j$. Remove the mean mass, as required by the compact Poisson equation. For point particles let $M_j=\sum_p m_p f_j(x_p)$, bounded commuting multiplication operators on the position Hilbert space with volume measure h. Put
$$V_j=-4\pi G e^{-\sigma^2\lambda_j}/\lambda_j.$$
Equivalently use one heat smearing of width parameter $\sigma^2/2$ at each vertex. The scalar potential of record r is $\phi_r=\sum f_j V_j r_j$. It solves the leaf Poisson equation for the twice-smoothed record. All geometry, projections, measures and transports are defined by fields. Changing basis in degenerate eigenspaces rotates the records and kernels together.

## One cycle of clock duration h₀

Write $\delta=h_0$. At the beginning of the cycle use a real positive precision matrix $\Gamma$ and the leaf instrument
$$M(r)=\det(\delta\Gamma/(2\pi))^{1/4}
 \exp[-\delta(r-M)^t\Gamma(r-M)/4].$$
Here M without parentheses is the column of mass modes. Integration of $M(r)^\dagger M(r)$ gives identity by the joint spectral theorem. Conditional on a mass configuration x the record has mean $M(x)$ and covariance $(\delta\Gamma)^{-1}$. In general its mean is the conditional quantum expectation. There is genuine backreaction.

Use a smooth nonnegative pulse b supported strictly inside the first half of the unit interval, integral one. During cycle k set
$$N=1+c^{-2}b((T-k\delta)/\delta)(\phi_r-\min_{\Sigma}\phi_r).$$
This constraint fixes the homogeneous clock convention by the minimum lapse. Every finite record gives a smooth Lorentzian metric with $N\ge1$, including extreme Gaussian tails. Leafwise potential differences and forces are independent of the added constant. The lapse, determined on the physical slice, is held through a smooth pulse. The construction is not a white-noise spacetime metric at finite c.

Specify the matter law as a stroboscopic medium. During the first half trap the particles in the comoving labels, accumulating the rest action $-\sum m_p c^2\int N\,dT$. During the remaining time with $N=1$ let them propagate by the intrinsic free Hamiltonian $H_0=-\sum D_p^2/(2m_p)$ with integrated duration $\delta$ (double mobility in half the cycle). The supported-particle phase, modulo a common phase at fixed total mass, is exactly
$$U(r)=\exp[-i\delta M^t V r].$$
The coupling is to the metric proper time. Holding and releasing matter is part of the dynamics. One may also use bounded hopping in a regulated matter space with diagonal densities. Write $K(r)=e^{-i\delta H_0}U(r)M(r)$. The joint state assigns a set of records E the positive trace-class operator $\int_E K(r)\rho K(r)^\dagger dr$. Classical fields are its deterministic record image. Completeness gives total probability one, including with spectator systems, and composition gives consistency of the history laws. In particular the lapse has not been sampled independently of the conditioned matter.

Under a simultaneous diffeomorphism of g, T and the matter data, the normal transport, spectral projectors, volume integrals and slice minimum pull back, the matter spaces are related by the induced unitary, and the record measure is unchanged up to orthogonal basis change. The optimal precision below is a spectral function of the same leaf operator. This verifies covariance without any external coordinate lattice. Choosing a different physical congruence at fixed geometry can change the predictions.

## Exact optimization

Take position matrix elements with mass vectors m and n, set $d=m-n$. Completing the square centers the record integral at $(m+n)/2$. Before free propagation the multiplier is
$$\exp\{-i\delta(m^tVm-n^tVn)/2-\delta d^t D d/2\},
\qquad D=\Gamma/4+V\Gamma^{-1}V.$$
Put $A=-V>0$. Without assuming commutation,
$$D-A=(\Gamma/2-A)\Gamma^{-1}(\Gamma/2-A)\succeq0.$$
Thus the whole kernel has a least element attained at $\Gamma=2A$, uniquely for equality on all retained modes. This is a finite-step statement for independent Gaussian monitoring followed by the specified reciprocal feedback. It makes no optimization claim over arbitrary hybrid theories. Nontrivial precision mixing cannot improve even one quadratic form below this minimum.

## Limit and normalization

At fixed spatial regulators take $\delta\downarrow0$ and $c\uparrow\infty$ with $\log(1/\delta)/(c^2\delta)\to0$ in fixed reference units. Each record is a mixture of Gaussians with uniformly bounded centers. A union bound over a fixed duration and finitely many modes controls all spatial derivatives of $N-1$ of any fixed order in probability by
$O(c^{-2}\sqrt{\log(1/\delta)/\delta})$. The stronger displayed scaling also makes $g_{TT}+c^2+2b(\phi_r-\min\phi_r)$ small in probability. This is a weak metric and slow-motion limit, with a stochastic potential interpreted through integrated impulses. It is not convergence of ordinary time derivatives of white noise. The conditional mean potential gradient is Newtonian with the fixed smearing, and its integrated innovation covariance is $\delta V\Gamma^{-1}V$ per cycle.

The exact multiplier is a semigroup step generated by the bounded interaction and dephasing terms. The product formula with the strongly continuous free unitary group on trace class yields
$$\dot\rho=-i[H_0+\tfrac12 M^tVM,\rho]-\tfrac12\sum_{ij} A_{ij}[M_i,[M_j,\rho]].$$
For flat increasing periodic boxes this gives Fourier multipliers $-4\pi G e^{-\sigma^2 k^2}/k^2$ and its positive magnitude. With a fixed nonzero smearing one may first raise the spatial cutoff and then take the box limit for fixed localized configurations. Gaussian decay bounds the ultraviolet tail, and the missing small ball contributes $O(k_{\min})$ in three dimensions by shell counting. The interaction has the usual one-half for pair double counting and the identical positive magnitude governs decoherence. The zero-mode clock offset cannot affect this result within a mass sector. The formula agrees with the regularized Newtonian least-decoherence model, while the clock sector explicitly states the extra price paid in this covariant extension.

## Sources

- [PC-9611](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9611)
- [Tilloy and Diósi, Newtonian least decoherence](https://arxiv.org/abs/1706.01856)
- [Covariant path integrals for hybrid gravity](https://arxiv.org/abs/2302.07283)
- [Metric fluctuations in postquantum gravity](https://arxiv.org/abs/2605.05375)
- [Limits on Lorentz-invariant noise](https://blog.marcsperzel.com/papers/html/dp-preferred-time.html)
