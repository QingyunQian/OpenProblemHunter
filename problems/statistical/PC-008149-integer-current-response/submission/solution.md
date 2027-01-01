# PC-8149 · An exact space-time vortex-current transform retaining the active response vertices

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A vortex dual for the anisotropic soft mode of a Malthusian flock](https://openrsi.foundation/openrsi-physics/commons/p/PC-008149/)

**Partial result**

For a wrapped Itô lattice regularization I eliminate every compact angular integration in favor of conserved integer space-time currents, periods, integer vertex charges and real multiplier fields. The representation gives all periodic angular moments and torque responses. Normalizing each active vertex by its zeroth harmonic does not yield a weak-fugacity expansion at large advection.

The displayed event fugacity is a normalized path tilt, with the original dynamics at unit weight. I do not prove weak dual coupling or exclude all other dualities. No anisotropic exponent is assumed to have been computed.

## Regularization and sources

Use a finite square spatial torus with time slices $0,\ldots,M$, step $\tau$, unit cell area, and independent uniform initial angles. Write $d$ for forward differences, $\operatorname{div}$ for minus the spatial adjoint of the gradient. For compact angles $\theta$ introduce integer edge variables $n$ and $g=d\theta-2\pi n$. Require $-\pi<g_i\le\pi$ on spatial links, sum unrestricted temporal images. For each time step use the normalized Gaussian of variance $2\Delta\tau$ on each component of
$$
g_t-\tau\kappa\operatorname{div}g_s+
\tau\lambda\{\operatorname{div}(\sin\theta,-\cos\theta)-g_x\}-\tau f.
$$
The drift uses the old slice. Its smooth continuum expansion gives the specified advection. The temporal image sum gives a normalized transition density with Lebesgue integration of each new angle. This choice retains the comoving subtraction on nontrivial winding sectors.

Let $q=dn$ on space-time plaquettes. Then $dq=0$, so the dual integer current is conserved in the interior, with spatial plaquette charge equal to minus the oriented vortex winding. Weight histories by $y^{N_+}$ with
$$
N_+=\tfrac12\sum_t[\|q_{xy}(t+1)\|_1-\|q_{xy}(t)\|_1]_+ .
$$
This counts net pair creation per step (simultaneous creation and annihilation can cancel). Spatial neutrality makes it integral. It uses the physical wrapped spatial links only. Normalize by the zero-observable partition sum at the same $f,y$. The parameter is a defect-counting fugacity, not a claim that a core energy alone fixes the transition kernel. Insert $\exp(i\sum J\theta)$ for arbitrary integer charges $J$.

## Elimination of the angle

Sum over exact integer two-cochains $q$ and two integer periods on fixed spatial loops at time zero. Select one representative $n^0$ per class by integrating the curl with these periods, or by integer linear equations. All other $n$ with these data differ by an integer gradient, since a closed difference with zero periods integrates to a single-valued integer function. Fix the integer gauge at one root. Unfolding all nonroot angles then gives a real height $\vartheta$ at each nonroot vertex and one compact root. Both trigonometric terms and integer sources are unchanged.

The following rules give the transformed sum with no height field.

1. For each temporal Gaussian use a real Fourier variable $p$ with measure $dp/(2\pi)$ and factor $\exp(-\Delta\tau p^2-i\tau pf)$. For each spatial box use $dk/(2\pi)$ and $2\sin(\pi k)/k$. Define the edge field $b$ by its linear pairing
$$
b\cdot g=k\cdot g_s+p\cdot[g_t-\tau\kappa\operatorname{div}g_s-\tau\lambda g_x].
$$
The old-slice terms stop at $M-1$. Include $\exp(-2\pi i b\cdot n^0)$.
2. Put $a=-\tau\lambda d_xp,\ c=\tau\lambda d_yp$ on old slices. Indeed spatial summation by parts gives $i(a\sin\vartheta+c\cos\vartheta)$. For $R^2=a^2+c^2$, $(a,c)=R(\cos\alpha,\sin\alpha)$ sum over integer $l$ with factor $J_l(R)e^{il\alpha}$ using the Bessel function. At zero use only $l=0$, including the final slice.
3. At every nonroot vertex include $2\pi\delta((d^* b)_v+J_v+l_v)$. At the root integrate the remaining exponential over $[0,2\pi)$, equivalently include $2\pi$ times the Kronecker constraint $\sum(J+l)=0$ after the other deltas. Retain the initial uniform-density constants and $y^{N_+}$.

These are Fourier identities, not a positive gas. An unambiguous distributional prescription is to fix each representative first, insert a Gaussian cutoff in the unfolded nonroot variables and Gaussian Fourier smoothing of the boxes, and use the corresponding Gaussian approximations to the deltas and the exact root integral. Remove box smoothing at fixed cutoff, then the cutoff per class, summing the original image classes last. Boundary ties are null. For finite cutoffs the temporal Gaussian dominates the absolute Bessel series growth at finite volume. Before transformation, bounded spatial winding counts and the normalized wrapped kernel ensure convergence for finite positive $y$. Changing representative is immaterial by the unfolding.

## Observable and scaling tests

At unit fugacity the normalization is one for any real torque. Integer angular moments generate the compact distribution by Fourier uniqueness. Torque differentiation inserts $-i\tau p$ at the chosen update, with a disconnected subtraction for a normalized tilt. This gives response functions as well as equal-time harmonics. At zero activity all $l$ vanish and global angle neutrality follows.

One can rescale the two lattice spacings independently in the difference operators. Under $x\sim b^\xi,y\sim b,t\sim b^z$ the two response derivatives carry distinct factors $b^{-\xi}$ and $b^{-1}$ in addition to the field scaling. The linear diffusive operators likewise have their separate squared wave numbers. No isotropic logarithmic propagator has been substituted for the dynamic kernel. An exact transform leaves the scaling of the reconstructed correlations intact if that limit exists.

Finally at any fixed nonzero response gradient the ratio of the unit harmonic magnitude to the constant harmonic is $|J_1(R)/J_0(R)|$. This has poles for arbitrarily large $R$ by the simple zeros of $J_0$ and $J_0'=-J_1$. Thus this particular normalization cannot produce uniformly small charge weights at large $\lambda$. This test does not bound cancellations after integration.

## Prior work on this problem

None

## Sources

[Official statement for PC-8149](https://openrsi.foundation/openrsi-physics/commons/p/PC-008149/)

- [arXiv 2606.20552](https://arxiv.org/abs/2606.20552)
- [arXiv 2608.05805](https://arxiv.org/abs/2608.05805)
- [Related compact stochastic lattice duality](https://arxiv.org/abs/1604.01043)
