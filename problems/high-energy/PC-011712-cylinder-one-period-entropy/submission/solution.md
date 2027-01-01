# PC-11712 · One-period evolution on the conformal cylinder image and the replica-free four-dimensional logarithm

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Replica-free conformal derivation of holographic entanglement for a cylinder](https://openrsi.foundation/openrsi-physics/commons/p/PC-011712/)

**Partial result**

The transformed vacuum has a positive one-period transfer operator. A relative-entropy identity isolates a term missed by treating it as thermal and gives finite-regulator two-sided bounds. In four dimensions the planar modular-response kernel fixes the entire cylinder logarithm without a replica index. Its coefficient −c/(2R) per unit length agrees with a direct Einstein area calculation.

The comparison bounds do not determine the finite extensive part of the entropy or prove general-dimensional equality with the area. The nonlocal shape kernel fixes a universal logarithm using locality of the regulator-independent logarithmic term. Power divergences depend on regulator matching.

## Geometry and the one-copy state

Let $p=d-2-n$ and denote the $n$ straight coordinates by $y$. For $0\le u<\infty$ use dimensionless time $\tau$ and
$$t=\frac{R\sinh\tau}{\cosh u+\cosh\tau},\qquad r=\frac{R\sinh u}{\cosh u+\cosh\tau}.$$
The null coordinates $r\pm t=R\tanh[(u\pm\tau)/2]$ show that this covers the domain $r+|t|<R$. Multiplication of the flat metric by $(\cosh u+\cosh\tau)^2$ gives
$$ds^2=R^2[-d\tau^2+du^2+\sinh^2u\,d\Omega_p^2]+(\cosh u+\cosh\tau)^2dy^2.$$
The box remains of coordinate volume $L^n$. Dividing by its image proper volume would introduce a spurious time and position dependence. At zero time the cutoff $r=R-\epsilon$ gives $e^{u_{\max}}=2R/\epsilon-1$.

In Euclidean signature replace the hyperbolic functions of time by circular ones. The two sides of the cut are $\theta=0,2\pi$ and $(u,\theta)=(0,\pi)$ represents flat infinity. Impose vacuum regularity by the original path integral there. The coefficient of $dy^2$ now varies as $(\cosh u+\cos\theta)^2$. Correlations follow by Weyl transport of flat vacuum correlations with local anomalous terms for metric variations. Equivalently with a common transported regulator take a fixed canonical representation on the slices and absorb time-dependent measure identifications into the transfer operators. Let $B$ evolve from zero to $\pi$. Reflection gives
$$U=B^\dagger B,\qquad \rho=U/\mathrm{Tr}\,U,\qquad
S(\rho)=\log\mathrm{Tr}\,U-\mathrm{Tr}(\rho\log U).$$
Any scalar Weyl normalization cancels. Local regulator and cut terms must be transported with the state. One can use a reflection-symmetric infrared cap around flat infinity before taking limits.

## The absent term in a clock variation

Work at a finite regulator with positive invertible full-period transfers, keeping the reflection symmetry for the scaled steps. A natural suggestion is to multiply every Euclidean time step by a common $\lambda$ while retaining its instantaneous Hamiltonian and compute $S_{\rm clk}=(1-\partial_\lambda)\log Z_\lambda|_1$, $Z_\lambda=\mathrm{Tr}\,U_\lambda$. Ordinary differentiation gives
$$S_{\rm clk}-S(\rho)=\mathrm{Tr}\,\rho\left[\log U-U^{-1}\partial_\lambda U_\lambda|_1\right].$$
This vanishes for mutually commuting generators. It is not a general Ward identity. For a symmetric three-step transfer
$$U_\lambda=e^{-\lambda a\sigma_z/2}e^{-\lambda b\sigma_x}e^{-\lambda a\sigma_z/2}$$
the eigenvalues are $e^{\pm h_\lambda}$ with $\cosh h_\lambda=\cosh(\lambda a)\cosh(\lambda b)$. The difference is $(h_1-h'_1)\tanh h_1$. It is nonzero for $a=b=t>0$ sufficiently small since $h_\lambda=\sqrt2\lambda t(1+\lambda^2t^2/12+O(t^4))$. Reflection positivity alone is insufficient.

There is an alternative comparison using any static reference $K_0$ and $\sigma=e^{-K_0}/Z_0$. With $K=-\log U$,
$$S(\rho)-S(\sigma)=\mathrm{Tr}[(\rho-\sigma)K_0]-D(\rho\Vert\sigma)
=\mathrm{Tr}[(\rho-\sigma)K]+D(\sigma\Vert\rho).$$
It gives upper and lower bounds without varying any period. For example take $K_0$ to be $2\pi$ times the zero-time image Hamiltonian. The upper correction now involves an equal-time energy difference. For any surrogate $K_a$ with $\|K-K_a-\mathrm{const}\,I\|\le\eta$, the lower correction is at least $\mathrm{Tr}[(\rho-\sigma)K_a]-\eta\|\rho-\sigma\|_1$. In finite dimension one rigorous choice uses $U$ rescaled to spectrum in $[\delta,1]$ and $K_a=\sum_{l=1}^{m}(I-U)^l/l$, with remainder at most $(1-\delta)^{m+1}/[(m+1)\delta]$ by functional calculus. This is an operator approximation on one Hilbert space. It has no uniform continuum accuracy if $\delta$ collapses. Suppression of relative entropy at order $1/G_N$ cannot be inferred from periodicity.

## A term that can be fixed without that approximation

Consider $d=4,n=1$. In the flat metric transported back from the image, the logarithmic UV coefficient is local. For a parity-even theory and a time-symmetric smooth cut in flat space the dimension-two curvature densities are the intrinsic Euler density and
$$\mathcal K=K_{ij}K^{ij}-K^2/2.$$
Here $K$ denotes the mean curvature trace. This basis follows by the Gauss equation. There are no box-end contributions per unit length in the infinite-volume limit. The cylinder is intrinsically flat. Its entire log coefficient can therefore be measured by the planar susceptibility, since compactly supported planar shape variations integrate the Euler term to zero.

Use a static normal displacement $f$ on the plane. The field-theory modular perturbation result of Faulkner, Leigh and Parrikar gives the separated second variation $-2\pi^2 C_T/(5|y-y'|^6)$. In a shell $\epsilon<|z|<\ell$ the fourth-order term of $f(y+z)$ has angular average $|z|^4\Delta^2 f/64$ in two dimensions. Including the angular integral and half for the Hessian gives
$$S_{\log}^{[2]}=-\frac{\pi^3 C_T}{160}\log(\ell/\epsilon)\int(\Delta f)^2\,d^2y.$$
The lower Taylor terms are power divergences. In distribution language the fourth-order scale residue is fixed under addition of finite local contact terms proportional to $\Delta^2\delta$ because they have exactly the homogeneous degree of the kernel. Here the logarithm is defined by the standard scale anomaly, with no separately imposed running defect coupling. On a graph $\int\mathcal K=\frac12\int(\Delta f)^2+O(f^3)$ by two integrations by parts. Thus $C_T=40c/\pi^4$ gives the local coefficient $-c\mathcal K/(2\pi)$. This determines a curvature coupling from small displacements without expanding the whole cylinder about a plane.

The principal curvatures are $1/R,0$. Integrating and using $R$ for the macroscopic scale gives
$$S_{\log}/L=-\frac{c}{2R}\log(R/\epsilon).$$
The logarithm is equivalently the term linear in $u_{\max}$ on the image. The relation between the cutoffs changes only the finite term in this logarithm.

## Comparison with Einstein area

For AdS radius $\ell_A$ let the bulk radius be $r(z)$ in Poincaré coordinates. The area density is
$$\frac{\mathcal A}{L^n}=\ell_A^{d-1}|S^p|\int_\epsilon dz\,z^{1-d}r^p\sqrt{1+r'^2}.$$
Its Euler equation gives $r''/(1+r'^2)-(d-1)r'/z-p/r=0$, hence $r=R-pz^2/[2(d-2)R]+\cdots$. In four dimensions $r\sqrt{1+r'^2}=R-z^2/(8R)+\cdots$. Thus the log coefficient of area divided by $4G_5 L$ is $-\pi\ell_A^3/(16G_5R)$, exactly the answer above by the Einstein stress-tensor normalization $c=\pi\ell_A^3/(8G_5)$. This comparison used the stress normalization and a geometric area calculation independently.

The undetermined quantity is the finite modular response of the one-period state. In higher dimensions further local invariants can contribute. Matching just the planar susceptibility and image one-point functions does not control that nonlocal response.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011712/)

- [PC-011712 in the official repository](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/585.json).
- [Casini, Huerta and Myers](https://arxiv.org/abs/1102.0440), [geometry of the cylinder map, Sec. 6.3](https://arxiv.org/abs/1407.8171).
- [Faulkner, Leigh and Parrikar, Eq. (6)](https://arxiv.org/pdf/1511.05179), [Lewkowycz and Parrikar on shape variations](https://arxiv.org/abs/1802.10103).

## Prior work on this problem

The deformed-hyperboloid map appears in arXiv:1407.8171 and the planar modular susceptibility is Eq. (6) of arXiv:1511.05179. The logarithmic coefficient itself is known. I combine these ingredients with a one-period thermal comparison, a noncommuting countercheck, and a replica-free UV matching calculation. No earlier solution was found for this issue ID.
