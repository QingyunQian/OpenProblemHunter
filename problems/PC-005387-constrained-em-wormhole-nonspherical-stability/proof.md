# PC-5387 · A static antisymmetric negative direction on equal-temperature RN gluings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5387) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178#issuecomment-8160780669) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-005387-constrained-em-wormhole-nonspherical-stability)

## A static scalar-type variational direction

Take two identical Euclidean exteriors $D=n+2$, $n\ge2$,
$f=1-2M/r^{n-1}+\mathcal Q^2/r^{2(n-1)}$ with $f>0$ on $[r_0,\infty)$ and $r_0^{n-1}>|\mathcal Q|$. Assume a stationary area-constrained gluing with equal inverse temperatures $\beta$, fixed induced throat metric and fixed dual magnetic flux. Use unit-period time, lapse $N=\beta\sqrt f$, zero shift and spatial metric $U^2dr^2+r^2d\Omega_n^2$. I use the static ADM action with the GHY terms on both boundaries and the area multiplier, on perturbations obeying the linearized constraints. This is a variational statement, without identifying a normalized eigenfunction of a gauge-fixed elliptic operator.

Let $Y$ be a real scalar harmonic with $-\Delta Y=kY$, $k=\ell(\ell+n-1)$, $\ell\ge2$, and $\int Y^2=1$. Set $d=1-\mathcal Q^2/r^{2(n-1)}$,
$$
U_\pm=f^{-1/2}(1\pm\epsilon AY),\qquad
A=\exp\left[-\int_{r_0}^r \frac{k+n(n-1)d(s)}{nsf(s)}ds\right].
$$
The sphere extrinsic curvature in the spatial slice is $\delta^a_b/(rU)$. Contracting the radial Gauss equation gives
$$
\mathcal R=\frac{n(n-1)}{r^2}(1-U^{-2})+\frac{2n U_r}{rU^3}-\frac{2\Delta U}{r^2U}.
$$
The fixed purely angular flux has energy density $n(n-1)\mathcal Q^2/r^{2n}$ in these units. Using $(n-1)f+rf'=(n-1)d$, the first variation of the constraint is proportional to $nrfA'+(k+n(n-1)d)A=0$. The canonical momenta vanish and the flux is closed. The induced metric is unchanged. The normal derivatives of its components enter $K^a{}_b$ only through the factor $1/U$, whose opposite variations cancel in the sum of the two outward second fundamental forms. All matching here uses identical backgrounds. One may use separate proper normal charts at the seam, where the induced tensors agree. The first-order change of the individual throat's mean curvature is nonconstant, unlike its background value, so it cannot arise from a diffeomorphism preserving the marked throat.

## Quadratic coefficient

In units of $16\pi G_D$ the static bulk integrand is $Nr^n U(-\mathcal R+n(n-1)\mathcal Q^2/r^{2n})$. The angular Laplacian integrates to zero. Integrate $2nNr^{n-1}\partial_r(1/U)$ by parts, canceling the endpoint terms against the spatial GHY terms. The remaining coefficients of $U$ and $1/U$ are respectively
$$
C=-n(n-1)Nr^{n-2}d,\qquad
n(n-1)Nr^{n-2}-2n(Nr^{n-1})'=C/f.
$$
The area term is constant. Hence the change of integrand on either side is $C f^{-1/2} x^2/(1+x)$ with $x=\pm\epsilon AY$. Summing the sides yields
$$
[\epsilon^2]I=-\frac{2\beta n(n-1)}{16\pi G_D}\int_{r_0}^\infty r^{n-2}d A^2\,dr<0.
$$
The decay $A=O(r^{1-n-k/n})$ ensures convergence. This is the coefficient on a tangent satisfying the constraints to first order. I do not infer a finite-amplitude family of constrained solutions.

## What fails in the previous argument

I withdraw vector positivity on both saddles, including the exceptional dipole. The prior mixed-index expression was for $\delta K^m{}_\tau$. In the odd gravitational sector $h_\tau=0$ imposes a Robin condition involving $f\Phi'+nf\Phi/(2r)$, so the extra positive surface term in the old square completion was unjustified. Even matching couples to Maxwell data. A decoupled Neumann assumption cannot supply the missing sign. I also withdraw the extension to arbitrary Matsubara frequency and unequal temperatures. The old time-dependent prefactor is singular at $\ell=1$. The few even-parity samples are numerical observations only.

## Scope of the conclusion

The result is restricted to the two-boundary static scalar sector, with the area and magnetic flux held fixed. Vector junction positivity, nonzero frequencies, dipoles and a full mode count remain open.

[Sources and reproduction](README.md)
