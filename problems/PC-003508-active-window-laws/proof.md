# Window laws for polar and nematic fluids with a logarithmic wet regime

Qingyun Qian and Huai-Ming Yu

## Models and observable

Take the infinite-volume stationary limit of a periodic box first, excluding the spatial means, with a fixed isotropic ultraviolet cutoff $|k|\le1$. Measure the integrated density fluctuation $n$ in a ball $B_L$ of radius $L$ about a mean density $\rho_0>0$. The exponent refers to the power of $\rho_0|B_L|$ in its standard deviation. We work with continuum fluctuations, without particle discreteness. All diffusivities and the angular noise strength are one. Our models are linear, with a prepared ordered axis $x$ and rotations in the $xz$ plane. Write $\theta$ for a tilt, odd under reversal of the polar vector perturbation in the polar current, or the $xz$ director tensor perturbation in the nematic. Zero drift coefficients are used in this frame.

In both cases set
$$
\dot\theta=\Delta\theta+c\sum_{ij}A_{ij}\partial_j u_i+\xi+J,\qquad
\dot u=\Delta u-\nabla P+c A\nabla\theta,\qquad\nabla\cdot u=0 .
$$
Here $u$ is solvent momentum at unit mass density, $P$ imposes incompressibility, and $\xi$ is white noise of covariance 2 in space-time with the indicated cutoff. Noise need not satisfy detailed balance. Each term in the momentum equation is a divergence. We choose separately
$A=e_z e_x^\top+e_x e_z^\top$ (shear)
or $A=e_z e_x^\top-e_x e_z^\top$ (rotation). The second allows torque exchange with internal angular degrees of freedom, retaining linear momentum conservation. Take $c>0$ in the wet models. The dry model has the solvent removed, as for complete momentum loss to a substrate, equivalently $c=0$ in the particle equations.

The polar current gives $\dot n=\Delta n+\partial_z\theta+\nabla\cdot\eta$, $J=\partial_z n$. The nematic curvature current gives $\dot n=\Delta n+\partial_x\partial_z\theta+\nabla\cdot\eta$, $J=0$. The vector noise $\eta$ has independent components of covariance 2, independent of $\xi$. Both density equations conserve number. All first-derivative couplings of propagating fields are skew-adjoint after incompressible projection. The nematic density is downstream. Hence all nonzero modes decay.

## Spectra

Write $q=|k|,\ s=k/q,\ G=|(I-ss^\top)As|$. Only one transverse velocity couples, with Fourier coefficient $icqG$ in both directions. For the polar system set $W^2=s_z^2+c^2G^2$. The impulse from angular noise to density at time $t$ is $i s_z e^{-q^2t}\sin(qWt)/W$. For the nematic it is $-q^2s_xs_z e^{-q^2t}\sin(cqGt)/(cqG)$. At zeros take continuous limits. Integrate twice their squared moduli. The tilt contributions to the density structure factors are respectively
$$
S_P=\frac{s_z^2}{2q^2(q^2+W^2)},\qquad
S_N=\frac{s_x^2s_z^2}{2(q^2+c^2G^2)} .
$$
Conserved density noise adds exactly one for the nematic. In the polar case it adds between zero and one because the propagator is a unitary times $e^{-q^2 t}$. Spectra here use Fourier measure $d^3k/(2\pi)^3$.

The spherical average of $q^2 S_P$ tends to a strictly positive finite constant for both dry and wet systems by domination by $1/2$. The dry nematic average is $1/(30q^2)$. For wet rotation $G^2=s_x^2+s_z^2$, so the nematic spectrum is bounded, with a finite angular mean at zero.

For wet shear,
$$
G^2=1-s_y^2-4s_x^2s_z^2 .
$$
At the two poles along $y$ the numerator vanishes to fourth order and the quotient stays bounded. Write $s_y=y$, $(s_x,s_z)=\sqrt{1-y^2}(\cos\phi,\sin\phi)$. The area element is $dy\,d\phi$. At each of the four diagonals $y=0,\ \phi=\pi/4+j\pi/2$, with angular offset $v$, the denominator factor $G^2=y^2+4v^2+O((y^2+v^2)^2)$ while $s_x^2s_z^2=1/4+O(y^2+v^2)$. Replacing by the leading terms costs a bounded integral uniformly as $q\to0$. Changing variables to $(y,2v)$ therefore gives
$$
\overline S_N(q)=\frac{4}{4\pi}\frac18\frac12\frac{2\pi}{c^2}\ln(1/q)+O(1).
$$
This marginal enhancement is lost if one fixes a generic wavevector direction first.

## Windows, cutoffs and instability

The variance is the integral of the total spectrum against $L^6|\widehat{1_{B_1}}(Lk)|^2$. This radial transform is bounded by $C/(1+|Lk|^2)$ from the explicit ball formula. After rescaling, both $q^{-2}$ and $|\ln q|$ are integrable against the squared transform in three dimensions. Dominated convergence and Parseval give variance proportional to $L^5$ for both dry systems and the wet polar system, hence exponent $5/6$. Wet rotation nematics give ordinary volume variance and exponent $1/2$. Wet shear nematics give
$$
\operatorname{Var} N=\frac{|B_L|}{8c^2}\ln L+O(|B_L|).
$$
The exponent is $1/2$ with a square-root logarithm in the standard deviation.

At $c\ll q\ll1$ the nematic formula uniformly approaches the dry spectrum in relative factor $1+O(c^2/q^2)$, giving a dry window regime $1\ll L\ll1/c$ by the same rescaling. With a fixed orientational pinning rate $m>0$ added as $-m\theta$ in the nematic equation the angular response in temporal Fourier space is
$[i\omega+q^2+m+c^2q^2G^2/(i\omega+q^2)]^{-1}$.
Its modulus is at most $1/m$ by the real part. The tilt contribution to density variance is at most $q^2/m^2$, so ordinary volume scaling returns for large windows. This pinning case explicitly breaks rotational symmetry.

Finally reverse the sign only of the tilt stress in the momentum equation. Then a nematic eigenvalue is $-q^2+cqG$ and a polar one is $-q^2+q\sqrt{c^2G^2-s_z^2}$. Both are positive on open cones around $s=e_x$ at sufficiently small $q$. Angular noise excites them. A finite box can miss these cones or wavelengths. There is no stationary homogeneous exponent for this sign in the infinite-volume linear model. A post-instability phase requires additional dynamics.

## Sources

- [PC-3508](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3508)
- [Simha and Ramaswamy, hydrodynamics of ordered suspensions](https://arxiv.org/abs/cond-mat/0108301)
- [El Korde et al., pseudo-giant fluctuations](https://arxiv.org/abs/2503.18068)
- [Toner, dry polar correlations](https://arxiv.org/abs/1812.04532)
