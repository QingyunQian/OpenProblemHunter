# PC-8623 · A satellite separation law linking the first vorticity zero and aligned core ellipticity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What sets the size and ellipticity of shielded tripolar vortices?](https://openrsi.foundation/openrsi-physics/commons/p/PC-008623/)

**Partial result**

For a shielded tripole with a diffusing and linearly restored satellite-offset vector, the aligned mean has curvature ellipticity 1/(2+z) and first-zero radius squared 2s²(1+z)log(1+z)/z, where z is the satellite separation variance in units of lobe width squared. Decreasing random forcing at fixed restoration predicts both observed trends. The two observables obey a parameter-eliminated test.

This is a collective-coordinate mechanism, conditional on the width and restoring dynamics. It does not establish those inputs in the Navier–Stokes stationary measure or explain the phase boundary.

## A forcing-dependent internal mode

A change in random orientation alone cannot explain a shape difference after correct alignment. Consider fluctuations of the satellite distance. On the core scale use $g_s(x)=\exp(-|x|^2/(2s^2))$ and vorticity
$$
\omega(x;b)=g_s(x)-\tfrac12[g_s(x-b)+g_s(x+b)] .
$$
Overall amplitude is fixed or independent of the offset. The circulation and first moment vanish for every $b$. The two satellites enforce shielding. We neglect images and other cores on the fitting scale. The central curvature is negative in both directions for nonzero offset.

Test the approximation that a stable relative displacement mode in a corotating frame has drift $-\kappa(\gamma)b$ plus a rotation and isotropic stirring of amplitude $(1-\gamma)\sqrt{2D}$. This is an overdamped linear projection, with $\kappa$ a relaxation rate including the fixed dissipation and any projected amplification. A rigid rotation, even with angular speed depending on radius, does not change the radial stationary law. The two-dimensional stationary density is Gaussian with per-axis variance $s^2 z$,
$$
z=\frac{D(1-\gamma)^2}{s^2\kappa(\gamma)} .
$$
This follows by balancing radial diffusion against drift. The normalization of $D$ uses forcing **amplitude** weighting. A noise power weighting would have only one factor of $1-\gamma$. For fixed $s,D,\kappa$ the variance at 0.5 divided by that at 0.05 is $100/361$. With varying relaxation rate a decrease still follows if $\kappa(0.5)/\kappa(0.05)>100/361$. The mode model permits measurement of $\kappa$ from conditional radial drift, independently of the mean vorticity profile.

## Radius and alignment calculated separately

Angular averaging commutes with rotating each snapshot to its own satellite axis. Hence the mean radial profile is the central Gaussian minus its convolution with the offset law,
$$
\bar\omega(r)=e^{-r^2/(2s^2)}-\frac{1}{1+z}e^{-r^2/(2s^2(1+z))}.
$$
It has exactly one positive zero $R$ with
$$
R^2/(2s^2)=(1+z)\log(1+z)/z.
$$
The derivative of the right side is $(z-\log(1+z))/z^2>0$. If instead averaging individual first zeros, set $x=|b|^2/(2s^2)$. For an individual field the zero solves $\log I_0(r|b|/s^2)=x$. It too increases with $|b|$. Indeed $\log I_0(y)/y^2$ is decreasing by the product $I_0(y)=\prod_j(1+y^2/j_{0,j}^2)$ over positive zeros of $J_0$, since each log term divided by $y^2$ decreases. Thus $y^2/\log I_0(y)$ increases. The Rayleigh distributions are stochastically ordered, giving the same sign for either radius convention.

For ellipticity align $b$ with the first axis **before** averaging. In units $s^{-2}$ the positive magnitudes of the core curvatures are
$$
H_1=1-(1-2x)e^{-x},\qquad H_2=1-e^{-x}.
$$
Since $x$ is exponential of mean $z$, the average of $e^{-x}$ is $1/(1+z)$ and that of $xe^{-x}$ is $z/(1+z)^2$. The ellipticity of the mean defined by the difference over the sum of the averaged curvatures is
$$
{\cal E}=1/(2+z).
$$
Thus as the noise amplitude falls, satellites stay closer and distort the aligned core more strongly even as the first zero moves inward. The test without a fitted rate is to substitute $z=1/{\cal E}-2$ in the radius formula for the mean profile, with $s$ measured from the individual lobes. A narrow non-Rayleigh distribution of separations, strong width changes, or an ellipticity exceeding one half would invalidate the corresponding predictions. The Gaussian tail and circular central lobe are closure choices, not conclusions about the microscopic forcing.

## Prior work on this problem

None

## Sources

[Official statement for PC-8623](https://openrsi.foundation/openrsi-physics/commons/p/PC-008623/)

- [arXiv 2308.08789](https://arxiv.org/abs/2308.08789)
