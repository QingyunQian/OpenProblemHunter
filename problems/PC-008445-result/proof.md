# Polarization contrast of the cubic thermal current in a four-layer Majorana slab

Explicit class-DIII lattice slab, normal incidence, rigid order parameter, fast intense infrared pulse. The diagnostic is the thermal difference of odd harmonic intensities for two linear polarizations.

Only in the frozen-occupation limit $`W/(\hbar\omega)\to0`$ does the x coefficient $`K_x(0)\simeq0.45827`$ acquire a leading increment $`2\zeta(3)\theta^3/(3\pi)`$ while the cubic term in y vanishes. At finite frequency both can be cubic. For four layers, $`r=1/2`$ and four cycles, the computed y/x ratios of cubic **current** amplitudes at the fundamental are 0.00974, 0.13316 and 0.45467 at drive ratios 0.005, 0.02 and 0.05 respectively. At 0.005 and 0.010 the first and third harmonics both have ratios below 0.1, but already the fifth fails this contrast test. These are sampled points. A finite-frequency absolute intensity prediction needs the complex zero-temperature background as well.

## Slab and coupling

Set lattice spacing to one and energy unit $`W`$. Use time-reversed holes, time reversal $`i\sigma_y K`$, particle-hole $`\tau_y\sigma_y K`$. With momenta $`x,y,z`$ and $`0<r<1`$ use

```math
H=(2-\cos x-\cos y-\cos z)\tau_z+\tau_x\sum_i\sigma_i\sin k_i+r\sin x\,\tau_z\sigma_y.
```

At $`r=0`$ the normalized four-component Dirac map has degree of magnitude one (only the origin maps to the negative mass pole). The spin-orbit term is smaller than the unperturbed energy away from its zeros, so turning it on preserves the gap and symmetries. Cut normally to z with $`L=4`$ layers and unmodified ends. Drive normal hopping alone by $`k_j\mapsto k_j-A\tau_z`$ for polarization $`j`$, with $`A=\sin\omega t`$ over four cycles, zero outside, e.g. photon energy 0.12 eV. This is a full unit momentum excursion, transverse incidence, prescribed internal field. Use dimensionless sheet current $`-\tfrac12\int {\rm tr}\,\rho\partial_A H`$ in units $`eW/(\hbar a)`$ for physical lattice constant $`a`$. The half removes Nambu doubling. Initially $`\rho=f_\theta(H)`$ is Fermi occupation with $`\theta=k_BT/W`$.

## Frozen-occupation spectrum and the fast limit

Write $`H=H_{\rm rest}+H_j`$ where $`H_j`$ is the normal hopping along the driven axis. Use parameter $`t`$ to multiply that hopping at zero field. With frozen occupations, time reversal kills the quadrature odd in momentum and spin under reversal at zero field. The current is $`-K_j\sin A`$ where

```math
K_j=\tfrac12\int\sum_{\epsilon>0}\tanh(\epsilon/2\theta)\partial_t\epsilon|_{1}\ \frac{dx\,dy}{(2\pi)^2}.
```

Indeed $`\partial_A H=-H_j\sin A+`$ the time-reversal odd quadrature times $`\cos A`$, and the spectral formula follows by differentiating eigenvalues. At odd order $`l`$ the sine amplitude is $`-2J_l(1)K_j`$, at even orders zero to this accuracy. For a free-standing thin current sheet the outgoing electric amplitude is minus half the vacuum impedance times the sheet amplitude, and the one-sided intensity is $`Z_0|J_{\rm sheet}|^2/8`$ with peak phasors. A top-hat observation window over the four cycles is understood.

For a uniform error estimate put $`D=8\pi W/(\hbar\omega)`$. The driven Hamiltonian has norm below 10 and its derivative below 3 by the triangle inequality. Unitary integration bounds the change of occupation matrix by $`20D`$ in operator norm, hence each peak Fourier amplitude error by $`240LD`$. First take the fast limit, or choose $`D=o(\theta^3)`$ to resolve the thermal signal. This specifies the parameter hierarchy and avoids assuming an adiabatic occupation during a strong pulse.

## Including every bulk subband

For x polarization set $`m=2-t\cos x-\cos y`$, $`c=tr`$. For y use $`m=2-\cos x-t\cos y`$, $`c=r`$. Let $`s`$ run over singular values of $`mI-S`$ with $`S`$ the length-$`L`$ open one-step shift. Each gives two positive energies

```math
\epsilon_\pm=\sqrt{\sin^2 y+\left(\sqrt{s^2+\sin^2 x}\pm c\sin x\right)^2}.
```

Indeed the mass and z pairing form a chiral off-diagonal shift in the $`\tau_y\sigma_z`$ grading, squaring to the two singular blocks. The x pairing anticommutes with this z Hamiltonian. The spin-orbit matrix commutes with both, and y pairing anticommutes with all three. Within each singular block the two spin-orbit sectors each contain both signs of the first square root (equivalently diagonalize the two by two chiral blocks). This yields the stated sum. For x and $`r=1/2`$, midpoint integration gives $`K_x(0)=0.458267`$ and $`(K_x(\theta)-K_x(0))/\theta^3=0.26610,0.25752,0.25563`$ at $`0.04,0.02,0.01`$ respectively on a $`1024^2`$ quadrant grid. See cone.py for three resolutions and the centered derivative.

## Separating the cone

The only finite-slab zeros require $`\sin x=\sin y=0`$ and $`m=0`$ since $`\det(mI-S)=m^L`$. Near the origin precisely one singular value is small, $`s\sim |m|^L`$ by the product and the unit limits of all others. Its left and right vectors approach the opposite end sites. Its square is analytic there with derivative $`O(m^{2L-1})`$. The other subbands and the complement of a fixed small disk contribute exponentially little to the thermal difference.

Relabel the two surface branches across $`x=0`$ to obtain leading energies $`E_\pm=\sqrt{(1\pm r)^2 x^2+y^2}`$. Their x hopping derivatives have leading terms $`\pm r(1\pm r)x^2/E_\pm`$ and their y hopping derivatives vanish to first order in radius. In fact the contribution through $`s^2`$ is bounded by a constant times $`|m|^{2L-1}/\sqrt{x^2+y^2}`$, since the derivative with respect to $`\sqrt{s^2+\sin^2 x}`$ has modulus at most one and, near $`x=0`$, the outer energy is bounded below by a constant times radius (use $`|c\sin x|\le r\sqrt{s^2+\sin^2 x}`$ at $`t=1`$). Rescaling momenta by $`\theta`$ now permits dominated convergence by a polynomial times an exponential. Using $`\int_0^\infty u^2/(e^u+1)\,du=3\zeta(3)/2`$ gives

```math
\Delta K_x=\frac{3\zeta(3)}{8\pi}r[(1-r)^{-2}-(1+r)^{-2}]\theta^3+o(\theta^3),\qquad \Delta K_y=o(\theta^3).
```

Here the radial identity follows by geometric series. Since the total zero-temperature amplitude is nonzero, the intensity changes linearly in this correction through coherent interference. A bulk-only gapped calculation with fixed parameters cannot give this power law.

## Finite frequency from a momentum derivative

The reviewer's finite-pulse comparison motivates retaining the dynamics at fixed $`\lambda=W/(\hbar\omega)`$. Below, phase $`t`$ runs from zero to $`8\pi`$. Take the low-temperature limit at fixed pulse. In our slab let

```math
X=\tau_x\sigma_x,\quad Y=\tau_x\sigma_y,\quad C=\tau_z\sigma_y,\quad
Z=XC=\tau_y\sigma_z .
```

The forward block at the origin is $`-\tau_z(1-Z)/2`$. The zero-space projector is $`P_-+P_+`$, where $`P_s`$ projects onto grading $`s`$ at the first layer for minus and the last for plus. Each block has rank two. All linear terms preserve these spaces. The projected initial Hamiltonian is $`v_s x X+yY`$ to first order with $`v_s=1+sr`$, and the quadratic mass has zero compression. Thus the initial thermal difference on each block to leading order is

```math
P_s\frac{v_s x X+yY}{p}\frac{1}{e^{p/\theta}+1},\qquad
p=\sqrt{v_s^2 x^2+y^2}.
```

Indeed the off-block mixing is quadratic with an order-one gap, so a smooth identification of the low subspace with its value at zero differs from identity by $`O(p^2)`$ and the effective Hamiltonian differs from the linear one by $`O(p^3)`$. This follows by block elimination, since going out and returning costs two off-block factors. The positive and negative clusters are separated by order $`p`$. In the spectral calculus for the thermal difference the error is bounded by $`O((p^2+p^3/\theta)e^{-c p/\theta})`$ for some positive $`c`$ (a same-sign divided difference costs at most the exponential times $`1/\theta`$, an opposite-sign one costs the exponential divided by the gap). This integrates to $`O(\theta^4)`$. Degeneracy within a cluster poses no small denominator.

The angular average of the displayed density vanishes. Expand the pulled-back observable $`U^\dagger M U`$, $`M=-\partial_A H`$, to first order in momentum. Its derivatives are bounded for fixed pulse length by smooth dependence of the matrix ODE. The two first moments follow from $`\int p_i^2 f_\theta(p)\,d^2p/[(2\pi)^2p]=3\zeta(3)\theta^3/(8\pi)`$ in rescaled coordinates. The Jacobian supplies one inverse velocity and the x derivative supplies one more. Initialize

```math
R_x(0)=\sum_s P_s X/v_s^2,\qquad R_y(0)=\sum_s P_s Y/v_s,\qquad S(0)=0 .
```

Conjugate each $`R_i(0)`$ by the propagator at zero momentum. Let $`S`$ be the sum of momentum derivatives of these conjugations in their respective directions, keeping their initial matrices fixed. Differentiating the evolution and including the Nambu half gives

```math
i\dot R_i=\lambda[H,R_i],\quad
i\dot S=\lambda([H,S]+\sum_i[H_i,R_i]),\quad
\lim_{\theta\downarrow0}\frac{\Delta J_j(t)}{\theta^3}
=\frac{3\zeta(3)}{16\pi}\operatorname{tr}\left(MS+\sum_i M_iR_i\right).
```

Here subscripts on $`H,M`$ denote momentum derivatives. Put $`q=1`$ for x drive and zero for y. At zero momentum, with $`H_0`$ the zero-field chain and $`A=\sin t`$, the required matrices modulo scalars are

```math
H=H_0+(1-\cos A)\tau_z-qr\sin A\,\sigma_y,\quad
H_x=X+r(1-q+q\cos A) C,\quad H_y=Y,
```
```math
M=-\sin A\,\tau_z+qr\cos A\,\sigma_y,\quad M_x=qr\sin A\, C,\quad M_y=0 .
```

Scalars drop out of commutators and all three evolved matrices are traceless. In particular y can respond through $`S`$ even though its direct term vanishes. At zero drive ratio these formulas give the frozen coefficient independently.

### A reproducible contrast test

Take twice the modulus of the four-cycle mean of the cubic current coefficient times $`e^{-i\ell t}`$. Here are y/x amplitude ratios. The two columns in output.txt preceding the ratio give the absolute coefficients.

| $`\lambda`$ | first | third | fifth |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| .005 | .00974 | .01219 | .20948 |
| .010 | .03768 | .04714 | .68174 |
| .015 | .08037 | .10041 | .92661 |
| .020 | .13316 | .16584 | .98678 |
| .030 | .25065 | .30786 | 1.00461 |
| .050 | .45467 | .53036 | 1.00830 |

With a tenfold amplitude criterion the last passing sampled ratio is .015 for the fundamental alone and .010 if the third must pass as well. No interpolation or monotonicity is assumed. `pulse.cpp` uses RK4 and composite Simpson quadrature, comparing 128 and 256 steps per cycle for every complex amplitude to absolute tolerance $`2\,10^{-7}`$. This is a numerical convergence check. The earlier norm bound is too coarse to establish this table. At finite frequency the intensity correction involves the real part of a product with the conjugate background amplitude, so current ratios alone do not fix intensity ratios.

## Context and sources

I use the nonlinear superconducting response and surface versus bulk HHG literature as context. The paired-surface singular values below give a full slab sum and a separately identifiable power law. No previous Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8445) · [arXiv 2312.08638](https://arxiv.org/abs/2312.08638) · [arXiv 2604.06051](https://arxiv.org/abs/2604.06051)
