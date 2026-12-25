# Longitudinal registry of dilute Wigner ribbons has scaling dimension of order inverse width

Zero-temperature wide-stripe asymptotic within stable quantum elasticity, for identical commensurate strips with nonzero nearest-neighbor registry. Includes transverse bending at harmonic order and the leading geometric strain correction.

The sliding fixed point is unstable. For width $`W`$, longitudinal reciprocal vector $`G`$, relaxed areal modulus $`Y`$ and areal inertia $`\rho`$, the nearest-stripe dimension approaches $`\hbar G^2/(2\pi W\sqrt{\rho Y})`$ in the regular dilute limit. Locking can occur exponentially far beyond the stripe spacing. The limits of infinite separation and infinite observation length need not commute.

## Which coordinate slides?

Take $`x`$ along the strips and let their pitch be $`R\gg W\gg a`$, with $`a`$ an electron spacing. In a fixed broken-orientation frame write a surviving density harmonic as $`\rho_G(y)e^{iG(x-u_j(x,\tau))}+{\rm c.c.}`$ in strip $`j`$. A rigid shift by one period relabels the solid. Here $`G`$ is a microscopic reciprocal component of order $`1/a`$, not $`2\pi`$ times the number of electrons per unit length in the entire strip. The distinction changes the width power.

Below the transverse acoustic cutoff, integrating the kinetic term across the strip gives $`M=\rho W`$ to leading order. For an isotropic solid with Lamé constants $`\lambda,\mu`$, relaxing the transverse normal strain under zero transverse stress gives $`\epsilon_{yy}=-\lambda\epsilon_{xx}/(\lambda+2\mu)`$, hence

```math
B=W Y,\qquad Y=4\mu(\lambda+\mu)/(\lambda+2\mu).
```

Use the static relaxed modulus including screening and the actual boundary conditions if different. Both coefficients are extensive in width when the derivative expansion has finite positive bulk coefficients and subextensive edge corrections. The motion is a longitudinal distortion of crystalline rows. Sliding a liquid-crystal interface by converting one phase into the other is a distinct variable.

Allow forward coupling between strips. With array wave number $`q\in[-\pi,\pi]`$ and imaginary time in seconds, the unpinned longitudinal quadratic action has kernel

```math
[M(q)\omega^2+B(q)k^2]/\hbar
```

in the convention $`S/\hbar=\frac12\int u^* K u`$. Assume bounds $`M(q)\ge c_m W,\ B(q)\ge c_b W`$ for relaxed coefficients with positive width-independent constants. More generally a lower bound by this kernel as a quadratic form suffices for the fluctuation upper bound. Passive damping added to a fixed static kernel cannot increase its Gaussian covariance.

For the gate interaction $`V(r)=v(1/r-1/\sqrt{r^2+4h^2})`$, $`h`$ the gate distance, the forward off-diagonal terms from line compression $`\delta n_{\rm line}=-nW\partial_x u`$ are bounded by

```math
|B_m|\le v n^2 W^2\log(1+4h^2/(|m|R-W)^2).
```

Indeed integrate the positive image difference along $`x`$, using the minimum row distance. For $`R>2W`$ their absolute sum is $`O(v n^2 W^2 h^2/R^2)`$, uniformly in $`q`$. Thus at fixed strip parameters dilution does not require a transverse soft point in $`B(q)`$. An independently tuned instability or singular entrainment would require checking the kernel again.

## Relevance

Integrate a logarithmic shell of longitudinal spatial and frequency modes but do not scale $`q`$. For a difference $`u_j-u_{j+m}`$ the shell variance is

```math
\frac{\hbar\,d\ell}{2\pi}\int_{-\pi}^\pi\frac{dq}{2\pi}
\frac{2-2\cos(mq)}{\sqrt{M(q)B(q)}}.
```

One obtains this directly by integrating all frequencies for a shell in $`|k|`$. The Gaussian average of the registry vertex is the exponential of minus $`G^2/2`$ times that variance. Hence for any nonzero integer $`m`$,

```math
\Delta_m=\frac{\hbar G^2}{4\pi}\int_{-\pi}^\pi\frac{dq}{2\pi}
\frac{2-2\cos(mq)}{\sqrt{M(q)B(q)}}
\le\frac{\hbar G^2}{2\pi W\sqrt{c_m c_b}} .
```

The linear eigenvalue is $`2-\Delta_m`$. In particular $`W>\hbar G^2/(4\pi\sqrt{c_m c_b})`$ suffices. In the asymptotic formula in the summary take $`M/W\to\rho`$, $`B/W\to Y`$ uniformly. A fixed higher harmonic costs its harmonic number squared. The conclusion holds at sufficiently large width even if several low harmonics vanish.

There is also a compactness test. For uncoupled strips the isotropically rescaled action for $`\theta=Gu`$ has stiffness $`K=\sqrt{MB}/(\hbar G^2)`$ multiplying $`(\nabla\theta)^2/2`$. A unit spacetime dislocation has action $`\pi K\log(L/a_*)`$ outside its core, compared with positional entropy $`2\log(L/a_*)`$, where $`a_*`$ is the line-theory cutoff. The lower kernel bound gives the same lower estimate with $`K=W\sqrt{c_mc_b}/(\hbar G^2)`$, also for a vector of windings with the sum of their squares. Thus dilute dislocations do not disorder the wide, stiff starting fixed point before weak registry grows.

## Can stripe wandering wash out registry?

Rotation requires a slope term as well as a displacement difference. For transverse displacement $`h_j`$ a small rigid rotation gives $`u_{j+1}-u_j=-R\alpha`$ and $`\partial_x h=\alpha`$, so the linear relative coordinate is $`u_{j+1}-u_j+R\partial_x h`$ with an interpolated slope. At fixed pitch the soft inertial smectic propagator is proportional at low energy to

```math
[\omega^2+c_\perp^2 q^2+\kappa k^4]^{-1},\qquad c_\perp,\kappa>0.
```

The slope has finite infrared variance since its integral is bounded by a constant times $`\int_0^\Lambda dk\, k^2(1+|\log k|)`$. Its contribution can greatly reduce the initial coupling but gives no logarithmic dimension. The leading metric strain replaces $`\partial_x u`$ by $`\partial_x u+(\partial_x h)^2/2`$. Subtract its mean into the equilibrium period. The zero-momentum connected susceptibility of the square of the slope is finite:

```math
\int dk\,dq\,d\omega\ \frac{k^4}{(\omega^2+c_\perp^2 q^2+\kappa k^4)^2}<\infty
```

with a UV cutoff, as the two inner integrals scale as $`k^{-4}`$. Cauchy-Schwarz bounds shifted bubbles by the same integral. At this order integrating out the slopes gives a bounded correction to the strain modulus. This check uses a dynamical displacement with its own inertia. Treating its gradient as required to cancel *every instantaneous* local excess arc length would discard that inertia. The stated elastic bounds apply after finite renormalizations and at fixed nonzero transverse compression. The estimate is not uniform at vanishing stripe density.

## Why a locked ground state can look like a smectic

For two parallel line harmonics distance $`s`$ apart the bare image kernel at $`G`$ is

```math
2v[K_0(|G|s)-K_0(|G|\sqrt{s^2+4h^2})]>0.
```

This follows by the one-dimensional Fourier integral or the Laplace representation of the inverse distance. The kernel falls as an exponential times powers of $`s`$. For fixed $`h,G`$ its large-$`s`$ leading factor relative to $`2vK_0(|G|s)`$ is $`2|G|h^2/s`$. Sum over rows with their complex form factors. A noncancelling coefficient produces a cosine with a preferred relative phase, possibly staggered. These estimates are for the direct gate contribution. The metal can change both the initial amplitude and the preferred phase.

For dimensionless $`g_0`$ at the line cutoff and weak initial coupling, $`\log(\xi_x/a_*)\sim\log(1/|g_0|)/(2-\Delta_1)`$ to leading logarithmic accuracy at the fixed point. Thus a coupling of order $`\exp(-|G|s)`$ locks on an exponentially large scale. Beyond it expansion about the preferred registry gives positive shear. The remaining ordinary two-dimensional acoustic displacement has finite zero-temperature infrared variance, since $`\int d^2p/|p|`$ converges. Including the rotational slope in the shear gives the usual symmetric shear strain, with transverse compression and longitudinal extension supplying the other elastic terms. This permits long-range positional order in both directions in the stiff phase. At zero bare coupling, at strict infinite separation, with incommensurate periods, or beyond elastic stability this inference does not follow.

## Context and sources

Spivak and Kivelson left longitudinal order open in Secs. II and III.A. I adapt the sliding-array stability test, also used for Coulomb wires by Sur and Yang, to a wide gated solid, including a transverse-momentum uniform bound, the finite-width mass and strain response, and a check of the metric coupling. No prior Commons answer found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8696) · [arXiv cond-mat/0310712](https://arxiv.org/abs/cond-mat/0310712) · [arXiv 1705.00417](https://arxiv.org/abs/1705.00417)
