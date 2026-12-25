# A finite-volume continuation and a correlation test with running elastic constants

Conditional diagnostic for positive Euclidean weights. Deriving the long-distance phase from the flow of the effective action after a finite-wavevector instability remains open.

The covariance identity gives a regulated finite-volume continuation. The infrared completions are supplied as examples. The fixed Landau–Peierls exponents apply only in harmonic theory. In the rotationally invariant three-dimensional layered case the running exponent grows as $`(\log r)^{1/5}`$. The diagnostic then gives zero inverse length with a diverging power slope.

## Continue the ordering channel

Keep a finite box and ultraviolet lattice. Use a pair of quadrature sources at $`\pm p_M`$, selecting the orientation before taking the thermodynamic limit. Track a shifting maximum if necessary. Add a positive smooth quadratic regulator covering the entire soft shell, for example a function large for $`||p|-|p_M||\lesssim k`$, tending to zero at fixed momentum as $`k\to0`$. In real independent coordinates take the logarithm $`W_k`$ of the source integral, then subtract the regulator form from its Legendre transform. At an attained mean,

```math
\Gamma_k^{(2)}+R_k=(\operatorname{Cov}_{k,J}\Phi)^{-1}.
```

This follows by differentiating the source integral twice and inverting the mean map. For full support on the retained variables the covariance is positive definite. Finite volume, the moment hypothesis and smooth regulation give smooth continuation. In particular a zero of the unshifted Hessian is harmless if the regulated one is positive. A pole of a homogeneous truncation violating this test is a reason to change expansion, not to evolve an indefinite covariance. Use a spatially modulated mean and retain the two-point matrix including harmonics coupled by that mean.

Remove the regulator. A selected direction may be fixed by boundary conditions. For a pure-state test take the volume limit before sending the amplitude source to zero and avoid interpreting a disconnected Bragg contribution as a decaying correlation. Use the complex envelope of the order field, e.g. the two quadratures of its fundamental modulation. In a symmetric ensemble with a random global displacement the one-point mean can vanish identically. Check the unconnected envelope correlator for a plateau first. Use local envelope variables or a smooth localized averaging kernel, since sharp Fourier cropping can create artificial algebraic tails.

## Test

For a positive asymptotic envelope $`C(r)`$ along a specified direction, form

```math
m(r)=-\log[C(2r)/C(r)]/r,\qquad \eta(r)=r m(r)/\log 2.
```

A nonzero limiting $`\eta`$ with $`m\to0`$ diagnoses a power in the log-slope sense. A positive limiting $`m`$ gives inverse length for an exponential times powers. In using the first test check also that $`C(r)r^\eta`$ tends to a nonzero constant if a pure power is claimed. Neither test forces other behaviors into these two classes.

Write the envelope as $`\rho e^{iQ u}`$ with $`Q=|p_M|`$ and a massive amplitude replaced by its matched value. In a defect-free Gaussian displacement theory with elastic energy density $`[B(\partial_z u)^2+K(\Delta_\perp u)^2]/2`$, the negative log of the normalized correlation is

```math
Q^2 T\int\frac{1-\cos(q\cdot r)}{B q_z^2+K q_\perp^4}\frac{d^3q}{(2\pi)^3}.
```

Integrating $`q_z`$ leaves the radial measure $`Q^2T\,dq/(4\pi\sqrt{BK}\,q)`$ times

```math
1-J_0(qr_\perp)e^{-q^2|z|\sqrt{K/B}}.
```

With fixed transverse ultraviolet cutoff this gives $`\eta_\perp=Q^2T/(4\pi\sqrt{BK})`$ and $`\eta_z=\eta_\perp/2`$. The logarithm comes from momenta above $`1/r_\perp`$ or $`1/\sqrt{|z|}`$ respectively. This derives the diagnostic on the order field itself. In the two-dimensional phase model with stiffness $`\rho_s`$, the same integral with denominator $`\rho_s q^2`$ gives $`T/(2\pi\rho_s)`$ for the phase vertex of unit charge.

## Running and disordering

For Gaussian shells with scale-dependent transverse elastic coefficients, replace $`1/\sqrt{BK}`$ by its shell value in the transverse integral. If this tends to a positive constant with integrable deviations in log scale the pure power persists. For instance if it grows as $`(\log(\Lambda/q))^\nu`$ with $`\nu>0`$, the negative log grows instead as a constant times $`(\log r)^{1+\nu}`$ by integration. Infinite correlation length alone does not suffice.

As a second exact completion multiply the matched modulation by an independent sign field changing at stationary Poisson planes perpendicular to each coordinate direction, of rate $`\lambda`$ per unit distance in each. Give the origin a fair sign. The sign product over a separation is $`(-1)^N`$, with mean $`\exp(-2\lambda\sum_i|r_i|)`$ by the Poisson generating function. This is an explicit phase-slip control with unchanged pointwise modulus. On an axis the inverse length is now $`2\lambda`$, though the field looks algebraic below that scale. The control is illustrative and does not approximate the microscopic defect fugacity. It demonstrates why a finite-scale amplitude or a zero of the homogeneous curvature is insufficient. The long-distance correlation or equivalent defect-sensitive flow must be retained.

## Running slopes are a third case

The fixed exponents above are harmonic only. In the three-dimensional rotationally invariant layered case the Grinstein–Pelcovits scaling corresponds to $`\nu=1/5`$. Write $`l=\log(r/r_0)`$. For a shell slope of the negative log envelope $`a l^{1/5}(1+o(1))`$, $`a>0`$, integration gives $`-\log C\sim (5a/6)l^{6/5}`$. Integrating the same slope on the short interval from $`l`$ to $`l+\log2`$ gives
```math
 \eta(r)\sim a l^{1/5}\to\infty,\qquad
 m(r)\sim a l^{1/5}\log(2)/r\to0 .
```
Thus the envelope is faster than every fixed power yet slower than an exponential in distance. The shell assumption matters for a local slope. If only the leading cumulative asymptotic is available, use the more stable ratio
```math
 \frac{-\log C(r_0 e^{2l})}{-\log C(r_0 e^l)}\longrightarrow 2^{6/5}.
```
The corresponding limits are 2 for fixed positive-power decay and infinity for a positive inverse length. This discriminator avoids differentiating an unknown remainder. These correlators are inputs for testing the diagnostic. No integration of the flow selecting one of them is supplied.

## Context and sources

[Grinstein and Pelcovits, Phys. Rev. Lett. 47, 856 (1981)](https://doi.org/10.1103/PhysRevLett.47.856) give the anomalous scaling of rotationally invariant three-dimensional layers. [arXiv:1505.00848](https://arxiv.org/abs/1505.00848) discusses this qualification for modulated chiral condensates. The use here is to classify the running slope in the proposed diagnostic.

The cited work motivates instabilities at nonzero momentum and intermediate condensation. I combine the exact regulated covariance identity with a real-space test, a running-stiffness qualification and a solvable phase-disordering control. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3745) · [arXiv 2512.20510](https://arxiv.org/abs/2512.20510) · [arXiv 2602.11265](https://arxiv.org/abs/2602.11265)
