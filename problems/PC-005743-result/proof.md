# Finite-time phonon matching and a width-resolved one-loop angular cut

A finite-time definition at small nonzero chemical potential, with a one-loop demonstration for the leading low-energy absorptive amplitude and the associated nonanalytic real part.

In a matched pole-packet measurement the external width error is at most $`2\Gamma_{\max}T`$ times an absolute packet norm. The unsuppressed one-loop s-channel imaginary part at low energy is $`c^2s^4[25/9+P_2(\cos\theta)/45]/(32\pi)`$, with $`c=\lambda/(2M^4)`$. I specify matching of analytic terms and a hierarchy resolving the loop.

## Definition at positive chemical potential

Use the rotating frame, with the chemical potential in the covariant time derivative. Fix a broken phase by a source before removing the volume regulator. Keep the phase zero mode out of the wave packets. Choose incoming and outgoing smooth packets supported near a nonforward center-of-mass configuration with energies comparable to $`E`$, below the radial threshold. Source and detect the *light eigenvector of the two-point matrix*, including its radial admixture. Use two creation filters near the initial time and two annihilation filters near the final time in the time-ordered connected four-point function. Subtract disconnected contractions. A phase-sensitive response is required to access the imaginary part.

More precisely define the collision kernel by amputating the connected function with the full two-point matrices at real frequencies, then contracting with the light pole vectors and square roots of residues in a fixed phase convention. This can be done first with regulators off the real singularities. Reattach only the positive-energy pole envelopes for the external paths. This last step defines a matched observable, so a continuum contribution to a source response is not counted as external damping. Normalize by the zero-width free packet factors. Use a smooth collision window supported inside a total flight interval of length $`T`$. For example average energy mismatch with $`T\hat w(T\nu)/(2\pi)`$ for an even smooth compact time window of unit value at zero, using the light real dispersion in $`\nu`$. This has unit integral. Conserve spatial momentum. Keep the same filters and packet normalization in tree and loop calculations. Internal exchanges, including reducible exchanges between proper vertices, remain in the kernel.

## Error accounting

In a propagation-time representation of this prescription let $`dA`$ be the complex undamped packet integrand including the fixed internal kernel. Restrict external flight times $`0\le t_i\le T`$ and take compact smooth packet supports. The damped integrand multiplies it by $`\exp(-\sum_i\Gamma_i t_i/2)`$. Therefore

```math
|A_{\rm damp}-A_{\rm undamp}|\le 2\Gamma_{\max}T\int |dA|.
```

Apply this before removing any singular regulators, or to a smooth matched kernel away from internal threshold singularities. The norm is absolute, not the possibly cancelling amplitude. It can be measured or bounded packet by packet. A real-kernel alternative is to extract the constant and fitted secular terms from several flight windows after two-point calibration. Neither prescription drops genuine internal absorptive parts. The mismatch average of a Lipschitz function of energy has error bounded by its Lipschitz constant times $`\int |u\hat w(u)|du/(2\pi T)`$. Fixed smooth angular and energy averaging away from exceptional kinematics is understood.

At fixed $`E/M`$ the width scale in the question permits $`1\ll ET\ll\Delta^2/(\lambda\mu^2)`$. To resolve a relative signal $`\epsilon_{\rm loop}`$ with order-one packet conditioning, require more strongly

```math
1/\epsilon_{\rm loop}\ll ET\ll \epsilon_{\rm loop}\Delta^2/(\lambda\mu^2).
```

Use the actual norm ratio if large. The window exists for sufficiently small $`\mu`$ at fixed coupling and packet energy. Comparing at the same smeared kinematics avoids treating resolution as a loop shift.

## One-loop coefficient

Extract terms of order $`\mu^0`$ at fixed filters before sharpening the energy window. A precise order of limits uses finite volume, ultraviolet regulator and finite times first, takes the zero-density coefficient of the diagrams, then removes the regulators in the renormalized smeared coefficient. At fixed regulators this is a continuous expansion around the selected vacuum with no infinite-time external pinch. Positive-density residuals, including possible nonuniform terms at exceptional momenta, are separate observables.

Write $`\Phi=\rho e^{i\pi/v}/\sqrt2`$, $`v^2=M^2/\lambda`$ at zero density. Eliminating the heavy field to leading derivative order gives $`(M^2+(\partial\pi)^2/v^2)^2/(4\lambda)`$ up to a constant. Thus the four-point tree amplitude in relativistic normalization is

```math
A_0=c(s^2+t^2+u^2)=cs^2[5/3+P_2(x)/3],\quad x=\cos\theta.
```

At positive $`s`$ below heavy production the leading two-phonon cut in the zero-density coefficient obeys

```math
2\Im A_1=\tfrac12\int \frac{d\Omega_n}{32\pi^2}A_0(\hat p\cdot n)A_0(n\cdot\hat p').
```

The half is for identical intermediate bosons. Integrating the Legendre products gives $`4\pi P_l(x)/(2l+1)`$ for matching orders and zero otherwise. This yields the claimed answer. At forward angle it is positive. Its relative size is of order $`\lambda(E/M)^4`$ times phase space, independent of the vanishing external width. The corresponding log term is minus this imaginary coefficient divided by $`\pi`$ times $`\log[(-s-i0)/\nu_R^2]`$, with crossed logarithms in the other channels. This continuation is for the zero-density coefficient only.

## Analytic matching and higher orders

The cut cannot determine subtraction polynomials. Fix them by matching the Taylor coefficients of the difference of full and low-energy proper actions with common infrared regulator at a Euclidean subtraction point. At one loop compute the full correction from $`\tfrac12{\rm Tr}\log S_E''`$ in the two real field components, plus local counterterms fixing the vacuum, radial mass and field normalizations and a coupling convention with independent inputs. Equivalently expand the log as $`\sum_{j=1}^4(-1)^{j+1}{\rm Tr}[(G\,\delta S_E'')^j]/(2j)`$ through fourth field order, with $`G`$ the vacuum propagator. Include the tadpole shift, external residues and the exchange graphs made from the corrected vertices. Matching differences removes the common light cut. At higher orders use renormalized proper diagrams in the same window, put pole shifts already propagated into two-point subtractions to avoid double counting, and repeat the width test at the smallest coefficient to be resolved. If the window closes only the finite-duration response has that operational meaning.

## Context and sources

The cited superfluid studies motivate the instability issue. I use ordinary identical-particle phase space only for the stable zero-density coefficient. The increment is the finite-window prescription, width budget and explicit angular unitarity test. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5743) · [arXiv 2312.08440](https://arxiv.org/abs/2312.08440) · [arXiv 2509.21667](https://arxiv.org/abs/2509.21667)
