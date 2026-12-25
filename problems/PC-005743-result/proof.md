# A finite-time pole-packet width bound and a rederivation of the zero-density scalar cut

A prescription for matching at positive chemical potential and a width-error estimate. The explicit one-loop calculation only rederives the known stable, zero-density cut. A smeared one-loop evaluation at nonzero density is open.

The four-external-leg width error in the pole-packet observable is bounded by $`2\Gamma_{\max}T\int|dA|`$. The resolving window assumes the absolute norm divided by the magnitude of the amplitude is of order one. I have not evaluated that norm or ratio at nonzero density. I give a sufficient phase-sector test and a positive zero-density cut control. The latter does not test finite-density propagation.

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

## Conditioning matters

Set $`K=\int |dA|/|\int dA|`$ for a nonzero amplitude. The relative external error bound becomes $`2K\Gamma_{\max}T`$. There is no universal constant for $`K`$. Two pieces with masses $`1,-1+\delta`$ give $`K=(2-\delta)/\delta`$ when $`0<\delta<1`$. A sufficient test is that after a constant phase rotation all complex integrand phases lie within $`\beta<\pi/2`$ of zero, except on a set of at most fraction $`p`$ of the absolute mass. Taking a real part shows
```math
 K\le [(1-p)\cos\beta-p]^{-1}
```
when the denominator is positive. For example, at $`\beta=\pi/3`$ and $`p=1/10`$, the relative width error is at most $`40\Gamma_{\max}T/7`$. This is conditional. No such concentration test or norm evaluation has been established here for the nonzero-density loop.

For a stable-limit control take only the on-shell absorptive coefficient below with nonnegative weights uniform in $`s\in[s_0,2s_0]`$ and $`x\in[-1/2,1/2]`$, normalized to unit total weight. Its sign is fixed, so $`K=1`$ for this real cut integral. The average is
```math
 \frac{c^2 s_0^4}{32\pi}\frac{31}{5}
 \left(\frac{25}{9}-\frac{3}{8\cdot45}\right).
```
Here the average of $`P_2`$ is $`-3/8`$. This averages stable kinematics only. It is not the complex finite-time packet integral at positive density.

## Known one-loop coefficient at zero density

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

The one-loop amplitude in [arXiv:2501.09717, Eq. (5)](https://arxiv.org/abs/2501.09717) already gives the shift-symmetric scalar result. At $`d=4`$ and $`g_2=c`$ the physical s-channel imaginary part is $`c^2s^2(41s^2+t^2+u^2)/(480\pi)`$. Substituting $`t,u=-s(1\mp x)/2`$ gives precisely the Legendre expression rederived here. The contribution is the finite-time prescription and its width and conditioning tests.

The cited superfluid studies motivate the instability issue. I use ordinary identical-particle phase space only for the stable zero-density coefficient. The angular unitarity test is a cross-check on the prior result. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5743) · [arXiv 2312.08440](https://arxiv.org/abs/2312.08440) · [arXiv 2509.21667](https://arxiv.org/abs/2509.21667)
