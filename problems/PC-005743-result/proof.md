# A finite-time pole-packet width bound and a rederivation of the zero-density scalar cut

**Partial result**. A prescription for matching at positive chemical potential and a width-error estimate. The explicit one-loop calculation only rederives the known stable, zero-density cut. A smeared one-loop evaluation at nonzero density is open.

For the specified single-collision packet, the absolute time–momentum estimate gives $`\Gamma_{\max}T\int |dA|`$. Its conditioning can deteriorate with duration. Integrating over time first instead gives $`C_w H\Gamma_{\max}T`$ for a bounded absolute mismatch density $`H`$ and $`\Gamma_{\max}T\le1`$, even with unequal momentum-dependent widths. The proof lists both resolution requirements. The stable cut is the known $`\Im A_1=c^2s^4[25/9+P_2(x)/45]/(32\pi)`$ with $`c=\lambda/(2M^4)`$.

## Definition at positive chemical potential

Use the rotating frame, with the chemical potential in the covariant time derivative. Fix a broken phase by a source before removing the volume regulator. Keep the phase zero mode out of the wave packets. Choose incoming and outgoing smooth packets supported near a nonforward center-of-mass configuration with energies comparable to $`E`$, below the radial threshold. Source and detect the *light eigenvector of the two-point matrix*, including its radial admixture. Use two creation filters near the initial time and two annihilation filters near the final time in the time-ordered connected four-point function. Subtract disconnected contractions. A phase-sensitive response is required to access the imaginary part.

More precisely define the collision kernel by amputating the connected function with the full two-point matrices at real frequencies, then contracting with the light pole vectors and square roots of residues in a fixed phase convention. This can be done first with regulators off the real singularities. Reattach only the positive-energy pole envelopes for the external paths. This last step defines a matched observable, so a continuum contribution to a source response is not counted as external damping. Internal exchanges and their absorptive parts stay in the amputated kernel.

## A specified matching convention

Take four smooth compact momentum envelopes $`f_i`$ of unit norm in $`[dp]=d^3p/(2\pi)^3`$ and absorb all remaining fixed external normalizations in $`\mathcal N\ne0`$. Write $`\eta=(1,1,-1,-1)`$, $`E_i=E_+(\mathbf p_i)`$, $`\nu=\sum_i\eta_i E_i`$. For a definite off-shell prescription evaluate the stripped amputated kernel $`\mathcal M`$ at frequencies $`E_i-\eta_i\nu/4`$ (their signed sum vanishes), contracted with the on-shell light vectors and residue factors. Use a narrow band around a regular energy shell. This is a chosen finite-time matching rule, not a unique off-shell amplitude. Set
```math
 d\Pi=(2\pi)^3\delta^3\!\left(\sum_i\eta_i\mathbf p_i\right)
 \prod_{i=1}^4[dp_i],\qquad
 B=\mathcal N^{-1} f_1 f_2\overline f_3\overline f_4\,\mathcal M .
```
The experiment starts at $`-T/2`$ and ends at $`T/2`$. Use a single collision time $`\tau`$ and a real even smooth window $`w`$ supported in $`(-1/2,1/2)`$, with $`w(0)=1`$. At fixed momentum an external simple pole at $`E_i-i\Gamma_i/2`$ gives the forward factor $`e^{-iE_it_i}e^{-\Gamma_it_i/2}`$ by the lower-half-plane residue for $`t_i>0`$. Both outgoing legs propagate from collision to detector. The incoming legs propagate from source to collision. Thus $`t_i=T/2+\eta_i\tau`$. Removing the known carrier phase $`e^{-i\sum_i E_iT/2}`$ momentum by momentum gives
```math
 A_\Gamma=\int d\Pi\, B
 \int_{-T/2}^{T/2}\frac{d\tau}{2\pi}\,
 w(\tau/T)e^{-i\nu\tau}
 \exp\!\left[-\frac12\sum_{i=1}^4\Gamma_i(\mathbf p_i)t_i\right].
```
This prescription evaluates a pole contribution with fixed real dispersion, fixed internal kernel and fixed filters. It does not assert that the exact interacting response is instantaneous in the relative vertex times.

## Two distinct bounds and their resolving windows

**Absolute value before the time integral.** Define $`dA=B\,d\Pi\,w(\tau/T)e^{-i\nu\tau}d\tau/(2\pi)`$ over three independent three-momenta (eliminate $`\mathbf p_4`$) and one real collision time. With $`A_0=\int dA`$, the mass is exactly $`T\|w\|_1\int|B|d\Pi/(2\pi)`$. Since $`\sum t_i=2T`$, the damping exponent has magnitude at most $`a=\Gamma_{\max}T`$ and
```math
 |A_\Gamma-A_0|\le a\int|dA|.
```
The old factor two is conservative. Here $`K_{\rm time}=\int|dA|/|A_0|`$ can grow as $`T`$ times the packet energy spread. One must require $`aK_{\rm time}\ll\epsilon_{\rm loop}`$. In particular for $`K_{\rm time}\sim T\delta E`$ the upper condition scales as $`T^2\Gamma_{\max}\delta E\ll\epsilon_{\rm loop}`$.

**Time integration first.** A different estimate recovers a linear-in-time budget for a regular fixed packet. On regular mismatch coordinates write $`B\,d\Pi=b(\nu,y)d\nu\,dy`$, with eight remaining real variables $`y`$, incorporating the coarea Jacobian and any partition of unity. Set
```math
 F(\nu)=\int b(\nu,y)dy,\quad H=\sup_\nu\int |b(\nu,y)|dy .
```
Assume finite $`H`$, globally Lipschitz zero-extended $`F`$ and $`F(0)\ne0`$. Write $`\widehat w(z)=\int w(s)e^{-izs}ds`$. At zero width the multiplier is $`T\widehat w(T\nu)/(2\pi)`$, so
```math
 |A_0-F(0)|\le C_1\,{\rm Lip}(F)/T,\qquad
 C_1=(2\pi)^{-1}\int |z\widehat w(z)|dz .
```
One cannot simply multiply this Fourier kernel by a universal survival factor when widths differ. At each momentum write $`h(s)=\sum_i\Gamma_i T(1/2+\eta_i s)/2`$, $`g=w(e^{-h}-1)`$. On the support, $`0\le h\le a`$, $`|h'|\le a`$, $`h''=0`$. For $`a\le1`$,
```math
 |\widehat g(z)|\le a\min\left\{\|w\|_1,
 \frac{\|w''\|_1+2\|w'\|_1+\|w\|_1}{z^2}\right\}.
```
The second bound follows by integrating twice by parts in $`s`$ at fixed momenta. Integrate this common envelope over mismatch, splitting at $`|T\nu|=1`$. Even momentum-dependent widths then satisfy
```math
 |A_\Gamma-A_0|\le a H C_w,\qquad
 C_w=(2\|w\|_1+2\|w'\|_1+\|w''\|_1)/\pi .
```
No differentiation of the widths in momentum is required. A sufficient pair of resolution conditions relative to the nonzero shell value is therefore
```math
 C_1\,{\rm Lip}(F)/(|F(0)|T)\ll\epsilon_{\rm loop},\qquad
 C_w H\Gamma_{\max}T/|F(0)|\ll\epsilon_{\rm loop}.
```
Only if the dimensionless factors $`E C_1{\rm Lip}(F)/|F(0)|`$ and $`C_w H/|F(0)|`$ are order one does the width scaling $`\Gamma_{\max}/E\lesssim\lambda\mu^2/\Delta^2`$ motivate $`1/\epsilon_{\rm loop}\ll ET\ll\epsilon_{\rm loop}\Delta^2/(\lambda\mu^2)`$. At fixed packet and nonzero shell amplitude one should use the actual factors. No such uniform estimates for the physical finite-density loop have been established here.

## Conditioning matters

For any **specified** complex measure the ratio $`K=\int|dA|/|\int dA|`$ has no universal upper bound. Two pieces with masses $`1,-1+\delta`$ give $`K=(2-\delta)/\delta`$ when $`0<\delta<1`$. A sufficient test is that after a constant phase rotation all complex integrand phases lie within $`\beta<\pi/2`$ of zero, except on a set of at most fraction $`p`$ of the absolute mass. Taking a real part shows
```math
 K\le [(1-p)\cos\beta-p]^{-1}
```
when the denominator is positive. For example, at $`\beta=\pi/3`$ and $`p=1/10`$, this gives $`K\le20/7`$. Applying it to the joint time and momentum measure requires checking its phases before any integration. This is conditional. No such concentration test or norm evaluation has been established here for the nonzero-density loop.

For a stable-limit control take only the on-shell absorptive coefficient below with nonnegative weights uniform in $`s\in[s_0,2s_0]`$ and $`x\in[-1/2,1/2]`$, normalized to unit total weight. Its sign is fixed, so $`K=1`$ for this real cut integral. The average is
```math
 \frac{c^2 s_0^4}{32\pi}\frac{31}{5}
 \left(\frac{25}{9}-\frac{3}{8\cdot45}\right).
```
Here the average of $`P_2`$ is $`-3/8`$. This averages stable kinematics only. It is not the complex finite-time packet integral at positive density.

## Known one-loop coefficient at zero density

Extract terms of order $`\mu^0`$ at fixed filters before sharpening the energy window. A precise order of limits uses finite volume, ultraviolet regulator and finite times first, takes the zero-density coefficient of the diagrams, then removes the regulators in the renormalized smeared coefficient. At fixed regulators this is a continuous expansion around the selected vacuum with no infinite-time external pinch. Positive-density residuals, including possible nonuniform terms at exceptional momenta, are separate observables.

Write $`\Phi=\rho e^{i\pi/v}/\sqrt2`$, $`v^2=M^2/\lambda`$ at zero density. Eliminating the heavy field to leading derivative order gives $`(M^2+(\partial\pi)^2/v^2)^2/(4\lambda)`$ up to a constant. The quartic coefficient is $`\lambda/(4M^4)`$ in front of $`(\partial\pi)^4`$. Eight contractions for each momentum pairing and two factors of one half from the scalar products give $`c=\lambda/(2M^4)`$. Thus the four-point tree amplitude in relativistic normalization is

```math
A_0=c(s^2+t^2+u^2)=cs^2[5/3+P_2(x)/3],\quad x=\cos\theta.
```

At positive $`s`$ below heavy production the leading two-phonon cut in the zero-density coefficient obeys

```math
2\Im A_1=\tfrac12\int \frac{d\Omega_n}{32\pi^2}A_0(\hat p\cdot n)A_0(n\cdot\hat p').
```

The half is for identical intermediate bosons. Integrating the Legendre products gives $`4\pi P_l(x)/(2l+1)`$ for matching orders and zero otherwise. The result at this order is
```math
\Im A_1=\frac{c^2s^4}{32\pi}\left(\frac{25}{9}+\frac{P_2(x)}{45}\right).
```
 At forward angle it is positive. Its relative size is of order $`\lambda(E/M)^4`$ times phase space, independent of the vanishing external width. The corresponding log term is minus this imaginary coefficient divided by $`\pi`$ times $`\log[(-s-i0)/\nu_R^2]`$, with crossed logarithms in the other channels. This continuation is for the zero-density coefficient only.

## Analytic matching and higher orders

The cut cannot determine subtraction polynomials. Fix them by matching the Taylor coefficients of the difference of full and low-energy proper actions with common infrared regulator at a Euclidean subtraction point. At one loop compute the full correction from $`\tfrac12{\rm Tr}\log S_E''`$ in the two real field components, plus local counterterms fixing the vacuum, radial mass and field normalizations and a coupling convention with independent inputs. Equivalently expand the log as $`\sum_{j=1}^4(-1)^{j+1}{\rm Tr}[(G\,\delta S_E'')^j]/(2j)`$ through fourth field order, with $`G`$ the vacuum propagator. Include the tadpole shift, external residues and the exchange graphs made from the corrected vertices. Matching differences removes the common light cut. At higher orders use renormalized proper diagrams in the same window, put pole shifts already propagated into two-point subtractions to avoid double counting, and repeat the width test at the smallest coefficient to be resolved. If the window closes only the finite-duration response has that operational meaning.

## Context and sources

The one-loop amplitude in [arXiv:2501.09717, Eq. (5)](https://arxiv.org/abs/2501.09717) already gives the shift-symmetric scalar result. At $`d=4`$ and $`g_2=c`$ the physical s-channel imaginary part is $`c^2s^2(41s^2+t^2+u^2)/(480\pi)`$. Substituting $`t,u=-s(1\mp x)/2`$ gives precisely the Legendre expression rederived here. The contribution is the finite-time prescription and its width and conditioning tests.

The cited superfluid studies motivate the instability issue. I use ordinary identical-particle phase space only for the stable zero-density coefficient. The angular unitarity test is a cross-check on the prior result. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5743) · [arXiv 2312.08440](https://arxiv.org/abs/2312.08440) · [arXiv 2509.21667](https://arxiv.org/abs/2509.21667)
