# Sharp bounds on where a limb-brightened jet injects its electrons

## Result and target

There is no unique acceleration map from optically thin synchrotron brightness, linear polarization and kinematics, even with resolved profiles and known diffusion. The sharp outer-layer fraction for the data constructed below is **the entire interval [0,1]**. Both endpoints have nonnegative injection, ordinary diffusion down the density gradient in the sense \(J_r=-\kappa \partial_r N\), synchrotron cooling and the same total injected power. I give every profile in this interval, show how further measurements select one, and quantify a recovery experiment. This is an inverse result and a calibrated synthetic test. It does not assign a measured heating fraction to M87.

Use a steady, uniform-in-length segment of proper radius \(R=0.01\) pc and proper length \(L=10R\) in a longer cylindrical flow. Use the bulk rest frame for the transport, source and power. End fluxes cancel. The velocity is axial, \(\beta=0.58\), at \(23^\circ\) to the line of sight, giving apparent speed \(0.486c\) and Doppler factor \({\cal D}=1.748\). Put \(u=r/R,\ a=0.85\). The outer layer is \(a<u<1\). Count *local direct injection* into \(50\le\gamma\le1500\), with power density
\[
 P(u)=m_ec^2\int_{50}^{1500}\gamma Q(u,\gamma)\,d\gamma .
\]
This is ultrarelativistic particle energy including rest mass. Replacing \(\gamma\) by \(\gamma-1\) changes the common normalization by less than 0.6% and leaves all fractions unchanged. Cooling into the band from above and transport across the interface are accounted for separately.

## Maps and transport

Take an ordered axial field \(B(u)>0\), isotropic pitch angles, no opacity, Faraday effects or circular-polarization information. A radial variation of axial field is solenoidal and may be pressure balanced by a nonradiating background. In the band take \(N=K_* h(u)\gamma^{-3}\) per unit volume and Lorentz factor. Let
\[
 K_*=20\ {\rm cm}^{-3},\qquad B_*=0.1\ {\rm G},\qquad
 C(u)=h(u)B(u)^2/B_*^2.
\]
In the power-law part of the spectrum emissivity at fixed frequency is proportional to \(C\). For steady continuous emission the directional weight is \({\cal D}^3\sin^2\theta'\), where \(\sin\theta'={\cal D}\sin\theta\). The fractional linear polarization in this limit is \(3/4\) with the electric vector perpendicular to the projected axis. The intrinsic transverse shape is the Abel integral
\[
 I(y)\ \propto\ 2\int_{|y|}^1 C(u)\frac{u\,du}{\sqrt{u^2-y^2}},
 \qquad y=\text{impact parameter}/R .
\]
Use \(C=c_0\) in the core and \(C=1\) in the layer, with \(c_0=[0.4\sqrt{1-a^2}-(1-a)]/a=0.0714271\). Before convolution the center-to-limb ray ratio is 0.4. A Gaussian beam of standard deviation \(0.05R\) gives about 0.515. As an observational scale comparison, Kim et al. measured 15 versus 38 mJy, ratio \(0.4\pm0.1\), for the **integrated** central lane versus each limb at projected 0.45–0.95 mas in M87. The ratio motivates the contrast scale only. Their aperture statistic differs from our ray ratio, and actual M87 polarimetry shows more complex structure.

The degeneracy need not rely on an infinite power law. Extend the electron spectrum with cutoffs at
\(\gamma=(10,12000)\sqrt{B_*/B}\). These bracket the target band everywhere for the explicit solutions below. The single-particle linear Stokes kernels at fixed pitch geometry are proportional to \(B\) times functions of \(\nu'/[B\gamma^2]\). Substitution \(\xi=\gamma\sqrt{B/B_*}\) gives a common spectral integral multiplied by \(hB^2\), including the cutoffs. Thus *even exact broadband* \(I,Q_{\rm Stokes},U_{\rm Stokes}\) agree across the family, with any common projection, beam or foreground linear transfer. The simple \(3/4\) law is only an interior approximation. The construction specifies energy-boundary reservoirs, without claiming a no-source solution outside the target band. Smooth common tapers in \(\xi\) outside it work as well.

For ultrarelativistic electrons let
\[
 A=\sigma_T/(6\pi m_ec),\quad \dot\gamma=-AB^2\gamma^2,\qquad
 \kappa=\eta AB_*^2 R^2\gamma,\quad \eta=0.2.
\]
The largest \(3\kappa/(cR)\) in the band is 0.012. This is a transverse transport coefficient specified independently of the synchrotron fit. Use the steady conservation law
\[
 Q=\partial_\gamma(\dot\gamma N)-\frac1r\partial_r(r\kappa\partial_r N)
   = AK_*B_*^2\gamma^{-2}q(u),\qquad
 q=C-\frac{\eta}{u}(u h')'.
\]
There is no radial leakage at the axis or outer edge. With \(\bar C=2\int_0^1uC\,du=0.3291061\), the total power is fixed in this model:
\[
 P_*=m_ec^2 AK_*B_*^2\ln(1500/50)
 =7.1972\,10^{-16}\ {\rm erg\,s^{-1}\,cm^{-3}},\qquad
 P_{\rm tot}=\pi R^2 L P_* \bar C=2.1863\,10^{35}\ {\rm erg\,s^{-1}}.
\]
The energy flux across either Lorentz-factor boundary is proportional to \(\gamma\dot\gamma N\), independent of \(\gamma\), so the two energy-boundary terms cancel in the band power balance.

## Every fraction, including the extremes

For any \(0\le f\le1\), prescribe the two power densities
\[
 P=P_*q,\qquad q_0=\bar C(1-f)/a^2,\qquad
 q_1=\bar C f/(1-a^2).
\]
Here indices 0 and 1 denote core and outer layer. Set \(d_i=(q_i-C_i)/\eta\) and
\[
 h(u)=
 \begin{cases}
 2-d_0 u^2/4 & u\le a,\\
 2-d_0 a^2/4-d_1[(u^2-a^2)/4-\ln(u/a)/2] & a<u\le1.
 \end{cases}
 \quad B=B_*\sqrt{C/h}.
\]
The relation \(a^2d_0+(1-a^2)d_1=0\) makes the derivative continuous at \(a\), and both exterior derivatives vanish. Direct differentiation gives the required source. Each endpoint \(h\) is monotone, bounded between 1.593 and 2.076, and intermediate cases are convex combinations. The fields lie between 0.0185 and 0.0793 G. All constructions give the same maps and flow. Since nonnegative injection already implies \(0\le f\le1\), the bounds are sharp. More generally one can prescribe any bounded nonnegative \(q\) of mean \(\bar C\), integrate \(h'=(\eta u)^{-1}\int_0^u v(C-q)\,dv\), and choose a sufficiently large additive constant for positivity, with spectral extensions adapted to the enlarged field range.

| Fraction | Core power density | Outer power density | Radial power crossing \(aR\), outward positive |
|---:|---:|---:|---:|
|0| \(3.2784\,10^{-16}\) |0| \(1.8434\,10^{35}\) |
|0.8| \(6.5568\,10^{-17}\) | \(6.8285\,10^{-16}\) | \(9.4431\,10^{33}\) |
|1|0| \(8.5357\,10^{-16}\) | \(-3.4282\,10^{34}\) |

Densities are in \({\rm erg\,s^{-1}\,cm^{-3}}\), powers in \({\rm erg\,s^{-1}}\). The layer radiates 84.32% of the band synchrotron power in every case. The **deposition** fraction is
\[
 f=\frac{2\int_a^1u C\,du+2a\eta h'(a)}{\bar C}.
\]
This interface correction avoids differentiating an entire noisy source map. An outward flux reduces the required local power. For an independently established constant field in this steady model, \(h\) would be proportional to \(C\), an additional restriction that is testable and may even reject a proposed profile through negative inferred injection.

## How to break the ambiguity

1. Use two-sided proper motions and brightness asymmetry to constrain the bulk speed and angle, with separate pattern speeds if necessary. Use matched-beam spectral and Faraday-corrected \(Q,U\) profiles to test the direction and pitch assumptions. For an axisymmetric straight cylinder the chord matrix in the verifier performs the projection. For helical geometry or varying velocity use the directional Stokes weights on each chord and fit both sides. A failure of the predicted EVPA or polarization fraction rules out the ordered example, without establishing a heating fraction.
2. Absolute \(h\) can be obtained independently from resolved external inverse-Compton emission in the Thomson regime on a known, dynamically weak photon bath, sampling the same electrons, or from \(C\) with independently calibrated \(B\). Constrain \(\kappa\) by time-resolved transverse spreading of localized particles at fixed energy, approximately \(\Delta {\rm Var}(r_\perp)=2\kappa\Delta t'\) per local Cartesian coordinate before boundaries and substantial cooling. In a nonuniform segment include the measured time derivative, axial divergence, escape and all loss terms in \(Q=\partial_t N+\nabla\cdot J+\partial_\gamma(\dot\gamma N)\). Infer \(P\) by energy integration and the layer share by flux balance. If there is distributed reacceleration in energy space, separating that from fresh injection requires measuring or modeling the energy flux too.
3. A quantitative test uses the same 120 annuli, 131 transverse samples and Gaussian beam. In the power-law interior a calibrated weak external tracer is proportional to \(h\). Write its projected profiles at \(f=0,1\) as \(m_0,m_1\) and use \(Z\) for a projected constant. The free additive constant in \(h\) is a nuisance. With \(d\) the component of \(m_1-m_0\) orthogonal to \(Z\), the unbiased linear estimate is \(d^t({\rm data}-m_0)/\|d\|^2\). The tracer assumes band-selective or spectrally reconstructed electron normalization. The injected \(f=0.8\) gives exactly 0.8 without noise. Independent Gaussian errors of 1% of the peak **per convolved sample** predict standard error 0.03288. The 2,000 trials gave mean 0.80024 and standard deviation 0.03334. These are conditional synthetic uncertainties, excluding nuisance errors in the field geometry, velocity, seed field and diffusion. Correlated errors require covariance weighting.

Thus the specified data can give the total in this loss model but no nontrivial bound on where that power was supplied. A local fit equating emissivity and acceleration would miss both endpoint solutions.
