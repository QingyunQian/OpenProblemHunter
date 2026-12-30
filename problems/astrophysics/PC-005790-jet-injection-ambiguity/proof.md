# PC-5790 · Sharp deposition limits for a limb-brightened jet with Bohm-capped transverse diffusion

**Partial result.** Model-specific sharp bound. The field band is an additional prior. No inference of a measured jet fraction, mechanism for super-Bohm transport or minimum source length is made.

The review identified the transport scale issue. I derive and attain limiting inequalities for spatially variable diffusion, including exact saturation of the Bohm cap.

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

## Benchmark with artificially large constant diffusion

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


## Sharp limiting interval with a local Bohm cap

The original $\eta=0.2$ construction is a mathematical benchmark. No transport mechanism has been demonstrated that would support it in an ordered field. Impose instead $0<\kappa\le r_gc/3$ with the ultrarelativistic convention $r_g=\gamma m_ec^2/(eB)$ in Gaussian units. Specify a conservative rounded field band **as a separate prior**, $B_l=.018$ G, $B_h=.080$ G, containing the previous explicit examples. It is not inferred from the maps. Keep the same separable energy dependence but permit a spatially varying coefficient. The cap becomes
$$0<\eta(u)\le E(B)=\frac{m_ec^3}{3eB A B_*^2 R^2}.$$
Thus the earlier constant is about 2.6 to 11.6 million times the ceiling within this band.

Require continuous positive piecewise smooth h, continuous radial flux, no endpoint leakage and nonnegative injection, with no bound on the local injection rate. Put $C_0=0.0714271471,C_1=1$ to the indicated precision, $M=\bar C$, $j=u\eta h'$. Then
$$j'=u(C-q)\le uC,\quad f=f_0+2j(a)/M,\quad f_0=(1-a^2)/M.$$
In zone i write $L_i=C_i(B_*/B_h)^2$, $U_i=C_i(B_*/B_l)^2$. The field restriction says $L_i\le h\le U_i$. At the interface $L_1\le h(a)\le U_0$. Set
$$G_i(h)=\frac{2E(B_*)}{3\sqrt{C_i}}h^{3/2},\qquad G_i'(h)=E(B).$$
On an increasing segment $dG_i/du\ge j/u$, with the reverse inequality on a decreasing segment. Both are equalities for the local Bohm value.

For $j(a)=J>0$, integrating the upper bound on $j'$ back into the core gives $j(u)\ge C_0(u^2-b^2)/2$ on $b\le u\le a$, where $b^2=a^2-2J/C_0$. A larger J making this square negative violates the axis condition. Thus
$$I(J)=\int_b^a\frac{C_0(u^2-b^2)}{2u}\,du\le G_0(U_0)-G_0(L_0).$$
For $j(a)=-J<0$, integrate forward into the rim. With $d^2=a^2+2J$ the edge condition requires $d\le1$, and
$$O(J)=\int_a^d\frac{d^2-u^2}{2u}\,du\le G_1(U_0)-G_1(L_1).$$
Both left sides increase strictly from zero (differentiate under the integral, noting the moving endpoint has zero integrand). The equality roots are approximately $J_+=0.00010731654$ and $J_-=0.00013268847$. Hence the sharp **closure** of the fraction range is
$$[f_0-2J_-/M,\ f_0+2J_+/M]\simeq [0.84238673,0.84384526].$$

To see sharpness use $\eta=E(B)$ throughout. For any $0<J<J_+$ use zero flux up to b and the quadratic lower envelope to a. Choose $h(a)$ strictly between $L_1$ and $U_0$ sufficiently close to $U_0$ to fit the required rise in $G_0$. Immediately outside a, decrease j linearly from J to zero over a short interval, then leave it zero. The further rise in $G_1$ tends to zero with the interval width. Similarly for $J<J_-$ start with zero flux, decrease it linearly to $-J$ just inside a and take $j=(u^2-d^2)/2$ from a to d and zero thereafter. Choose $h(a)$ sufficiently close to but below $U_0$ and a sufficiently short ramp so the core stays below $U_0$ and the rim ends above $L_1$. In both cases integrate $G_i'=dG_i/dh$ via $dG_i/du=j/u$ with the chosen common interface height. The ramp has $j'<0$ and hence $q\ge0$. The quadratic segment has $q=0$. Zero flux everywhere realizes $f_0$. Approaching either extremum may require narrow spatial features, so this is a continuum result without a minimum source length. Imposing a gradient limit or a different field band changes the problem. No extrapolation to a particular measured jet is intended.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005790/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14306#issuecomment-8211468780) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8cf5eb5fd236c8ceb39ca919da58fe682a336067/problems/astrophysics/PC-005790-jet-injection-ambiguity) · [Sources and checks](README.md)
