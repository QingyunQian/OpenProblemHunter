# PC-8468 · Preloaded currents can reverse apparent separator activation order

**Partial result.** Only a non-identifiability example. The voltage is independent of the network function and the response is diffusive. No mechanism for propagation through an evolving coronal network follows.

The earlier event comparison motivated the ordering question. I identify the invisible initial currents and separate the peak-time and threshold range of a preloaded profile from inter-site triggering.

## Scope of this example



The network function $g$ drops out of $e(z,t)$ and all segment voltages. The remote current near $z=5$ is present at the initial time even when two transverse contributions cancel on the axis. The following example concerns diffusion of preloaded current. It does not establish propagation of reconnection from null to null.

### Defining an onset

Orient each segment once. Track the nonideal voltage $V_e=\int_e (E+u\times B)\cdot d\ell$ along it. The motional term vanishes there. Separate sign changes along a long separator by recording voltages on individual patches as well. Track current or $E+u\times B$ on a small null neighborhood separately because at the null itself parallel direction is undefined. One can take the along-axis limit for a regular specified segment. [Parnell](https://arxiv.org/abs/2403.04076) discusses the relevance of parallel electric fields to identifying reconnection sites. A finite detection level, or a local time of peak response, is essential. In parabolic resistive equations an arbitrarily small diffusive tail can be present immediately.

For a surface whose contour moves at $v_c$,
\[
 \dot\Phi=-\oint (E+v_c\times B)\cdot d\ell.
\]
On separator edges this reduces to the signed voltage sum, independent of the speed of the line itself. Return legs, nonideal endpoint regions and changes of domain must be included. On closed contours in an ideal exterior, the incidence of oriented edges fixes the linear combinations entering each budget. It does not prescribe the values $V_e(t)$. Signed cancellation in a budget can coexist with large total processed flux, and repeated transfer can count the same flux more than once.

## An exact dynamical test with arbitrarily many connected nulls

Use incompressible viscous resistive MHD in units $\rho=\mu_0=1$, unit null spacing and equal magnetic diffusivity and viscosity $\eta$. This local solution has open boundaries. In particular its linear background need only be used in a finite patch with matching boundary traces. Set
\[
 g(z,t)=e^{-\pi^2\eta t}\sin(\pi z),\qquad
 B=(4x,-(4+g_z)y+h(x,z,t),g),\qquad u=B .
\]
Take $p+B^2/2$ spatially constant. For any odd-in-$x$ heat solution $h_t=\eta(h_{xx}+h_{zz})$ this is exact. The divergence vanishes, the ideal induction term vanishes, and the advective and tension terms cancel. Both dynamical equations reduce to diffusion. This is a controlled Alfvénically aligned relaxation of current deposited by a driver, with no imposed sequence of switching times.

The only nulls are $(0,0,j)$ for integral $j$. Each Jacobian there is triangular with eigenvalues
\[
 4,\quad -(4+g_z),\quad g_z .
\]
The last alternates sign, and $4>|g_z|$. The axis is invariant. With the orientation of field-line time, each interval on the axis runs from a null with positive $g_z$ to one with negative $g_z$. At the former it lies on the two-dimensional outgoing fan and at the latter on the two-dimensional incoming fan. The incoming fan is in $x=0$ while the outgoing fan has a transverse direction with nonzero $x$ component, giving a transverse separator intersection. Neither the connectivity nor the null coordinates change under the perturbations below.

For each packet let $D=w^2+2\eta t,\ F=l^2+2\eta t$, and set
\[
 h=x\,a(t)e^{-x^2/(2D)}e^{-(z-c)^2/(2F)},\quad
 a(t)=A(w^2/D)^{3/2}\,l/\sqrt F .
\]
This is a derivative of a transverse Gaussian times a longitudinal Gaussian, both diffusing. Sum any number of such terms. They specify the initial current distribution, not a voltage prescription. The exact electric field is $E=\eta\nabla\times B=\eta(g_{zz}y-h_z,0,h_x)$. On the axis the first component is zero, giving the parallel response per unit length in the $+z$ orientation
\[
 e(z,t)=\eta\sum a(t)e^{-(z-c)^2/(2F)},\quad V_j=\int_j^{j+1} e(z,t)\,dz .
\]
The integral is an error-function difference. To check transfer explicitly take a fixed ribbon $y=0$, $x\ge0$, $j\le z\le j+1$, normal $+y$. Its background flux is zero. For one packet with $f=e^{-(z-c)^2/(2F)}$,
\[
 \Phi_j=D a\int_j^{j+1}f\,dz,\qquad
 \dot\Phi_j=-V_j+\eta D a[f_z(j+1)-f_z(j)].
\]
This follows by integrating the heat equation and separately from Faraday's law. Sum over packets. The second term is the actual return-leg correction, not a second separator voltage. It telescopes for a chain. The code checks this balance by time differences and independent quadrature. These ribbons measure flux across cuts, not a count of statistically independent reconnected tubes.

### Order, thresholds and bypass

For a single packet with $w=l$ and $A>0$, at distance $d=|z-c|$ the response is $\eta A(w^2/D)^2e^{-d^2/(2D)}$. It is strictly ordered by distance at every time. The strongest response is at $D=\max(w^2,d^2/4)$, giving
\[
 t_{\rm peak}={(d^2/4-w^2)_+\over 2\eta},\qquad
 e_{\rm peak}=16\eta A w^4 e^{-2}/d^4\quad(d>2w).
\]
Thus there is a finite detectable range at any positive threshold. Equal-length segments recede in the same order on either side of a centered packet. This describes the time of a local maximum of a diffusing profile. At every positive time the Gaussian is nonzero arbitrarily far away, so there is no finite-speed signal front. For a detection threshold $e_*>0$ the distant-signal peak formula requires $d\le(16\eta A w^4 e^{-2}/e_*)^{1/4}$ for a single packet. This range depends on the source and threshold even with an unchanged network. For a preloaded patch, take the difference of two packets at the same $c,l$ with opposite equal initial amplitudes and distinct $w_1>w_2$. Its initial axial voltage is exactly zero everywhere, yet it becomes positive at all later times because the narrower transverse distribution relaxes faster. Thus even **all** initial separator voltages and the entire graph together are insufficient. The transverse profile matters.

### Eight-null calculation

Use $\eta=1$ and one packet $(A,w,l,c)=(1,0.2,0.2,0.5)$. Compare with the same initial axial signal plus the cancelling pair $(\pm0.02,w_\pm,0.2,5)$, $w_+=0.3$, $w_-=0.1$. For definiteness monitor nulls 0 through 7 and edges 0 through 6, edge $j$ being $[j,j+1]$. The initial packet extends through edges 0 and 1 above the $10^{-4}$ voltage threshold. At this threshold, reached times in units of squared spacing over diffusivity are

|Observable|One packet|With preloaded remote current structure|
|---|---:|---:|
|Null 2|0.07103|0.07103|
|Null 5|below threshold|0.0000189|
|Edge 2|0.14853|0.14830|
|Edge 3|below threshold|below threshold in scan|
|Edge 5|below threshold|0.0000764|

The same numerical cutoff is used on voltage per unit length at each null and on each unit-length segment's integrated voltage. Times are first crossings resolved in the included search through 30 diffusion times. For the lone packet the pointwise peak bound proves the exclusions beyond distance 2.5. At $10^{-6}$ all seven edges in the lone-packet case pass, with edge 6 near 1.836. For the second solution the distant segment fires before the intervening segment even though the initial axial voltage at the distant site is negligible. The bypass is local release of pre-existing stress. A brightness front passing sequentially through the same graph could instead be a common driver acting at progressively different times.

## From this test to an erupting region

In general the current loading can be evaluated from
\[
 \mu_0 \partial_t J=\nabla\times\nabla\times(u\times B-\mathcal R),
 \qquad \mathcal R=E+u\times B .
\]
One must also differentiate the moving path, the field direction and the closure for $\mathcal R$ to predict the voltage. In a wave-driven event measure or model these terms along the moving skeleton. A disturbance arriving along an admissible route needs the integral of inverse signal speed along that route, followed by the local time to reach the specified transfer level. With independent pulses that each suffice, the earliest such arrival plus buildup wins. If subthreshold pulses superpose, sum the responses *before* testing the level. The shortest path on an unweighted separator graph is justified only in the special case of equivalent delays and thresholds, no other routes and no independent loading. For a finite null neighborhood even the speed along the separator is highly nonuniform. With $B_\parallel\simeq b'(s-s_0)$ near a simple null, the pure Alfvén travel time from distance $L$ to $\delta$ is $\sqrt{\mu_0\rho}\ln(L/\delta)/|b'|$. Extrapolation through an exact zero is singular. Fast waves can cross field lines, and nonideal or kinetic regions require their own crossing physics.

For the [2012 June 3 event](https://arxiv.org/pdf/2507.08469), the inferred activation runs from the southern cluster toward a northwestern hot spot. A projected length around 5000 km and the later reported wave speed of about 2000 km/s give the paper's 2.5 s crossing estimate. This is a benchmark under the common-speed assumption, not a measured series of inter-null lags. A purely diffusive pulse following the solution above would have $t_{\rm peak}\simeq d^2/(8\eta)$ for $d\gg w$. Traversing 5000 km in 2.5 s by this mechanism would demand an effective magnetic diffusivity near $1.25\,10^{12}$ m²/s. This is the diffusivity one must independently justify for that interpretation. The model does not infer that value from the brightening.

A discriminating measurement compares multiple segment-voltage or flux-change times, subtracting particle transport and radiative delays before using footpoints. Equal-speed propagation predicts delays linear in path length. Single-site diffusion here predicts a quadratic peak law and a strongly shrinking peak amplitude. Remote buildup before arrival of a causally possible disturbance excludes that disturbance as the trigger for that site. The observed direction is consistent with an eruption loading the chain, but connectivity and simultaneous brightening of remote footprints do not establish successive triggering.

These calculations determine the limits of a topology-only prediction and give quantitative dynamics in a solvable regime. They are not a full compressible simulation of the June eruption. The general order for a specified region requires its drivers, stresses and nonideal transport, inputs absent from a static connectivity map.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008468/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14220#issuecomment-8210510677) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/77d12fe6c22bafd09ffbe49c8275c27301ab0dca/problems/plasma/PC-008468-separator-fronts) · [Sources and checks](README.md)
