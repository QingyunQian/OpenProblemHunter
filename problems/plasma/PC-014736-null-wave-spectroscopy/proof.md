# Which signatures of an oscillating null survive optically thin projection?

## What to look for

Take the proper null and spine–fan perturbation in Schiavo et al. (S, equations 6–8 and Figs. 2, 7–13). Use their dimensionless units. The unperturbed field is $(x,y,-2z)$, density 1, pressure 0.005, and the perturbation is the curl of $0.05\exp[-r^2/(2\cdot0.21^2)]\hat y$. An impulse produces repeated changes of sign of the central current. Distinguish the time between reversals from a full cycle $P$. In particular, the late roots near 17.1, 20.5 and 24.2 give $P\simeq7.1$, within S's quoted $8.1\pm1.1$. Use the measured reversals in a particular event.

* After the fast transient, seek outward slanted alternating bands on both spine legs and expanding arcs in the fan. In the model, the late fan compression is especially pronounced towards $\pm x$. A fan circle projects to an ellipse, or a line edge-on. Fit arrival times to $t_j+\int_0^s ds'/v_g(s')$ on each leg, allowing a common delay from the diffusion region. For a locally straight ray making angle $\theta$ to the sightline, projected slope is $v_g\sin\theta$. Outside equipartition the field-guided slow speed is approximately $c_s=\sqrt{\gamma p/\rho}$, 0.0913 in the unperturbed plasma. Use the local heated state and flow when available.
* S finds slow proxies at $P$ and shorter-period cavity structure within about half a length unit. A signed perturbation can repeat at $P$, while a compression or heating pulse at **each** reversal recurs at $P/2$. A standing disturbance gives phase plateaus and nodes. Superposed moving depletions, standing oscillations and evolving backgrounds need not have the group speed as their fitted phase speed.
* Along the selected fan directions near $\pm y$, also seek a channel with little first-order emission modulation, transverse Doppler oscillation and, if the vortex is resolved across its width, opposite Doppler signs on its flanks. Its travel time scales with $\int ds/v_A$ outside the coupling region. Unresolved opposite streams give extra line variance, potentially at twice the frequency. The field-aligned vorticity used in S measures a derivative of velocity. It does not determine the sign or magnitude of the line centroid. In particular there is no requirement for a corresponding shear feature along the spine in this geometry.

## Image and spectrum, including zeros

For a thin, collisionally excited line with ionization equilibrium and fixed composition, set $j=n_e^2G(T)$. A symmetric microscopic line gives exactly
\[
 I=\int j\,dl,\qquad V=I^{-1}\int j\,\mathbf n\cdot\mathbf v\,dl,\qquad
 W^2=\langle w_{\rm micro}^2+(\mathbf n\cdot\mathbf v-V)^2\rangle_j.
\]
Here $\mathbf n$ points along positive measured velocity. Convolve the **numerator and denominator** separately for finite pixels. For zero background velocity the first variations are the emissivity-weighted averages of
\[
 (2-g)\rho'/\rho+g p'/p,\qquad \mathbf n\cdot\mathbf v',
 \quad g=d\log G/d\log T .
\]
An outgoing low-beta longitudinal traveling wave gives $v_s'\simeq p'/(\rho c_s)$ for outward coordinate $s$. The Doppler sign reverses on opposite legs, intensity has the same sign for equal compressions, and the adiabatic brightness coefficient is $2+(\gamma-1)g$. A line with $g=-3$ can therefore hide such a wave at $\gamma=5/3$. A change in passband can invert the observed phase. A stationary foreground dilutes fractional intensity and centroid by the emitting fraction to first order.

There is a stronger prediction valid even beyond linear theory. The rotation $R=\mathrm{diag}(-1,1,-1)$ preserves the equilibrium and vector potential above. For symmetric boundaries and the symmetry-preserving MHD solution, scalars are invariant and velocities rotate by $R$. For **any** view in the $xz$ plane, write a ray as $y\hat y+b\hat e+l\mathbf n$ with $\hat e$ in that plane perpendicular to $\mathbf n$. The rotation sends $(b,l)$ to $(-b,-l)$. Thus $I(y,-b)=I(y,b)$ and $V(y,-b)=-V(y,b)$, so the entire projected $y$ slit is Doppler-dark even for strong unresolved motions. The same result holds for reflection-symmetric PSFs and complete symmetric columns. Also, inversion combined with magnetic sign reversal leaves these data invariant (initial field odd in position). This gives even scalar images and opposite centroid signs at diametrically opposite pixels at **all** angles. Stratification, asymmetric obscuration or a different perturbation can break these selection rules.

## Numerical prediction from a published simulation

For reproducibility use S Fig. 8(a,b), positive spine, $z=0.20$ to 0.65 every 0.025. These are time-dependent MHD data in a plot, not a 3D datacube. Decode red minus blue against the linear color bars, rejecting overplotted black trajectories. The pixel scales are 683 columns per 30 time units and about 152.5 rows per length unit. Evaluate $j/j_0=\rho^{2-g}(p/0.005)^g$ for three power-law response templates. At each height fit an intercept, a secular linear term and both quadratures at the two periods over $14\le t<29.83$ (last retained column 814). The median fitted amplitudes, as fractions of the undisturbed emissivity, are

| response slope | $P$ | $P/2$ |
|---|---:|---:|
| 0 | .0141 | .0619 |
| +1 | .0198 | .1086 |
| −1 | .0083 | .0332 |

The strong half-period modulation is present already in the density and pressure cuts. It cannot all be attributed to squaring the emissivity. For $g=0$ a linear fit to the unwrapped second-harmonic phase vs height gives apparent outward speed 0.144 and phase residual RMS 0.105 radians. Shifting the pressure registration a pixel, changing the starting time to 16, or using $P=8.1$ gives the sensitivity in check.txt. Across these tests the flat-response half-period amplitude stays between .061 and .065 and its apparent speed ranges from .116 to .149. These are windowed slopes. In particular, interpreting 0.144 as a direct measurement of the unperturbed sound speed would be erroneous. No stable speed is inferred from the weaker fundamental in this cut.

For a resolved one-leg view, here are two velocity predictions with their closures explicit. The pure traveling acoustic relation gives median half-period amplitude $0.00445|\cos\theta|$ in velocity units. Alternatively use the straight-spine linear momentum equation $i(4\pi/P)\rho_0 u=-\partial_s\hat p$ on the complex pressure amplitude, which permits standing components. Ignore background advection and bending in this estimate. For a uniform-cross-section emitting tube of radius .05, take a central chord crossing the axis at $z=.425$. Average $\hat j/j_0$ and $u\cos\theta$ along $z=.425+\lambda\cdot.05\cot\theta$, $-1\le\lambda\le1$. This models a finite spatial aperture using the measured axial variation.

| angle | flat-response fractional intensity amplitude | centroid amplitude | cosine of their phase difference |
|---|---:|---:|---:|
| 15° | .0255 | .00078 | .997 |
| 30° | .0612 | .00200 | .969 |
| 60° | .0740 | .00148 | .957 |
| 90° | .0761 | 0 | undefined |

The small-angle signal can fall even as the local projection factor increases. The opposite spine leg changes the sign of the velocity. These are forward predictions for specified response functions, aperture and linear velocity closures. Pressure alone cannot give the full nonlinear velocity or thermal distribution on an arbitrary ray. Image quantization, overplots, broad passbands, unresolved strands and non-equilibrium ionization matter for absolute amplitudes.

## Discrimination and its limit

The above patterns locate a radiating region and test its orientation and clock. They do **not** identify the energy source. Kumar et al. show the relevant confounder, a passing fast front followed by outward slow waves on both open and fan structures. More generally, surround the null and conversion layer with a surface. Decompose into incoming and outgoing characteristics on its regular exterior. For example along a slow ray $a_\pm=(p'\pm\rho c_s v_s')/2$ have directed flux magnitudes $a_\pm^2/(\rho c_s)$. This follows by multiplying the linear momentum and pressure equations by $v_s'$ and $p'/(\rho c_s^2)$, respectively. Include transverse magnetic and velocity fluctuations for Alfvén flux, oblique fast rays and unobserved directions in any balance.

1. Compare the back-propagated launch times with independent sheet reversals (alternating jets or sheet orientations), and search the preceding incoming travel-time cones for a fast front or a periodic driver. A coherent missing precursor is informative only with an actual upper bound on its possible flux. Reversals alone can be externally forced.
2. In a calibrated linear exterior let $x,y$ denote flux-normalized incoming and outgoing histories, $S$ the causal passive conversion operator with memory, and $b$ known initial ringdown. A driven-only hypothesis predicts $y=Sx+b$. For measurement operators $H$ compare the actual outgoing data with the entire feasible set $H(Sx+b)$ over incoming errors, hidden modes and calibration uncertainty. A residual outside that set after outgoing errors rejects that hypothesis. The residual's phase lock to the independently observed reversals tests the specific oscillatory interpretation.
3. Without a calibrated conversion matrix a sufficient rejection test still exists. For all observed times $T$, passivity implies $E_{\rm out}(\le T)\le E_{\rm in}(\le T)+U_{\rm initial}$, by integrating wave-energy conservation and dropping nonnegative stored energy and losses. Include other pumps, boundary work and background-flow work on the right if allowed. A lower bound on outgoing energy exceeding the upper bound on this budget requires local power or an omitted pump. In particular an outgoing onset before every possible input with zero initial storage rules out passive conversion. An energy excess by itself does not identify reconnection among local pumps.
4. Conversely, with missing incoming channels even perfect exterior snapshots can coincide. A lossless delayed converter acting on an unobserved incident packet can emit $y(t)=Qx(t-\tau)$ for an isometry onto an observed outgoing mode. A local emitter with that same packet in the outgoing mode and zero input produces the identical exterior outgoing traces. Propagation and projection preserve this equality, including harmonics and Doppler parity. The construction suffices for non-uniqueness and does not assert that every calibrated null has unit conversion efficiency.

Thus the separating information is causal and energetic, with independent evidence of topology change. There is no unique outgoing intensity or centroid morphology that alone proves the mechanism.
