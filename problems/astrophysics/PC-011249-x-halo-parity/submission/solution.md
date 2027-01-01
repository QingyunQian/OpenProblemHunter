# PC-11249 · A layer-restricted parity ambiguity in edge-on radio halos

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Three-dimensional magnetic geometry of X-shaped spiral-galaxy halos](https://openrsi.foundation/openrsi-physics/commons/p/PC-011249/)

**Partial result**

Opposite transverse parities within truncated layers can yield identical ideal edge-on polarization maps and Faraday columns. Global solenoidality with definite parity and localization removes this freedom. The two inverse kinematic histories take their inputs from the target, so they test only realizability.

The exterior field is part of the construction. A generative wind or dynamo fit with independently constrained inputs remains open.

## A question of compatibility and identifiability

Take $x$ along the major axis, $z$ normal to the disk and $y$ along the line of sight towards the observer. I compare two exactly edge-on, layer-restricted inverse realizations. The parity freedom is local to the truncated layers. In fact if $B_x$ has parity $s$ under $z\mapsto-z$ and $B_z$ has parity $-s$ globally, then $\partial_y B_y=-\partial_x B_x-\partial_z B_z$ has parity $s$. Integrating from $y=-\infty$ with a vanishing boundary term forces $B_y$ to have parity $s$ too. The constructions use freedom outside the sampled layers. In this geometry one can constrain the parity of a signed **column**. One cannot in general determine the parity of the transverse components within those layers, even adding a grid of background-source rotation measures and noiseless, continuous-frequency linear polarimetry.

Use two emitting layers $z_0<|z|<z_1$, $z_0>0$, with finite extent in $x,y$. In either layer set
$$B_x=C_\pm x/z^2,\qquad B_z=C_\pm/z,\qquad B_y=Y_\pm(x,z).$$
Here $C_\pm$ has dimensions field times length and the signs on the subscripts label the upper and lower layers. The signed functions $Y_\pm$ are free. The divergence is $C_\pm/z^2-C_\pm/z^2=0$. The sky lines have $dx/dz=x/z$ and run along an X. For $C_-=C_+$, $B_x$ is even and $B_z$ odd. For $C_-=-C_+$ they have the opposite parities. The line-of-sight field can be even, odd, or neither in both cases.

No singular current sheet or infinite-energy field is required. On each layer take a vector potential with $A_y=C_\pm x/z$ and $A_z=-\int_0^xY_\pm(t,z)\,dt$, $A_x=0$. Its curl gives precisely the displayed field. Extend the potentials slightly beyond the emitting volumes and multiply them by smooth cutoff functions supported away from $z=0$, identically one on the volumes. Curl the result. The return field can lie in a dark, nonrotating region. Use symmetric cutoffs in $z$ for the chosen transverse parities. The $y$ cutoff on $A_z$ adds an $x$ component where the cutoff varies. For globally pure transverse parity choose $Y$ with matching $A_z$ parity, or use the following alternative for arbitrary $Y$. Continue $Y$ unchanged in $y$ over the measured region and return it outside using the same potential. Then the asserted two parities apply in the observed layers, with unconstrained parity in the outer return region. This qualification matters when claiming a global symmetry of a finite field.

## Forward maps

Let $n_e$ and the cosmic-ray electron normalization be fixed and nonnegative. At a given sky point define $\phi(y)=K\int_y^{y_{\rm obs}} n_e B_y\,dy'$ with $K=0.812$ in the usual cm$^{-3}$, microgauss, parsec units. After a common foreground subtraction the background RM is $\Phi=\phi(y_{\rm back})$. The optically thin complex polarized intensity is
$$P(\lambda^2)=\int dy\,\Pi j_\nu(y)e^{2i\chi_0(y)}e^{2i\lambda^2\phi(y)},$$
where $j_\nu$ is proportional to $B_\perp^{(p+1)/2}$ for a power-law electron distribution of index $p$, and the intrinsic electric angle is perpendicular to the projected field. Reversing **both** sky components in the lower layer changes $\chi_0$ by $\pi$ and neither $B_\perp$ nor $\phi$. Thus the entire integrand, total intensity, background RM, and any common beam convolution agree. This construction uses the same thermal and relativistic electron distributions. It does not depend on a cancellation of unrelated noise.

For a uniform emitting and rotating slab of depth $D$ one obtains
$$\Phi=K n_e D Y,\qquad P/P(0)=e^{i\lambda^2\Phi}\,{\rm sinc}(\lambda^2\Phi)$$
after division by the intrinsic synchrotron spectrum. The small-wavelength angle slope is $\Phi/2$. A pure foreground screen would give slope $\Phi$. Conflating these two interpretations would misestimate the magnetic field by a factor of two. The slab predicts a specific depolarization curve as an independent check.

As a direct morphological test, CHANG-ES XV reports nearly vertical northern sign regions extending to about 2 kpc in NGC 4631, with a sign-change scale of about 1.9 kpc. Take $Y_+=Y_0\sin[\pi(x-x_0)/(1.9\,{\rm kpc})]$ through the observed height range. This gives precisely the reversal spacing, independent of height, while the projected lines remain oblique. The small-wavelength RM amplitude is $K n_eD|Y_0|/2$. In particular, given an observed slope amplitude $S$ the required product is $n_eD|Y_0|=2S/K$ in the slab convention. The southern pattern need not be its reflection. Taking $Y_-$ to vary mainly with $z$ gives reversals parallel to the disk, as reported in parts of the halo. These are checks of signs, scales and the projection law, not a pixel-level likelihood analysis. One can also align the stripe boundaries with the inferred transverse field, as suggested by the northern morphology. On each layer replace $z$ by $u=z+\operatorname{sgn}(z)h$, $h>0$, in the transverse profile and potential. This preserves the divergence identity and both parity alternatives. For the northern layer replace $x$ in the stripe model by $x u_{\rm ref}/u$, with $u_{\rm ref}$ fixed at the measured cut. The projected lines are $x/u=$ constant, so the stripes follow them and retain the observed half wavelength on the cut. Increasing $h$ makes the inner lines more vertical. For a simple external rotating screen the reported approximate range $-150$ to $+200$ rad m$^{-2}$ can be represented on the cut by a depth offset 25 and sinusoidal amplitude 175 in those units, followed by division by $K n_eD$ to obtain $Y$. This illustrates the amplitude scale under a stated screen interpretation. A Faraday spectrum peak in a mixed medium need not equal either the total depth or the short-wavelength slope.

More generally any smooth target background RM is attained by $Y=\Phi/(K\int n_e\,dy)$ where the column is positive.

## Two kinematic histories

These are inverse constructions. The injection data in one and the seed and shear in the other are built from the desired field. They can therefore reproduce the input X and rotation pattern by design. Predictive model comparison would have to fix those data independently before computing either map.

Consider ideal magnetic induction in the weak-field limit. It is sufficient to exhibit flows on the observed layers and their finite-time domains of dependence, with smooth continuations outside. Backreaction and maintenance over many turnover times are additional physical tests.

**Injection by a wind.** In each half-space let the speed be constant $v_z=\pm v$ from a launch plane between disk and emitting layer. At the observing time $T$ prescribe the displayed field. At the plane $z=z_b$ feed the values of the same profile evaluated at $z_b+v_z(T-t)$ over the required injection times. The solution in the layer is the profile evaluated at $z+v_z(T-t)$, since ideal induction for a constant velocity is translation. Its divergence vanishes at every time, including the boundary compatibility $\partial_t B_z=v_z\partial_x B_x$ for the $y$-independent profile. Smoothly continue the input outside the relevant times. This is a magnetized transient with vertical transport. The X does not require fluid streamlines parallel to the apparent field.

**In situ amplification and winding.** Start in the halo without any $B_y$. Around a center in each layer apply an incompressible strain with deformation gradient $\mathrm{diag}(s,s^{-2},s)$, $s>1$, generated by constant strain rates proportional to $(1,-2,1)$. Under the ideal Cauchy formula the field is multiplied by this matrix at the transported point. Choose the seed transverse field as $1/s$ times the desired transverse profile evaluated at the strained position. It is solenoidal by the equal scaling in $x,z$. This gives amplification by $s$ without drawing the seed from the plane. The backward images in $z$ lie between the layer points and the halo center. Next apply a shear displacement $y\mapsto y+G(x,z)$. It leaves $B_x,B_z$ fixed and produces $B_y=B_x G_x+B_z G_z$. Set
$$G(x,z)=\frac1{C_\pm}\int_{z_b'}^z u\,Y_\pm(xu/z,u)\,du,$$
where $z_b'$ is in the same half-space. Along a line of constant $x/z$ the derivative is $zY_\pm/C_\pm$, precisely what is required. This realizes the signed stripes by local winding. For the curved-stripe variant the same integral uses shifted heights and the corresponding shifted argument of the prescribed profile, since the height derivative is unchanged within each layer. The shear is volume preserving and can be spread over any finite interval. Both stages can act inside a larger patch on which the prescribed fields extend. This construction is local generation of the line-of-sight field and amplification of a transverse seed, not evidence of a self-sustaining dynamo.

## Actual parity constraints

For symmetric $n_e$, exactly even or odd $B_y$ implies the same reflection law for foreground-clean background RM. Significant departures exclude the corresponding joint hypothesis. Even without symmetric weights, if $B_y$ is single-signed on each ray, opposite column signs require opposite signs somewhere in the two emitting volumes. With reversals along a ray, a signed column alone does not give a pointwise parity. For the slab, mirrored intrinsic orientations and emissivities make the derotated normalized spectra equal for even $Y$, and complex conjugates after removal of the common intrinsic angle for odd $Y$. General depth profiles need the full integral.

A small inclination error $i$ from edge-on introduces a term of order $i B_z$ into the line of sight and shifts sampled positions. The exact equality need not hold at known nonzero inclination. For smooth compact layers the maps vary continuously with $i$ on any bounded wavelength band, so there is no uniform separation extending to edge-on. A known inclination and independent near-side geometry, velocities and electron columns are valuable precisely because the two histories agree on the stated edge-on observables. The observed X and signed rotation can therefore establish ordered three-dimensional structure while leaving the transport history and transverse reversal undecided.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011249/)

- [Official PC-011249 record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/562.json).
- [CHANG-ES XV on NGC 4631, Figs. 5–6 and discussion](https://www.aanda.org/articles/aa/pdf/2019/12/aa35961-19.pdf), [CHANG-ES XXII](https://arxiv.org/abs/2004.14383), [Galactic Dynamos](https://arxiv.org/abs/2211.03476).
- [Computational approaches to modeling galactic dynamos](https://arxiv.org/abs/2401.04015).

## Prior work on this problem

CHANG-ES reports coherent halo structure and northern sign changes in NGC 4631. Magnetic winds and dynamos have both been modeled. The increment here is an explicit degeneracy of the entire wavelength-dependent signal under two distinct parities, with two realizable ideal-induction histories, and separation of signed column constraints from component-wise conclusions. No earlier solution was located in the issue search.
