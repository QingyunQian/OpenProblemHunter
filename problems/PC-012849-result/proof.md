# A two-origin angular momentum null test and its identifiability limit for electron vortices

Leading low-velocity operational test and sensitivity bound for a specified charge-centroid convention. Includes an angular-momentum no-go result for measurements of only the closed system.

In crossed geometry the conjectured term gives 97.85 units of $`\hbar`$ in an origin difference with a 1 mm baseline. Yet the independent requirement is still 11.33 m/s of odd transverse centroid velocity or 11.33 pm over 1 ps. A longer angular lever arm cannot improve the referred momentum noise. A closed torsion measurement alone cannot distinguish the proposed partition.

## Fix the subsystem before taking moments

Let the beam propagate along $`z`$, with winding $`s\ell`$ for $`s=\pm1`$ and electric field $`tE\hat x`$, $`t=\pm1`$. Take $`\ell,E>0`$ and electron charge $`-e`$. Use the equal-laboratory-time charge centroid $`R`$, not a center inferred from total momentum. Define an internal mechanical residual $`P_{\rm mech}-P_{\rm tr}`$ where $`P_{\rm tr}`$ is the momentum of a nonrotating matched packet with the measured centroid velocity and calibrated dispersion. To leading order its transverse component is $`m\dot R_y`$. The proposed coefficient $`\chi`$ gives in the double-odd sector

```math
P_{{\rm res},y}=-\chi P_*,\qquad P_*=\frac{e\ell\hbar E}{2mc^2}.
```

This tests the convention $`\mathbf m\times\mathbf E/c^2`$ and $`\chi=1`$. Define $`[A]=\sum_{s,t} st A_{st}/4`$.

For origins $`O_\pm=\pm b\hat x/2`$ use the axial angular momenta of the same subsystem at the same time. By translation,

```math
J_z(O_-)-J_z(O_+)=b P_{{\rm mech},y}.
```

This identity includes finite packets, distortion, spin and changing intrinsic OAM. Subtract the same orbital moment of the tracked centroid, giving estimator

```math
\hat\chi=-\frac{[\Delta J_z]-b[P_{{\rm tr},y}]-b[P_{{\rm ordinary},y}]}{bP_*}.
```

Here ordinary denotes the predicted internal residual in the reference theory, excluding the tested term. In particular the known precession of intrinsic angular momentum cancels algebraically between origins. If interpreting a finite interaction time, replace initial $`\ell E`$ by the measured time average of $`L_z E_x-L_x E_z`$ divided by $`\hbar`$ with the sign convention above. A fall of projected winding reduces the signal.

## Measurement without assigning field angular momentum to the particle

Prepare matched opposite helical phases on the same envelope, alternate plate polarity shot by shot, average both spin polarizations and repeat at zero winding. Use a long uniform plateau with static electrodes, keeping both ends of a short observation interval away from fringes. Recover incident transverse momentum from far-field diffraction with fields off upstream. Propagate it to each observation time by the integrated Lorentz force on the measured current and charge distribution, including fringes, image and magnetic forces and any radiation recoil. This reconstructs the mechanical angular difference above. In an exactly uniform electrostatic plateau the charge impulse is entirely along $`x`$. A second realization measures the angular impulse by subtracting the source and field terms below.

Independently reconstruct charge centroids using stroboscopic images of repeated identical packets at the two in-field times, for instance by a synchronized thin sampling plane translated between runs with identical upstream fields. Measure centroids at the plane rather than slopes after release. Use the same arrival-time slices, calibrate the sampling transfer with nonvortex beams and reverse scan order. Differences give the interval-mean $`\dot R_y`$. Likewise average the momentum reconstruction over that interval. A free downstream momentum reading alone loses a transient internal momentum.

In the source-inclusive version enclose electrodes, supports and leads. About each origin subtract the change of their mechanical angular momentum, the field moment $`\int(\mathbf r-O)\times\epsilon_0(\mathbf E\times\mathbf B)d^3r`$ and outward angular momentum flux from the externally applied angular impulse to obtain the electron change. Subtract empty shots and use a consistent dressed-electron self-field convention. Translation gives exactly the analogous linear balance. In particular if the stationary field and mechanical internal momenta cancel, their two origin differences cancel too. A measurement of total angular impulse has identical predictions for any redistribution of equal and opposite hidden and field momenta. Lever-arm variation alone cannot resolve this degeneracy.

## Controls and sensitivity

For a freely propagating scalar positive-energy packet in a uniform electric field in temporal gauge the kinetic momentum distribution is the incident one translated by the charge impulse. An axial pair of opposite windings has identical momentum probabilities. The mean group velocity from $`c^2\mathbf p/\sqrt{m^2c^4+c^2p^2}`$ is therefore identical for both. This is a useful zero reference. It shows why one cannot infer the effect just from a circulating current. A bound on additional terms requires checking the actual preparation, relativistic centroid corrections, precession during switching, field gradients coupling to multipoles and spin-dependent deflections. The spin mixture removes a fixed spin moment. Winding-dependent spin leakage must be bounded independently by polarimetry. An unresolved odd ordinary effect is degenerate with $`\chi`$.

At $`\ell=1000,E=10^8`$ V/m and $`b=1`$ mm the predicted scale is $`1.032\times10^{-29}`$ kg m/s. A residual odd force equivalent to 64.4 V/m over 1 ps would fake the entire effect. For equal independent counts in the four sign bins, total count $`N`$ per plane, single-shot rms width $`w`$, the centroid velocity standard error is $`\sqrt2 w/(T\sqrt N)`$. At $`w=100`$ nm and $`T=1`$ ps even ideal five-sigma detection needs $`3.90\times10^9`$ electrons per plane before momentum and systematic noise. The angular signal and momentum-derived angular noise both scale with $`b`$.

With an approximately Gaussian referred statistical error $`\sigma_p`$ and bounded residual systematics $`B_p`$, a conservative 95 percent limit is $`|\chi|\le|\hat\chi|+(1.96\sigma_p+B_p)/P_*`$. A null with both errors at $`0.1P_*`$ would give 0.296. Absent this independent calibration there is no model-independent determination.

## Context and sources

I test the conjecture of Cameron and Cotter, with large winding motivated by arXiv:2203.00477 and field-induced evolution by arXiv:1709.00065. The new part is an explicit origin-difference estimator with a nuisance budget, matched free-packet null and sensitivity inequality. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12849) · [arXiv 1712.06423](https://arxiv.org/abs/1712.06423) · [arXiv 2203.00477](https://arxiv.org/abs/2203.00477) · [arXiv 1709.00065](https://arxiv.org/abs/1709.00065)
