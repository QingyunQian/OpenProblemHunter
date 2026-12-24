# A tagged-current force and torque prescription with an absorbing host bath

A regulated fluctuating-current prescription for passive reciprocal electric media, with an explicit mechanical partition, frequency and spatial resolution, host noise, and a lossless-host limit.

Resolve inclusion and host polarization separately against a real reference dielectric. Translation and rotation tests of a smeared Maxwell solution give finite force and torque traces. The host gets its own mechanical term and carries away far momentum in the bulk absorption limit. A finite-matrix optical identity keeps the incident bath when the host loss goes to zero.

## Mechanical convention

Use a scalar homogeneous real positive reference permittivity $`\epsilon_b`$ and real permeability, and split the physical permittivity into this reference and tagged excess electric responses. For a homogeneous absorbing exterior choose the reference equal to its real part on the working band, or use a fixed real reference and include the residual real contrast in the host. Use peak phasors $`e^{-i\omega t}`$. For each material $`a`$ (including a tag for the host) let

```math
\rho_a=-\nabla\cdot P_a,\quad J_a=-i\omega P_a.
```

Use the time-averaged Lorentz force on these charges and currents in the reference medium. Integration by parts and $`\nabla\times E=i\omega B`$ give

```math
F_{a,j}=\tfrac12\Re\int P_{a,i}^*\partial_j E_i,\quad
\tau_a=\tfrac12\Re\int[(r-o)\times(P_{a,i}^*\nabla E_i)+P_a^*\times E].
```

The intrinsic term comes from differentiating the lever arm. All torque sums use one common origin $`o`$.

In a finite surrounding domain, adding the tags yields the surface integral of the reference Maxwell stress, by substituting the total tagged sources into Maxwell's equations. Its symmetric tensor is one half the real part of $`\epsilon_b EE^*+\mu_b HH^*-(\epsilon_b|E|^2+\mu_b|H|^2)I/2`$. Symmetry gives the moment identity too. Thus an inclusion force equals the total flux integral minus forces on all other tags inside. An infinite absorbing host may absorb essentially all escaping excess radiation. Assigning the remote stress integral to the inclusion alone would lose that recoil.

## Finite formula

Choose smooth real compact vector shapes $`b_i`$ of width $`a_0>0`$, separately labeled by material and $`L^2`$ orthonormal, for example disjoint translated normalized bumps times Cartesian axes. Project each local contrast or prescribed nonlocal response to a reciprocal passive matrix $`X`$ with independent material blocks. For a homogeneous host use equal response on all host cells. This specifies a spatially dispersive microscopic regularization. Resolve a finite host region first with a radiation bath outside, then increase the host extent. Alternatively use a finite periodic radiation box with limiting absorption and take the volume limit first. All identities below already apply to the finite open calculation.

Let $`G`$ map polarization to electric field in the real outgoing reference medium. Form $`G_{ij}=\langle b_i,G b_j\rangle`$ and $`G^D_{ij}=\langle b_i,D G b_j\rangle`$. For force take $`D=\partial_j`$. For torque component along unit vector $`e`$ take

```math
DE=[e\cdot((r-o)\times\nabla)]E-e\times E.
```

Use the same tests on the incident random field to form $`e_0,e_0^D`$. For material noise $`\xi`$ compute

```math
p=(I-XG)^{-1}(\xi+X e_0),\qquad f_D=e_0^D+G^D p.
```

If these maps from the stacked random input are $`A,B_D`$, the desired component is

```math
\tfrac12\Re\,{\rm Tr}(\Pi_a B_D C A^\dagger)
```

per frequency, where $`\Pi_a`$ selects the tag and $`C`$ is the input spectral covariance. Integrate with the same frequency measure as the covariance.

For definiteness take the real field to have two-sided thermal spectrum $`2\Theta_T(\omega)\Im G/\omega`$ on the positive axis, $`\Theta_T=\hbar\omega/(\exp(\hbar\omega/k_BT)-1)`$. With peak phasors integrated over $`d\omega/(2\pi)`$ on the positive axis use four times that two-sided spectrum. Use the identical factor multiplying $`\Im X_a=(X_a-X_a^\dagger)/(2i)`$ for each polarization noise block at its own temperature. Incoming fields and derivative tests are **joint** samples of the reference bath at the exterior temperature, obtained by testing its covariance on both arguments. Independent baths add. The thermal-only convention subtracts the entire zero-temperature result. A band-limited observable can be used, or integrate under the usual low-frequency integrability and polynomial high-frequency response bounds with finite temperatures.

## Coincidence and limiting checks

In Fourier space the reference electric multiplier is a transverse outgoing resolvent times $`\omega^2\mu_b`$ plus the longitudinal contact multiplier $`-P_L/\epsilon_b`$. Pairing with the rapidly decreasing transforms of both test functions makes the principal value and on-shell delta finite, even with the extra derivative or coordinate factor. No delta self term is silently deleted. Equivalently transfer the test derivatives to the shapes. Eliminating host cells by a Schur complement now produces a finite complex effective Green matrix **and** transformed noise. Treating that matrix as a bare point kernel without the noise would change the problem.

For example at common temperature the total field covariance follows from

```math
\Im[(I-GX)^{-1}G]=(I-GX)^{-1}[\Im G+G\Im X G^\dagger](I-GX)^{-\dagger}.
```

This is direct multiplication by the denominators. It displays the exterior radiation term that can otherwise be missed by setting loss to zero before doing a host integral. For matched real background and host excess $`i\delta I`$, fixed mesh and extent, let $`\delta\downarrow0`$ at regular frequencies. The host currents and their tagged mechanical contribution vanish in mean square for currents and in expectation for forces. The incident radiation covariance remains. The remaining formula is precisely the reference-medium Lorentz or enclosing-stress calculation for the same regularized bodies. At this point one can refine consistent body discretizations on a separated exterior stress surface wherever the exterior solution converges. For the ideal infinite bath use equal remote and host temperature and the outgoing limiting-absorption prescription. The common-temperature part reduces by the displayed identity, while body temperature differences are compact sources. The local limit requires convergence of the retarded resolvents on the tested shapes, excluding lossless trapped poles or treating them by frequency smearing. No interchange of a divergent point-kernel integral and zero absorption is used.

## Context and sources

Reid and collaborators identify the singular cancellation problem in a complex exterior. I avoid evaluating that coincidence limit by resolving the lossy host into material currents, and give the associated noise and momentum bookkeeping. No earlier Commons solution was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6819) · [arXiv 1708.01985](https://arxiv.org/abs/1708.01985)
