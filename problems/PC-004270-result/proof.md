# A rank-one Andreev arc leaves a fifth-power local longitudinal response on each paired sheet

Clean specular hard wall with parabolic spin sheets, constant axial gap coefficients and spin-conserving reflection. Local exchange samples a fixed microscopic depth. The transverse axes depend on relative pair phase.

At zero temperature the arc gives a linear circular transverse signal. The paired-sheet longitudinal channel instead starts at fifth power from arc to continuum pair creation. For one normal sheet the total longitudinal response is linear. With two same-phase sheets the reduced z and x pumping currents are both linear although the longitudinal response is fifth power.

## Half-space spectral weights

Use energy $`E`$ and write $`\omega=\hbar\Omega`$. Take $`y>0`$ and sample the spin density at any fixed $`y=y_0>0`$. Each paired spin has normal dispersion $`d(k^2-k_F^2)`$ and gap $`v e^{i\phi}(k_x-i k_y)`$ with $`d,v>0`$. Constants can differ by spin. Remove its phase and use the $`\tau_x`$ eigenbasis in Nambu space. On the two Dirichlet components $`(A,B)`$ the Hamiltonian is

```math
\begin{pmatrix}a&D^\dagger\\D&-a\end{pmatrix},\qquad a=vk_x,\quad m=d(k_x^2+k_z^2-k_F^2),\quad D=-d\partial_y^2-v\partial_y+m.
```

There is an arc $`E=a`$ for $`m<0`$ with $`B=0`$. Indeed both roots of $`-d\kappa^2+v\kappa+m=0`$ have positive real part and the difference of their decaying exponentials vanishes at the wall (use the derivative at coincidence). The integrated positive-energy $`A`$ weight tends to a finite positive constant. One integrates over $`k_z`$ at fixed $`k_x=E/v`$ with Jacobian $`1/v`$. Normalized profiles vary continuously inside the arc, are nonzero at $`y_0`$ on an open interval near its ends and vanish there in the endpoint limit by normalization. There is no second subgap branch. For $`E\ne\pm a`$ matching two decays requires equal values of $`-d\kappa^2+v\kappa+m`$ and hence sum of exponents $`v/d`$ (also by derivative at a double root). The squared dispersion then gives product $`-m/d`$ and $`E^2=a^2`$, a contradiction. At $`E^2=a^2`$ use $`H^2`$ and the kernels of $`D,D^\dagger`$, the latter trivial. A single decaying exponential cannot satisfy the two Dirichlet conditions.

Near zero energy the continuum comes only from the two bulk points. For a positive propagating wave number $`q`$,

```math
E^2=a^2+(m+dq^2)^2+v^2q^2,\qquad \kappa^2=q^2+2m/d+v^2/d^2.
```

There is one reflected wave and one extra decay $`e^{-\kappa y}`$. Write the plane-wave $`A`$ coefficients as $`a_\pm`$, their $`B/A`$ ratios as $`r_\pm=(m+dq^2\mp ivq)/(E+a)`$, and the decaying ratio as $`s=(E-a)/(m-d\kappa^2-v\kappa)`$. The boundary gives

```math
a_e=-(a_++a_-),\qquad (r_+-s)a_++(r_--s)a_-=0.
```

Thus unit incident spinor normalization gives bounded plane components on both rays. The decay has bounded $`A`$ and $`B=O(E)`$. Since the full $`B`$ vanishes at the wall, the plane-wave variation at fixed depth is also $`O(q)=O(E)`$.

These bounds are sharp on a patch of angles with $`vq/E`$ away from zero. There $`U=a_++a_-`$ stays away from zero by the ratio formula. At fixed depth the two components obey

```math
A=U(1-e^{-vy/d})+O(E),\quad B=U(E-a)\left[\frac yv-\frac{d}{2v^2}(1-e^{-vy/d})\right]+O(E^2).
```

For the second formula expand the plane waves to first order using $`iq(r_+a_+-r_-a_-)=(E-a)U/v+O(E^2)`$ from matching. The bracket is strictly positive. Plane scattering states with unit incident amplitude use wave-number measure $`dq`$ up to a constant, since the two rays have equal norm and opposite velocity. The regular coordinates $`(a,vq,m+dq^2)`$ give shell measure of order $`E^2`$. Thus the local continuum spectral weights of $`A,B`$ have orders $`E^2,E^4`$ respectively. In particular counting just the continuum density of states misses a cancellation.

## Dissipation and pumping

At zero temperature sum squared two-quasiparticle creation amplitudes with energies adding to $`\omega`$. For locally sampled spin there is no parallel momentum constraint. The pair coefficient for a single-spin density is $`u_i^*v_j^*-u_j^*v_i^*`$ with particle and hole amplitudes $`(u,v)=(e^{i\phi/2}(A+B),e^{-i\phi/2}(A-B))/\sqrt2`$. Hence it is a determinant in $`A,B`$. Two arcs give zero identically. An arc and a continuum state give a positive contribution of order $`\int_0^\omega E^4\,dE`$, while two continuum states contribute at most order $`\omega^7`$. Independent spin sheets add in $`S_z`$. A normal sheet supplies the usual linear term from two nonzero Fermi densities.

For a circular transverse vertex $`c_\uparrow^\dagger c_\downarrow`$ the coefficient is $`u_\uparrow^*v_\downarrow^*`$, yielding order $`\omega`$ for two arcs or one arc and a normal sheet. For two paired sheets the arc-arc terms of $`S_x,S_y`$ have squared factors proportional to $`\sin^2((\phi_\uparrow-\phi_\downarrow)/2)`$ and $`\cos^2((\phi_\uparrow-\phi_\downarrow)/2)`$ respectively. A dark linear polarization has the same determinant suppression and fifth power as above. With one normal sheet both linear polarizations give linear response.

For comparison the bulk angular average of the anomalous axial term vanishes and paired weights scale as $`E^2`$. Bulk transverse and total longitudinal exponents are respectively $`(3,1)`$ for one paired sheet and $`(5,5)`$ for two. Each paired bulk density separately has exponent five.

After removing the insulator resonance and occupation factor, z pumping samples circular transverse absorption, while x pumping samples $`S_y`$ and $`S_z`$ with disjoint final spin sectors. For one paired sheet both reduced currents are linear. With two paired sheets z is linear and x is linear except when the relative phase makes $`S_y`$ dark, in which case x starts at fifth power. The bulk x current in the one-paired case already has a linear normal contribution. Direct subtraction using transverse isotropy needs care since the arc can break that isotropy.

## Context and sources

I start from the bulk spin-pumping setup of 2301.11027. The addition here is a half-space scattering calculation retaining the local anomalous coherence factors, including their first nonzero contribution near the point nodes. I found no earlier submission on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4270) · [arXiv 2301.11027](https://arxiv.org/abs/2301.11027)
