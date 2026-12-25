# Conditional two-packet depletion in a fermionic antenna model with calibrated linear ports

Partial result for assumed loss profiles and an impulsive fermionic model. A geometry-resolved nonlocal electromagnetic calculation and derivation of the loss profiles remain open.

The two-lobe optical loss profile $`f_i`$ is an input. For matched packets it drops out of the two-photon formulas because each original antenna acts on one lattice site. The linear reference is an input-output calibration to the microscopic one-packet probabilities. It is not computed from the geometry. At one-cell separation and delay $`\hbar/J`$ the second signal falls from 0.25 to about 0.188 in the single-site example. A two-site orbital extension yields immediate depletion even at ordered zero delay.

## Device, packets and record

Take a metallic tight-binding ring of $`N`$ cells of pitch $`a`$, with one active spin band

```math
H=-J\sum_j(c^\dagger_{j+1}c_j+\mathrm{h.c.}).
```

At zero temperature let the occupied momenta form a symmetric interval, with density $`\nu`$. The metal is gapless in the large-ring limit. Put two independently accessible plasmonic gap antennas at cells 0 and $`r\ne0`$. Each couples to a different, initially empty, deep-trapping upper orbital $`d_i`$ at its own cell. Monitor its occupation locally. An upper electron and a hole in the conducting band constitute the recorded absorption. Neither the other antenna's charge nor a low-energy intraband shakeup alone is a detection.

Here is a concrete projected spatial response. At each gap take two orthonormal electric-field lobes $`g_{iL},g_{iR}`$ on the two facing patches with centers separated by $`a/3`$, oriented along the gap axis. Use the normalized bright combination $`f_i=(g_{iL}+g_{iR})/\sqrt2`$ in signed axis conventions, the orthogonal combination dark. For instance the lobes can be constant on disjoint patches of diameter $`a/10`$ in the surface-mode discretization. Use two distinguishable incident channels, frequency or guided-port selected, matched by the linear input couplers to these bright profiles. Light 1 arrives at zero, light 2 at $`t`$ after the first interaction. The zero-delay value denotes the limit of ordered, short nonoverlapping gates. The two trapping bands are spectrally or polarization resolved. Use identical packets and readout definitions with the first source on or off.

## Linear nonlocal reference

Specify the linear electromagnetic response in the addressed packet subspace by the detected absorption operator

```math
{\cal A}_i=\eta_i |f_i\rangle\langle f_i|,\qquad
\eta_i=\nu\sin^2\theta_i .
```

Equivalently the absorbed fraction of incident packet energy in port $`i`$ is $`\eta_i|\int f_i^*(x)E_i(x)\,dx|^2`$ for a unit-energy profile. This is a nonlocal dissipative kernel in the field variables: opposing patches have nonzero off-diagonal loss. Such a rank-one loss port is the coupled-mode reduction of a passive polarization resonance with current profile $`f_i`$ and a matched dissipative output. Explicitly use the unitary two-port rotation on the bright wave and a vacuum electronic reservoir packet with sine $`\sqrt{\eta_i}`$, identity on the dark subspace. This defines the linear macroscopic input-output model over the selected packet modes without assuming a unique position-resolved heating density inside a nonlocal dielectric. All undetected channels are traced out. Its one-packet calibration is derived below. The linear reference matches the detected probabilities, not every amplitude for unobserved inelastic light.

This reference is calibrated to the microscopic one-packet probabilities by construction. No solution of the nonlocal electromagnetic boundary problem for this geometry is used. For distinguishable photons in separate, nonconverting channels this gives $`p_2^{(0)}=p_2^{(1)}=\eta_2`$, $`p_{12}=\eta_1\eta_2`$. More generally for a passive linear map that preserves the labels the two input creation operators map to linear combinations of output creations in orthogonal label spaces. The product state then factors across labels. Spatial nonlocality in those maps cannot make a connected coincidence. Neither indistinguishable-boson exchange nor an unlabelled threshold detector is part of this reference.

## Same modes with fermionic pair creation

Represent the bright packet by annihilator $`a_i`$. In the rotating frame its integrated interaction is

```math
U_i=\exp[-i\theta_i(a_i d_i^\dagger c_{j_i}+a_i^\dagger c_{j_i}^\dagger d_i)],\qquad j_1=0,\quad j_2=r.
```

The assumed optical mode profile $`f_i`$ determines which incoming field is matched. In the original microscopic example the electronic operator acts at a single site, so the profile does not enter the two-packet probabilities for matched inputs. This is the impulsive limit of a resonant, number-exchanging interaction with a single packet mode. Use a pulse duration long compared with an optical cycle but short compared with $`\hbar/J`$, and assume other transitions far outside the bandwidth. The upper levels remain populated over the observation time. Free propagation between impulses is exact. The mode approximation idealizes lossless delivery to each antenna.

In an occupied lower orbital the one photon rotates into an upper electron with probability $`s_i=\sin^2\theta_i`$. In an empty orbital it cannot. Thus the first click probability is $`s_1\nu`$, and without the first pulse the second is $`s_2\nu`$, exactly the two calibrations. Let $`C=\cos\theta_1`$, $`b=1-C`$. The two maps on the lower band from the first pulse, after fixing a fermion ordering and dropping a phase, have Kraus operators

```math
K_1=\sin\theta_1 c_0,\qquad K_0=1-b n_0.
```

They are complete. A readout of $`d_1`$ can be deferred because the second unitary does not involve it.

Write $`u=\{c_r(t),c_0^\dagger\}`$ and $`h=\langle c_0^\dagger c_r(t)\rangle`$. For $`z=2Jt/\hbar`$ these are

```math
u_{\rm prop}\equiv u=\frac1N\sum_{k}e^{ikr+iz\cos k},\qquad
h=\frac1N\sum_{k\ \rm occupied}e^{ikr+iz\cos k},
```

with $`k`$ in inverse cell units. On one-body expectations the nonselective removal multiplies the site-0 row and column of the covariance by $`C`$ each. This follows by applying the two Kraus maps to $`c_i^\dagger c_j`$, with factors $`1,C,C^2`$ according as neither, one or both indices are zero. Hence

```math
p_2^{(1)}-p_2^{(0)}=s_2[-2b\,\mathrm{Re}(u^*h)+b^2\nu |u|^2].
```

The conditional branch is different. Wick's identity for the initial sea gives

```math
p_{12}=s_1s_2\langle c_0^\dagger c_r^\dagger(t)c_r(t)c_0\rangle
=s_1s_2(\nu^2-|h|^2).
```

Subtracting the actual marginal product yields

```math
p_{12}-p_1p_2^{(1)}=-s_1s_2|h-b\nu u|^2.
```

Thus the connected event probability is always nonpositive in this model. Conditioning on a click gives $`p_{12}/p_1`$ when $`p_1>0`$. Neglecting the no-click branch would incorrectly infer a change of the unconditioned second signal even at zero propagation time.

## Distance, delay and checks

On an infinite chain $`u=i^r J_r(z)`$ and $`h`$ is the same Fourier integral restricted to $`[-\pi\nu,\pi\nu]`$. At $`t=0,\ r\ne0`$ the marginal change vanishes while the covariance is $`-s_1s_2[\sin(\pi\nu r)/(\pi r)]^2`$. At fixed time the marginal tail is factorially small because $`|u|\le (|z|/2)^r e^{z^2/4}/r!`$ for positive $`r`$. The coincidence can retain a power-law tail from the Fermi edge. Inside the ballistic cone, away from coalescing saddles and Fermi endpoints, stationary phase gives amplitudes of order at most $`z^{-1/2}`$ and both corrections are $`O(z^{-1})`$. Where no occupied stationary point exists, $`h=O(z^{-1})`$ by integration by parts. At the fastest front $`r=z+O(z^{1/3})`$ the cubic saddle allows $`O(z^{-1/3})`$ amplitudes and $`O(z^{-2/3})`$ corrections. These estimates precede finite-ring recurrences. The short-time spatial bound concerns lattice hopping, not an assertion about strict continuum light cones.

Take $`N=50`$ with momenta $`2\pi k/N`$, occupied $`k=-12,\ldots,12`$, $`\theta_1=\pi/3`$, $`\theta_2=\pi/4`$. The matched linear numbers are $`0.375,0.25,0.09375`$ for first, second and joint. At $`r=1`$ and $`Jt/\hbar=1`$ the nonlinear second and joint numbers are $`0.18763534`$ and $`0.06255881`$. At $`r=7`$ and $`Jt/\hbar=4`$ they are $`0.23072925`$ and $`0.08382950`$. The check compares the closed expressions with a propagated attenuated occupied-orbital sum and an independent exterior-product norm. Summing the change in band density over all second sites gives exactly $`-p_1`$ by particle conservation.

## An electronic overlap control

To distinguish optical mode selection from a nonlocal electronic vertex, replace the two lower-band annihilators by normalized orbitals $`a,b`$ (using new symbols in this section only, with $`b`$ evolved to the second time). Let $`u=\{b,a^\dagger\}`$, $`h=\langle a^\dagger b\rangle`$, $`n_1=\langle a^\dagger a\rangle`$, $`n_2=\langle b^\dagger b\rangle`$, $`\ell=1-\cos\theta_1`$. The orthogonal decomposition $`b=ua+b_\perp`$ and the same first-pulse channel damp the $`a`$ contribution to the covariance by $`\cos\theta_1`$ on each side. Wick pairing uses the actual two orbital occupations. Thus
```math
 p_i^{\rm alone}=s_i n_i,\quad p_{12}=s_1s_2(n_1 n_2-|h|^2),\qquad
 \Delta p_2=s_2(-2\ell\Re(u^*h)+\ell^2 n_1|u|^2).
```
At half filling take $`a=(c_0+c_1)/\sqrt2`$, $`b=(c_1+c_2)/\sqrt2`$ with no intervening propagation. Then $`u=1/2`$, $`n_1=n_2=1/2+1/\pi`$ and $`h=1/4+1/\pi`$ by the filled-band Fourier integral. At $`\theta_1=\theta_2=\pi/2`$ one gets $`\Delta p_2=-1/8-3/(4\pi)`$. The change is now present even at zero delay, caused by overlap in the **lower electronic orbitals**. This is an input change, not a derivation of that overlap from antenna electrodynamics.

## Context and sources

The nonlocality roadmap motivates the question. Microscopic plasmon decay into electron-hole pairs in metallic dimers is discussed in arXiv:1407.6569. I specify a different, exactly solvable band and detector model, match the linear single-packet loss and separate the two possible correlation measurements. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1945) · [arXiv 2503.00519](https://arxiv.org/abs/2503.00519) · [arXiv 1407.6569](https://arxiv.org/abs/1407.6569)
