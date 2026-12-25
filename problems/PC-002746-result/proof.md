# Phase-resolved ion heating from marked electron cascades and coherent motional sidebands

Periodic covariance, all cyclic spectra, heating functional and a quantitative test of the stationary white approximation, with a worked ballistic gap.

Average the outer product of the whole cascade waveform at frequencies separated by an RF harmonic. Cross terms survive both between parent and secondary electrons and between micromotion sidebands. In an example with a flat diagonal spectrum, changing RF phase takes the rate from 7.858 to 8.514 quanta/s.

## From emissions to field covariance

Take period $`P=2\pi/\Omega`$, primary intensity $`\lambda(s)=I_{\rm em}(s)/e`$ and one random mark per primary, conditional on its phase $`s\bmod P`$. The mark includes initial energy and direction, the entire secondary tree and any common electrode impulse. Solve each flight in the specified applied fields and add its electrostatic Green-function field along the selected unit vector at the ion. At a hit sample jointly the offspring, delays and outgoing phase-space coordinates from the material law at that impact. Linear circuit responses to the same impacts are added to the same mark. Denote the resulting real waveform at age $`u`$ by $`h_s(u)`$, zero before birth. Assume finite second moments of the integrated absolute waveform and finite mean integrated squared waveform. A mean yield without joint second moments need not suffice.

For Poisson primaries the mean is $`\int ds\,\lambda(s)\mathbb E h_s(t-s)`$. Subtract it, including any coherent drive lines. In the product of two fields all distinct-primary terms cancel against the product of means. The remaining covariance and its harmonics are

```math
C(t+\tau,t)=\int ds\,\lambda(s)\mathbb E[h_s(t+\tau-s)h_s(t-s)],\quad
C_k(\tau)=P^{-1}\int_0^P e^{ik\Omega t}C(t+\tau,t)\,dt .
```

With $`H_s(\nu)=\int h_s(u)e^{i\nu u}du`$, changing variables gives the two-sided convention

```math
S_k(\nu)=\int e^{i\nu\tau} C_k(\tau)d\tau
=\left\langle \lambda(s)e^{ik\Omega s}\mathbb E[H_s(\nu)H_s(\nu-k\Omega)^*]\right\rangle_P .
```

A daughter starting at delay $`l`$ contributes $`e^{i\nu l}H_{\rm daughter}`$ before multiplication. In particular independently adding its power misses even the mean-waveform interference. If primaries are independent but have non-Poisson counts one needs their second factorial moment measure as well.

## Motional filter

Let the raising part of the interaction-picture position be $`\sqrt{\hbar/(2m\omega)}\sum_n c_n e^{i\nu_n t}a^\dagger`$, $`\nu_n=\omega+n\Omega`$, with Wronskian normalization $`\sum_n\nu_n|c_n|^2=\omega`$. In first-order transition amplitude integrate $`-q_i x E`$ over many cycles, square, divide by elapsed time and use the covariance above. The upward and downward classical noise terms differ by one quantum in their matrix-element weights. The net growth is

```math
\dot{\bar n}=\frac{q_i^2}{2m\hbar\omega}\sum_{n,m'}c_n c_{m'}^* S_{n-m'}(\nu_n)
=\frac{q_i^2}{2m\hbar\omega}\left\langle\lambda(s)\mathbb E\left|\sum_n c_n e^{in\Omega s} H_s(\nu_n)\right|^2\right\rangle_P .
```

Here $`m`$ is ion mass. The second expression guarantees nonnegativity. For proposed white level $`W>0`$, a sufficient relative error bound with respect to the white prediction is

```math
\frac{\sum_n |c_n|^2|S_0(\nu_n)-W|+
\sum_{n\ne j}|c_n c_j S_{n-j}(\nu_n)|}{W\sum_n |c_n|^2}.
```

The signed sum gives the exact error. Pulse shortness controls frequency variation, but modulation at sideband differences must also be small or phase-cancelled. In the absence of micromotion only the diagonal level is needed.

## Worked geometry and inputs

Use the local parallel conducting end-plane approximation $`z=0,L`$ with $`L=10`$ micrometres and ion at $`(0,0,L/2)`$. Other electrodes provide the quadrupole mode, with their image corrections neglected. Use the $`x`$ component. The emitter at $`(b,0,0)`$ with $`b=0.23L`$ launches monoenergetic 100 eV normal flights at $`3\times10^5(1+0.8\cos\Omega s)`$ per second. Use ideal metallic surface A absorbing all returns, and metal B absorbing the primary and emitting one 25 eV normally returning electron with probability 0.25, otherwise none. Ignore launch and impact circuit tails. These specify a conditional yield and energy law for the example. The field of an electron at height $`z`$ is

```math
\frac{e b}{4\pi\epsilon_0}\sum_{j\in\mathbb Z}
\left[(b^2+(L/2-z-2jL)^2)^{-3/2}-(b^2+(L/2+z-2jL)^2)^{-3/2}\right].
```

Use constant flight speeds, with primary transit $`t_0=1.686`$ ps. The return takes $`2t_0`$ and begins at $`t_0`$. By midplane symmetry the respective transform phases are $`\nu t_0/2`$ and $`2\nu t_0`$. At DC the return impulse is twice the primary. The mean squared total impulse in primary units is $`0.75+0.25(3)^2=3`$, versus 2 with the cross term deleted.

For a singly charged 40 u ion take $`\omega/(2\pi)=1`$ MHz and $`\Omega/(2\pi)=30`$ MHz. The mode equation in time $`\Omega t`$ has coefficient $`A+0.05\cos(\Omega t+\theta)`$. Solve the harmonic recurrence $`[(\omega/\Omega+n)^2-A]u_n=0.025(u_{n-1}+u_{n+1})`$ with $`u_0=1`$, normalize and apply phase $`e^{in\theta}`$. This gives $`A\simeq-0.000143081`$. The code compares two harmonic cutoffs, image cutoffs and quadratures.

| phase | full rate in quanta/s | diagonal only | stationary white |
|---:|---:|---:|---:|
|0|8.51393|8.18576|8.18576|
|$`\pi/2`$|8.18563|8.18576|8.18576|
|$`\pi`$|7.85760|8.18576|8.18576|

The stationary white result is accurate to one percent in the middle row and misses by about four percent at either extreme. This comparison keeps the secondary statistics fixed throughout.

## Context and sources

The ion-trap noise review sets the spectral heating context. Here the input is the phase-conditioned distribution of an emission cluster. I keep within-event correlations through to the Floquet transition and supply a two-plate image-field calculation. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2746) · [arXiv 1409.6572](https://arxiv.org/abs/1409.6572)
