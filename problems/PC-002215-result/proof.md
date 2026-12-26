# Gate screening in a two-shell pairing model and a continuum correction to the pole weight

**Partial result**. Model-level sign and threshold tests at fixed sheet density, supplemented by a long-wavelength polarization comparison. The dependence of $`T_c`$ on gate distance in a SrTiO3 layer remains open.

With $`u=\nu_{\rm total}V_d`$, the singlet shell equation uses $`u/g`$ for $`g`$ equivalent flavours. Pole-only pairing requires $`u^2\log(E/\Omega)>g`$. For spin degeneracy two and $`E/\Omega_0=50`$, $`u_c\simeq0.741804`$. Lowering $`u`$ from 0.9 to 0.3 turns off the already small $`T_c/\Omega_0\simeq4.32\times10^{-11}`$. With fixed background attraction 0.22, lowering $`u`$ from 0.1 to 0.03 raises that ratio from 0.004965 to 0.008995. Both examples use a phenomenological pole inside the particle-hole continuum. The actual isolated long-wavelength RPA pole accounts for a fraction $`2u/(1+2u)`$ of the static drop.

## Isolate the metal first

Hold the sheet charge, dielectric background and transverse wave function fixed. For a grounded ideal plane at distance $`d`$, images give $`V_d(q)=2\pi e^2(1-e^{-2qd})/(\varepsilon q)`$ in Gaussian units. For $`qd\ll1`$ this tends to $`4\pi e^2d/\varepsilon`$. In a number-conserving compressibility pole take positive Matsubara polarization $`\Pi=\nu c^2q^2/(\omega^2+c^2q^2)`$, $`\nu c^2=n/m`$. At one representative nonzero transfer (with unit weight in the illustrative scalar shell kernel), put $`u=\nu V_d`$ and $`\Omega_0=cq`$. Then

```math
\nu W=u/(1+V_d\Pi)=u-\frac{u^2}{1+u}\frac{\Omega^2}{\omega^2+\Omega^2},\qquad \Omega=\Omega_0\sqrt{1+u}.
```

The ungated square-root collective dispersion at small $`q`$ becomes acoustic. Moving the metal nearer lowers both the pole energy and the subtraction $`u^2/(1+u)`$ in screening units. In a parabolic two-dimensional band $`n/(m\nu)=v_F^2/2`$. Hence $`\Omega/(v_F q)=\sqrt{(1+u)/2}`$. In **both** numerical examples below this lies inside the long-wavelength particle-hole continuum for every quoted endpoint. These numbers illustrate a phenomenological kernel. They do not represent sharp RPA plasmon predictions.

## Exact comparison within two logarithmic shells

Let $`\nu`$ be the **total** density of states of $`g`$ identical flavours. This is the convention fixed by $`\nu c^2=n/m`$ and $`n/(m\nu)=v_F^2/2`$. In the spin-singlet example $`g=2`$. The gap sum for a specified partner samples one species, hence the density of states multiplying $`W`$ is $`\nu/g`$. The generalization below assumes a single such pairing channel with no additional flavour sum at the vertex. It must not be applied blindly to an interflavour matrix.

Put $`\mu=u/g`$, $`\lambda_p=u^2/[g(1+u)]`$ and let $`\lambda_b`$ already be in **pairing** units. Define $`L=\log(E/\Omega)>0`$, $`l=\log(1.13\Omega/T)`$. The two gap equations are
```math
\Delta_H=-\mu(l\Delta_L+L\Delta_H),\quad
\Delta_L=(\lambda_b+\lambda_p)l\Delta_L-\mu(l\Delta_L+L\Delta_H).
```
Elimination gives $`1=lk`$, with
```math
 k=\lambda_b+\frac{u^2}{g(1+u)}-\frac{u}{g+uL}
 =\lambda_b+\frac{u(u^2L-g)}{g(1+u)(g+uL)} .
```
For $`k>0`$ the logarithmic model gives $`T_c=1.13\Omega e^{-1/k}`$. Otherwise it has no positive-log instability.

For zero background attraction pairing requires $`u^2L>g`$. Since $`L'=-1/[2(1+u)]`$ and $`g+uL>g(1+u)/u`$ on this side,
```math
k'=\frac{1-(1+u)^{-2}}g-\frac{g+u^2/[2(1+u)]}{(g+uL)^2}
>\frac{2u-u^4/[2g(1+u)]}{g(1+u)^2}>0
```
for $`0<u\le1.2`$ and $`g\ge1`$. Both the transition and its prefactor then decrease as the gate approaches. For $`E/\Omega_0=50`$, $`u^2L`$ increases on that interval since $`2L>u/[2(1+u)]`$. For $`g=2`$ the unique threshold there is $`u_c=0.74180359`$ (rounded). If the ungated coupling exceeds this value the crossing occurs at $`d=-\log(1-u_c/u_\infty)/(2q)`$.

At fixed positive $`\lambda_b`$, $`k'(0)=-1/g`$ and the initial logarithmic slope of the transition is $`1/2-1/(g\lambda_b^2)`$. If the attraction varies it is $`1/2+[\lambda_b'(0)-1/g]/\lambda_b(0)^2`$. In particular, a screened competing attraction can reverse the trend. With $`g=2`$, $`E/\Omega_0=50`$ and $`\lambda_b=0.22`$ the fixed-attraction slope is approximately $`-9.831`$.

| Pairing channel | Initial and final coupling | Initial and final transition in units of the bare pole energy |
|---|---|---|
| Pole only | 0.90 to 0.30 | $`4.32238\times10^{-11}`$ to no instability |
| Added attraction 0.22 | 0.10 to 0.03 | 0.00496511 to 0.00899463 |

All four endpoints are below $`u=1`$. The examples therefore test the phenomenological kernel only.

## A continuum check in the parabolic band

The following weights are in total screening units. Dividing **both** the pole and continuum by $`g`$ for the specified gap channel leaves the fraction unchanged.

One can quantify what the one-pole model assigns incorrectly. At zero temperature take $`q/k_F\to0`$ at fixed positive $`u`$, before sending $`u`$ to zero. Linearizing the band and the Fermi step gives the positive polarization divided by $`\nu`$ as the angular average of $`\cos\theta/(\cos\theta-z)`$, $`z=(\omega+i0)/(v_F q)`$. The radial integral is just the density of states. The substitution $`t=\tan(\theta/2)`$ in the angular integral gives $`1-z/\sqrt{z^2-1}`$ with the square root asymptotic to $`z`$. In this limit
```math
 \nu W(z)=\frac{u}{1+u(1-z/\sqrt{z^2-1})}.
```
The positive isolated pole is at $`z_*=(1+u)/\sqrt{1+2u}>1`$. Its residue is $`(z_*^2-1)^{3/2}`$ by differentiation. The opposite pole has opposite residue. Their combined contribution to the drop from high frequency to zero is
```math
 \lambda_*=\frac{2(z_*^2-1)^{3/2}}{z_*}
 =\frac{2u^3}{(1+u)(1+2u)}.
```
The total drop is still $`u^2/(1+u)`$. The remainder equals the continuum integral, directly from the imaginary part on the cut,
```math
 \frac{2u^2}{\pi}\int_0^{\pi/2}
 \frac{\cos^2\theta\,d\theta}{(1+u)^2\cos^2\theta+u^2\sin^2\theta}
 =\frac{u^2}{(1+u)(1+2u)}.
```
Use $`z=\sin\theta`$ on the cut, then partial fractions in $`\tan\theta`$. Thus the isolated fraction is only $`2u/(1+2u)`$, tending to zero at small $`u`$. The cut and the pole carry different retardation scales. One cannot insert the total static drop as a sharp pole and infer a quantitative gate curve. Near $`u=0`$ the pole lies only order $`u^2`$ above the edge, so finite wavevector effects can matter as well. The oxide calculation would require the frequency and angle dependent pairing kernel with actual subbands.

## Confinement control and a separate sign test

Even dual gates holding $`n`$ fixed can change the displacement field. A soluble confinement proxy is a well of effective width $`b`$ with hard walls at $`z=0,b`$ and metal at $`-d`$. Use $`\psi_i=\sqrt{2/b}\sin(i\pi z/b)`$ and $`E_i=\pi^2\hbar^2 i^2/(2m_z b^2)`$. If the total two-dimensional density of states per occupied band is $`\nu`$, solve

```math
n_i=\nu(\mu-E_i)_+,\qquad \sum n_i=n.
```

The second band enters at $`n/\nu=3E_1`$. For $`n/\nu=4`$ and $`E_1`$ falling from 2 to 1, the occupations in units of $`\nu`$ change from $`(4,0)`$ to $`(3.5,0.5)`$. This changes $`k_{Fi}`$ and the dynamic polarization even at unchanged total density. In the density interaction replace the image factor by

```math
\int dz\,dz'\,|\psi_i(z)|^2|\psi_j(z')|^2[e^{-q|z-z'|}-e^{-q(2d+z+z')}].
```

For pair transfer use the transition densities $`\psi_i^*\psi_j`$ and their conjugates instead. Recompute poles with the occupied bands in the dielectric matrix. For a common low shell in density-of-states symmetrized pair space and diagonal high logs $`L_i`$ cut by actual band edges, the same elimination gives

```math
K=\Lambda_b+\Lambda_p-(I+U L)^{-1}U.
```

All entries here use the pairing densities of states, one species per band in the singlet example. Use its largest positive eigenvalue for $`k`$. With unequal lower windows use the eigenvalue-one condition on $`\sqrt l K\sqrt l`$ with band-specific low integrals. A shallow subband cannot automatically be assigned a full Fermi-surface logarithm.

Even keeping the old diagonal, a second diagonal $`b_2`$ and transfer $`j`$ raise a screened first diagonal $`a`$ above a reference eigenvalue $`k_0>\max(a,b_2)`$ exactly when $`j^2>(k_0-a)(k_0-b_2)`$ at a common cutoff. This follows by evaluating the two-band characteristic polynomial. Hence experimental isolation of the image effect requires matching subband populations and wave functions, or subtracting their calculated change. A measured sheet density alone supplies neither.

## Context and sources

[arXiv:2007.15002, Sec. IV.3, Eqs. (17)–(18), Fig. 6b](https://arxiv.org/abs/2007.15002) already finds a decrease followed by an increase on approaching a metallic gate in a plasmon and phonon calculation for twisted bilayer graphene. [arXiv:1402.6227](https://arxiv.org/abs/1402.6227) solves a plasmon–phonon gap problem for LaAlO3/SrTiO3 including a metal electrode. The present calculation separates a two-shell sign criterion, the influence of gate-dependent extra attraction and the pole share of the static drop. It does not establish a new material prediction.

The low-density plasmon mechanism and gate question are motivated by Ruhman and Lee, arXiv:1605.01737. I give a sign and threshold test including the change of the retardation logarithm, and separate confinement and occupation effects. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2215) · [arXiv 1605.01737](https://arxiv.org/abs/1605.01737)
