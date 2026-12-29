# Which effect controls onset? A slit with two independently defined interventions

Choose aqueous calcite at 298 K. Compare rates per solution volume at identical **local composition**, using the same convention for the ion activity product $I$ in the bulk and the pores. A second comparison at matched **local driving force** separates the effects. The following is a predictive model with variable parameters and explicit crossover conditions. It also gives a prescription for replacing the modeled solubility with an independently measured one.

## Thermodynamic convention

Let $s_0=\ln(I/K_0)=4$, per neutral formula unit. Consider a well-mixed slit of width $H$ in nm with a solvent-mediated change in transfer free energy between dissolved ions and bulk-like solid. In a simple overlapping-layer approximation let the contribution of a wall a distance $z$ away to the dissolved-pair standard potential relative to solid be $-2k_BT e^{-z/\ell}$, with $\ell=1$ nm. Define the uniform effective medium by averaging the two wall contributions over the slit. This is a prescribed **mean-field mixing** law for the standard potential, without a resolved Boltzmann concentration profile. Its dimensionless stabilization is $4(1-e^{-H/\ell})/H$ for $H$ in nm. Use the saturated-layer version
$$
 \Delta=d/H,\quad d=4\ {\rm nm},\quad
 K_H=K_0 e^\Delta,\qquad s=s_0-\Delta.
$$
The dropped fraction is at most $e^{-6}$ at the widths below. The sign follows from the lowering of the dissolved chemical potential. For a stoichiometric ideal 1:1 solution the saturation concentration ratio is $e^{\Delta/2}$. No further factor of two enters $s$.

Here $K_H$ refers to the zero of **volume** driving force for a flat, free reference solid in the same solvent. It excludes replacement of a piece of wall by a crystal. This distinction prevents double counting. A solubility measured for a pore-spanning plug includes changes in wall area. That contribution must first be removed with the same wall free energies used below. If the fluid is instead open to a fixed chemical potential reservoir, composition must be recomputed. One cannot impose the same local concentration and the same reservoir chemical potential under arbitrary partitioning.

## Kinetic law and crossover

Adopt an isotropic classical-nucleus model with $v=6.13\times10^{-29}$ m³ per formula unit and $\gamma=0.103$ J m$^{-2}$, using [calcite parameter estimates](https://chemrxiv.org/engage/api-gateway/chemrxiv/assets/orp/resource/item/60c746a4842e6521f3db2851/original/thermodynamic-and-kinetic-parameters-for-calcite-nucleation-on-peptoid-and-model-scaffolds-a-step-toward-nacre-mimicry.pdf) as scales. The wall chemistries are specified by contact angles $90,120,140,155$ degrees through the solid, varying only the contact energy in this intervention. The solvent-layer parameter can be varied separately. Treat the initial metastable regime with no depletion, competing polymorphs or plug formation.

The free sphere has work $4\pi R^2\gamma-4\pi R^3k_BT s/(3v)$. For a cap the area, volume and base replacement energy $-\gamma\cos\theta$ per unit base area give the same work times $f=(2+\cos\theta)(1-\cos\theta)^2/4$. Hence
$$
 R_* = 2\gamma v/(k_BT s),\qquad B(s)=16\pi\gamma^3 v^2/[3(k_BT)^3s^2],
$$
where $B$ is the homogeneous barrier in thermal units. Require $s>0$ and $2R_*<H$ in consistent units. Both conditions hold here, with central $R_*$ between 0.78 and 0.93 nm. Capillarity at these radii is a model assumption and is sensitive to molecular corrections.

Partition kinetic attempts into a wall fraction $a=2b/H$ and interior fraction $1-a$, with effective capture length $b=0.30$ nm. This is a site density convention, with equal total attempt frequency $J_0$ per volume. It reduces to bulk at $f=1$ at matched $s$. Thus
$$
 J/J_0=(1-a)e^{-B(s)}+a e^{-fB(s)},\quad
 \ln[J/J_{\rm bulk}(s_0)]=
 \underbrace{B(s_0)-B(s)}_{S}
 +\underbrace{\ln[1-a+a e^{(1-f)B(s)}]}_{W}.
$$
$S$ is measured by changing only the affinity in the homogeneous reference. $W$ compares pore and bulk at the same $s$. Any nonlinear interaction goes to the second step by this specified ordering. A common $J_0$ cancels, while a measured prefactor change would add its own log term. For a Poisson onset experiment compare equal volumes and times, or use $-\ln(1-p)/(Vt)$ from onset probability $p$ to remove the [finite-volume effect](https://doi.org/10.1038/s42004-023-01049-3).

In this raised-solubility example $S<0$ and $W\ge0$. The wall dominates precisely for
$$
 f<f_c=1-B(s)^{-1}\ln[1+(e^{-S}-1)/a].
$$
If $f_c<0$ no admissible contact angle wins. For decreased solubility the terms reinforce, so compare magnitudes instead. The following are natural logs. Each entry after $f_c$ is $S+W$.

|$H$ nm|$S$|$f_c$|90°|120°|140°|155°|
|---:|---:|---:|---:|---:|---:|---:|
|6|−27.17|.669|14.98|−15.58|−25.83|−27.09|
|12|−11.74|.800|22.01|−3.25|−11.17|−11.71|
|24|−5.49|.864|24.44|1.33|−5.23|−5.47|
|48|−2.66|.892|25.16|3.03|−2.53|−2.65|

For 120° the cap factor is 0.84375. At 6 nm matched supersaturation gives a wall enhancement of 11.59 log units, insufficient to overcome 27.17 units of solubility suppression. At 48 nm the enhancement 5.68 outweighs 2.66. For $d\in[3,5]$ nm and $b\in[0.1,0.6]$ nm the sign is robust at 6 and 48 nm for this angle, but the two intermediate cases can reverse. Checking corners suffices because both component rates decrease with $d$ and the combined rate increases with $b$. The [script](verify.py) tests these extrema, verifies both ways of computing the rate ratio and substitutes the crossover back into the full rate.

No universal critical width follows from geometry. An independent affinity or solubility measurement, a contact law and an attempt-density calibration are needed to apply these inequalities to a named experimental wall.
