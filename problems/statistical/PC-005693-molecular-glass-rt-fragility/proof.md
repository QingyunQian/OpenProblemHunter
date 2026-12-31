# PC-5693 · Paired stiffness effects on rotational and translational relaxation along a pressure-matched series

**Partial result.** A finite bent-trimer stiffness comparison at matched target pressure. Changes in the selected density are included in this contrast. Fragility in the deep glass regime and a causal link between coupling and fragility remain open.

I replace the single-model isobar versus isochore contrast with 64 new trajectories. All comparisons below have a matched geometry and independent paired seeds, with an independent equilibration control.

## Protocol

Use the archived bent_tri force law with 100 molecules, fixed bond stiffness 1000, angular spring 0 or 300, target pressure 30, starting density .96, step .002. At each temperature pair the two models by seed $97481+227i$, i=0 through 7. Select density by 15000 pressure-adjustment steps, averaging the second half. Lock the box at the resulting mean density, equilibrate for 7000 further steps and record 24000 production steps. This is a pressure-matched series with fixed-volume production. At the lowest temperature independently repeat using seeds $59629+227i$ and preparation lengths 30000 and 14000. Different temperatures share initial seed labels in the main series, so I do not pool temperatures as independent replicates.

The translation and rank-two rotation times are interpolated first $1/e$ decays of the center-of-mass self scattering function and second Legendre correlator. The coupling measure is the pooled single-molecule Pearson correlation between the 12-direction average of the center-of-mass phase cosine and the second Legendre reorientation observable at the sampled lag near the center-of-mass time. This comparison uses each model's own structural time and scattering convention. It is not a common physical lag. Each row reports the mean difference (stiff minus flexible) with approximate pointwise 95% half-width $2.365\,s_d/\sqrt8$ from eight independent pair differences.

|T|mean molecular pressure|Δ translation|Δ rotation|Δ correlation|
|---|---:|---:|---:|---:|
|6.5|30.013|.00881 ± .00546|.13753 ± .00402|.03122 ± .00579|
|5|30.001|.02449 ± .00384|.20987 ± .00582|.02364 ± .00729|
|4|30.040|.05595 ± .01118|.31818 ± .00868|.02198 ± .00662|
|4 longer preparation|30.022|.05400 ± .00878|.32128 ± .01213|.02560 ± .00554|

Every individual correlation contrast is positive. At a single temperature, under a null of independent fair signs, the two-sided probability of a unanimous sign is 2/256. This sign diagnostic avoids a normality assumption but no familywise or population-level universality is claimed.

## Diagnostics and limits

Across all runs the larger divided by smaller half-run time is below 1.064 and every production interval spans over 60 center-of-mass times. Doubling preparation at T=4 with disjoint seeds preserves the effect. For example the original T=4 mean rotation times are .40249 and .72067, versus .40098 and .72226 on retest. These checks address drift and initial transients without proving full equilibration. At T=4 the primary mean densities are 1.01284 and 1.02210, an important possible mediator. The measured slopes in this warm range do not supply a glass-transition extrapolation.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005693/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14385#issuecomment-8232298409) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/da0930ab187310a05074d8f00b8db3acd9c36716/problems/statistical/PC-005693-molecular-glass-rt-fragility) · [Sources and checks](README.md)
