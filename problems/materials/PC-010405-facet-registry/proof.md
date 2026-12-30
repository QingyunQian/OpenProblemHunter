# PC-10405 · Facet first passage in a conditional two-family prism model

**Partial result.** Both the surface law and kinetic parameters are imposed. There is no calibration to hematite or explanation for crystals lacking basal facets.

Wang et al. report nonbasal repulsion. I remove the hematite attribution and add a control with repulsive sides and disabled side attachment as well as the no-basal limit.

Consider a model of two like hypothetical hydroxylated prisms at fixed dilute concentration in water at 298 K, with fixed screening and surface state. Specify the chemistry by an effective interaction law below. Compare regular hexagonal prisms of equal volume with basal faces B normal to the $c$ axis and one symmetry family S of six side faces. Join only matching families in registry. The measured frequency is the family fraction among **successful pairs**, counting one completed attachment per pair. Failed pairs return to the well-mixed reservoir. This is a conditional theoretical prediction. The absolute potential and kinetic parameters are declared inputs, so these numbers do not estimate a particular sample from its habit alone.

The physical distinction between torque and attachment energy is discussed in the [anisotropic surface potential study](https://doi.org/10.1038/s41467-025-64494-9). Some observed habits can even attach at corners along the same crystal axis. The following controlled comparison uses actual planar facets on all shapes. Extrapolation to a habit with a missing basal face would require adding corner states.

## Geometry and dynamics

For edge $a$ and height $H$ let $A=H/(\sqrt3 a)$. The ratio of side area to combined basal area is $2A$. Use an isotropic incidence model of independent small contact patches, valid as an idealized kinetic boundary condition when each facet is large compared with the interacting patch. Isotropic incident flux gives equal weight per unit area after cosine averaging. Put $f=1/(1+2A)$. At entry the pair distribution over BB, mixed, SS is
$$
 g=(f^2,2f(1-f),(1-f)^2).
$$
The law for subsequent orientation changes has this geometrical degeneracy as well. Global tumbling and hydrodynamic mobility changes are held out of this comparison so that the varying area and topography effects can be isolated.

The states are $(r,j,t,x)$. Gap $r=0,\ldots,8$ has step half a screening length, initially 6. $j=0,1,2$ labels the three pairs above. Twist $t$ and lateral displacement $x$ are initially independent uniform bins on separate six-site rings, each spanning one registry period. A bin is a finite thermally populated configuration class. This is a kinetic lattice model with 972 states. Set $m_j=2-j$, the number of basal faces. For an added stand-off $\sigma$ in screening lengths **per basal surface**, take the potential of mean force in thermal units
$$
 U=-D_j e^{-m_j\sigma-r/2}
 [1+0.12(\cos(\pi t/3)+\cos(\pi x/3))],\qquad D=(5,1,2).
$$
The inward force is $-\partial_r U$ in gap-step units. The twist torque and sliding force are the corresponding negative derivatives in phase coordinates. Facing-pair changes sample the difference between the tilt wells. The extra topography reduces the overlap of the short-range attractions and slows fine registry through a mobility factor $d_j=e^{-2m_j\sigma}$. This is a coarse-grained asperity model. Only $A$ or $\sigma$ is changed in the primary comparisons.

From transient state $i$ to adjacent state $k$ the rate is $a_{ik}\exp[(U_i-U_k)/2]$. The prefactors in common inverse time units are

* 4 for gap steps inside the interval,
* $3g_{j'}$ for a tilt step to $j'=j\pm1$ inside the three classes,
* $5d_j$ for either direction of twist or slide.

Thus the closed internal process is reversible with weights $g_j e^{-U_i}$, since the prefactor ratio on tilt edges is $g_{j'}/g_j$. These moves include diffusion and energetic drift and allow sliding and reorientation after an unsuccessful first contact. At gap 8 the pair escapes at rate 4. At $r=t=x=0$ like faces join at rate $8d_j$. Reflect the other attempted inward steps at zero. No assumption of instantaneous rotational equilibration enters the model.

## Absorption and controls

Let $Q$ be the transient row generator including losses, $R$ the rates into the three joining families and escape. Every transient state can escape. First-step conditioning therefore gives the unique absorption matrix $P=(-Q)^{-1}R$. The entry distribution $p$ gives yields $pP$. Normalize the first three outcomes by their sum to condition on a join. To measure first-contact selection solve the same system with **all** gap-zero states absorbing and tagged by family. Normalize by the probability of reaching contact. In particular, changes from mixed first contacts to a matching join are possible only in the continuing process.

|$A$|$\sigma$|first contact BB / mixed / SS|total join yield|BB among joins|BB with no tilt|BB with 10× slower twist and slide|
|---:|---:|---|---:|---:|---:|---:|
|0.25|0|.816 / .105 / .079|.489|.982|.871|.987|
|1|0|.306 / .230 / .465|.399|.793|.296|.830|
|4|0|.027 / .118 / .855|.322|.139|.026|.198|
|0.25|.25|.684 / .199 / .117|.299|.843|.820|.840|
|1|.25|.199 / .258 / .543|.274|.252|.222|.250|
|4|.25|.018 / .106 / .875|.307|.020|.018|.017|
|0.25|.5|.570 / .277 / .152|.136|.366|.577|.431|
|1|.5|.139 / .266 / .595|.242|.035|.079|.044|
|4|.5|.013 / .098 / .889|.304|.00245|.005|.003|

The SS share among joins is the complement. At unit aspect ratio smooth basal surfaces win despite more SS first contacts. Freezing pair identity reverses that verdict. Raising the basal stand-off to 0.25 reverses it even with tilt allowed. Slower registry can bias the conditional yield toward longer-lived contacts.

For an interpretable threshold define $Y_{ij}$ as the probability to end in join $j$ starting from entry family $i$, averaged over the initial phases. B wins exactly when $\sum_i g_i(Y_{i0}-Y_{i2})>0$. With tilt frozen this reduces to $Y_{00}/Y_{22}>4A^2$. For equal interaction strengths and mobilities it gives a purely geometrical BB fraction $1/(1+4A^2)$. With tilt present, even mixed and side entries can feed basal joins. In a separate stronger-attraction control $D=(13,1,2)$ at zero stand-off the BB fractions are .996, .960, .698, preserving basal preference for all three shapes. This illustrates one route to habit-insensitive selection. It does not identify a unique cause in the hematite experiments.

[Verification](verify.py) checks the probability equations, normalization, positivity, the geometrical no-tilt limit and a neutral model allowing all three joins. Rates and surface potentials from independent force, torque and registry measurements can replace the explicit inputs to predict sample-specific frequencies.

## Limits from a repulsive side channel

[Wang et al.](https://doi.org/10.1073/pnas.2112679119) report repulsion for the nonbasal hematite faces they studied and attachment along [001] even for starting shapes without a basal face. The SS sink and attractive SS interaction above are illustrative choices that cannot describe such surfaces as measured. To isolate the effect, replace the depths by $(5,-1,-2)$ and disable SS absorption. In the connected finite contact chain a path of positive probability still reaches a BB sink at every finite aspect ratio. All successful events are then BB, although the yield varies. If both entry and conversion into BB are excluded because the required face is absent, there is no join channel at all and the conditional share is undefined. A corner or reconstructed interface would have to be added. This is why neither the {104} rhombohedra nor {116} bipyramids are explained.

More generally, for ratio of success probabilities $r$ in the no-turn control the basal share is $r/(r+4A^2)$. Thus independent bounds on $r$ propagate by monotonicity. Setting the depths and mobilities equal gives .8, .2 and .01538 for the three aspect ratios. Without independent measurements of the wells, corrugation, rates and roughness there is no material-specific ordering.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010405/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13472#issuecomment-8203728746) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4fee3803c71a019a723b20a9cc0dfc89b4c91222/problems/materials/PC-010405-facet-registry) · [Sources and checks](README.md)
