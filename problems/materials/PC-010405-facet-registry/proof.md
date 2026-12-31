# PC-10405 · Sharp kinetic intervals and an identifiability limit for facet selection

**Partial result.** A model identifiability result only. Independent material-specific rates, a roughness calibration and a quantitative application remain missing.

I recover the review counterexample and derive an occupation-time criterion for robust selection under uncertain sticking rates. I cannot infer the material parameters independently from alignment data.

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
The inward force is $-\partial_r U$ in gap-step units. The twist torque and sliding force are the corresponding negative derivatives in phase coordinates. Facing-pair changes sample the difference between the tilt wells. The extra topography reduces the overlap of the short-range attractions and slows fine registry through a mobility factor $d_j=e^{-2m_j\sigma}$. This is a coarse-grained asperity model. The following uncertainty calculation is at zero stand-off and also varies the depth and the terminal reaction rates.

From transient state $i$ to adjacent state $k$ the rate is $a_{ik}\exp[(U_i-U_k)/2]$. The prefactors in common inverse time units are

* 4 for gap steps inside the interval,
* $3g_{j'}$ for a tilt step to $j'=j\pm1$ inside the three classes,
* $5d_j$ for either direction of twist or slide.

Thus the closed internal process is reversible with weights $g_j e^{-U_i}$, since the prefactor ratio on tilt edges is $g_{j'}/g_j$. These moves include diffusion and energetic drift and allow sliding and reorientation after an unsuccessful first contact. At gap 8 the pair escapes at rate 4. At $r=t=x=0$ like faces join at rate $8d_j$. Reflect the other attempted inward steps at zero. No assumption of instantaneous rotational equilibration enters the model.

## Absorption and controls

Let $Q$ be the transient row generator including losses, $R$ the rates into the three joining families and escape. Every transient state can escape. First-step conditioning therefore gives the unique absorption matrix $P=(-Q)^{-1}R$. The entry distribution $p$ gives yields $pP$. Normalize the first three outcomes by their sum to condition on a join. To measure first-contact selection solve the same system with **all** gap-zero states absorbing and tagged by family. Normalize by the probability of reaching contact. In particular, changes from mixed first contacts to a matching join are possible only in the continuing process.

## A sharp kinetic identification interval

The numerical prefactors above are hypothetical. Replace the two rates at the single registered BB and SS states by positive free rates $k_B,k_S$. Remove these two sinks temporarily, retaining physical escape. Write $A_0$ for the resulting negative transient generator, $U$ for the two indicator columns of the registered states, and $p$ for the row of initial probabilities. Because escape remains accessible from every transient state, the following occupation times are finite:
$$
 G=U^T A_0^{-1}U,\qquad (b,s)=p A_0^{-1}U .
$$
$G_{ij}$ is expected time at $j$ starting at $i$. For $K=\mathrm{diag}(k_B,k_S)$ the unconditional join probabilities are
$$
 y=p(A_0+UKU^T)^{-1}UK=(b,s)(K^{-1}+G)^{-1}.
$$
The identity follows by multiplying the resolvent by $A_0+UKU^T$. Thus
$$
 \frac{y_B}{y_S}=\frac{b/k_S+bG_{SS}-sG_{SB}}{s/k_B+sG_{BB}-bG_{BS}} .
$$
Both constant terms are nonnegative. For example $G_{SB}/G_{BB}$ is the probability of ever reaching B from S before escape, by stopping on the first visit to B. The probability of reaching B from entry is at least the probability of reaching S and then B, giving the numerator bound. The other follows by exchange. This reasoning allows reorientation and repeated registry loss.

For accessible sites, the odds strictly increase with $k_B$ and decrease with $k_S$. Hence a rectangular calibration interval gives a **sharp** interval by evaluating just two corners. For two geometries under the same kinetics, the sign of their odds difference after clearing positive denominators is bilinear in $1/k_B,1/k_S$ (the separate quadratic terms are absent). Its extrema on a rectangle occur at corners. Testing four shared corners is therefore necessary and sufficient for a strict ordering throughout. In contrast, with neither rate constrained, holding one fixed and sending the other to zero in turn gives the full open interval $(0,1)$ of possible shares by continuity, even if **all** motion before joining is known.

## What survives a specified uncertainty set?

At zero roughness, $D=(d,1,2)$, $d\in\{3,4,5\}$, vary both rates independently from 2 through 32. These are illustrative sensitivity bounds, not experimental confidence intervals. Values below are lower and upper endpoints for the basal fraction among joins.

|aspect|d=3|d=4|d=5|
|---:|---:|---:|---:|
|0.25|.721–.980|.884–.991|.950–.994|
|1|.139–.760|.324–.874|.558–.928|
|4|.011–.127|.028–.220|.061–.326|

The two extreme shapes have opposite majorities over this set. At unit aspect the choice of depth matters. For rates both equal to 8 I recover the reviewer's .418 at depth 3 against .793 at 5. I withdraw a material-specific reversal, including any roughness prediction based on the imposed stand-off law.

## Data required for a material prediction

For example [the Pt study, Fig. 5c–e](https://www.nature.com/articles/s41467-025-64494-9) reports facet-dependent zeta potentials in 2.9 mM HCl, 2.9 mM KCl and 26.5 mM formic acid and models the alignment odds. At total area 30 m²/L the stated potentials for {100} and {111} are −0.7 and −3.2 mV. Those data constrain electrostatic orientation but do not specify the waiting time to fuse in registry. They cannot be substituted for either terminal rate, nor for the prism's tilt or roughness law. To use the interval without fitting a microscopic tilt model one could measure the two occupation times from the entry ensemble and the four from registry-conditioned preparations in a nonreactive reference. It would require that suppressing joining left those dynamics invariant. Separate registered time at risk and irreversible event counts for each face would then constrain the two hazards. No such matched material data are established here.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010405/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13472#issuecomment-8228513286) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e782f33984e7d11b1109df1f6299751d593ff4a9/problems/materials/PC-010405-facet-registry) · [Sources and checks](README.md)

## Inverse test for common hazards

For geometry i write its four occupation coefficients above as $a_i,b_i,c_i,d_i$ in the order giving odds $r_i=(a_i u+b_i)/(c_i v+d_i)$, with $u=1/k_S$ and $v=1/k_B$. An independent odds measurement imposes
$$
a_i u-r_i c_i v=r_i d_i-b_i.
$$
Two nonparallel rows determine the hazards uniquely if the solution is positive. Any third geometry with these common hazards must satisfy the third row without another fit. For interval observations replace equality by two half planes using the lower and upper odds, since the denominator is positive. Thus for fixed independently measured occupation coefficients one can intersect all half planes with the positive quadrant and a prior rate box. An empty intersection falsifies the common-rate model. At any feasible vertex the odds of another geometry can be evaluated, and their extrema on a bounded polygon occur at vertices because every level set is linear. This is a sharp uncertainty test conditional on the occupation coefficients.

The additional audit.py block generates conditional shares from full absorbing solves at aspects 0.25 and 1 and predicts aspect 4 for three depth settings and three pairs of hazards. It reports the condition number and third residual. This is a synthetic inverse consistency check. No material-specific prediction is inferred from it.
