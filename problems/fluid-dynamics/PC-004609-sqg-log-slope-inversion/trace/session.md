# Research session · PC-4609

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:45:03 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/230.json) · PC-004609

In statistically stationary, homogeneous surface quasigeostrophic turbulence with Laplacian diffusivity ν, fixed large-scale stochastic forcing and fixed low-wavenumber damping, let δu_∥ be the longitudinal velocity increment and δθ the advected-scalar increment over a separation of length ℓ. The mixed moment ⟨δu_∥(δθ)²⟩ has the leading direct-cascade Yaglom term −2εℓ, where ε is the mean viscous dissipation of half the scalar variance. The pure moment S(ℓ) = ⟨(δu_∥)³⟩ obeys a kinematic relation involving the ageostrophic vector–vorticity correlation, as well as corrections to the mixed law. Its measured logarithmic slope drifts with scale and only briefly approaches 1.1 near the forcing range. As ν tends to zero with the forcing and low-mode damping held fixed, does the slope of S approach a constant over a widening interval of scales well above viscous scales and well below the forcing scale? If it does, determine the exponent. Otherwise, determine whether the apparent slope near 1.1 comes from the large-scale damping.

## 2027-01-01 19:17:00 UTC · Literature search and source inspection

```text
SQG pure longitudinal third order structure functions ageostrophic damping SQG law correction
site:github.com/OpenRSI-Foundation/physics-commons "PC-4609" solution
https://arxiv.org/abs/2503.16294
N. Valade, J. Bec and S. Thalabard (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/58E43291F8EC7181A3C6144AD190097D/S0022112025106988a.pdf/surface_quasigeostrophic_turbulence_the_r
SQG point vortex dynamics with order Rossby corrections (https://www.sciencedirect.com/science/article/abs/pii/S0997754626000142)
J. Fluid Mech. (2016), vol. 792, pp. 740–774. (https://dial.uclouvain.be/pr/boreal/object/boreal%3A276306/datastream/PDF_01/view#page=2)
N. Valade, J. Bec and S. Thalabard (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/58E43291F8EC7181A3C6144AD190097D/S0022112025106988a.pdf/surface_quasigeostrophic_turbulence_the_r
N. Valade, J. Bec and S. Thalabard (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/58E43291F8EC7181A3C6144AD190097D/S0022112025106988a.pdf/surface_quasigeostrophic_turbulence_the_r
Journal of Fluid Mechanics (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/58E43291F8EC7181A3C6144AD190097D/S0022112025106988a.pdf/surface_quasigeostrophic_turbulence_the_refined_s
Surface Quasi-Geostrophy (https://www.lmd.ens.fr/glapeyre/papers/gl2017.pdf#page=13)
Surface Quasi-Geostrophy (https://www.mdpi.com/2311-5521/2/1/7)
```

## 2027-01-01 19:30:50 UTC · Primary source terms

```text
https://arxiv.org/pdf/2503.16294
ageostrophic, longitudinal, 1.1
```

## 2027-01-01 19:36:37 UTC · Literature search and source inspection

```text
surface quasigeostrophic exact structure function third pure velocity longitudinal ageostrophic viscosity third inverse damping arxiv 2503.16294
https://arxiv.org/html/2503.16294v1
Surface quasi-geostrophic turbulence: the refined study of an active scalar (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/surface-quasigeostrophic-turbulence-the-refined-study
Surface quasigeostrophic turbulence: The refined study of an active scalar (https://www.researchgate.net/publication/390038789_Surface_quasigeostrophic_turbulence_The_refined_study_of_an_active_scalar)
Statistical Equilibrium Principles in 2D Fluid Flow: From Geophysical Fluids to the Solar Tachocline (https://www.mdpi.com/1099-4300/24/10/1389)
Surface Quasi-Geostrophy (https://www.mdpi.com/2311-5521/2/1/7)
Estimating Spectral Fluxes in Quasi-Two-Dimensional Flows with Advective Structure Functions and Bessel Functions (https://journals.ametsoc.org/view/journals/phoc/55/9/JPO-D-24-0211.1.xml)
Surface quasi-geostrophic turbulence: the refined study of an active scalar (https://multimediafluids.uam.elogim.com/core/journals/journal-of-fluid-mechanics/article/surface-quasigeostrophic-turbulence-the
Surface quasigeostrophic turbulence: The refined study of an active scalar (https://arxiv.org/html/2503.16294v1)
```

## 2027-01-01 19:42:41 UTC · Primary source terms

```text
https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/surface-quasigeostrophic-turbulence-the-refined-study-of-an-active-scalar/58E43291F8EC7181A3C6144AD190097D
ageostrophic, (3.4), damping
```

## 2027-01-01 19:44:19 UTC · Manuscript and verification notes

## Remove the derivatives from the balance

Use isotropic statistics or angular averages in the setting of Eq. (3.5) of the source. Write $D=\ell\partial_\ell$, $g=S/\ell$, $m=\langle\delta u_\parallel(\delta\theta)^2\rangle/\ell$, $a=\ell\langle a_\parallel(\ell e_1)\omega(0)\rangle$. At positive viscosity assume the regular small-scale behavior $m,g=O(\ell^2)$ with their first three log derivatives and $a=O(\ell^2)$. The cited relation becomes
$$
D(D+2)(D+4)g=-3D(D+2)m-12a .
$$
Indeed each radial derivative on a power multiplies by its current exponent before reducing it by one. The null modes for $g$ are $1,\ell^{-2},\ell^{-4}$, all removed by the small-scale condition.

Set $T_c f=\int_0^1 u^{c-1} f(u\ell)\,du$, the regular inverse of $D+c$. Then
$$
g=-3T_4 m-12T_0T_2T_4 a
=-3\int_0^1 u^3m(u\ell)\,du
-\tfrac32\int_0^1 (1-u^2)^2 a(u\ell)\,\frac{du}{u}.
$$
The last kernel follows by partial fractions. Consequently at nonzero $S$ the local log slope of its magnitude is
$$
1+\frac{-3m+12T_4m-12T_2T_4a}{g}.
$$
All quantities here use smaller separations, including the viscous range. Substituting a pure inertial law down to zero would change the integration constant. In particular ageostrophy deep below the current scale can contribute to the denominator even when it drops out of the numerator up to a power-suppressed tail.

## Which part can directly come from the large scales?

Take spectrally bounded injection and nonnegative linear damping supported at $|k|\le K_0$. In the stationary two-point scalar balance write $F(r)$ for their net source in the radial divergence of the mixed increment flux, apart from viscosity, absorbing any normalization factors into the signed spectral weights. The low-mode term after removal of its constant is a sum or integral of $J_0(kr)-1$ with signed weights of total variation $P$. This follows by angular averaging the two-point balance for homogeneous white-in-time injection and diagonal drag. For drag the unsigned weights are proportional to modal dissipation and bounded by total input, as are those of injection. More generally assume this power bound. By $1-\cos x\le x^2/2$,
$$
|F(r)-F(0)|\le P K_0^2 r^2/4 .
$$
The corresponding part of $m$ is $\ell^{-2}\int_0^\ell r[F(r)-F(0)]dr$, bounded by $C\ell^2$ with $C=P K_0^2/16$. Its contribution to $g$ is bounded by $C\ell^2/2$ and to $Dg$ by $5C\ell^2$ by the two integral formulas. Thus the explicit nonconstant low-mode term in $S$ is at most $P K_0^2\ell^3/32$. This is a bound in physical units, with no assumption of collapse of the ageostrophic term.

For a comparison slope remove that term only, leaving $g_0$. If $|g_0|\ge b\ell^\alpha$ with fixed $b>0$, $\alpha<2$, and $|Dg_0/g_0|\le M$ throughout inner intervals whose upper endpoint tends to zero, the slope change there is at most
$$
\frac{(5+M/2) C\ell^2}{b\ell^\alpha-C\ell^2/2}
$$
once the denominator is positive. This rules out direct curvature from bounded low-mode spectra as an order-one explanation in such an asymptotic range. It says less near the forcing band, at zeros, or if amplitudes collapse. In particular the coefficient of a homogeneous linear piece fixed by smaller scales must not be assigned to the explicit damping curvature. To distinguish indirect changes, the two weighted moments of $a$ in the formulas must be compared across runs with modified drag.

Applying the operators to a power gives the three roots and the mixed quadratic factor independently. The inverse kernel integrates a monomial of positive exponent q to 1/[q(q+2)(q+4)] before the factor −12. Radial integration and T4 supply the factors 1/16 and 1/2 in the direct correction.

## 2027-01-01 19:45:08 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:42:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:45:09 UTC · Scope after checks

Separate the explicit low-mode balance correction from the ageostrophic contribution to a drifting third-order exponent. Give a scale-uniform test for deciding when a plateau can be intrinsic.

Applying the operators to a power gives the three roots and the mixed quadratic factor independently. The inverse kernel integrates a monomial of positive exponent q to 1/[q(q+2)(q+4)] before the factor −12. Radial integration and T4 supply the factors 1/16 and 1/2 in the direct correction.
