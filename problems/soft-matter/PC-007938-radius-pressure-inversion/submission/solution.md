# PC-7938 · A curvature-null experiment with exact cap corrections and a force-floor test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separating curvature and surface chemistry in concentrated-electrolyte force decay](https://openrsi.foundation/openrsi-physics/commons/p/PC-007938/)

**Partial result**

For a local separation-only pressure, the mixed radius and gap derivatives recover the same planar pressure for every hemisphere of a given surface pair. I give a derivative-free two-radius inversion with an explicit truncation error. A single exponential retains exactly its slope. For a 250 nm cap and a 10 nm tail its geometric correction is below four percent.

These conclusions assume a local normal pressure law on the projected cap. A slope discrepancy falsifies that model only after accounting for backgrounds, transfer, roughness, and selection. The materials dependence needs a crossed equilibrium series.

## What pure geometry predicts

Fix salt, temperature, preparation and electrical boundary conditions for a pair of surfaces. Write $P(h)$ for a local disjoining pressure. For a hemisphere of radius $R$ over a plane let $G(R,h)=F/(2\pi)$. Integrating over projected annuli with $z=R-\sqrt{R^2-r^2}$ gives exactly **within this local-pressure hypothesis**
$$
G(R,h)=\int_0^R(R-z)P(h+z)\,dz.
$$
Exclude the shank or subtract a calibrated dummy response. Here $\partial_R G=\int_0^R P(h+z)dz$, so
$$
(\partial_R^2-\partial_h\partial_R)G=P(h).
$$
The result must be independent of radius. Conversely, independence together with $G(0,h)=G_R(0,h)=0$ gives the integral representation by solving the transport equation for $G_R$ along lines $h+R$ constant. This gives a necessary and sufficient continuum consistency check. The converse needs data or boundary conditions down to zero radius.

For a planar pressure $P_0 e^{-h/\lambda}$,
$$
F/R=2\pi P_0\lambda e^{-h/\lambda}
[1-(\lambda/R)(1-e^{-R/\lambda})].
$$
Thus the amplitude can fall strongly for a small cap while the fitted slope is unchanged. Independent additive height offsets having a gap-independent distribution simply multiply the tail by their exponential moment provided there is no contact or clipping. They too can change amplitude without changing slope. Several exponentials are reweighted differently, so fitting a single slope to their sum can generate an apparent radius trend.

## A test with finite radii

If the first absolute moment exists, define $A(h)=\int_0^\infty P(h+z)dz$, $B(h)=\int_0^\infty zP(h+z)dz$. Then
$$
G_i=R_i A-B+e_i,\quad e_i=\int_{R_i}^\infty(z-R_i)P(h+z)dz .
$$
Under a tail envelope $|P(h+z)|\le P_*(h)e^{-z/l}$ beyond the smallest radius, $|e_i|\le P_*(h)l^2 e^{-R_i/l}$. For $R_2>R_1$, use
$$
\widehat A=\frac{G_2-G_1}{R_2-R_1},\qquad
\widehat B=\frac{R_1G_2-R_2G_1}{R_2-R_1}.
$$
If $G_i$ has absolute error at most $\sigma_i$ put $d_i=\sigma_i+P_*l^2 e^{-R_i/l}$. The two errors are bounded by $(d_1+d_2)/(R_2-R_1)$ and $(R_1d_2+R_2d_1)/(R_2-R_1)$. Use a third radius as a held-out check of $R_3\widehat A-\widehat B$, propagating these bounds. A second independent check uses $B(h_1)-B(h_2)=\int_{h_1}^{h_2} A(h)dh$. For a positive exponential mixture $B/A$ is a weighted mean of lengths. A single component requires it to equal the inverse logarithmic slope of $A$. Closely spaced radii make this test ill conditioned.

## What the published scale can exclude

[The smooth-silica study, especially pp. 3–4 and 7](https://doi.org/10.1016/j.jcis.2022.05.004) uses $R=250$ nm and discusses reported normalized long-range forces of 0.1–1 mN/m as resolvable. For an illustrative $\lambda=10$ nm the factor above is $1-(1-e^{-25})/25>0.96$. If that normalized range were the large-radius value **at the same gap and chemistry**, the probe would see roughly 24–240 pN. The exact geometric attenuation cannot by itself turn that slope into the sub-nanometer decays reported on silica. This is a conditional exclusion. The silica versus mica comparison does not hold chemistry fixed.

For an absolute force floor $F_{\min}$ and fitted large-radius prefactor $A_0=2\pi P_0\lambda$, the last detectable gap is
$$
h_{\max}=\lambda\log\!\left(\frac{R A_0[1-(\lambda/R)(1-e^{-R/\lambda})]}{F_{\min}}\right).
$$
A negative value gives no detectable tail. Nondetections should enter as censored observations over the actual accessible gap interval. Excluding them biases the radius trend.

## Crossed equilibrium protocol

Use identical cap fabrication with at least three calibrated radii per coating and a common flat counterface. Repeat the complete radius series for a second coating and, within each coating, at controlled surface potentials. Measure adsorption, roughness and contact-offset distributions independently. In each salt bath lower the approach speed until successive force windows and the retraction agree within error, then check fixed-gap relaxation. Subtract electrostatic instrument drift, hydrodynamic forces and the independently constrained dispersion baseline with propagated uncertainties. Test the radius and gap identities within each chemistry before comparing the reconstructed $A,B$ across chemistries. Failure within a coating after these controls detects a breakdown of the separation-only law, possibly through curvature-dependent charge regulation. It does not identify a unique molecular mechanism.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007938/)

- [Silica AFM measurements](https://doi.org/10.1016/j.jcis.2022.05.004)
- [Underscreening review](https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/a2cb9774-faab-4d2d-8d26-398ad77809d1/content)
