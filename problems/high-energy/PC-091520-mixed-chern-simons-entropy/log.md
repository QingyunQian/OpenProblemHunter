# Research log for PC-91520

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the single-species thermal kernel against the on-shell mixed free energy. The masses may be coupled, while the two contributions at fixed masses share a holonomy. Pairing the kernels gives a convex function of the squared cosine. I checked the equal-mass gap equation separately for the self-dual theory and estimated both parts of the asymptotic deficit.

## Verification

At u=0 the cosh expansion produces the alternating fourth-power sum. At u=1 the two kernel values are ζ(3) and 3ζ(3)/4. The common C_T normalization therefore gives 7/8 at the free endpoint. In the supersymmetric gap equation the real part of the ratio inside the argument is positive, fixing the arctangent branch. The 1/t singularity of the mass derivative produces the logarithm in the endpoint expansion.

## Scope

Both species share one holonomy. The bound allows different self-consistent thermal masses away from the supersymmetric point. The scalar-normalized factor 7/8 is realized at the free paired endpoint.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091520/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15278)

Herzog and Stergiou, [The Free Scalar as a Thermal Envelope for Three-Dimensional CFTs](https://arxiv.org/pdf/2610.33179), Supplement Eqs. (S54)–(S57), derive the positive thermal kernel and the bounds in the individual single-species theories. Aharony, Giombi, Gur-Ari, Maldacena and Yacoby, [The Thermal Free Energy in Large N Chern-Simons-Matter Theories](https://arxiv.org/pdf/1211.4843), §§6–7, especially Eqs. (7.1)–(7.3), (7.13)–(7.16), give the mixed thermodynamics and self-duality used here. The coupling-dependent paired inequality and analysis of the normalized self-dual curve are the present additions.

## Revision · 2027-01-01 06:10:51 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16546#issuecomment-8262429380)

Attributed the uniform paired bound to the several-flavor result after (S62) and isolated the stronger coupling-dependent and supersymmetric statements.

Leading planar coefficients for a complex fundamental scalar and a Dirac fundamental in the same U(N) Chern–Simons theory on the standard homogeneous thermodynamic saddles. This leaves arbitrary three-dimensional CFTs and finite-N corrections open.
