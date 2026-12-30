# PC-15724 · A two-term geometric exclusion law and limits of the four-body barrier evidence

**Partial result.** This establishes a short-distance geometric effect, without a converged universal barrier, Efimov tetramer assignment, tunnelling probability or shielding result. The earlier claims of these properties are withdrawn.

The review identified artificial inner walls and inconsistent summaries. The revision goes one term beyond the leading pair count and audits only reproducible potential rows.

## Geometric result

Use \(R_A^2=(2/A)\sum_{i<j}r_{ij}^2\), with three-dimensional Jacobi blocks scaled so the first can be any chosen pair displacement. The uniform angular measure is the law of a normalized isotropic Gaussian in \(3(A-1)\) dimensions. Thus \(r_{ij}^2/R_A^2\) is beta with parameters \(3/2,b=3(A-2)/2\). Expanding the integral to \(\epsilon^2\) gives a single-pair probability
\[
\frac{2\epsilon^3}{3\,{\rm B}(3/2,b)}
\left(1-\frac{3(b-1)}5\epsilon^2+O(\epsilon^4)\right).
\]
For four particles any two distinct pair differences are independent linear forms in the sense of rank, including when they share an atom. Together they have rank six. On the eight-sphere the six-coordinate marginal has density proportional to \((1-|x|^2)^{1/2}\) on the unit ball, by the same Gaussian argument. The nonorthogonal change to the two difference vectors has fixed nonsingular Jacobian, so each pairwise intersection is \(O(\epsilon^6)\). The first two Bonferroni bounds now give the stated result after multiplying by six. For three particles any two small differences force the third small by the triangle inequality and conflict with fixed unit radius for sufficiently small ε. The corresponding leading coefficient is \(16/\pi\). This concerns angular volume, without a dynamical wave-function weight.

## Numerical corrections

In [Test 4](verification_output.txt) at unitarity the printed W at radius 3 is +4.43 for Core-vdW n=2 and −0.50 for Soft-cm n=3. The latter stays negative at every sampled radius 2.6 through 4.2, while its separate finite-scattering-length row at −5 gives +2.41 at radius 3. Flat-vdW n=3 goes from +0.19 at 2.8 to +2.18 at 3.0, a nonmonotonic sequence. Neither the Core n=2 finite-length extrapolation, a Soft n=2 diagonal term of 3.03, nor a converged 3.02 radius is retained. The old record and pass labels are superseded.

The radial grid excluded radii below 2.8 and 2.2 in the two highlighted models. A small mass inside radius 3 on those domains does not measure transmission into excluded radii. No absorbing-boundary calculation is supplied. Channel tracking, radial differentiation and the basis would all have to converge, with thresholds separately resolved, before a barrier could be assigned to a particular state.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015724/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14137#issuecomment-8209737218) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/458cb88b7c7a7a8684baa5c06aa707278b2bf5a2/problems/atomic-molecular/PC-015724-four-body-vdw-barrier) · [Sources and checks](README.md)
