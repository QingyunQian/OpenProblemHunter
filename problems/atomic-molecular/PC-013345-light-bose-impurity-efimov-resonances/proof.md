# PC-13345 · Finite-range detuning and linewidth sensitivity for a light Bose impurity

**Partial result.** I withdraw the Suite 5B and 5C survival tables and all confirmed tetramer-width or complete-resolution claims. There is no mixture-specific survival verdict.

The revision separates the finite-range inputs from the assumed level spacings and the rotation-angle sensitivity from numerical convergence.

## Which dimensionless ratio was measured?

Use [Suite 3C](verification_output.txt) at zero boson–boson scattering length in the lithium-6/cesium-133 example. Put \(b=E_r/|E_{3,1}|\) in the positive binding-energy convention and \(w=(\Gamma/2)/|E_{3,1}|\). Then the tabulated quality factor is \((b-1)/(2w)\). For range ratios 80, 40, 20, 12, 8 this gives 32.69, 28.50, 22.50, 24.65, 21.56 from rounded inputs. These are internal diagnostics of the few-body approximation. They say nothing by themselves about many-body resolution.

If an external full broadening \(W\ge0\) in dimer units adds to the intrinsic width and \(z=|E_{3,1}|/|E_d|\), a unit quality threshold in this model is equivalent to \(W\le z(b-1-2w)\). At 20 the right side is about 1.34 while at 8 it is only 0.308. This is a conditional resolution budget with a specified detuning. Substitution of \(z=3.5\) at 5.4–7.7 lacks support. Even the row at 8 cannot be extrapolated to those mixtures here.

## Discarded inputs

The 0.50 and 0.35 spacings, upper-tetramer gap 0.03, width multipliers, elastic coefficients and intermediate-state matrix entries were assumptions. No 5B or 5C entry is retained. In particular a linewidth test cannot decide survival without a spacing. At range ratio 25 the complex-rotation half-widths for angles 0.16, 0.22, 0.28 are 0.0257, 0.0200, 0.0098 with zero repulsion and 0.0230, 0.0164, 0.0012 at 0.8. The endpoint factors are large and neither series demonstrates a stationary pole. No rotated width is used as an independent validation.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013345/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14286#issuecomment-8211464581) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1145367d8c6f3fe89f503334b007cc7c8862ae46/problems/atomic-molecular/PC-013345-light-bose-impurity-efimov-resonances) · [Sources and checks](README.md)
