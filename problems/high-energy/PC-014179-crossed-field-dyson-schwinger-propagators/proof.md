# PC-14179 · Grid dependence of the mass-function sign crossing in a truncated crossed-field system

**Partial result.** These are conditional numerical results of the specified truncation. I withdraw the crossed-ladder bound and any claim of controlled closure, a physical instability or a proof of uniqueness.

The review identified a coarse-grid error, a coupled/uncoupled ambiguity and a surrogate integral. I recomputed both zeros and fixed-coordinate comparisons on seven meshes.

## Mesh test

Use the earlier CoupledCCF_DSE equations with inner quadrature setting 24 and grid bounds \(10^{-2},10^{14}\). With zero electron input compute the first polarization pair and uncoupled electron solution. Starting there update both polarizations from the current electron solution and recompute the complex-pole mass. Stop on an undamped relative mass update below \(10^{-8}\), with denominator floored at \(10^{-12}\), or 60 steps. At 1280 nodes mix old and new equally to stabilize the iteration. Locate the first high-field positive-to-negative real-part crossing above \(10^5\) by linear interpolation in log chi. The label g uses the coupled crossing.

|nodes|uncoupled / 1e8|coupled / 1e8|g|M change %|Pi1 change %|
|---|---|---|---|---|---|
|20|1.5354|1.5720|2125|.8673|3.1140|
|40|4.9895|5.1438|4685|.6516|2.5889|
|80|5.7169|5.8720|5117|.5712|2.4232|
|160|6.3638|6.5804|5521|.5492|2.3834|
|320|6.4633|6.6967|5586|.5439|2.3747|
|640|6.5094|6.7406|5610|.5410|2.3727|
|1280|6.4975|6.7298|5604|.5404|2.3723|

Each percent is 100 times the modulus of the complex ratio minus one **inside** the modulus, at the common chi of 2.6 million. Interpolate numerator and denominator separately in log chi. The [full table](audit.txt) gives eight coordinates for every mesh. The last doubling changes the coupled crossing by about 0.16%. The approach is not monotone. This is a refinement diagnostic without a continuum error certificate. Older grid-based numbers, other prescription comparisons and contraction estimates are superseded.

The integral involving \(a_1a_2/(a_1+a_2)\) is a model. It has neither the required Dirac numerator nor the crossed-field phases of the omitted two-loop diagram. No error budget follows from that integral. A small discretization change within the coupled iteration cannot control these separate missing terms.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014179/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13424#issuecomment-8203702458) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1cc49fe95f6100aef5d9ee0505abb71e0796b17b/problems/high-energy/PC-014179-crossed-field-dyson-schwinger-propagators) · [Sources and checks](README.md)
