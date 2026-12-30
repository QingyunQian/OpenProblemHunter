# PC-5677 · Edge and corner Hopf thresholds in ten triangular-crystal slices

**Partial result.** I withdraw the corner-selection theorem, the three-star formula as an onset prediction, the analytical monotonicity and phonon interpretations and the universal exclusion of equilibrium descriptions.

The revision evaluates the two symmetry points separately with the original reciprocal-lattice operator. It does not infer the global minimum from one symmetry point.

## Calculation

For a triangular cell of area \(A=\pi/\phi\), let \(p=q+G,\ g_p=|p|^2+\alpha,\ h_0=\sum_G |G|^2e^{-|G|^2}/(2Ag_G)\). The earlier dispersion operator is \(h_0 I-\sum_G pp^Te^{-|p|^2}/[A(\lambda+g_p)]\). At \(q=b_1/2\) the little-group reflection separates polarizations. At \(q=(2b_1+b_2)/3\) rotation makes the symmetric tensor scalar. For either invariant polarization e define \(w_p=(e\cdot p)^2 e^{-|p|^2}/(Ag_p)\). The equation \(\lambda=M D_e(\lambda)\) at nonzero imaginary \(\lambda=i\omega\) gives
\[
\sum_p w_p\frac{\omega^2}{g_p^2+\omega^2}=\sum_p w_p-h_0,\quad
M^{-1}=\sum_p\frac{w_p g_p}{g_p^2+\omega^2}.
\]
The first left side is strictly increasing in squared frequency. A positive root exists exactly when the right side is positive, since \(h_0>0\). Bisection and the second relation give the threshold for each branch. Take the smaller positive one. Away from these symmetry points the polarization can depend on frequency, so the same scalar shortcut is not assumed globally.

|loss|density|edge|corner|
|---|---|---|---|
|0.10|0.1068|31.003|40.788|
|0.10|0.1357|41.323|55.635|
|0.10|0.1714|61.992|84.630|
|0.10|0.2123|103.285|141.550|
|0.10|0.2645|206.661|281.914|
|0.02|0.1246|30.262|42.070|
|0.50|0.2255|196.256|248.445|
|2.00|0.2700|897.533|1024.789|
|0.02|0.1829|62.030|87.286|
|0.50|0.1643|103.371|128.127|

At the highlighted point the archived corner approximation gives about 70.46, distinct from both. Nothing in the table excludes a different minimum, as reported at density 0.35. At the lowest drive the edge frequency 0.599 times 62.97 gives 37.7, outside the former range 10–21.

The 1024-particle defect-free runs near 0.162–0.166 and the 51.6 ratio concerned perturbed-lattice starts only. Random preparations at 0.161 and 0.165 still had defect fractions around 0.07–0.08 by time 640. The single equilibrium test at 0.156 lacks density matching. These comparisons cannot establish absence of any equilibrium mapping.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005677/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14251#issuecomment-8211022765) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5acd9a32a38489c3f51c1bd0940dd79f5a17b293/problems/soft-matter/PC-005677-marangoni-surfers-hexatic-ordering) · [Sources and checks](README.md)
