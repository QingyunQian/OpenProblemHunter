# PC-8277 · Finite-resolution budget diagnostics for stratified-layer energy conversion

**Partial result.** The data give a resolution and sampling diagnostic only. I withdraw the ablation table and causal ranking, universal shares, grid-convergence inference and quantitative centroid scaling.

I compare the actual windows and budget residuals. No ablation effect size or precision is retained without replicates.

## Quantities

Normalize large-scale horizontal drag, total kinetic-to-potential conversion and the recorded budget residual separately by measured energy input. These are ratios of means. Drag is a sink proxy, not a direct inertial transfer measurement. The last column is the 3D wave contribution divided by the signed total conversion. It need not be a probability.

|case|samples|drag|conversion|residual|wave share|
|---|---:|---:|---:|---:|---:|
|4|51|.28133|.09547|.03630|.70768|
|8|51|.20378|.18895|−.02442|.87216|
|12|51|.10392|.25132|−.06902|.92772|
|16|51|.07226|.22248|−.04772|.96550|
|24|51|.07727|.18543|−.04788|1.00134|
|8 RK4|30|.14994|.22516|−.10728|.85998|
|12 fine|9|.22671|.24540|−.19988|.90585|

At 8, RK2 averages over [7,22] and RK4 over [7,18]. The drag difference .05385 and conversion difference .03621 cannot be attributed to time integration alone. The samples are correlated and different averaging windows and residuals confound the test. At 12 the fine run averages over [4.5,9.5]. Even the 2D vortical share of peak forward potential-energy flux changes from about .91 to .49 as noted in review. Close gross conversion estimates cannot validate a transfer decomposition.

## Interpretation

The former centroid prediction ranges from about 7.3 to 1.0 versus 11.9 to 3.1 for buoyancy frequencies 4 to 24. This is at most a trend. The old percentage ranges fail across the full sweep, including 0, 2 or 16. A vertically sheared horizontal velocity U can supply energy to waves through a term proportional to the integral of the wave velocity dotted with the advection of U by the remaining flow. The vertical advecting component couples directly to the height derivative of U. Incompressibility and periodicity give antisymmetry under interchange of donor and recipient by integration by parts. They do not set either individual transfer to zero.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008277/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15270#issuecomment-8229980402) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b523f006da03d5445174009f8c475d25728181bd/problems/fluid-dynamics/PC-008277-stratified-thin-layer-transfers) · [Sources and checks](README.md)
