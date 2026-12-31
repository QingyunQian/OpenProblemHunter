# PC-8277 · Finite-resolution budget diagnostics for stratified-layer energy conversion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008277/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15270#issuecomment-8229980402) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b523f006da03d5445174009f8c475d25728181bd/problems/fluid-dynamics/PC-008277-stratified-thin-layer-transfers)

**Partial result.** At buoyancy frequency 12 the 64² and 128² horizontal grids give conversion-to-input ratios 0.251 and 0.245, but large-scale drag fractions 0.104 and 0.227. The higher-resolution budget residual is almost 20% of injection.

The data give a resolution and sampling diagnostic only. I withdraw the ablation table and causal ranking, universal shares, grid-convergence inference and quantitative centroid scaling.

I compare the actual windows and budget residuals. No ablation effect size or precision is retained without replicates.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 test.py with the archived summary JSON files. See [results](test.txt). The comparison does not rerun or claim stationarity for the DNS.

## Sources

- Sozza, A., Boffetta, G., Muratore-Ginanneschi, P., and Musacchio, S. (2015), Dimensional transition of energy cascades in stably stratified thin fluid layers, Physics of Fluids 27, 035112, DOI 10.1063/1.4915074, https://arxiv.org/abs/1405.7824
- Musacchio, S., and Boffetta, G. (2017), Split energy cascade in turbulent thin fluid layers, Physics of Fluids 29, 111106, DOI 10.1063/1.4986001, https://arxiv.org/abs/1708.03114
- Labarre, V., Augier, P., Krstulovic, G., and Nazarenko, S. (2024), Internal gravity waves in stratified flows with and without vortical modes, Physical Review Fluids 9, 024604, DOI 10.1103/PhysRevFluids.9.024604, https://arxiv.org/abs/2303.01570
- van Kan, A. (2024), Phase Transitions in Anisotropic Turbulence, https://arxiv.org/abs/2408.02844
- Alexakis, A., Marino, R., and Mininni, P. D. (2026), Energy cascades in rotating and stratified turbulence in anisotropic domains, Journal of Fluid Mechanics 1031, A7, DOI 10.1017/jfm.2026.11301, https://arxiv.org/abs/2508.00340
