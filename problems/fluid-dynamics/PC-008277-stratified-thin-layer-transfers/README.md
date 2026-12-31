# PC-8277 · Equal wave feeding at each mode and an explicit scale of buoyancy conversion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008277/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15270#issuecomment-8241590397) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/955b498261ccac0d2b518886e18f73b03d96b3ae/problems/fluid-dynamics/PC-008277-stratified-thin-layer-transfers)

**Partial result.** For periodic Boussinesq flow, the two cross-advections of the vertically averaged horizontal velocity and the vertically varying toroidal velocity give identical poloidal forcing at every output mode. Their joint contribution to the wave kinetic budget is twice either signed term. A two-cosine initial state gives strictly positive conversion at order t³ on the horizontal shell √(a²+d²) and vertical wavenumbers ±c. A separate scalar example realizes a nonzero horizontal potential-energy transfer by the mean at fixed vertical wavenumber.

Exact transfer identities, shell budgets and short-time solutions. No claim of stationary channel dominance, universal ratios, numerical convergence or an explanation of the full turbulent crossover.

The previous revision retained only a numerical resolution warning. Here I prove the mean-flow identities, distinguish advection from donation, and give the mode coefficient, a nonzero conversion example and independent rational Fourier checks. The under-resolved DNS is not used to infer these results.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify_all.py from this directory. It runs [modes.py](modes.py) using fractions.Fraction. [Expected output](verification_output.txt). The older test.py and archived data concern the earlier sampling diagnostic only.

## Sources

- Sozza, A., Boffetta, G., Muratore-Ginanneschi, P., and Musacchio, S. (2015), Dimensional transition of energy cascades in stably stratified thin fluid layers, Physics of Fluids 27, 035112, DOI 10.1063/1.4915074, https://arxiv.org/abs/1405.7824
- Musacchio, S., and Boffetta, G. (2017), Split energy cascade in turbulent thin fluid layers, Physics of Fluids 29, 111106, DOI 10.1063/1.4986001, https://arxiv.org/abs/1708.03114
- Labarre, V., Augier, P., Krstulovic, G., and Nazarenko, S. (2024), Internal gravity waves in stratified flows with and without vortical modes, Physical Review Fluids 9, 024604, DOI 10.1103/PhysRevFluids.9.024604, https://arxiv.org/abs/2303.01570
- van Kan, A. (2024), Phase Transitions in Anisotropic Turbulence, https://arxiv.org/abs/2408.02844
- Alexakis, A., Marino, R., and Mininni, P. D. (2026), Energy cascades in rotating and stratified turbulence in anisotropic domains, Journal of Fluid Mechanics 1031, A7, DOI 10.1017/jfm.2026.11301, https://arxiv.org/abs/2508.00340
