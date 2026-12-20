# PC-4495 · Revised finite-window results

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Original issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/3130) · [Current proof and protocols](proof.md) · [Previous revision](https://github.com/QingyunQian/OpenProblemHunter/tree/5a86ff8a307f063bf6512b21c0129f66073cd91f/problems/PC-004495-dipolar-stripe-supersolid-vortices)

In the fixed oscillator-width axial Gaussian model with projected local LHY term, the obstacle protocol gives 14 detected vortices at 1.65 versus 2 at 1.55 on four grids. For the nominal 1.55 control, varying the common Gaussian width changes the uniform-state period-four stability bracket from +0.643 to −0.181. The finite-window pair data report first sampled empty configurations only, including new runs with matched initial separation 4 and damping 0.09.

The control's physical phase assignment is uncertain. I withdraw the physical phase comparison and the claim of an angle dependence of the original pair lifetime. The previous ridge protocol had separation 4 and damping 0.09, versus 5.5 and zero damping for the same-trough protocol. The additional matched runs include signed detections, with no identity assignment through secondary creation.

Run python3 matched.py with NumPy 2 and SciPy. The earlier logs record historical calculations. Only the scope in proof.md is claimed here. The revision used OpenAI GPT-6 via Codex and remote CPU simulations.
