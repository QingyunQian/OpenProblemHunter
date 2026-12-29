# PC-1649 · A correlation criterion for polar, nematic and joint closures

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001649/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Two independent questions determine a closure for the measured flow. Does the retained orientation information supply the spectral energy in the measured geometry? Does the omitted moment predict the later retained moments or later flow once the retained history is known? Both tests reduce to orientational correlations under a linear response model, with a conditional-expectation version for nonlinear response.

Run `python3 -B verify.py` with NumPy for synthetic tests of the projection, dynamical memory and spectral slopes. The result is a derived regime criterion. Numerical concentration or gap boundaries need joint orientational statistics and a calibrated velocity response.

## Sources and scope

- [Active Turbulence](https://arxiv.org/abs/2104.02122) for the polar, nematic and momentum-conservation distinctions.
- [Scaling transition of active turbulence from two to three dimensions](https://arxiv.org/pdf/2307.15720), especially the planar spectral convention and Figure 3. The slopes there are discussed separately from the bulk benchmark in the problem.

Text and data CC BY 4.0. Code Apache-2.0.
