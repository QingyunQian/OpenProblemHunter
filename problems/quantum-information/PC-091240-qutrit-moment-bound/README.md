# Strict local optimality of the qutrit MUB triple for arbitrary POVMs and an analytic 0.698883 upper bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-91240](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91240) · partial result

Writing a > 1 for the root a³−a = 2/9, I prove p < (1+a)/3 < 0.698883 without restricting the measurements. A separate exact Hessian and polar-decomposition argument shows that the proposed MUB code is strictly locally optimal modulo simultaneous conjugation, including nonprojective perturbations.

The covariance estimate supplies a global analytic bound and a necessary purity condition for a better code. An exact ten-dimensional negative second variation controls the projective slice. Splitting an effect incurs a first-order cost.

The remaining gap to the achieved score is less than 0.001737. A distant better code is not excluded. This improves the general analytic bound in the proposal without claiming to outperform all numerical relaxations.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Also run `python3 -I verify_hessian.py` for the exact Hessian and gradient identities. Both scripts use the standard library.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.


The corrected test sums d(e−2d/3) over 27 strings at each mixture. The two pair contributions cancel the corresponding variance. Retaining the one-site deficit in the mean cubic moment sharpens the necessary purity condition to U < 0.02091.
