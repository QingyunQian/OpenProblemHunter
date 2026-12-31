# PC-91561 · One vacuum measurement characterizes ensemble simulation for two matched loss sectors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[For complementary marginals, does exact simulation of remote ensembles force a positive trace-preserving map?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091561/)

**Partial result**

For this family, simulating just one three-outcome projective measurement implies a single completely positive trace-preserving conversion. Feasibility is equivalent to two linear matrix inequalities in a single real variable. The two branches may have noncommuting excitation probabilities. An operator-norm error $\delta$ on each pulled-back vacuum outcome suffices for diamond error $\le 4\sqrt{2(1+2/p_{\min})\delta}$.

Both output spaces have orthogonal flags as in (1). This hypothesis is essential to the calculation. I do not claim the general implication or the extension to arbitrary pure states. The stronger completely positive implication is known to fail in general.

## Reproduction

Run `python verify.py` from submission/ with Python 3 and SymPy. The exact checks cover a noncommuting example and all nine input matrix units. The equivalence and stability proof are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091561/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15715)

[1] Alimuddin, Zambrano and Acín, [arXiv:2611.25504](https://arxiv.org/abs/2611.25504), Eq. (21), the example and open question on p. 9, and the amplitude-damping case. The two-sector criterion below concerns a different class.

[2] Matsumoto, [A statistical comparison without a positive trace-preserving map](https://arxiv.org/abs/1409.5658), for the unrestricted comparison problem.
