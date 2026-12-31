# PC-91526 · Sharp minimum at stabilizer rank two and a quantitative unrestricted neighborhood

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the four-qubit spike state a global maximizer of order-two stabilizer Rényi entropy?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091526/)

**Partial result**

The proposed value is the exact minimum among states of stabilizer rank at most two, with equality precisely on the Clifford orbit of the spike and its conjugate. In any projective direction from a minimizing ray, at angle $\arctan t$ with $0\le t\le1/50$, the fourth moment increases by at least $t^2/[12(1+t^2)^4]$.

Any strict counterexample must have stabilizer rank at least three and squared fidelity below 2500/2501 with every minimizing spike in the indicated orbits. The global inequality on that remaining region is open.

## Reproduction

Run `python verify.py` in `submission/` using SymPy (tested with Python 3.12). All proof checks use rational or polynomial arithmetic. The NumPy experiment in the research record is exploratory.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091526/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15290)

[Ye, spike-family calculation](https://github.com/LingyeNBird/multi-qubit-mub-nonexistence/blob/main/paper/main.tex) · [Ye, unrestricted bound and open gap](https://github.com/LingyeNBird/four-qubit-contextuality-magic/blob/main/paper/main.tex) · [E28](https://openquantumproblems.com/p/E28)
