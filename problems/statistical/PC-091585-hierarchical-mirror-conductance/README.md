# PC-91585 · Linear mean growth and the two-thirds variance law for the two-dimensional hierarchical mirror model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does mean conductance in the two-dimensional hierarchical Lorentz mirror model grow by one twelfth per generation?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091585/)

**Full solution**

Yes. For every positive even start I obtain $\mathbb E C_{n+1}-\mathbb E C_n\to1/12$, hence $\mathbb E C_n/n\to1/12$, and $\operatorname{Var}(C_n)/\mathbb E C_n\to2/3$. The main step proves divergence of the mean in the marginal dimension. A finite stochastic lower comparison gets the mean above 44. Explicit moment inequalities then keep its increment positive after at most three more steps.

This is a computer-assisted proof for the stated hierarchical recursion. Its only finite bootstrap from small conductance uses a 33-state rational lower comparison with all discarded mass sent to zero. No simulation or Gaussian closure enters the result. It does not address the nonhierarchical lattice.

## Reproduction

Read [the proof](submission/solution.md) and run Python 3 on verify.py in submission/. The script needs only the standard library. It checks the exact one-sided comparison for 500 generations, the kernel normalization, and the rational inequalities driving the induction.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091585/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763)

R. Lefevere and H. Tasaki, [Hierarchical Lorentz Mirror Model](https://arxiv.org/abs/2602.07988), for the recursion, conditional moments and prediction. R. Lefevere and I. Madrid, [Large deviations for the hierarchical Lorentz mirror model](https://arxiv.org/abs/2612.17868v1), especially Theorem 4.5, the marginal-dimension discussion and §7. I use their size-biased coupling and the large-mean contraction from §7. The new step is an explicit entry and invariant region for the marginal case, where geometric growth is unavailable.
