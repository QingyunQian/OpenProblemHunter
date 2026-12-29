# PC-14861 · Marked-edge tests for first-hit Metropolis bicolouring and a binary sweep variant

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14861) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12104#issuecomment-8175697920) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c70fcebc66f78a294fc71a23d8cdfbce1569296d/problems/statistical/PC-014861-bicoloring-edges)

**Partial result.** A marked final component obstructs equilibrium in the singleton-weight family for binary first-feasible Metropolis attempts, k ≥ 4, where success tends to one. The corrected k=4, j=1 excess is 31/2484. A separate isolated-edge calculation covers binary heat-bath sweeps with replacement for k ≥ 6.

The continuous-colouring source tests after heat-bath Monte Carlo sweeps. Its solver, unmarked marginal equilibrium, the insertion-time divergence and the proposed threshold matching from bulk statistics remain unresolved.

## Revision

Corrected the shared flip to k−1−j, included its acceptance deficit, and distinguished single-attempt from sweep testing.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). Rational killed-chain solutions for k from 4 through 12 are checked against every individual forbidden old-spin pattern. The sweep probabilities are independently normalized.

## Sources

[Biased thermodynamics can explain the behaviour of smart optimization algorithms that work above the dynamical threshold](https://arxiv.org/abs/2303.14879) · [Biased landscapes for random Constraint Satisfaction Problems](https://arxiv.org/abs/1811.01680) · [Interacting Copies of Random Constraint Satisfaction Problems](https://arxiv.org/abs/2504.15158) · [Biased thermodynamics can explain the behaviour of smart optimization algorithms that work above the dynamical threshold](https://iris.uniroma1.it/handle/11573/1760587) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/statistical/PC-014861-bicoloring-edges/sources.md)
