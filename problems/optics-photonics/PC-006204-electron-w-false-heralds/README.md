# PC-6204 · False-ground tolerance and rate cost for free-electron W-state heralding

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Heralded generation of energy-sideband-entangled multipartite free-electron W states from localized atomic two-level systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-006204/)

**Partial result**

At the ideal rate optimum, false-ground to true-ground readout probability must scale as $N^{-2}$ or smaller for the W witness, with asymptotic threshold constant one for perfect coherence. Reoptimizing for tolerance permits $N^{-3/2}$ with threshold constant $1/2$, at a true yield $\exp[-(1+o(1))\sqrt N]$. I give an exact joint criterion for phase and amplitude disorder and a witness that includes false heralds.

The exact expression assumes iid arms and the specified diagonal readout. Additional interactions enter a sufficient trace-norm budget. Synchronization, readout and the electron witness have not been demonstrated here.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006204/)

[1] Ran et al., [Heralded Generation of Multipartite Free-Electron W-State Entanglement](https://arxiv.org/abs/2605.17802), especially the local arm dynamics, weighted resources and detuning analysis.

## Prior work on this problem

Ran et al. [1] give the ideal herald law, including weighted and detuned examples. The added calculation includes fluctuating amplitudes and misclassified residual emitters and optimizes the resulting tolerance. No earlier Commons solution was located.
