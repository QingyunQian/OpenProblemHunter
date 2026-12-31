# PC-91517 · The n log log E lower bound holds even for centered pure Gaussian states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does adaptive Gaussian tomography require a factor of the mode count in its energy cost?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091517/)

**Full solution**

Yes, even restricting the unknown input to centered pure states. With $B=\log\log E$, for every fixed $0<\epsilon<1$ the liminf of $N_\epsilon/(nB)$ is at least $1/\log 4$. In fact below any strictly smaller positive coefficient the average success probability tends to zero under an explicit pure-state prior. This holds already for $n,B\to\infty$ with $\log\log(n+3)=o(B)$, and covers adaptive joint Gaussian measurements, arbitrary batch sizes and stopping.

This resolves the pure-input question left open in #15635. My proof controls two families of projections of the latent position samples, then pays for their random conditioning by a fractional moment. No Gaussian assumption on the estimate is needed. Optimality of the numerical coefficient is open.

## Reproduction

The proof is in [solution.md](submission/solution.md). Run `python3 verify.py` and `python3 sharpen.py` inside submission/ with SymPy for exact algebraic tests. These include noncommuting joint seeds, the latent variable divergence, projection inequalities and recurrence exponents. The last block-packing test in verify.py concerns the initial draft. The start-index grouping of the final proof and the Gram estimate are checked in sharpen.py. They are auxiliary checks. No statistical simulation or finite sample extrapolation is used.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091517/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15275)

[S. Chen, W. Gong, Q. Ye and Z. Zhang, The log log jam in Gaussian state tomography, arXiv:2607.12983v1](https://arxiv.org/pdf/2607.12983v1), §3 (many-mode question), §4 (covariance and joint seed conventions), §§5–6 (adaptive information control and the one-mode lower bound). The argument here uses the Gaussian measurement model and proves its own history estimates.
