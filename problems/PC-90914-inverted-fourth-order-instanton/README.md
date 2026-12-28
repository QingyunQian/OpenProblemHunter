# PC-90914 · Inverted-regime fourth-order rates under analytic, saddle and edge hypotheses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90914) · [Proof](proof.md) · [Research log](log.md) · [Original evidence](trace/)

**Partial result.** I give a conditional contour decomposition for regularized fourth-order integrals, including both closing terms, and a corner expansion with an $O(\hbar^2\log(1/\hbar))$ absolute remainder for the reduced rectangle. The rate formulas require analytic continuation and integrable cluster remainders, continued saddles with the stated Morse indices and block signs, $W''(E)>0$ along the energy branch, a positive rectangle exponent with the specified inward derivatives, and uniform bounds on the remaining contour pieces. Under these inputs the fourth-order A and B approximations have relative error $O(\hbar)$. The B coefficient is negative for sufficiently small $\hbar$ when the crossing coupling is nonzero.

Partial result for PC-90914. Smoothness of anharmonic surfaces and non-Condon couplings alone establishes none of the complex-time trace or saddle assumptions. Applicability to general systems in (i) and (ii), including growth, continuation without caustics and control of the other contour domains, remains open. The spin-boson and scattering computations test particular models.

At $\hbar=0.00625$ the maximum Wronskian discrepancy is $4.146045\times10^{-2}$ on 60,801 spatial points. With 121,601 points it is $2.109045\times10^{-2}$, and the weighted $k_{4B}$ changes by $5.539398\times10^{-6}$ relatively at fixed energy quadrature. Non-Condon well amplitudes generally give $O(\hbar)$ relative corrections to the leading closing term. The factor $k_2^{\rm sc}/k_2=1+O(\hbar)$ also limits the relative accuracy of the full B approximation.

## Reproduction

Run `python3 verify_all.py` from this directory with Python 3, NumPy and SciPy. The four finite-model checks include a spatial refinement at fixed energy quadrature. The archived numerical diagonal interpolation is distinct from the analytic edge formula in Section 4. See [verification output](verification_output.txt). The log and trace describe earlier work. The current claims are those in the revised proof.

## References

The starting fourth-order integrals follow [Trenins and Richardson](https://arxiv.org/abs/2202.08874). For the negative product-time construction see [Heller and Richardson](https://arxiv.org/abs/1911.06730). The review identified missing general-case hypotheses and the original accuracy errors. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9132#issuecomment-8106064066).

- https://arxiv.org/abs/2202.08874
- https://doi.org/10.1063/5.0088518
- https://arxiv.org/abs/1911.06730
- https://doi.org/10.1063/1.5137823
- https://arxiv.org/abs/2407.01323
- https://doi.org/10.1063/5.0218653
- https://doi.org/10.1063/5.0279454
