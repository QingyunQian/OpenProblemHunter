# PC-13953 · Joint pointer recovery with a spectrum-only guarantee independent of local dimensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13953) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I construct one factorization and k pointers, with simultaneous bounds on entanglement and pointer spreading for finite-width peaked preparations. For peak leakage η, the optimal worst-site short-time cost lies between 4η²(1−η)²Δ²/k and Δ², where Δ² is a computable least-squares residual of the energy grid. Zero cost is characterized exactly. The returned factorization has fixed pointer probabilities and expected maximum linear entropy at most 2t²Δ².

The input is the Hamiltonian and the dimensions only. I give a finite preparation ensemble, prove the comparison by diagonalizing its second moment, and give both an approximation algorithm and an exact algebraic optimization option. A one-outlier spectrum separates two different choices of dimensions.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Full solution for an explicit choice of joint objective as requested. Stationary pointer distributions are permitted. Arbitrary spectra need not admit a low-cost solution. Recovery may be nonunique and the certified search can be very expensive.

## Sources

[Quantum mereology](https://arxiv.org/abs/2005.12938), [finite-window alternatives](https://arxiv.org/abs/2403.10895), [subsystems from the spectrum](https://arxiv.org/abs/2409.01391), [wave packets](https://arxiv.org/abs/2606.10004) and [interaction benchmark](https://doi.org/10.5281/zenodo.23293219). The new comparison concerns joint peaked dynamical costs and the spectral residual.
