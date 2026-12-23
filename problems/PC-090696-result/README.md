# PC-90696 · The full subadditive Bogoliubov upper bound after the thermodynamic limit, including Gaussians

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bogoliubov's excitation spectrum of the Bose gas with the thermodynamic limit taken first: prove Conjecture 1.2 of Cornean, Dereziński and Ziń](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90696)

**Partial result**. The upper half of milestone 4, including momenta where splitting strictly lowers the one-mode energy. I assume an even nonnegative Schwartz interaction with strictly positive Fourier transform. This includes Gaussian interactions, without a rotational symmetry assumption.

For every such potential, density parameter and total momentum, the limsup of the exact thermodynamic infimum in the weak-coupling scaling is at most the subadditive Bogoliubov hull. The proof localizes the third-moment estimate to obtain simultaneous lower bounds for density-mode packet norms, then takes products in a common momentum-invariant cutoff.

The lower half, even positivity at a fixed nonzero momentum after taking the limits, is not addressed. All packet widths and the number of factors are held fixed through the volume limit.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
