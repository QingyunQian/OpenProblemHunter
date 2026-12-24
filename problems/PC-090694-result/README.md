# PC-90694 · Ballistic propagation to inverse-square times up to logarithms in the two-dimensional Ando model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A metal in two dimensions: prove that the Ando model (square lattice with spin–orbit hopping, symplectic class) has absolutely continuous spectrum at weak disorder](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90694)

**Partial result**. A quantitative weak-disorder transport result for the exact matrix hopping and uniform disorder in the question. The time scale diverges as disorder goes to zero. Absolute continuity at a fixed disorder remains open.

On regular clean energy windows the mean squared difference of the random and clean propagators on any fixed packet is $`O(1/\log(1/W))`$ uniformly for $`|t|\le W^{-2}/\log^2(1/W)`$. A spectrally filtered local excitation consequently travels a distance of that order with probability tending to one.

This rules out uniform dynamical confinement on shorter scales as disorder decreases. The probability assertions are for each deterministic observation time, not simultaneous pathwise estimates for all times.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

## Relation to the scalar weak-disorder theory

Schlag, Shubin and Wolff, *Frequency concentration and localization lengths for the Anderson model at small disorders*, J. Anal. Math. (2002), study scalar lattice eigenfunctions in dimensions one and two. In dimension two their momentum-shell scale is $\lambda^{2-\delta}$. [Chen](https://arxiv.org/abs/math-ph/0305051) obtains a three-dimensional lower localization scale at least of order $\lambda^{-2}/\log(1/\lambda)$ by time-dependent expansions. The [Erdős–Yau weak-coupling limit](https://arxiv.org/abs/math-ph/9901020) identifies kinetic transport at the scattering scale for a continuum random Schrödinger problem.

The argument here retains standard ingredients including momentum conservation at disorder blocks, resolvent regularization, coarea control on regular energies and the unitary residual estimate. Its application is to two dispersive matrix bands in two dimensions with uniform non-Gaussian scalar site disorder. One needs bounds on the spinor products and cumulant partitions for that model. The conclusion is finite-time packet comparison through $W^{-2}/\log^2(1/W)$ on regular windows. This stops short of a kinetic limit and gives no spectral-type conclusion at fixed disorder. These observables differ from eigenfunction concentration, so no improvement of the scalar localization-length estimates is claimed.
