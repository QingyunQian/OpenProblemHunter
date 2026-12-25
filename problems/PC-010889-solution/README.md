# [PC-10889 · Hua–Pickrell point intensity for complex impurity parameter](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10889)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Intensity via a harmonic phase primitive for all complex impurity parameters

**Full solution.** For every β > 0 and Re δ > −1/2, the intensity is the expectation of the normalized circular Jacobi weight at the entrance phase. The complex Fourier series after averaging converges absolutely off zero. The proof covers the divergent and jump cases, including separate limits at zero.

The proof is analytic. The value of a density at a jump is specified by the symmetric interval derivative. The two one-sided derivatives differ there. Numerical checks only test conventions and special cases.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy and SciPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

- Li and Valkó, [Operator level limit of the circular Jacobi β-ensemble](https://arxiv.org/abs/2108.11039), (26), (75) and the proof of Theorem 18.
- Qu and Valkó, [On the pair correlation function of the Sine β process](https://arxiv.org/abs/2509.15446), Theorem 11 and Problem 2.
- Hörmander, [Hypoelliptic second order differential equations](https://doi.org/10.1007/BF02392081), Theorem 1.1.

Text and data CC BY 4.0. Code Apache-2.0.
