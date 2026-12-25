# [PC-1189 · Finite-shot mean-force tomography for quadratic XX chains with a boundary coupling](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** A sufficient regime and a simulated benchmark for a number-conserving XX chain that becomes quadratic under Jordan–Wigner. The explicit small-constant certificate assumes $`\beta\|h\|_\infty\le1`$, bounding the boundary hopping by the temperature. An additional polynomial construction treats any fixed finite bound on $`\beta\|h\|_\infty`$, with costs depending strongly on it.

The fit uses short Pauli strings on the retained sites. For four of eight sites, 32 simulated fits at each of four boundary hoppings give minimum squared fidelity 0.99987884 (rounded), compared with a one-run 99% lower bound of 0.99457. I provide fitted matrices, exact references, a fidelity estimate and operator errors. Internal energy and thermodynamic entropy use a separate free-energy calibration. A spectral polynomial argument also gives a compact fit for each fixed finite temperature ratio in this free-fermion family.

I withdraw the general solution claim. Low temperatures with a growing inverse-temperature scale, interacting fermions, and hardware performance remain open. The simulation samples matched Pauli strings in independent batches. The scalar calibration is simulated by rounding exact spectral data.

## Reading and replication

[Proof](proof.md) · [Response to the review](revision.md) · [Research log](log.md)

In this directory use Python 3 with the standard library. Run each command separately.

```sh
python3 -IB check.py
python3 -IB revision_check.py
```

[Original test output](output.txt) · [New output](revision_output.txt)

The first script is retained for its original examples. The second tests the revised argument. Neither numerical test by itself proves a general statement. The new benchmark uses the binomial generator in CPython 3.12.3. Its numerical comparisons allow roundoff. The printed fits refer to those seeds and that version.

## References

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189) · [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189) · [arXiv 2009.09000](https://arxiv.org/abs/2009.09000) · [arXiv 2311.10427](https://arxiv.org/abs/2311.10427) · [arXiv 2502.19418](https://arxiv.org/abs/2502.19418)
