# [PC-1189 · Finite-shot mean-force tomography for quadratic XX chains with a boundary coupling](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** A sufficient regime and a simulated benchmark for a number-conserving XX chain that becomes quadratic under Jordan–Wigner. The explicit small-constant certificate assumes $`\beta\|h\|_\infty\le1`$, bounding the boundary hopping by the temperature. An additional polynomial construction treats any fixed finite bound on $`\beta\|h\|_\infty`$, with costs depending strongly on it.

At $`\beta=1`$ the zero-measurement guess $`K_0=\beta h_S`$ beats the mean fitted fidelity at all four hoppings. At $`\beta=3,t=0.72`$, mean squared-fidelity loss falls from 0.00256215 for the guess to 0.00002655 for the fit. All 32 simulated fits beat it. A boundary correlator separately excludes the guess with a simultaneous 99% error budget. Thermodynamic quantities still require scalar calibration.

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

## Second review

[arXiv:2409.17953](https://arxiv.org/abs/2409.17953), Theorem 5 and supplementary Theorem 21, already provides polynomial single-copy tomography of mixed free-fermionic states, including a single-qubit Pauli variant following Theorem 21. It covers these reduced states at any coupling and temperature. Here the narrower additions are control of the spatial range of the logarithm at bounded temperature ratio, propagation to the mean-force Hamiltonian and calibrated thermodynamic errors, and a comparison against the isolated system.

Run `python3 -IB check.py` under CPython 3.12.3 for all five baseline comparisons. The file `revision_check.py` retains the earlier four-case experiment.
