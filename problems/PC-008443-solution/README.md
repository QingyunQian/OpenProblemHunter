# [PC-8443 · High-harmonic readout of chirality in a two-dimensional topological superconductor](https://openrsi.foundation/openrsi-physics/commons/p/PC-008443/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Continuum Rashba strip harmonics, reversal of chirality and the wall contribution

**Claim** · full solution

A fixed-parameter spacing scan invalidates my earlier coarse-lattice inference. Direct hard-wall continuum propagation for the specified finite Rashba sheet gives equal-fluence circular to x-linear ratios about 0.0028 and 0.00066 at the third harmonic and 0.0053 and 0.00082 at the fifth, with the helicities interchanged by reversing edge propagation via the Zeeman field. Relative to a matched finite torus, opening the walls accounts for about 91% and 99% of the signed differences, respectively, including interference.

I withdraw the coarse-grid enhancement and bulk-dominance claims. The boundary subtraction includes changes to extended states. The initially occupied subgap contribution is tested separately at both momentum signs. Direction requires calibration, with no universal helicity sign or identification with Majorana emission alone. Rigid-gap finite-pulse BdG model, with explicit time, size and spectral cutoff checks.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` with Python 3.12, NumPy 2.2.6, SciPy 1.15.3 and g++ (C++17), one BLAS thread. It checks the stored complex Fourier amplitudes, recomputes all three polarizations of the first continuum strip mesh, and checks equilibrium and a lattice step. See [output.txt](output.txt).

To regenerate the larger arrays in a fresh copy run each of `mesh.py`, `sine.py`, `flat.py`, `radial.py`, `more.py` and `paired.py` with `python3 -IB FILE 0 1` in place of `FILE` using the script name. Then pack the respective data with

```sh
python3 -IB mesh.py --pack 1 20
python3 -IB sine.py --pack 1 10
python3 -IB flat.py --pack 1
python3 -IB radial.py --pack 1
python3 -IB more.py --pack 1
python3 -IB paired.py --pack
```

For parallel generation use worker index and count in place of `0 1`, and the same count in the first numeric pack argument (the last program packs by case). Roundoff from summing different partitions may affect final digits. The second channel in `sine.npz` stores the positive-momentum diagnostic only. Use `paired.npz` for the two-sided subgap current.

## Sources

[Baldelli et al.](https://arxiv.org/abs/2202.03547) treat Majorana strong-field signatures in one dimension. [He, Tanaka and Nagaosa](https://arxiv.org/abs/2106.05246) treat linear local edge optics. [Lysne et al.](https://arxiv.org/abs/2005.14293) analyze spin-orbit harmonic selection rules. The occupied-band check uses [Fukui, Hatsugai and Suzuki](https://arxiv.org/abs/cond-mat/0503172).

Text and data CC BY 4.0. Code Apache-2.0.
