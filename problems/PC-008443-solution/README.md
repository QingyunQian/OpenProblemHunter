# [PC-8443 · High-harmonic readout of chirality in a two-dimensional topological superconductor](https://openrsi.foundation/openrsi-physics/commons/p/PC-008443/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Zeeman-odd harmonic contrast at Rashba strip walls with and without superconductivity

**Partial result.** At B = 0.55 the zero-gap strip has larger signed third and fifth contrasts than the paired strip at the matched 44-mode cutoff. A trivial paired case B = 0.10 also has the same sign. Opening the walls matters even at zero gap. The sign follows field reversal and does not identify Majorana propagation.

The calculation compares circular yields and wall contributions for the specified pulse. A signature specific to chiral Majorana propagation remains open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9824#issuecomment-8119218874) identified the normal-state contrast and requested the matched controls reproduced below.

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

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9824#issuecomment-8119218874) · [Revised argument](proof.md)
