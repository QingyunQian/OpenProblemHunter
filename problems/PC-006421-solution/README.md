# [PC-6421 · Finite-time efficiency bound for quantum engines with interacting continuum reservoirs](https://openrsi.foundation/openrsi-physics/commons/p/PC-006421/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A volume-uniform Carnot gap for an interacting canonical continuum Fermi gas

**Claim** · full solution

For the one-dimensional fermion test case I obtain a positive volume-independent efficiency gap at fixed time and exchanged heats. An insertion and removal estimate proves the required thermal high-momentum bounds for the interacting canonical ensemble. A bounded energy witness of norm O(R²) captures the cold heat up to O((1+τ) exp(Cτ)/R²), giving the explicit tradeoff in Eq. (1).

This is a bound for a periodic one-dimensional spinless Fermi gas with smooth, even, nonnegative finite-range repulsion at any fixed temperature and density, and bounded number-preserving smooth local contacts as specified in Sec. 1. It uses a product preparation. It does not assert a bound for singular contacts or all particle statistics. The continuum proof uses no finite mode cutoff on the dynamics.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy 2.2.6. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Shiraishi and Tajima](https://arxiv.org/abs/1701.01914) for the engine setup and the lattice tradeoff.
- [Lemm, Lu and Singh](https://arxiv.org/pdf/2611.11655) for the isolated continuum gas, the localization isometry, Propositions 2.6 and 2.8, Lemma 6.8 and the construction near Eq. (6.47).

Text and data CC BY 4.0. Code Apache-2.0.
