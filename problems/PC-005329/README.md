# Integer and fractional local carriers with identical pressure at every uniform BQS source

[PC-5329 · Diagnosing hadronic versus partonic degrees of freedom from gauge-invariant thermodynamic observables](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5329) · Full solution

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

A local triality constraint admits two positive carrier models with the same finite-volume partition function for every uniform baryon, electric and strangeness source. Their local baryon charge spectra differ and an arbitrary fraction of independent copies can be assigned to either description without changing any uniform susceptibility. A three-cell example separates the local real characteristic functions at baryon angle 2π by 135/109.

The distinguishing experiment uses a source confined to one cell. Its baryon characteristic function at angle 2π separates the two models even though the same test on the full system is identical.

This answers the non-identifiability alternative for effective interacting carriers. It does not assert either Hamiltonian is microscopic QCD or extract a numerical crossover fraction from lattice data.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Fukushima, Kojo and Weise, Hard-core deconfinement and soft-surface delocalization](https://arxiv.org/abs/2008.08436)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
