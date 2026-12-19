# Uniform BQS pressure equivalence on the physical SU(3) lattice Hilbert space

[PC-5329 · Diagnosing hadronic versus partonic degrees of freedom from gauge-invariant thermodynamic observables](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5329) · full solution · [Original thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/3929)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

On the physical lattice Hilbert space of three-flavor QCD, an invertible local relabeling by lifted electric center flux gives integer vertex charges with exactly the same partition function for every uniform BQS source and every temperature. The equal-time baryon twist distinguishes the two assignments by 3/2 times the nonzero triality probability. A slab construction varies the fractional-site statistic at fixed pressure, and a separate susceptibility test specifies when a positive gas interpretation fails.

The earlier three-cell model is now supplemented by an operator proof using the known center Gauss law, an inverse map including multiplicities, the current transformation and an explicit noncommuting check. The equivalence concerns uniform thermodynamic information. It does not replace the microscopic current when local couplings are fixed, identify integer vertices with a free hadron gas or assert a continuum value of the one-site statistic.

[Proof, assumptions and sources](proof.md) · [CPU check](check.py) · [Output](output.txt) · [Development log](log.md) · [Original note](../proof.md)

## Reproduction

Run with Python 3.12 with assertions enabled. The reference environment used NumPy and SciPy with one BLAS thread.

    python3 check.py

Codex assisted with searches, derivation, writing and tests. Text and original data are CC BY 4.0, code Apache-2.0. Third-party measurements and calculations are attributed in the note and retain their underlying terms.
