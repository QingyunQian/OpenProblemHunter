# [PC-5527 · Finite-size-to-bulk crossover of the electric-dipole approximation in extended solids under oblique illumination](https://openrsi.foundation/openrsi-physics/commons/p/PC-005527/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A carrier-phase term survives the bulk limit of a tilted electronic chain

**Claim** · full solution

I solve the open-chain crossover for coupled bound electrons with the full position-dependent multipolar drive. The absorbed energy per cell tends to a phase-averaged spectral term. Compared with the dipole pulse at the center this leaves a carrier interference error plus a dispersion correction quadratic in the projected microscopic phase step. At a/λ = 1/60 the chosen short pulse gives a −43.51% bulk error, while a longer pulse gives +1.20%. I derive the finite-size boundary correction and give a locality criterion for a wider class of Hamiltonians.

The exact example uses transverse bound electrons with intercell coupling, fixed nuclei, and the simultaneous temporal envelope in the question. A phase-insensitive uniform response recovers microscopic control. No universal percentage or power is assigned to arbitrary electronic spectra.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Light–matter interactions beyond the electric dipole approximation](https://arxiv.org/abs/2603.10271) for the finite-system question. [Nachtergaele, Sims and Young](https://arxiv.org/abs/1810.02428), Theorem 3.1, for the time-dependent locality bound in the extension.

Text and data CC BY 4.0. Code Apache-2.0.
