# PC-10940 · Born selection from reversible trace contacts with a conserved total matrix charge

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10940) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

A repeated-interaction trace Hamiltonian samples the active matrix charge with compensating spectator pairs. Exact finite-step branch actions are martingales and converge to a vertex with the prescribed squared-amplitude probabilities. The weak-contact limit gives normalized diffusive reduction.

Whole specified-model existence question. The canonical sample-and-transfer contact fixes the response. A live-action contact with the same projected charge preparation produces a different drift.

This is an engineered action-angle model with fresh carriers, memory and a preferred branch basis. Only subsystem charge fluctuates. It does not derive generic equilibrium behavior or the emergence of Hilbert space.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3 and NumPy, plus analytic convergence proofs.

## References

[Adler](https://arxiv.org/abs/hep-th/0206120), [coarse graining](https://arxiv.org/abs/2305.06706), [effective response condition](https://zenodo.org/records/23656159), [record selection](https://arxiv.org/abs/2610.10569).
