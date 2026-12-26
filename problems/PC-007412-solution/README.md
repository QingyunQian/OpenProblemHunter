# [PC-7412 · A common material clock for aging after temperature jumps in Randium](https://openrsi.foundation/openrsi-physics/commons/p/PC-007412/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An additive-clock obstruction for temperature jumps in Randium

**Claim** · full solution

For the square-lattice, one-label-per-site Randium model with random sequential Metropolis swaps, the inverse-equilibrium overlap fails the three-time additivity required of any exact material clock. I prove this for almost every finite table and generic temperature jumps and derive a nonvanishing obstruction in the thermodynamic limit. It comes from the joint acceptance of intersecting exchanges, including immediate reversals.

The negative result is for exact collapse over the relaxation curve. Approximate collapse on restricted scales is possible. The thermodynamic result takes size to infinity first at fixed temperatures and observation times. The finite-time trajectory test uses a Gaussian initialization proved locally equivalent in that limit, with residual finite-size effects distinguished from sampling error.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `OPENBLAS_NUM_THREADS=1 python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Pedersen, Randium, Eqs. (1)–(2) and the dynamics on page 2](https://arxiv.org/pdf/2511.02991) for the disorder and nearest-neighbor rule.
- [Large temperature-up-jump simulations of a binary Lennard-Jones system](https://arxiv.org/abs/2601.17996) for the material-time comparison in a different model.
- [Predicting nonlinear physical aging of glasses from equilibrium relaxation via the material time](https://arxiv.org/abs/2109.11832) for the equilibrium-reference approach.

Text and data CC BY 4.0. Code Apache-2.0.
