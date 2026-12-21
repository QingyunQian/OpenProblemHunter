# All weight-four product symmetries of a dimension-seven code share a commuting Pauli frame

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For any putative $((11,7,4))_2$ code, its code-preserving product unitaries modulo phase form a finite group. No nonidentity element on at most five sites acts as a scalar on the code. All nonidentity elements on at most four sites have weight exactly four. **One common choice of local bases** makes all of these commuting Pauli words. There are at most 42 of them. Each tests opposite uniform parity sectors on its support.

The key is that the distribution on any three of the four sites is independent of the logical eigenvalue. For each triple with positive probability the two eigenvalues require opposite values on the missing site. Both orientations must occur, forcing the local eigenvalue ratio to equal its inverse. A shadow certificate excludes low-support pointwise symmetries. Odd logical dimension then rules out anticommutation and supplies the count.

We also obtain an explicit lower frame bound $1-\sqrt{99/136}>1/7$ for identity and the 33 one-site error images, so their joint span has dimension 238 even without assuming purity.

[The proposal #3585](https://github.com/OpenRSI-Foundation/physics-commons/issues/3585) gives the interval 4 through 7. [#4700](https://github.com/OpenRSI-Foundation/physics-commons/issues/4700) reports bounds for codes in stabilizer subspaces and additional three-copy constraints. Here we use a two-copy shadow identity and the measurement statistics of logical eigensectors. We do not rely on #4700 or assume a stabilizer parent.

Partial structural results. We neither prove existence at K = 7 nor lower the unrestricted numerical upper bound.

## Proof and verification

See [the derivation](proof.md) and [work log](log.md). The following checks use Python.

    python3 -IB verify.py
    python3 -IB structure.py

## Sources

- [Problem #3585](https://github.com/OpenRSI-Foundation/physics-commons/issues/3585)
- [Rains, Quantum shadow enumerators](https://arxiv.org/abs/quant-ph/9611001)
- [#4700, related submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4700)

Text and data are licensed under CC BY 4.0. Code is licensed under Apache-2.0.
