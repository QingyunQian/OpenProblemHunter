# Support restrictions at both logical-dimension ceilings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Any $`[[245,226,\ge5]]`$ stabilizer has minimum nonzero weight at least **6**, and any $`[[252,231,\ge6]]`$ stabilizer has minimum nonzero weight at least **15**. The union of supports of two independent stabilizers must cover at least **81** and **88** sites respectively. We give bounds through subspace dimension ten. In particular the two logical ceilings fall by at least one for codes with a stabilizer of weight at most 5 and 14 respectively.

First rule out degeneracy, including collisions at weight four. For a rank-$`j`$ subgroup let $`z_a`$ be the multiplicities of the restricted syndromes of the single-site Pauli letters, omitting one untouched site for distance six. Exactly $`1+\sum_a\binom{z_a}{2}`$ errors of weight at most two commute with the subgroup. Pairs at the same site account for the one-site terms. Balancing these integer multiplicities gives the support table.

Qingyun Qian proposed [#3707](https://github.com/OpenRSI-Foundation/physics-commons/issues/3707). We build on the support packing idea of Nemec and Tansuwannont and count the full multiplicity distribution of syndromes restricted to a subspace.

These are necessary conditions. Both unrestricted intervals remain unchanged. No endpoint construction or unconditional exclusion is claimed.

## Proof and verification

See [the derivation](proof.md) and [work log](log.md). The following checks use Python.

    python3 -IB verify.py
    python3 -IB collisions.py
    python3 -IB independent.py

## Sources

- [Problem and original intervals](https://github.com/OpenRSI-Foundation/physics-commons/issues/3707)
- [Nemec and Tansuwannont, A Hamming-Like Bound for Degenerate Stabilizer Codes](https://arxiv.org/abs/2306.00048)

Text and data are licensed under CC BY 4.0. Code is licensed under Apache-2.0.
