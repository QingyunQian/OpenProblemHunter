# Square-root distance after compression of cell parities

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Partial result for [PC-90155](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90155). Suppose the pure check weights are at most four and $k>0$. Use disjoint blocks of $r\ge3$ cells of one or two sites. Within a block every pair of cells has union an X stabilizer. Replace two-site cells by their parities and delete singleton cells. If the projected X space has generators lifted from weight-at-most-four X stabilizers and intersecting pairwise in at most one projected site, then $d^2=O(n)$. The Z overlaps are arbitrary. The X and Z roles can be exchanged.

1. [Compression](proof.md) proves rank and distance control, constructs the Z list and first treats preimages meeting each three-pair block at most once.
2. [Path theorem](connector-paths.md) handles the resulting five-site rows, including arbitrarily long stretches of them. The proof uses [#12410](https://github.com/OpenRSI-Foundation/physics-commons/issues/12410) and [Zhang and Cui, #2425](https://github.com/OpenRSI-Foundation/physics-commons/issues/2425).
3. [Extension](extension.md) drops the single-intersection requirement on preimages in step 1 and includes a Pauli corollary using CSS doubling. This is the strongest version.
4. [Examples](family.md) separate the original and projected hypotheses in both orientations. Every short pure generating list in either orientation has linearly many forced repeated intersections in these connected examples.

Run `python3 -IB -Werror connectors.py` and `python3 -IB -Werror family.py` with Python 3.10 or later on a remote CPU. See [word and cycle checks](connectors.txt) and [family checks](family.txt). The asymptotic argument is analytical. General Pauli codes and cases for which neither projected family has the stated structure remain open here.

[Work log](log.md) · [Selected dated records](trace/README.md)
