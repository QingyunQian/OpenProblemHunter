# PC-90155 · Overlapping systems of pair stabilizers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** For a weight-four CSS code with $k>0$, perform the optional one- and two-site X reduction in [§1](proof.md). Group all pairs of sites of equal nonzero Z evaluation sum, allowing one formal zero point. Choose directions with at least three pairs. Arbitrarily many one-site overlaps are allowed. If the graph joining chosen supports that share at least two physical sites has maximum degree one, the square-root distance bound follows whenever the X parity projection onto connected components admits a linear generating family of images of short X stabilizers. The proof also gives a version using the patterns actually present in Z checks.

The [simultaneous contraction](proof.md) preserves the logical dimension. The [three-row calculation](triples.md) bounds the largest new check by six and gives pivots to return to weight four. This reduces to the disjoint theorem of [#12726](https://github.com/OpenRSI-Foundation/physics-commons/issues/12726), including its strengthened treatment of the remaining five-site checks. The [connected examples](family.md) have $k=1$, $d=L$ and no disjoint choice on either original side.

The general existence of these projections and the unrestricted Pauli question remain open. This argument relies on the mathematical proof in the cited earlier submission.

## Checks

Run `python3 -IB -Werror check.py` and `python3 -IB -Werror family.py` with Python 3.12. The [local enumeration](check.py) checks all two-direction shapes with three patterns and all its listed triples, giving [these counts](checked.txt). The [family test](family.py) checks commutation, connectivity, ranks, projections and logical representatives up to 8,695 sites. It also enumerates every short commuting support on the two smallest patches by equal-syndrome joins. The Boolean field in [the output](family.txt) indicates whether that additional exhaustive test ran. These are diagnostics for the proof.

[Work log](log.md) · [Selected dated records](trace/README.md)
