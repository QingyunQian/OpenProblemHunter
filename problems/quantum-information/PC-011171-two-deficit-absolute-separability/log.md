# Work log for PC-11171

I extended the filter argument by imposing the orthonormal-frame constraint as a linear compression and finding a rank-one operator in its kernel. The two Hermitian parts give the common variance required for the separable remainder.

Run `python3 verify.py`. Exact tests cover 12 filter isometries, three recombinations, the boundary and negative partial-transpose minors. The general reduction uses the product-vector dimension bound.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
