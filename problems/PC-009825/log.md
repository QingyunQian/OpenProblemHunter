# Work log for PC-9825

The physical code has local logicals, so ordinary topological-order stability does not apply directly. A rooted forest on each line supplies a local inverse. In the reduced problem the spectral gap is needed only for uniquely pinned systems, with any selection of positive clauses removed.

The Python/NumPy regression checks both canonical Pauli pairings after a nontrivial triangular transformation and diagonalizes all eight sign sectors of a four-marker example. Section 2 proves the comparison for growing systems, independently of the number of negative clauses.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
