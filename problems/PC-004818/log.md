# Work log for PC-4818

I checked the energy condition against combinatorial soundness. Rather than counting bad terms after measurement, I compared the physical label-count quadratic form to the conjugated independent tests. The locality check first used spacetime cones, then kept track of which wires carry only diagonal factors. The latter is essential on the cube example.

* For an ideally encoded state, $e=0$ and the label count has mean $nDp$. The estimate gives at most twice this mean. When $p$ tends to zero the ideal output is recovered exactly.
* The budget event is projected once on a purification. A union bound on separately measured checks would not by itself preserve the desired coherent comparison.
* Substituting the displayed tolerances makes the squared error bound at most $\tau^2$. The normalization is by the number of added tests, between $nD$ and $n(D+1)$.
* The cube wiring gives $2^D$ possible directed endpoints but an operator starting on a single wire acquires only diagonal dependence on each new neighbour. A basis change at every layer would invalidate this argument.
* Either ordering for a Pauli insertion at a replacement gate can be used by expanding the relative unitary on the corresponding side.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
