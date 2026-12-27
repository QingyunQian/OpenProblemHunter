# Independent checks and limitations

* For an ideally encoded state, $e=0$ and the label count has mean $nDp$. The estimate gives at most twice this mean. When $p$ tends to zero the ideal output is recovered exactly.
* The budget event is projected once on a purification. A union bound on separately measured checks would not by itself preserve the desired coherent comparison.
* Substituting the displayed tolerances makes the squared error bound at most $\tau^2$. The normalization is by the number of added tests, between $nD$ and $n(D+1)$.
* The cube wiring gives $2^D$ possible directed endpoints but an operator starting on a single wire acquires only diagonal dependence on each new neighbour. A basis change at every layer would invalidate this argument.
* Either ordering for a Pauli insertion at a replacement gate can be used by expanding the relative unitary on the corresponding side.

The terms are given by circuits on their supports. General noncommuting circuits can have large supports. A separate gate-substitution variant guarantees membership in the larger noisy span and changes the encoding.
