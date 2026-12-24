# A combinatorial criterion on the uncovered response cube

Form the binary cube with one bit per local pair of rays, grouped into sites. A row of the basis covers the subcube fixing the bits it specifies. Call the remaining vertices holes. There are holes because the disjoint subcubes cover a fraction equal to the number of rows divided by $`2^n`. Orthogonality on qubits means any two rows clash in at least one paired column.

Use only squares varying two bits **at one site**. A row intersects such a square in nothing, one edge, or the whole square. The following are all the rules.

* If two holes remain, join them. Contract connected components of these edges.
* On a four-hole square one may trade the two tokens at one diagonal for two at the other, in either direction. After contraction allow repeated components with their multiplicities. Ignore empty squares.

**Criterion.** Choose a base component. From each other component it must be possible to move a positive batch of identical tokens to the base using the trades. One may borrow an arbitrary finite stock of tokens on the components provided the entire stock is returned. Batch sizes and stocks may depend on the starting component.

Here is an equivalent finite forbidden pattern. With $`h` components, try to color them by integers between $`-4^h` and $`4^h`, with base color zero. Require the sum on either diagonal of every four-hole square to be the same. A nonzero coloring is exactly an obstruction. These tests do not construct the face, its vertices or its rank in behavior space. In particular connectivity alone suffices when there are no four-hole squares. The general test may be exponential or worse.

## Proof

Restrict any affine functional of behaviors to the deterministic tables. Its values are precisely the real functions on the cube that are affine in the bits at each site separately. In one direction each event probability is a product of one-bit literals at distinct sites. Conversely each monomial with at most one bit per site is a marginal event. These restrictions identify affine functionals on the affine hull uniquely.

Such functions are characterized by equality of opposite diagonal sums on every indicated square. Indeed in the unique multilinear expansion a mixed discrete derivative removes the two selected variables from every monomial containing them. Identical vanishing eliminates all these monomials. A functional vanishes on the tight face exactly when its values on covered vertices vanish. On two-hole squares the holes are adjacent, hence must be equal. On a full square one gets precisely the color rule. The game slack is the constant one on holes and zero elsewhere. The tight face therefore has codimension one exactly when only constant real colorings exist.

For the integer bound subtract the base color. If a nonzero real solution exists, take a maximal independent set of equations, choose pivot coordinates with a nonsingular minor, set one free coordinate to one and all other free coordinates to zero. Multiply by the minor determinant. Cramer's rule and the row norm bound four give the stated integer bound by Hadamard's inequality, also when no equations remain.

For the exchange formulation, a coloring preserves total color under every trade. Conversely if only constants exist, the real span of the trade vectors contains every difference of two unit coordinate vectors by orthogonal complementation. Since entries are integral the combinations can be taken rational. Clear denominators and reverse negative trades. A finite list of trades can be executed in any fixed order by initially borrowing enough tokens to cover every intermediate deficit. Its net change is exactly the stipulated batch transfer. This proves both directions using only the orthogonality pattern with its local pairing.

## Examples

The accompanying integer/rational check constructs Generalized Shifts by the standard cyclic word. For three parties all 32 holes are joined. For five there are 26,624 holes and 7,924 contracted components. Even imposing cyclic invariance leaves six free color parameters including constants. The program verifies a nonconstant coloring directly against the original squares. This recovers the known facet and nonfacet examples and illustrates why the second rule matters.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
