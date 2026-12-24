# A structural reduction and an exact dual test

The general dual test below still solves a linear problem separately for each basis, with one unknown per uncovered vertex before contraction. Rephrasing it as a trade problem does not by itself give the structural characterization asked for. I claim a partial result.

For layered qubit UPBs, Augusiak et al. ([arXiv:1112.3238](https://arxiv.org/abs/1112.3238), Sec. V.2, Method 1 and Eq. (42)) already proved—via Pironio's observer-lifting theorem ([arXiv:quant-ph/0503179](https://arxiv.org/abs/quant-ph/0503179), Theorem 4)—that adjoining a complete basis layer to a tight UPB layer yields a tight Bell inequality (their example $`\mathcal{U}_4 = \{\mathcal{U}_{\mathrm{Shifts}}\otimes|0\rangle, \mathcal{B}\otimes|1\rangle\}`$), whereas combining two UPB layers can fail to be tight (their example $`\mathcal{U}_{10}`$). The layer reduction below extends these known results by establishing (i) exact equality of face codimensions (even when the inner face is not a facet) for a unique incomplete inner layer under complete multi-site outer coverage with a shared inner setting list, and (ii) general non-facet criteria whenever the outer list is incomplete or two or more layers are incomplete.

## Dual formulation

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

## A structural rule for layers

Split the sites into two nonempty parts. Suppose distinct outer words $`a`$ (the first-part projections of the rows) are pairwise orthogonal. Group all rows with the same $`a`$. Let $`B_a`$ be their inner words. Write $`s`$ for the number of outer sites and $`t`$ for the number of inner sites. Call the outer list complete if it has $`2^s`$ words and the layer $`a`$ complete if $`|B_a|=2^t`$. Use the common ambient list of settings on the inner sites, including those used only by other layers.

**Prior work and scope of extension.** The facet-preservation case where a single tight UPB layer is joined to a complete-basis layer on an extra qubit is already established in Augusiak et al. ([arXiv:1112.3238](https://arxiv.org/abs/1112.3238), Sec. V.2, Method 1 and Eq. (42)), using Pironio's lifting theorem for adding an observer ([arXiv:quant-ph/0503179](https://arxiv.org/abs/quant-ph/0503179), Theorem 4); in particular, their examples $`\mathcal{U}_4`$ (tight) and $`\mathcal{U}_{10}`$ (not tight) are the one-outer-site ($`s=1`$) cases of the Shifts illustration below. The rule below extends that lifting result to general $`s\ge 1`$ outer sites and non-facet inner faces, proving exact codimension equality and explicit non-facet criteria for incomplete outer lists or multiple deficient layers without enumerating the full response cube:

* If the outer list is incomplete, the inequality is not a facet.
* If at least two layers are incomplete, the inequality is not a facet.
* For complete outer coverage and exactly one incomplete layer, the codimension is exactly that of the incomplete layer's tight face on the inner sites with the common setting list. In particular a facet there survives adjoining any such complete layers.
* Complete coverage at both levels would span the whole Hilbert space, excluded here.

Indeed each outer word has its own disjoint response subcube $`A_a`. The slack of the outer list alone vanishes on all saturating tables. When nonzero, it can be multiplied by **any** separately affine function on the inner sites, giving at least two independent vanishing functions. Also for each deficient layer the literal indicator of $`A_a` times the inner slack is a nonzero vanishing function, independent across layers by disjoint supports. Here counts test coverage exactly by disjointness and equal subcube sizes.

For the remaining case all holes lie in $`A_a` times the inner holes of the unique deficient layer. Any separately affine function supported there must factor as the literal indicator of $`A_a` times an inner separately affine function. At one outer site it is zero on the entire opposite half cube for the specified setting. Its affine expansion at that site thus has zero coefficients on all other settings and is proportional to the required literal. Iterate over the outer sites. The inner factor has precisely the original inner vanishing conditions. This gives a linear isomorphism of vanishing spaces, proving equality of codimensions. The argument also applies recursively when the pattern admits several such splits.

For example, use $`s\ge 1`$ outer computational-basis sites, attach three-party Shifts to one outer string and complete computational inner bases to every other outer string, using settings already present in Shifts. For $`s=1`$ this is precisely the known tight example $`\mathcal{U}_4`$ of [arXiv:1112.3238](https://arxiv.org/abs/1112.3238) (Sec. V.2, Method 1, Eq. (42)), and replacing a second complete layer by another UPB (such as Shifts) gives the non-tight $`\mathcal{U}_{10}`$-type construction. For general $`s\ge 1`$, any product extension has nonzero overlap with some outer string and would need to be orthogonal to the corresponding entire inner set, impossible; the multi-site single-deficient-layer family inherits the exact inner codimension (facet for three-party Shifts, non-facet with the exact same codimension for five-party Shifts), whereas any incomplete outer list or any second deficient layer forces non-facethood from layer counts alone.

## Known examples

The accompanying integer/rational check constructs Generalized Shifts by the standard cyclic word. For three parties all 32 holes are joined. For five there are 26,624 holes and 7,924 contracted components. Even imposing cyclic invariance leaves six free color parameters including constants. The program verifies a nonconstant coloring directly against the original squares. The three-party facet and five-party nonfacet are known from Example 5 of [arXiv:1205.3076](https://arxiv.org/abs/1205.3076). These tests reproduce them and illustrate why the second square rule matters.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
