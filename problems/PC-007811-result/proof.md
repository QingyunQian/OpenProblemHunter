# An identifiability obstruction and an exact aggregation formula

Fix the territory, not a stochastic law of cities. The one-cell distributions and the spatial two-point and cross-correlations specified in PC-7811 are insufficient, even if augmented by all pair distributions. They cannot predict even the direction of a change for some simple regular partitions. Higher-order spatial information restores an exact formula.

## Counterexample without a random-field approximation

Use a $`12\times12` square with coordinates $`i,j=0,\ldots,11`. Set $`b_{ij}=1_{(i+j)\bmod 12\in S}` and $`(N,Y)=(1+2b,1+8b)`. Use in turn

```math
S=\{0,1,4,6\},\qquad S'=\{0,1,3,7\}.
```

With periodic spatial correlations the full displacement-dependent pair laws coincide. Indeed the multiset of six unoriented circular distances is $`1,2,3,4,5,6` once each for both. For an offset $`(s,t)` the count of double ones is twelve times the cyclic overlap at $`s+t`. The other three entries follow from the same one-point frequencies. This includes all cross-statistics of arbitrary functions of the local variables. The toroidal convention can equally be realized by uniform translation of the periodic fields on the plane.

Partition each row from the left into adjacent disjoint units of width $`r` dividing 12. Every starting phase occurs equally often over rows, so for the distribution of the number $`k` of ones we may count just the twelve cyclic windows. Their unnormalized histograms starting at $`k=0` are

| width | first territory | second territory | first slope | second slope |
|---|---|---|---:|---:|
| 2 | 5,6,1 | 5,6,1 | 2.19115 | 2.19115 |
| 3 | 3,6,3,0 | 3,6,3,0 | 2.22283 | 2.22283 |
| 4 | 2,4,6,0,0 | 1,7,3,1,0 | 2.25848 | 2.04163 |
| 6 | 0,3,6,3,0,0,0 | same | 1.88771 | 1.88771 |

These entries use $`x_k=\log(r+2k)` and $`y_k=\log(r+8k)`. Given counts $`c_k`, take

```math
B(c)=\frac{\sum_{i<j}c_i c_j(x_i-x_j)(y_i-y_j)}{\sum_{i<j}c_i c_j(x_i-x_j)^2}.
```

This is exactly the slope by expansion. The separation is insensitive to rounding. To bound each logarithm of a positive integer $`m\le54`, use $`2\sum_{j=0}^{499}z^{2j+1}/(2j+1)` with $`z=(m-1)/(m+1)`, error at most $`2z^{1001}/(1001(1-z^2))`. Even errors of $`10^{-8}` in each log leave the opposite changes strict.

## Prediction from fine-scale statistics

For a uniform sample of units of a given size and shape let $`M_j` be the sum over its $`j`-subsets of offsets of the probability that all selected cells are ones. These are spatial joint incidences at the relevant anchors. Then $`M_j=\mathbb E\binom{k}{j}` and

```math
\Pr(k=l)=\sum_{j=l}^r(-1)^{j-l}\binom jl M_j.
```

This follows by expanding $`\mathbb E(1+t)^k`. It predicts the histogram and hence $`B` without fitting any new regression. The script uses exactly this route and separately refits on all the actual units. Width two in this binary phase-balanced design needs only first and second moments. General masks may require higher orders.

For arbitrary finite fields here is a transfer formula reusable across grouping rules. Label distinct one-cell pairs by types $`u`. Let $`p(J,\mathbf u)` be the joint incidence of specified types on distinct sites $`J` under the relevant spatial sampling. For a uniform draw of a group $`G` let $`w(J)=\Pr(J\subseteq G)`. For fixed fields and partitions one may use site-specific indicator products for $`p`, or aggregate translated copies when the rule samples each translate equally. The joint transform of the two totals is

```math
L(s,t)=1+\sum_{\emptyset\ne J}w(J)\sum_{\mathbf u}p(J,\mathbf u)\prod_{j\in J}[\exp(-s N_{u_j}-tY_{u_j})-1].
```

Expand the product of $`1+1_{j\in G}(\exp(-sN_j-tY_j)-1)` to prove it. For field-dependent grouping use joint inclusion-and-type frequencies in place of the factored weights, including commuting or other boundary variables. Without this selection information a generic commuting-based rule is not specified by the two fields.

For a fixed partition this gives the empirical distribution of totals via coefficients of distinct exponentials (unique by restriction to a generic ray). Discard atoms with either zero and apply $`B` to the log pairs weighted by the remaining masses, provided the denominator is positive. The formula works with unequal sizes and counts each unit once. For random partitions a pooled-law slope need not be the expectation of per-partition slopes. This is an exact sufficiency statement with potentially high-order input, not a universal low-order closure.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
