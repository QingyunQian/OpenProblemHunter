# Periodic pair laws, a finite-square obstruction and a two-point prediction test

For fixed territories with periodic pair laws, consider the following obstruction. The one-cell distributions and the spatial two-point and cross-correlations specified in PC-7811 are insufficient, even if augmented by all pair distributions. They cannot predict even the direction of a change for some simple regular partitions. Higher-order spatial information restores an exact formula.

## Counterexample without a random-field approximation

Use a $`12\times12`$ square with coordinates $`i,j=0,\ldots,11`$. Set $`b_{ij}=1_{(i+j)\bmod 12\in S}`$ and $`(N,Y)=(1+2b,1+8b)`$. Use in turn


```math
S=\{0,1,4,6\},\qquad S'=\{0,1,3,7\}.
```


Only with periodic spatial correlations in this example, the full displacement-dependent pair laws coincide. Indeed the multiset of six unoriented circular distances is $`1,2,3,4,5,6`$ once each for both. For an offset $`(s,t)`$ the count of double ones is twelve times the cyclic overlap at $`s+t`$. The other three entries follow from the same one-point frequencies. This includes all cross-statistics of arbitrary functions of the local variables. The toroidal convention can equally be realized by uniform translation of the periodic fields on the plane.

Partition each row from the left into adjacent disjoint units of width $`r`$ dividing 12. Every starting phase occurs equally often over rows, so for the distribution of the number $`k`$ of ones we may count just the twelve cyclic windows. Their unnormalized histograms starting at $`k=0`$ are

| width | first territory | second territory | first slope | second slope |
|---|---|---|---:|---:|
| 2 | 5,6,1 | 5,6,1 | 2.19115 | 2.19115 |
| 3 | 3,6,3,0 | 3,6,3,0 | 2.22283 | 2.22283 |
| 4 | 2,4,6,0,0 | 1,7,3,1,0 | 2.25848 | 2.04163 |
| 6 | 0,3,6,3,0,0,0 | same | 1.88771 | 1.88771 |

These entries use $`x_k=\log(r+2k)`$ and $`y_k=\log(r+8k)`$. Given counts $`c_k`$, take


```math
B(c)=\frac{\sum_{i<j}c_i c_j(x_i-x_j)(y_i-y_j)}{\sum_{i<j}c_i c_j(x_i-x_j)^2}.
```


This is exactly the slope by expansion. The separation is insensitive to rounding. To bound each logarithm of a positive integer $`m\le54`$, use $`2\sum_{j=0}^{499}z^{2j+1}/(2j+1)`$ with $`z=(m-1)/(m+1)`$, error at most $`2z^{1001}/(1001(1-z^2))`$. Even errors of $`10^{-8}`$ in each log leave the opposite changes strict.

## Prediction from fine-scale statistics

For a uniform sample of units of a given size and shape let $`M_j`$ be the sum over its $`j`$-subsets of offsets of the probability that all selected cells are ones. These are spatial joint incidences at the relevant anchors. Then $`M_j=\mathbb E\binom{k}{j}`$ and


```math
\Pr(k=l)=\sum_{j=l}^r(-1)^{j-l}\binom jl M_j.
```


This follows by expanding $`\mathbb E(1+t)^k`$. It predicts the histogram and hence $`B`$ without fitting any new regression. The script uses exactly this route and separately refits on all the actual units. Width two in this binary phase-balanced design needs only first and second moments. General masks may require higher orders.

For arbitrary finite fields here is a transfer formula reusable across grouping rules. Label distinct one-cell pairs by types $`u`$. Let $`p(J,\mathbf u)`$ be the joint incidence of specified types on distinct sites $`J`$ under the relevant spatial sampling. For a uniform draw of a group $`G`$ let $`w(J)=\Pr(J\subseteq G)`$. For fixed fields and partitions one may use site-specific indicator products for $`p`$, or aggregate translated copies when the rule samples each translate equally. The joint transform of the two totals is


```math
L(s,t)=1+\sum_{\emptyset\ne J}w(J)\sum_{\mathbf u}p(J,\mathbf u)\prod_{j\in J}[\exp(-s N_{u_j}-tY_{u_j})-1].
```


Expand the product of $`1+1_{j\in G}(\exp(-sN_j-tY_j)-1)`$ to prove it. For field-dependent grouping use joint inclusion-and-type frequencies in place of the factored weights, including commuting or other boundary variables. Without this selection information a generic commuting-based rule is not specified by the two fields.

For a fixed partition this gives the empirical distribution of totals via coefficients of distinct exponentials (unique by restriction to a generic ray). Discard atoms with either zero and apply $`B`$ to the log pairs weighted by the remaining masses, provided the denominator is positive. The formula works with unequal sizes and counts each unit once. For random partitions a pooled-law slope need not be the expectation of per-partition slopes. This is an exact sufficiency statement with potentially high-order input, not a universal low-order closure.

## Finite nonperiodic square with the global-mean convention

There is also an obstruction without wrapping for a usual definition of spatial covariance. Use global means and average centered products over valid pairs at each displacement. This statement does **not** assert equality of the full pair laws on the finite square or of correlations re-centered on lag-dependent subwindows.

Start every row of a $`12\times12`$ square with baseline $`(5,5)`$. To that row add translated copies of the three-cell deviation template

```math
D=((-2,0),(-1,-4),(3,4))
```

at horizontal starting positions $`A=\{0,3,7\}`$, or instead at $`7-A=\{0,4,7\}`$. Use the same choice on every row. The copies never overlap and the two deviations each sum to zero, so the full one-cell joint distributions agree and the mean is the stated baseline. Write $`D_a(x)`$ for either deviation sequence, zero off the three points.

At displacement $`(h,v)`$ the sum of centered products of components $`a,b`$ is

```math
(12-|v|)\sum_{i,j\in A}\sum_{x\in\mathbb Z} D_a(x)D_b(x+h+i-j)
```

for $`|h|,|v|<12`$. Extension by zero is exact because the **deviations** vanish outside the patch. Reflection of the starts preserves the multiset of ordered differences by exchanging $`i,j`$. This proves equality for every auto- and cross-covariance even before division by the common valid-pair count. Global variance normalization also agrees.

For aligned square units the singleton slope is $`1.1045419702`$ in both fields. At side two the slopes are $`0.8425265014`$ and $`1.3163863015`$ respectively. One can verify the strict inequalities by the log sum above. Equivalently, sum consecutive pairs of row entries and multiply by two for the second row, then use the pair-difference formula. Here the one-point and global two-point summaries lose the alignment of features with the partition.

## When two-point information is enough

Here is a sufficient condition that does not need a distribution of unit totals as input. Suppose the fine pair has two types $`v_0,v_1`$ with binary indicator $`b`$ of type 1. Group the units by a known list of offset masks $`H`$ with known proportions of units. For each mask assume the actual anchor sample reproduces the input one-site frequency $`\rho`$ and pair probabilities $`c(u-v)`$ at all mask offsets. Balanced translates suffice. This sampling assumption has to be checked or supplied separately for endogenous boundaries.

On each mask draw a graph on the offsets, joining $`u,v`$ when $`c(u-v)>0`$. If it is triangle-free, no unit in this stratum can have three occupied sites. Indeed a triple in any sampled unit would give positive frequency to each of its three pairs. Therefore for $`K=\sum_{u\in H} b_u`$ the two numbers

```math
m=|H|\rho,\qquad d=\sum_{\{u,v\}\subset H}c(u-v)
```

are its first and second binomial moments, and

```math
(\Pr(K=0),\Pr(K=1),\Pr(K=2))=(1-m+d,\ m-2d,\ d).
```

Use these three weights on $`|H|v_0+k(v_1-v_0)`$ and mix over masks **before** taking the pair-difference formula. Remove nonpositive units in the pooled law as prescribed. This is exact for unequal mask sizes as well. It uses only one-point and two-point field statistics, the stated sampling hypothesis, and mask geometry. Triangle-freeness can be tested from the same pair inputs.

Even without triangle-freeness, the clique number $`h`$ bounds $`K`$. One can bound slopes by allowing all nonnegative histograms on $`0,\ldots,h`$ with normalization and the two given moments. For example, to test a proposed lower bound $`b_*`$ form the numerator of $`B-b_*`$ using the pair sums above. It is quadratic in the pooled weights. Each stratum polytope has vertices with at most three positive entries, since the three linear constraints admit a two-sided perturbation on any larger support. Express each feasible pooled vector as a convex combination of pooled vertices. If the symmetric bilinear form of that numerator is nonnegative on every pair of pooled vertices (including equal vertices), the bound holds whenever the denominator is positive. Reversing the sign tests an upper bound. This test can be inconclusive.

## Out-of-sample grouping test on a fixed synthetic territory

On a $`276\times276`$ territory set $`v_0=(1,1)`$, $`v_1=(3,9)`$ and use type 1 when $`i+4j`$ modulo 23 is 0 or 5. This fine map is used to generate the statistics and to refit independently. The **predictor** only takes $`\rho=2/23`$, the following pair law and the masks. For offset $`(x,y)`$ let $`d=x+4y\bmod 23`$. The pair probability is $`2/23`$ for $`d=0`$, $`1/23`$ for $`d=\pm5`$, and zero otherwise.

1. Use aligned square grids of side $`1,2,3,4`$.
2. Within each aligned $`4\times4`$ tile assign every cell to its nearer workplace at $`(0,0)`$ or $`(2,3)`$ by unit Manhattan travel time, with travel restricted to that tile. No ties occur since the distance between centers is odd. These are synthetic commuting catchments, of sizes 7 and 9.

Each tile side divides 276 and is coprime to 23, so horizontal anchor phases cover each residue equally. This proves the sampling hypothesis for each mask. All offsets in a tile have distinct phases, and the nonzero pair graph is induced from the cycle with step 5 modulo 23. It is triangle-free.

| Grouping | Predicted from pairs | Refit from cell sums |
|---|---:|---:|
| Side 1 | 2.0000000000 | 2.0000000000 |
| Side 2 | 2.5658448862 | 2.5658448862 |
| Side 3 | 2.8712208173 | 2.8712208173 |
| Side 4 | 2.9653259438 | 2.9653259438 |
| Workplaces | 2.0657508284 | 2.0657508284 |

The two methods agree exactly by the derivation. The code independently checks them numerically. This is a controlled test on a constructed map, with fixed workplaces and no fitted commuting model. It does not establish empirical performance on real cities.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
