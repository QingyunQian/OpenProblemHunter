# Dotted Ward minors and an explicit two-loop supersum at chiral infinity

## Revised result

On the balanced four-graviton cut the dotted bound alone gives −4. The explicit MHV and conjugate-MHV sewing gives −5 at the checked point. A second graph with two independent shifted bundles has Smith cost two per index. The coefficient expansion does not predict every extra cancellation.

### Balanced two-loop example

Place two negative gravitons on the left, two positive on the right, with three cut lines between. In the notation of (1), for a single index there are five selected columns. Use two cut legs with independent limiting dotted spinors as local pivots. Then membership in the two local translation planes on the three shared legs forces the two translation parameters to agree, since their restrictions on the two pivots are invertible over the local ring. The missing right external columns constrain that common parameter by the right two-by-two dotted matrix. Its entries are regular with a unit and determinant a nonzero constant times $`w`$ for nonzero pair invariant. Gaussian elimination uses only unit pivots, leaving one invariant factor $`w`$. Thus $`b_A=1`$. Each **full** five-leg tree permits a simple external pole, so $`p_L=p_R=1`$, $`\rho=2`$ and (2) gives $`2+2-8=-4`$. The additional shared undotted translation in [the preceding four-graviton result](https://doi.org/10.5281/zenodo.24763616) is absent from this dotted matrix.

Here is a direct coefficient calculation with all scalar prefactors specified. For each five-point tree order the two external legs first, then the three internal legs. Let $`F`$ be the MHV supergravity prefactor with the supersymmetric delta stripped. In the standard five-point KLT normalization use

```math
F=\frac{s_{12}s_{34}}{\mathrm{PT}(12345)\mathrm{PT}(21435)}
+\frac{s_{13}s_{24}}{\mathrm{PT}(13245)\mathrm{PT}(31425)}
```

with PT the product of cyclic angle brackets. Write $`\bar F`$ for angle/square exchange. For each index the MHV coefficient on two chosen legs is their angle bracket, the conjugate MHV coefficient on three is the signed square bracket of the complementary pair by Grassmann Fourier transformation. Total degree forces opposite sectors on the two trees. With MHV left only one monomial can contribute. With conjugate MHV left each index picks one cut leg on that side, giving the sum of the angle-square products on complementary cut pairs. By the determinant of the total cut momentum that sum equals the left external invariant up to sign. The eighth powers remove the overall crossing signs. Therefore the finite-data coefficient is

```math
F_L\bar F_R(\langle12\rangle_L[12]_R)^8+
\bar F_L F_R(\langle12\rangle_L[12]_L)^8 .
```

This is the component calculation of §3, after the two-sector simplification. At nonsingular limiting internal brackets the external square brackets are proportional to $`w`$. In $`F`$ only the second term survives at zero, while $`w\bar F`$ keeps just the first with the two vanishing denominator brackets and the numerator bracket replaced by their slopes. This gives order at least seven. With the rational spinors in the program the two coefficients have the same sign and sum to $`-1111978568041695306/55863410112125`$. Restoring $`z^2`$ gives exactly $`z^{-5}`$ in this convention. This is an explicit evaluation of a known scaling, not a new proof from the dotted bound alone.

### A nonsingular two-bundle minor

Use four vertices in a chain with edge multiplicities $`3,2,3`$, a negative external pair at the left end and a positive pair at the right. Shift each triple separately. The central pair is unshifted. Use the same total momentum through all three bundles, choosing independent decompositions. For example, take the nonsingular physical total matrix from the script at $`w=1`$. Decompose it on two independent generic angle columns by solving the two-by-two momentum equation. Since its determinant is nonzero their dotted rows are independent. Use that pair on the central link. The two triples may be independently transformed by generic little-group-compatible factorizations of the same total, taking each shift vector in the kernel of its three angle columns. All incident pair brackets not forced to vanish can be kept nonzero by avoiding finitely many proper divisors. In contrast a single central line would force the pair invariant to vanish.

Eliminate each triple as before, leaving translation parameters $`x,y`$ for its endpoint vertices. The central pair gives $`D_{\rm bridge}^t(x-y)=0`$ and the omitted external pair gives $`D_{\rm right}^t y=0`$. Here each two-column matrix has Smith factors $`1,w`$ by independence at physical kinematics. The unimodular change to $`(x-y,y)`$ separates the systems. Thus $`k=b_A=2`$, and (2) gives $`4+\sum p_v-16`$ without any prediction of equality. This analysis excludes non-common shifts and algebraic branches requiring a Puiseux parameter.

We give a finite rule for the exact leading power, including an identically zero verdict. It also gives a structural bound before the coefficient tests. For maximal supergravity the bound involves **orders of minors** on the whole cut graph. Each independent internal translation at the limiting configuration costs at least eight powers relative to the local supertree pole bound. Higher orders of contact are included. In Einstein gravity a two-state contraction replaces the fermionic minors.

See [Edison et al., §3](https://arxiv.org/pdf/1909.02003) for the scaling problem and [2512.11787](https://arxiv.org/abs/2512.11787) for tree-level limits. The [Evidence Press research candidate](https://evidencepress.org/releases/n8-supergravity-four-graviton-cut-all-loop/) already describes a shared translation for the four-graviton cut, including the all-loop result for that family. We use that idea. The construction below uses saturated local translation spaces, arbitrary wiring, several possible defects, helicity-dependent column selection and a terminating test for the first nonzero coefficient. It does not assume a universal power for fixed loop number.

## 1. Turn the limit into finite incidence data

Take a generalized unitarity cut given by sewing tree amplitudes, strip bosonic delta functions and fix crossing conventions. The input is its on-shell graph, external states, spinors and deformation. Use the state-summed cut function as in (3.9) of Edison et al. If a cut differential is requested include its known scalar Jacobian and differential at the end. Assume a rational branch where the cut is defined at generic shift. Use a common anti-holomorphic shift

```math
 \widetilde\lambda_e(z)=(\alpha_e+z c_e,\beta_e)
```

in a dotted basis with the shift spinor first. Take $`c_e=0`$ off the shifted lines. Momentum conservation holds separately at each vertex for the constant and linear parts. Use the same dotted spinor on both ends of a line, negating its angle spinor on crossing. Put $`w=1/z`$ and use the **finite** dotted data

```math
 d_e(w)=(c_e+w\alpha_e,\beta_e).
```

All square brackets at the original data are $`z`$ times their values here. In a gravity tree component of dimension two with stripped couplings the square-bracket degree is $`1+\sum h_i/2`$, by dimension and little group. The two helicities of a sewn state cancel, so the conversion factor for the entire cut is

```math
 z^\rho,\qquad \rho=V+\tfrac12\sum_{\rm ext} h_i ,
```

with $`V`$ the number of trees. Holomorphic shifts use parity. The same calculation works with any common dotted linear transformation, replacing $`z`$ by its determinant. Only the stated rational common-spinor branch is used.

## 2. The graph matrices

Let $`K`$ be the field of the remaining kinematic variables on the branch, working in characteristic zero, and $`R=K[w]_{(w)}`$. Denote valuation at zero by $`\nu`$, with $`\nu(0)=+\infty`$. Use the chiral $`\mathcal N=8`$ supertrees and sum by integrating one Grassmann octet per internal line, as in [0808.1446](https://arxiv.org/abs/0808.1446).

At vertex $`v`$ write $`D_v`$ for the matrix with two rows given by the dotted components on its incident half-edges. Take the row space over $`K(w)`$, intersect with the free $`R`$ module and call the result $`T_v`$. This saturation is essential if two translation generators become proportional. Take a basis of the annihilator of $`T_v`$ over $`R`$ as rows of $`B_v`$. Both operations are ordinary elimination over a discrete valuation ring. A rank-one three-point branch uses just one independent translation. In particular $`B_v`$ is part of an invertible basis over $`R`$.

Identify the columns for the two halves of each internal line, adding contributions in the same column and padding other entries with zeros. Stack the resulting rows into $`B`$. Denote the set of internal columns by $`I`$. For each R-index $`A`$ let $`J_A`$ be the external legs carrying that index in the requested component. Set

```math
 b_A=\min_{|S|=|I|+|J_A|}\nu\det B[S,I\cup J_A]. \tag{1}
```

Use a fully ordered column set. If the full column rank fails over the function field, the answer vanishes. Otherwise $`b_A`$ is the sum of the Smith exponents of the column restriction. No maximal minor enumeration is needed for this bound.

Let $`p_v`$ clear the worst local pole of the finite-data supertree, i.e. take the least nonnegative integer such that $`w^{p_v}M_v`$ has regular components. One may also take any larger bound, for example the denominator order in a common rational representation. Then the following is a power bound and the starting point of an exact rule:

```math
 \boxed{\qquad \text{power of }z\ \le\ \rho+\sum_v p_v-\sum_{A=1}^8 b_A .\qquad} \tag{2}
```

**Proof.** The dotted supercharge kills each stripped vertex polynomial by the two contractions with the rows of $`D_v`$ in every index. It therefore kills the polynomial by every contraction in $`T_v`$, since the coefficient ring has no torsion. Complete the local annihilator rows to an invertible linear coordinate system over $`R`$. The regular polynomial $`w^{p_v}M_v`$ uses only the variables $`B_v\eta^A`$, by independence of the complementary Grassmann coordinates. Substitution of a shared internal variable implements precisely the column identification. To saturate each internal variable once and select the required external variables, every monomial therefore contributes one determinant per index as in (1). The other coefficients are regular. This proves (2), including possible rank loss at generic $`w`$.

In particular let $`k`$ be the dimension of internal edge assignments which, extended by zero on the external legs, restrict at every vertex to a member of $`T_v\bmod w`$. They are in the kernel of every restricted matrix at zero. Hence $`b_A\ge k`$ whenever finite. An unshifted exterior gives one such vector from the $`c_e`$ themselves for a nontrivial common shift. More generally one obtains an independent vector for **each vertex-disjoint shifted component**: restrict $`c_e`$ to that component and extend by zero. These vectors survive even when unshifted cut edges join the components into a connected diagram. For example two independently shifted multi-edge bundles joined by two unshifted links cost at least sixteen powers in (2). The calculation uses the full local supertrees in $`p_v`$ and does not exchange component projection with a charge derivative.

## 3. The equality test and leading coefficient

The following step is necessary because the minimum in (1) can be attained on monomials with zero coefficients, or terms of the same order can cancel.

1. Compute each local regular polynomial in the annihilator variables, writing it as $`P_v(w,\xi)/Q_v(w)`$ with polynomial coefficients and $`Q_v(0)\ne0`$. Use a common denominator for the entries of $`B`$ as well, say $`\widehat B=qB`$ with $`q(0)\ne0`$. Local input can be computed by ordinary good super-BCFW recursion with a separate auxiliary parameter, using generic data before specialization. The rational operations and the three-point seeds suffice. For a component projection one can instead use a complete local tree table.
2. Form the following scalar polynomial. For each choice of one ordered Grassmann monomial per $`P_v`$, multiply their scalar coefficients by

```math
 \operatorname{sgn}\prod_{A=1}^8\det\widehat B[S_A,I\cup J_A],
```

where $`S_A`$ is the list of chosen rows for index $`A`$. Skip a wrong cardinality. The sign is obtained by stably grouping the selected variables by $`A`$ and then permuting the resulting column lists to the chosen integration and external order. Sum over choices and call the polynomial $`P`$. The common denominator is $`Q=q^{\sum_A (|I|+|J_A|)}\prod_v Q_v`$.
3. Starting at $`\sum b_A`$ find the first nonzero $`[w^j]P`$. The exact exponent is $`\rho+\sum p_v-j`$, with coefficient $`[w^j]P/Q(0)`$. If all vanish the cut is zero. A sufficient last index is $`\sum_v\deg_w P_v+\deg_w(\widehat B)\sum_A(|I|+|J_A|)`$ with degrees taken as entrywise maxima. Thus the prescription terminates even on special kinematics. Rows may be changed by regular invertible transformations without changing the output.

Equivalently each coefficient test uses only finite jets of the separate trees and signed minors. In particular it identifies the leading cancellations beyond the common-translation zeros by a finite list of scalar equalities. All coefficients can be tested over the external field to obtain a generic verdict or recomputed on a specified exceptional stratum. An upper bound alone would not determine the leading power.

## 4. Einstein gravity and checks

For pure gravity there are two opposing helicities per internal line. At a vertex form a commuting multilinear polynomial with one variable per incident internal half-edge. Its coefficient on a subset is the tree with precisely that subset negative among those half-edges and the stated external helicities. Clear local poles and regular denominators as before. Identify both half-edge variables with $`x_e`$. In the product of the local polynomial numerators extract $`[\prod_{e\in I}x_e]`$. This is $`P`$ in the preceding test with $`q=1`$ and starting index zero, since exactly one end of each edge must be negative. The degree cutoff is $`\sum_v\deg_w P_v`$. There is no supersymmetry loss term. Coefficients can be multiplied in the quotient $`x_e^2=0`$. This includes cancellations between opposite helicity flows.

As a direct structural check take the two-tree cut with external $`--`$ on the left and $`++`$ on the right, at least three shifted lines and otherwise generic limiting spinors. Only the external pair at each vertex becomes generically square-collinear, assuming no further vanishing channels. Both angle brackets of those pairs stay nonzero. The left tree can have a simple $`w^{-1}`$ pole. The right tree cannot: the nonvanishing square-collinear three-point subamplitude would need two minus helicities. Thus $`\rho=2`$ gives at most $`z^3`$ in pure gravity already before cancellation of tied coefficients. With mixed external helicities on each side this pole argument changes, which is why the actual state assignment is an input.

Finally, for a cut form multiply by the Laurent series of its measure, including the $`dz=-dw/w^2`$ conversion when relevant. A pole of the resulting differential is present exactly when its $`w`$ order is negative. The rule is for physical on-shell cuts, with no inference from a large formal loop coordinate alone to a divergent integrated amplitude.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
