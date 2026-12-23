# A birational nonplanar six-leg example and limits of the oriented trace rule

## Revised result

A six-leg graph has an explicit rational inverse, a single-sheet logarithmic form and eight checked deletion residues. For general maps the algebraic trace and the signed real multiplicity are distinct operations. No general classification of positive images is claimed.

### Two notions of pushforward

Let $`f:X\to Y`$ be dominant generically finite between smooth irreducible varieties of equal dimension in characteristic zero, using a resolved graph when necessary. The rational trace of a top form is the sum of pullbacks by all inverse branches on an étale patch. In coordinates $`y`$ and ordered log coordinates $`x`$, its coefficient is the trace of $`1/J`$ with $`J=\det(\partial y/\partial\log x)`$. This follows from the inverse function theorem and separability. A real chamber instead gives a signed count of its real sheets in ordinary chain homology. These cannot in general be identified: $`y=x^2`$ on the positive half-line has one positive inverse with form $`dy/(2y)`$ but the field trace from both algebraic sheets is $`dy/y`$. The correction is to retain the algebraic covering data, or to work on a real patch where the one regular inverse is the entire algebraic fiber. The example below uses the latter. We withdraw a general identification through folds, real blowups, or indeterminacies.

For a birational chart take the orientation induced by the ordered log coordinates. For any compactly supported top test form in the regular image its integral on the transported chain is the change-of-variables integral, with orientation sign $`\mathrm{sgn} J`$ relative to the displayed target order. The rational form on that chart pulls back to $`\bigwedge dx_i/x_i`$, including the Jacobian sign. At $`x_j=0`$ its residue is $`(-1)^{j-1}`$ times the remaining wedge. This follows by moving that differential first, and negating once more at infinity. Use only the component where the inverse stays regular at the generic face. We do not infer that the entire real positive image is an ordinary positive geometry.

### A nonplanar on-shell diagram computed in both directions

Use four black trivalent vertices with ordered incident white vertices

```math
(1,2,3),\ (3,4,5),\ (5,6,1),\ (2,4,6).
```

Every white vertex has one external leg of its own label. Contracting the white paths gives $`K_4`$ with one boundary attachment on each edge. It cannot be embedded with all these attachments in one exterior face: every face of the planar tetrahedron meets only three edges. There are 18 edges and 10 internal gauges. Fix the six external edges by the white scalings and then the first incidence at each black vertex by its black scaling. Each pivot has exponent one, so the oriented torus coordinates are the two remaining weights per black vertex. Use the signed linear-relation convention with rows $`r_a=e_i+x_a e_j+y_a e_k`$, absorbing any fixed edge signs into weights. Boundary values span the two-plane annihilated by these four relations. Indeed each white equality identifies the incident variables with its boundary datum and the black relation gives the displayed equation. This is the incidence version of [nonplanar boundary measurement](https://arxiv.org/abs/1502.02034).

Let $`C`$ be a rank-two matrix for that plane and write $`p_{ij}`$ for its ordered minors. On the locus where the four rows have rank four and the four $`p_{jk}`$ are nonzero, the inverse is

```math
x_a=p_{ki}/p_{jk},\qquad y_a=p_{ij}/p_{jk}.
```

The relation follows by the three-column determinant identity, and the normalization makes it unique. Conversely the rows reconstructed from a plane annihilate it, hence recover it when independent. The program gives one rational point and a point on each deletion face meeting these conditions. Nonvanishing therefore holds generically. The image has dimension eight, hence is dense in $`\mathrm{Gr}(2,6)`$. The extension has degree one and the trace is just

```math
\bigwedge_{a=1}^4\left[d\log(p_{ki}/p_{jk})\wedge d\log(p_{ij}/p_{jk})\right] .
```

There is no cancellation between sheets. At each $`p_{ki}=0`$ in its inverse chart omit the first differential of block $`a`$ with plus sign. At $`p_{ij}=0`$ omit the second with minus sign. The other seven ratios remain free by the same inverse, so all eight residues are nonzero. For example $`p_{31}=0`$ leaves $`d\log(p_{12}/p_{23})`$ followed by blocks 2–4. The statements are for generic points of these divisors. Base loci, exceptional valuations, non-Plücker factors and boundaries outside the given charts need separate analysis.

### Algebraic calculation beyond the example

Over an effective characteristic-zero field, saturate the graph equations by the product of all nonzero chart denominators, implemented by $`tD-1`$, and eliminate source coordinates to obtain the implicit prime ideal on the chosen irreducible branch. Work over the fraction field of the resulting target ring. A Gröbner basis for the generic fiber has finitely many standard monomials when zero dimensional. Reduce products on that basis and sum diagonal entries of multiplication by $`1/J`$. For a generically finite boundary map repeat over the function field of its image, retaining the full residue-field extension. For a transverse uniformizer $`y=t^e`$ after absorbing a unit étale locally, $`dt/t=dy/(ey)`$. Summing the conjugate roots gives exactly the constant Laurent coefficient with no extra $`e`$. Then take the residue-field trace. This is a statement at an already specified divisorial valuation, not a terminating prescription for enumerating every real resolved boundary.

[Brown and Dupont](https://arxiv.org/abs/2501.03202) provide the broader relative-homology, modification, residue and functorial framework. [The graph toric treatment](https://arxiv.org/abs/2610.10041) supplies a perfect-matching compactification and the algebraic sheet convention. Our calculation provides explicit coordinates and a check in a specific graph. It does not compute their degree-two example or supply a general real resolution algorithm.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
