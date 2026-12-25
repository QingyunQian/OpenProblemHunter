# A zero-cost bisection of good quantum Tanner codes, and a sufficient condition for expansion

Does the construction in Chu's Theorem 6.1 force a linear intrinsic cost at every fixed balance?

No. For admissible fixed degree and component codes the square qubits admit an exact bisection with $`\chi=0`$ at every length. Conversely, coordinate indecomposability of both components suffices for linear cost at every fixed balance in the expanding double-cover construction.

## The quantifiers

Take the bipartite double cover with TNC in Section 4 of Leverrier and Zémor (LZ, arXiv:2202.13641, numbering as in v3). Write $`A`$ for the row index set and $`B`$ for the column index set of each link. We will keep a fixed degree $`\Delta`$ and an infinite family of complexes. First we may take $`\Delta`$ as large as needed. The admissible degrees $`q+1`$ in LZ following Theorem 1 include arbitrarily large multiples of eight, e.g. $`q=7^{2t+1}`$. Set $`m=\Delta/2`$.

Split $`A`$ into two inverse-closed sets of size $`m`$. Inversion has orbits of size one and two. Take pairs first and fill any remaining places with singletons. Split $`B`$ into equal halves as well. Choose the following binary codes on the two sets of coordinates


```math
C_A=E_1\oplus E_2,\qquad C_B=F_1\oplus F_2,\qquad
\dim E_i=m/4,\qquad \dim F_i=3m/4.
```


All four blocks have length $`m`$. Their duals split on the same coordinates. We verify that this imposed decomposition is allowed by **all** the robustness conditions.

## Simultaneous choice

For binary codes $`D,H`$ let $`W(D,H)`$ be the sum of the space of matrices with columns in $`D`$ and the space with rows in $`H`$. We need both $`W(C_A,C_B)`$ and $`W(C_A^\perp,C_B^\perp)`$. Take independent uniform subspaces of the stated dimensions. Fix $`0<\epsilon<1/2`$ and $`1/2+\epsilon<\gamma<1`$. Use LZ Theorem 9 on every pair $`(E_i,F_j)`$ and every pair $`(E_i^\perp,F_j^\perp)`$ with parameters $`\epsilon'=\epsilon/4,\ \gamma'=(1+\gamma)/2`$. A uniform generator or check matrix conditioned on full rank gives the corresponding uniform subspace. The conditioning has probability tending to one. Each pair is independent internally and a union bound over eight events suffices.

Thus every block sum is $`m^{3/2-\epsilon'}`$-robust with $`m^{\gamma'}`$-resistance. Both thresholds eventually exceed the required $`w=\Delta^{3/2-\epsilon/2}`$ and $`p=\Delta^\gamma`$ respectively. Also all eight constituent distances exceed $`cm`$ with high probability for any sufficiently small fixed $`c>0`$. Indeed a given nonzero vector belongs to a uniform dimension $`k`$ code with probability $`(2^k-1)/(2^m-1)`$, and the ball has size at most $`2^{m H_2(c)}`$ with $`H_2(c)<1/4`$. Fix a successful choice. The unsliced components and duals have distance at least $`c\Delta/2`$.

## Puncturing, including unbalanced losses between blocks

Work with either of the two required sums. After any permitted deletion of at most $`p`$ rows and as many columns take a word $`x`$ of weight at most $`w`$ in the resulting sum. Puncture the indicated constituents, including when the starting constituents are duals. Denote the resulting full codes by $`D,H`$ and their actual distances by $`d_A,d_B`$. They still have linear distances.

Each surviving block rectangle lies in its punctured block sum. Within that rectangle trim the longer dimension to the shorter. Each dimension has now lost the larger of the two original block losses, at most $`p`$. LZ Definitions 5 and 8 on this square cover the restricted support by $`O(w/m)`$ rows and columns, since all the block distances remain at least $`cm-p`$. Restore the trimmed lines and include all of them in the cover. Taking unions over four rectangles gives a cover by row set $`I`$ and column set $`J`$, each of size $`O(w/m+p)=o(m)`$. This estimate alone would be too weak for Definition 5 on very light words.

Here is the sharpening. Write $`x=C+R`$ with columns of $`C`$ in $`D`$ and rows of $`R`$ in $`H`$. On $`I^c\times J^c`$ the matrices agree. Their common restriction belongs to the tensor product of the further puncturings of $`D,H`$ since it satisfies both constraints (extend bases of the two codes to ambient bases). It lifts to an element of $`D\otimes H`$ by lifting each simple tensor. Add that element to both matrices as in the argument of LZ Proposition 6. Every column of the new $`C`$ outside $`J`$ vanishes by $`|I|<d_A`$, and every row of the new $`R`$ outside $`I`$ vanishes by $`|J|<d_B`$.

With $`j`$ nonzero columns and $`i`$ nonzero rows, count off their intersections to obtain


```math
|x|\ge j(d_A-i)+i(d_B-j)\ge\max\{j d_A,i d_B\}.
```


Indeed $`2j\le d_B`$ and $`2i\le d_A`$. This proves the exact two cover bounds even for the lightest words. All estimates are uniform in the allowed punctures, and include no deletions. LZ Theorem 17 now applies with $`\rho=1/4`$ and sufficiently small $`\delta>0`$. In particular rate and relative distance are positive.

## Bisection

Assign a square to $`U`$ if its $`A`$ label at a corner lies in the first half. Passing to another corner preserves or inverts that label, so this definition is consistent. Exactly half the entries in every link qualify, and counting the four incidences per square gives $`|U|=n/2`$. The local check spaces on opposite colors are $`C_A\otimes C_B`$ and $`C_A^\perp\otimes C_B^\perp`$ up to CSS convention. Each has a basis confined term by term to one side since both first factors split. Their extensions by zero generate the stabilizer. Therefore


```math
S=S_U\oplus S_{U^c},\qquad \chi_U(S)=0.
```


This one sequence works for every requested balance fraction. It does not conflict with the small-set result in Chu.

## Where the obstruction disappears

For comparison suppose neither component has a nontrivial coordinate direct sum decomposition. Assume the union edge graph on the double cover has a uniform positive edge expansion constant (as for the nonbipartite Ramanujan Cayley factors with their connected double covers, by the spectral gap). Keep the same TNC geometry. Then every fixed balanced cut costs $`\Omega(n)`$.

Call a vertex mixed when its link contains squares of both colors of the cut. If fewer than $`\alpha |V|/2`$ vertices are mixed, each pure color has at least $`\alpha |V|/2`$ vertices by incidence counting. No edge joins opposite pure colors since adjacent links share a line. Expansion applied to the smaller pure class and bounded degree thus force linearly many mixed vertices anyway. At each such vertex some row or column is mixed, since otherwise the rectangular array is constant. Hence there are linearly many edges whose shared line is mixed.

For a shared row, the restrictions of the two endpoint check spaces to the overlap are exactly $`C_B`$ and $`C_B^\perp`$ in matching coordinates by the link formulas in LZ Section 4. The first factors have full support since their dual distances exceed one. The TNC condition makes this line the entire overlap. If the restricted symplectic pairing on $`U`$ vanished for all such pairs then coordinate projection onto the selected part of that row would send $`C_B`$ into itself by duality. Subtracting the projection from the identity gives the complementary projection, a forbidden direct sum. The column case uses $`C_A`$.

Choose greedily a linear number of those edges with their endpoints at mutual graph distance greater than two between distinct pairs. Each selection discards only a degree-dependent constant. The corresponding pairs of checks give a diagonal identity minor for the restricted pairing since a square has diameter two. The radical of the pairing on $`S`$ contains $`S_U+S_{U^c}`$ by global commutation, so its rank is bounded above by $`\chi_U(S)`$. This proves the asserted sufficient condition.

## Reproduction

The finite script tests projection ranks and covers with actual cancellations on tiny split codes. It illustrates the two algebraic steps. The large-degree existence argument uses Theorem 9 and the distance union bound above.

## Context and sources

Chu proves the small-region estimate. I use the link geometry and the random component theorem of Leverrier and Zémor. The extra steps are a puncture-stable direct sum construction and a local commutation test detecting mixing across a cut.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10283) · [arXiv 2609.39705v1](https://arxiv.org/abs/2609.39705v1) · [arXiv 2202.13641](https://arxiv.org/abs/2202.13641)
