# Eleven occupied sources

The minimum degree is three. Eleven occupied left vertices under the cutoff 33 therefore all have degree three. No larger left support can occur.

## Three cyclic templates

Use five distinguished left vertices, specified by masks 295, 1107 and 55. Bit zero refers to vertex zero. The masks were found greedily by choosing a five-set covering as many uncovered translation orbits of eleven-sets as possible. Both [eleven.cpp](eleven.cpp) and [eleven.py](eleven.py) directly check that each of the 12,376 eleven-sets contains a translate of at least one of these masks. Translate the support back and order the five distinguished vertices by increasing index.

At each left vertex put the 36 incident positions in a six-by-six array, using local index $6i+j$. Enumerating all triples of labels gives exactly 48 zero sums. The programs check that each triple lies in a single row or in a single column. The first four distinguished vertices are unrestricted apart from the local equations. At the fifth solve the six local equations in separate groups, one group per row in mode zero or per column in mode one. More precisely, each group must have XOR zero in the full nine-bit label space. Either mode implies the ordinary local equation. Their union includes every allowed triple. The two modes may include heavier choices as well. Thus three masks and two modes cover the case. The direct rank check uses all 180 physical columns, a separate nine-bit equation block for each group at the fifth site, four ordinary blocks, and all 153 target equations.

## Matching

Six further vertices among twelve have degree three. Enumerate the 48 available triples at each position and project their target syndromes through the free system. Order the occupied positions $a<b<c<d<e<f$. Immediately before querying triples beginning at $d$, the table includes all triples ending before $d$. The same fingerprint, exact residual, tag and Gray-code completion checks as in the [smaller cases](small.md) apply. The 18 exterior bits are disjoint from the five carried physical masks. Their total weight is checked, including any additional choices admitted in the distinguished slots.

Each sector makes $6\binom{9}{3}48^3=55{,}738{,}368$ insertions and as many queries. Each packed index is below $12\cdot48=576$ and fits in ten bits. The [twelve records](eleven.trace) give sector with source orientation, size, zero-based system index, nullity, affine families with a possible nonzero tag, assignments, qualifying hits and the diagnostic count at 34. [Totals](eleven.txt) show zero hits through 33. As elsewhere, the diagnostic count is outside the coverage claim.
