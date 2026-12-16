# Eleven occupied sources

At weight at most 35, eleven occupied sources cost at least $11\cdot3=33$. At most two sources can exceed degree three. Mark every such source and, if necessary, enough degree-three sources to make exactly two marks. This covers one degree-five source, two degree-four sources, and all lighter cases. A twelfth occupied source would cost at least 36.

## A cyclic cover with two marked sources

Each template has five sources. Its first four sources in increasing order have the ordinary local equations. The last source, always 16, has extra constraints described below. A template covers a marked support if a simultaneous translate of its five sources lies inside the support and both marks lie among the translated first four. Translating back preserves both check and stabilizer spaces, hence the property of having a nonzero logical tag even if the tag itself changes.

The 31 masks in [eleven.cpp](eleven.cpp) and [eleven.py](eleven.py) use bit $i$ for source $i$. To reproduce their selection, enumerate the $\binom{16}{4}=1820$ candidate four-tuples from sources 0 through 15, append source 16, and repeatedly choose the template covering the most previously uncovered placements. Break ties by taking the lexicographically largest increasing four-tuple. The completeness checks do not rely on the selection algorithm.

For any unordered pair of marks on the cycle of length 17, a unique translation takes them to $\{0,k\}$ with $1\le k\le 8$. The search program directly checks all $8\binom{15}{9}=40040$ placements in this normalization. The Python audit independently checks all $\binom{17}{11}\binom{11}{2}=680680$ marked placements without normalizing. For every support, it collects the eligible pairs among the first four sources of every contained translate, and requires that their union equal the complete set of 55 pairs.

## Restricting the fifth source

At each left source put the 36 incident positions in a six-by-six array using index $6i+j$. Both programs enumerate the 48 triples whose nine-bit labels XOR to zero and check that every such triple lies in a single row or a single column. The fifth source of a covering template is unmarked, so it must carry a triple. Mode zero requires each row to have zero XOR separately. Mode one does the same for columns. Each mode implies the ordinary local equation, and their union covers every allowed triple. The free systems may admit additional possibilities, all of which are tested by physical weight. The independent rank computation uses the 180 physical columns, four ordinary nine-bit blocks, six nine-bit blocks for the fifth source and all 153 target equations.

## Matching

The six exterior occupied sources are all unmarked and have degree three. Place them among the twelve remaining sources in order $a<b<c<d<e<f$. For each position, project all 48 local triples through the free system. Immediately before queries beginning at $d$, the table contains exactly the triples ending before $d$. The hash is linear over the binary field and retains all collisions. Exact residuals, tags and Gray-code completions are checked as in the [smaller cases](small.md). The 18 exterior bits and the five free physical masks are disjoint, so the total weight equals 18 plus the five mask weights.

Each sector has $31\cdot2=62$ systems with $62\binom{9}{3}48^3=575{,}963{,}136$ table insertions and equally many queries in total. Each packed index is below $12\cdot48=576$ and fits in ten bits. The [124 records](eleven.trace) list sector with source orientation, support size, zero-based system index, nullity, affine families with a possible nonzero tag, assignments, qualifying hits and a diagnostic count at 36. The [totals](eleven.txt) give zero qualifying hits through weight 35. The diagnostic count does not establish coverage at 36.
