# PC-90094 | Exclusion of all nonzero kernel words below weight 16

The calculation in [bound.cpp](bound.cpp) searches the entire classical kernel of each check matrix. In particular it covers every nontrivial CSS logical in the opposite sector. The 16-column support controls use the same recursion on restricted inputs. The upper-bound rank tests are separate.

## Orbit reduction and parity

The loader checks that every column meets exactly one row in each of four groups of 49 rows, and that each row contains exactly one column from each of 16 blocks of 49. Summing the checks within a single row group gives the all-ones vector. Every kernel word has even weight. Thus it suffices to exclude weights 1 through 14.

Label a site by $g=7a+b$, representing $(a,b)$ modulo seven. In column block $k$, the incident row within group $j$ is $g+d_{k,j}$ in the group law. The loader checks this formula for every entry of its sparse input. Simultaneously translating all sites therefore permutes the check rows. Take the first occupied column block $k$ and translate any selected site of this block to zero. The branch rooted at column $49k$ starts with that column selected, with blocks below $k$ unavailable and all other columns of blocks at least $k$ available. The sixteen roots cover every nonempty kernel word up to translation.

## A counting bound on completions

Let $U$ be the set of currently odd rows, $m=|U|$, and $r=14-\text{depth}$ the remaining column budget. If more than $r$ rows are odd in a group, completion is impossible. If exactly $r$ are odd there, any completion must use all $r$ columns, each meeting an odd row in that group. Call such groups saturated. Restrict the available columns to those meeting an odd row in every saturated group for this step. If any odd row has no such incident column, return.

For a remaining candidate $c$, let $t_c$ count its incident odd rows. Denote by $n_i$ the number of candidates with $t_c=i$. Let $I$ count odd rows for which **every** incident candidate has $t_c=1$. Any completing set $R$ must use at least $I$ distinct one-hit columns, one per such row. Its total incidence with $U$ is at least $m$, since each odd row must be hit an odd number of times. Consequently

$$
m\le \sum_{c\in R} t_c
\le 2|R|+n_3+2n_4-I
\le 2r+n_3+2n_4-I .
$$

This gives the second pruning condition. The program accumulates six times the correction $n_3+2n_4-I$ while looping over odd rows. It subtracts six per isolated row, adds two per incidence of a column with at least three hits and one more per incidence of a four-hit column. A three-hit column contributes $3\cdot2=6$ and a four-hit column $4\cdot3=12$.

## Complete branching

Choose any odd row. The score in the program only selects which row to use. Every completion must contain one of its remaining candidates. For each candidate in increasing block order select it and exclude all earlier candidates at this row. Each completion belongs to the branch of its first selected candidate. The four availability bits for a column are changed together, so a selected column can never be reused. Upon return, the procedure restores all candidates changed at that level. Saturation filters are recomputed rather than permanently deleting other columns.

The child syndrome is the XOR of the parent syndrome and the column's four incidence bits. At depth 14, a nonempty syndrome is already rejected by the row-group test. A zero syndrome is a nonempty kernel word and records a hit immediately, even if further columns could be added. This stopping rule suffices for an existence test. Induction on the remaining budget proves that zero hits at all roots excludes every nonempty kernel word through weight 14.

## Representation and checks

For each odd row the 64 bits of `Incidences` are arranged as four masks of 16 blocks, one per row group. In mask $j$, bit $k$ is set exactly when the column of block $k$ incident to that row hits an odd row of group $j$. The scalar implementation uses seven seven-bit lookups per mask. With AVX-512 VBMI, `multishift` extracts the same bit as the sign bit of a byte by rotating the corresponding 64-bit word right by $(x-7)\bmod64$ for row index $x$. `-DBOUND_SCALAR` forces the lookup implementation. The threshold masks for at least two, three or four hits are ordinary bitwise Boolean formulas on these four masks, then intersected with the low 16 allowed bits. All checks run with integer arithmetic and no randomized tests.

| Check matrix | Kernel search | Nodes including all cutoffs | Nonempty words found through 14 |
|---|---|---:|---:|
| [Hx](bound_Hx.txt) | Z sector | 216,974,918 | 0 |
| [Hz](bound_Hz.txt) | X sector | 224,912,556 | 0 |

Each output row lists one root index, its hit count and the number of calls by depth. The separate `--control` mode starts with the first witness column, makes only the other fifteen support columns available, and raises the budget to 16. It requires exactly one hit at 16 and no earlier hits. This confirms detection on a positive case without claiming a full enumeration of weight-16 words.
