# H41 · The quantum distance of the [[2993,1025]] cyclic lifted product

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

## 1. Statement and inputs

For the [fixed PC-90073 instance](https://github.com/OpenRSI-Foundation/physics-commons/issues/1141) under ideal syndrome measurement, both logical distances are **$d_X=d_Z=d=24$**. The cost is physical Hamming weight. The minimum includes all binary sums of logical representatives.

Use [LS-H41-3X8.json](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H41-3X8.json), SHA-256 `2606c1e5011aba024c57aef9c5a29422eb0cd25f32504a41abaa6b664317d910`. All coordinates below start at zero. We compared both sparse arrays and the sector-exchange permutation entry by entry with the [reconstruction](../spectrum/instance.py). The two check matrices are orthogonal, each with 984 independent rows. The dimension is $2993-2\cdot984=1025$.

The following X support from [the earlier calculation](../spectrum/instance.txt) has 24 positions.

    48 73 78 79 95 111 116 120 131 140 141 170
    181 183 185 189 199 243 245 249 299 300 308 324

Its Z counterpart under sector exchange is

    335 360 365 366 669 685 690 694 992 1001 1002 1318
    1329 1331 1333 1337 1347 1678 1680 1971 2308 2309 2317 2333

In each case the opposite syndrome vanishes and appending the word to its own check matrix increases rank to 985. See [input checks](check23.txt). This proves both upper bounds.

## 2. Why one classical exclusion is sufficient

Write $R=\mathbb F_2[x]/(x^{41}-1)$, with adjoint $a^*(x)=a(x^{-1})$. Denote the three-by-eight polynomial check by $A=(a_0,\ldots,a_7)$, with the three coefficients of each column stored on one line of [columns.txt](columns.txt) as 41-bit masks. Multiplication by $x$ rotates the bits by one. The first 123 binary rows of $H_Z$ restricted to the first 328 coordinates give its expansion. [audit.py](audit.py) compares every column. Its binary kernel $C$ has dimension $328-123=205$.

A word in $\ker H_Z$ has light part $U\in R^{8\times8}$ and heavy part $Y\in R^{3\times3}$. At $(j,k)$ the equations are
$$
\sum_i A_{ki}U_{ji}=\sum_r A_{rj}^*Y_{rk}.
$$
For $Y=0$, each light row is independently a word of $C$. Any nonzero support of weight at most 23 would contain a nonzero classical row of at most that weight.

For $Y\ne0$ we use the [finite classification, Sections 3–4](../spectrum/proof.md), replayed from its own inputs. That computation covers **all** nonempty heavy supports admitting a completion of total weight at most 24. It covers small heavy weights by subset enumeration, sparse triples of light rows by three-row inversion, and the remaining supports by single-row preimages with explicit degree and cost bounds. The remaining exceptions are either ruled out by refined preimage costs or exactly stabilizer rows. Uniqueness of their light completions needs only $d(C)\ge13$, proved separately there. In particular this reduction does not assume the new distance. Its complete [replay](../spectrum/run.sh) forms part of the full test here.

By the checked sector exchange the same reasoning applies to $\ker H_X$. The heavy classification also explains why the kernel minimum does not give the quantum distance. In each sector all 369 rows of weight 20 and 615 rows of weight 21 are distinct, have nonempty heavy part, and belong to the opposite kernel. The exclusion below shows they account for **every** nonzero word through weight 23. They all become zero in the logical quotient.

## 3. A finite cover including every word through weight 23

Write $p_i$ for the weight on polynomial coordinate $i$ of a classical word. Because $A(1)=(I_3\mid0)$, the first three weights are even. Select as free variables the two coordinates with highest weights, breaking ties by smaller index. Denote their ordered indices by $f<g$. They are later solved as 82 unrestricted bits. The other six coordinates are the exterior.

It suffices to generate the profiles of totals 22 and 23. For a smaller total increase the weight of its heaviest block by an even amount until reaching one of these two totals. This leaves the selected pair and the exterior weights unchanged. This padding is only a rule for generating profiles. No padding is imposed on the actual bits.

The [planner](replan.py) divides an exterior into two halves on disjoint block sets. Each batch has one query pattern and a list of compatible stored patterns. Reuse and the floating-point cost estimates affect the choice of split only. We independently enumerate every actual integer profile with total at most 23 using eight separators and one slack coordinate, select its free pair, and require its exterior to appear in the schedule. The count at total $w$ is also checked against
$$
\sum_{j=0}^{\lfloor w/2\rfloor}\binom{j+2}{2}\binom{w-2j+4}{4}.
$$

The [audited plan](check23.txt) covers 1,474,512 profiles, of which 365,040 have weight 23. There are 136,017 distinct exteriors including the free-pair choice. Individual exterior blocks have weight at most seven. The largest half has weight nine.

## 4. Aligning cyclic orbits

For a half $v$, form the polynomial
$$
D(v)=\sum_{i\notin\{f,g\}}\det(a_f,a_g,a_i)v_i.
$$
If two halves $v,z$ can be completed after rotating $z$ by $t$, then $D(v)=x^tD(z)$ by multilinearity in characteristic two. This uses no division in $R$.

A nonempty half of pattern $b$ has
$$
\frac{1}{41}\prod_i\binom{41}{b_i}
$$
representatives modulo simultaneous rotations. Choose the first block of highest positive weight and require its mask to be minimal among its rotations. Since 41 is prime and the mask is neither empty nor full, its orbit has length 41. The smallest rotation has its low bit set, since otherwise a right shift would reduce it. Enumerate all subsets of that block containing bit zero and test all 41 rotations. Other blocks range over all subsets of their prescribed weights. The empty half appears once. Independently normalizing the two halves removes only absolute rotation provided every compatible relative shift is tried.

To find those shifts we use
$$
m=x^{20}+x^{19}+x^{17}+x^{16}+x^{14}+x^{11}+x^{10}+x^9+x^6+x^4+x^3+x+1 .
$$
[Independent binary checks](independent.py) verify that $m$ divides $x^{41}+1$ and that multiplication by $x$ partitions all nonzero residues into 25,575 cycles of length 41. For nonzero residue let $r(d)$ be the shift taking the residue of determinant $d$ to the chosen representative of its cycle. The oriented key is $x^{r(d)}d$. For zero residue take the smallest rotation of the full determinant. Equal-up-to-shift determinants therefore have equal oriented keys. The program appends the 20-bit residue to the 41-bit determinant in each block list. Both are linear under XOR, and so these fields remain valid under combinations.

If both residues are nonzero then $D(v)=x^tD(z)$ forces $t=r(D(z))-r(D(v))\pmod{41}$, since the residues have period 41. The program tests the full determinant at that shift. If either residue vanishes it tests all 41 shifts, including the case of two zero determinants.

### No loss from the filters

The [main program](align.cpp) takes a 40-bit fingerprint of the oriented determinant. The low eight bits select a bin. In each bin it marks two bits (which can coincide) for every stored fingerprint. A query survives when its required bits are marked. The surviving queries in turn mark a second filter. An actual match passes both stages since its two fingerprints are identical. Extra collisions cost time only.

Surviving queries are inserted into a linear-probing table, including duplicates, in the first empty slots. No slot is deleted. Each surviving stored key traverses its probe sequence up to the first empty slot and invokes the full test for every equal key. The test decodes the original masks and compares the full determinant after the allowed rotations. The two halves occupy disjoint blocks. Empty halves and multiple equal determinants are retained.

## 5. Solving every affine family

At each exact alignment solve
$$
A_{\{f,g\}}w=A(v+x^tz).
$$
The 82 free columns are eliminated over $\mathbb F_2$ while carrying the corresponding preimages. A dependent column yields a kernel vector with a new leading coordinate, and the vectors so obtained are a basis. The rank of each pair is $80+\mathbf 1_{f<3}+\mathbf 1_{g<3}$ by direct binary elimination. [align.cpp](align.cpp) applies descending elimination to each of the 328 binary columns in advance. Each step adds a fixed pivot and its preimage multiplied by one bit of the current residual, doing nothing at a missing pivot. This is a linear transformation of the residual and preimage. Each column is checked by reconstruction. XOR of its resulting pairs over selected columns therefore gives the same residual and preimage as reducing the full target. A nonzero residual proves inconsistency, while zero gives a particular solution.

After consistency is established, add every kernel combination to the computed preimage, visiting all masks by binary reflected Gray code. The weights on free and exterior positions add because their supports are disjoint. Any nonzero word within the threshold causes a direct syndrome check, printed support and exit status 19 instead of a successful shard record.

There is a further consistency check. Map a 123-bit target $s$ to the determinant $\det(a_f,a_g,s)$ with its all-ones component removed, together with the evaluations $s_j(1)$ for $j<3$ outside the chosen pair. The free image lies in this kernel. The [independent low-pivot check](independent.txt) verifies the complementary ranks for every pair. Thus the kernel equals the free image. All exterior weights in the first three positions are even. Consequently every exact determinant match should be consistent, and the transcript auditor tests that identity.

### Indices, counters and record boundaries

Product indices use mixed radices, with the first digit changing fastest. Quotients and remainders recover the original block masks. Stored products use disjoint offset ranges with at most 200,000,000 entries in total per batch. Query indices use a 64-bit base and local 32-bit IDs on chunks of $2^{29}$. Every chunk is matched against the entire stored list. The 32-bit empty marker lies outside the local ID range. Even if every query in a chunk survives in one bin, rounding three times the count plus one up to a power of two fits an unsigned 32-bit integer.

[limits.py](limits.py) bounds all completion counters before the run. For a fixed query and a nonempty stored pattern, fix all stored blocks but one of maximum weight. The determinant map on the remaining block is injective on low-weight masks. In each of 168 cases an independent elimination finds either rank 41 or rank 40 with the all-ones mask spanning the kernel. Complementary masks cannot both have weight at most seven. Therefore the number of matches including rotations is at most the product of subset counts on the other stored blocks. Each absolute stored choice has a unique normalized representative and restoring shift. For an empty stored half allow all 41 shifts. Summing over query and stored patterns and multiplying by the pair kernel size gives the [precomputed bounds](bounds.txt), all below $2^{64}$.

## 6. Execution and conclusion

The [1,970 shard records](records23.txt) partition the batches of each of the 28 free pairs into contiguous half-open ranges. The auditor verifies each boundary, binomial orbit count, and rank multiplier. Counts below include repeated coverage.

| Batches | Queries | Insertions | Aligned matches | Consistent | Assignments |
|---:|---:|---:|---:|---:|---:|
| 5,618 | 2,088,939,858,024 | 353,610,421,465 | 10,941,696,370 | 10,941,696,370 | 17,441,905,454 |

No nonzero classical word through weight 23 occurred. The transcript checks are consistency tests. The proof requires execution of the search and the mixed-support classification. [Reproduction](README.md) gives the commands and cross-checks.

The two weight-24 logicals in Section 1 attain the lower bound. Thus **$d_X=d_Z=d(C)=d=24$**. The ordinary kernel minimum in either sector is 20, attained by exactly 369 stabilizer rows.

The [classification and quotient checks](../spectrum/proof.md) now describe the minimum logicals. Every weight-24 logical is a single light row carrying a minimum classical word, up to sector exchange. If $C_{24}$ counts the weight-24 words of $C$, the exact number of minimum classes in either sector is $8C_{24}$. Each such class has one representative through this weight. The [explicit list calculation](../spectrum/classes.txt) gives at least 4,920 inequivalent minimum classes per sector. Their span has dimension 1,020 and contains every minimum class. Determining the exact value of $C_{24}$ is unnecessary for the distance and is left open.
