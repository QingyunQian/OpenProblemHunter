# PC-90073 · Excluding H41 words through weight 20

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

For [the fixed LS-H41-3X8 code](https://github.com/OpenRSI-Foundation/physics-commons/issues/1141), this computer-assisted result improves the lower bound by one. The new interval is

$$
21\le d_X=d_Z=d\le24.
$$

The exact distance remains open. The classical exclusion below starts from weight one. It needs no prior numerical lower bound.

## How the result transfers to the quantum code

Let $R=\mathbb F_2[x]/(x^{41}-1)$ and let $A$ be the $3\times8$ polynomial matrix in [instance.py](instance.py). The binary code $C=\ker A$ has length 328 and dimension 205. The coefficient of $x^t$ in block $i$ is physical position $41i+t$, with zero-based indices. Each line in [columns.txt](columns.txt) is a column of $A$ encoded by three integers with exponent zero at the least significant bit. The script reconstructs the full quantum checks from the [pinned matrix data](https://github.com/yeon-lee/QEDist/blob/dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0/examples/catalogue/paper/LS-H41-3X8.json), compares their sparse-array digests, and extracts this same classical check from the first 123 rows and first 328 columns of $H_Z$.

The quantum step uses the [pinned H41 reduction, sections 3–5](https://github.com/QingyunQian/OpenProblemHunter/blob/56665d8a44fb3731d6eb83f2365db317ed7bd2d5/problems/PC-090073-h41-distance/spectrum/proof.md). In its notation the equations imposed by $H_Z$ on an X-error support are

$$
\sum_i A_{ki}U_{ji}=\sum_r A_{rj}^{*}Y_{rk},\qquad p^*(x)=p(x^{-1}).
$$

Here $U$ is an $8\times8$ light array and $Y$ a $3\times3$ heavy array. The reduction classifies all solutions of weight at most 24 with $Y\ne0$ as stabilizers. With $Y=0$, every nonzero row of $U$ is a nonzero word in $C$. Thus excluding all nonzero words of $C$ through 20 excludes all nontrivial X logicals there. The checked transposition of both arrays gives the Z statement. The same reduction proves that a single light row carrying a minimum classical word up to 24 is nontrivial, so $d=d(C)$. Independently, [instance.txt](instance.txt) gives weight-24 supports with zero syndrome and stabilizer rank increasing from 984 to 985 in each sector. The present package rechecks the matrices and these witnesses. The heavy-array classification and its reproducible computation are in the [earlier package](https://github.com/QingyunQian/OpenProblemHunter/tree/56665d8a44fb3731d6eb83f2365db317ed7bd2d5/problems/PC-090073-h41-distance/spectrum).

## Exhaustive classical search

### Coverage of block weights

Evaluating $A$ at one gives $(I_3\mid0)$, so the first three block weights are even. There are

$$
N_w=\sum_{j=0}^{\lfloor w/2\rfloor}\binom{j+2}{2}\binom{w-2j+4}{4}
$$

possible profiles at weight $w$. Here $2j$ is the weight on the first three blocks. The two factors count weak compositions after dividing those three weights by two. Individual block capacities of 41 impose no further restrictions through 20.

Each batch selects two free blocks $f<g$. The six other blocks are called exterior. A line of [plan20.txt](plan20.txt) or [extra20.txt](extra20.txt) contains $f,g$, the query and insertion counts, one query profile, a table count $k$ and $k$ insertion profiles. These profiles are eight digits each. Within every query–insertion pair the two profiles have disjoint nonzero blocks and both vanish at $f,g$. Their sum prescribes the whole exterior.

The [audit](audit.py) first recovers all $N_{20}=166{,}023$ profiles from the main schedule with the free blocks among the two largest. To check every smaller weight it takes both schedules and assigns all admissible weights to the free blocks, allowing any order of block sizes. The union contains exactly $N_w$ profiles for each $w$ from 0 to 20, or 607,893 in total. Each enumerated profile obeys the weight and parity conditions, so equality of counts proves coverage. The heuristic used to group batches has no role in this implication.

### Cyclic enumeration of the two halves

For a nonempty half, choose the first block of smallest positive weight as its anchor. Generate its subsets in increasing index order and keep the least integer in each orbit under cyclic shift. The least representative always contains bit zero, since otherwise a one-step right shift decreases the integer. Each nonempty proper subset has orbit size 41 because 41 is prime. Other occupied blocks of the half are enumerated in full. Thus a nonempty half with prescribed weights $v_i$ produces exactly $\prod_i\binom{41}{v_i}/41$ entries. The empty half produces one entry. Both the audit and the search check the counts.

Removing $f,g$ leaves 246 positions, assigned consecutive labels 1 through 246. A zero byte terminates a shorter list. Each half has at most eight positions, so all its labels fit in 64 bits. Each append shifts by at most 48 bits because the largest block count is six. Fourteen scheduled halves use all eight bytes. The query and inserted halves normalize independently. A simultaneous rotation preserves the check equations and weight, so testing all 41 relative shifts includes every support up to this symmetry.

### Lookup and exact completion

Write $a_i$ for column $i$ of $A$. For an exterior half $v$, define the 41-bit polynomial

$$
D(v)=\sum_{i\ne f,g}\det(a_f,a_g,a_i)v_i\in R.
$$

If an inserted half $u$ and the query half $x^tv$ have a completion, multilinearity over $R$ implies $D(u)=x^tD(v)$. This is a necessary test without division in $R$. To make cyclic shifts share a key, [search.cpp](search.cpp) reduces each determinant modulo

$$
m=x^{20}+x^{19}+x^{17}+x^{16}+x^{14}+x^{11}+x^{10}+x^9+x^6+x^4+x^3+x+1.
$$

It verifies $m\mid x^{41}+1$ and that multiplication by $x$ partitions all nonzero residues into disjoint 41-cycles. The shift sending a nonzero residue to the chosen start of its cycle is applied to the full polynomial. At residue zero the program takes the least full rotation. Either rule gives the same 41-bit key on rotations.

The table stores all inserted entries in chains. The bucket is given by high bits of a 32-bit hash of the key. An OR mask records the low five hash bits present in each chain, one bit per possible value. The filter can reject only absent values. Both nodes and queries retain the full 32-bit hash. The queue drains every request, including its last partial group. For every equal-hash pair the engine rebuilds the stored determinant and checks exact equality at all 41 shifts.

For each surviving shift the full exterior syndrome is computed in 123 bits. Binary elimination on the 82 physical columns of the two free blocks yields a particular completion or an inconsistency. Each dependent column gives one homogeneous relation with its new coordinate set. These independent relations span the kernel by rank-nullity. The code visits every affine assignment by reflected Gray order. A nonzero assignment of total weight at most 20 prints the support and aborts, including when both exterior halves are empty.

The audit independently checks all 28 free-block ranks. The nullities are zero for three pairs, one for fifteen and two for ten. It also verifies that the determinant equations, augmented by the component parity equations outside the free pair, annihilate the free columns and have rank $123-\operatorname{rank}(A_{f,g})$ over $\mathbb F_2$. These tests therefore span the full annihilator. Because the exterior already respects those parities, every exact determinant match here must be consistent. The audit checks this identity and the multiplicative factor $2^{82-\operatorname{rank}(A_{f,g})}$ for the assignment count.

## Outcomes

| Schedule | Jobs | Batches | Queries | Insertions | Exact matches | Assignments |
|---|---:|---:|---:|---:|---:|---:|
| [Main](records.txt) | 31 | 4,818 | 47,586,955,537 | 13,793,233,305 | 20,586,401 | 57,932,568 |
| [Supplement](extra_records.txt) | 3 | 486 | 720,071,174 | 216,389,019 | 49,308 | 49,308 |
| Total | 34 | 5,304 | 48,307,026,711 | 14,009,622,324 | 20,635,709 | 57,981,876 |

All jobs exited successfully. **No nonzero word of weight at most 20 was found.** Assignments and matches include repetitions. Each record begins with a three-digit job ID, followed by $f,g$, batch count, queries, insertions, matches, consistent matches and assignments. The first two digits are $f,g$. The last digit is one for batches with more than 15,000,000 insertions and zero otherwise.

## Reproduction

Use a Linux system with Python 3.10 or later and GNU g++ with C++20 and unsigned 128-bit integers. Keep assertions enabled. The scripts use the standard library. Run from this directory.

```sh
python3 -BIS run.py --quick
python3 -BIS run.py --jobs 4
```

The quick check verifies [checksums](SHA256SUMS), reconstructs the matrices and witnesses, regenerates both schedules, compares the [audit](audit.txt) and runs [positive controls](controls.md). It skips the exhaustive searches. The second command also builds the engine and reruns every job in a fresh temporary directory, comparing all rows with the saved records. The default worker count is one. The three large jobs run one at a time, separate from the small jobs. The largest table has 174,824,000 entries, requiring about 3.1 GiB for nodes and bucket heads alone. Allow additional memory for the lists, compiler and interpreter. The full run is computationally expensive.

To check just the schedule and counters, run `python3 -BIS audit.py --extra`. To reproduce the quantum reduction, also run `sh run.sh` in the pinned spectrum package. See the [development log](log.md) for the corrected hash handling and the original run.
