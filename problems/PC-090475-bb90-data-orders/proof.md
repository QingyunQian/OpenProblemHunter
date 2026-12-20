# A necessary aperiodicity condition for BB90 at circuit distance ten

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Result for [PC-90475](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90475), [Physics Commons proposal 3708](https://github.com/OpenRSI-Foundation/physics-commons/issues/3708). The first author also proposed this problem. The general question remains open in this note.

## Result

In the specified depth-seven, one-ancilla, six-cycle memory experiment, record at each data qubit the six incident checks in order of interaction, ignoring the idle layer. Identify translated checks by translating their cell coordinates and keeping their types. Let $D$ denote this ordered array on both blocks.

**Theorem.** If any nonzero translation in $G=\mathbb Z_{15}\times\mathbb Z_3$ preserves $D$, then $d_{\rm circ}\le9$. The ancilla orders and idle-slot pattern need not have this symmetry. In particular, a distance-ten schedule would need all 45 translates of its data orders to be distinct.

**Further necessary conditions, with no symmetry assumption.** At each gate write $f$ for the number of opposite-type checks that have already interacted with its data qubit in the cycle. Along every data wire the sequence must be $011223$. Along each check wire it must be $011123$ or $012223$. In the first case the idle layer belongs to $\{4,5,6\}$, in the second to $\{0,1,2\}$. No wire is idle in layer 3. Exactly 45 checks have each pattern, by counting the occurrences of digit 1 over the 90 data wires. The first and last gates on every check must use the same data block.

The [QArena record](https://qarena.ai/b/bbdcirc) includes schedules of distance 9 and reports the earlier exhaustive study of 8,496 uniform schedules. The theorem excludes all proper translation periods of the data orders, including many schedules outside that study. It neither gives an example of distance ten nor rules one out for trivial stabilizer of $D$.

## 1. Incidences and logical witnesses

Use zero-based cells $3i+j$, with each coordinate taken modulo its own length. Put $A=\{(9,0),(0,1),(0,2)\}$ and $B=\{(0,0),(2,0),(7,0)\}$. The check $X_c$ visits $L(c+A),R(c+B)$, and $Z_d$ visits $L(d-B),R(d-A)$. These conventions follow the [pinned proposal materials](https://github.com/QingyunQian/OpenProblemHunter/tree/7068039429861ee49f09468d1c1dbfff45d3f780/proposals/bivariate-bicycle-90-8-10-depth-7-circuit-distance). Inversion of cell labels followed by block exchange interchanges check types. For each check the nine overlapping opposite checks use its nine distinct left-right pairs, the edges of $K_{3,3}$. The nine sums in $A+B$ are distinct. Even crossing means the relative order on both shared data qubits is the same.

For either check type and every pair of its sites there is a weight-ten logical of that type containing the pair. This finite assertion is checked from the 558 X supports in [words](words), each written as one integer with qubit 0 the least significant bit. [audit.py](audit.py) rebuilds the checks, verifies ranks 41 and 41, verifies the syndrome and nonmembership in the stabilizer using low-pivot elimination, and checks coverage on all 90 checks including the inverted, exchanged Z family. [code90.py](code90.py) records the search by extending a partial support at a violated check and translating the outputs. Completeness of that search and a distance lower bound are unnecessary.

## 2. A fault after two or four gates

Consider $X$ faults in Z memory. The exchanged case is identical under Hadamard duality. A control X inserted immediately after the fourth CNOT of an X ancilla propagates to its last pair. Its X-basis measurement is unaffected. After the second CNOT the control instead hits the last four sites. This differs from the first pair by the X stabilizer. For a Z measurement in this cycle the contribution of the entire X check would be zero, since zero or two shared X gates precede their Z gates. Thus in syndrome calculations the latter fault acts as an effective first pair, with the same timing convention as the last pair.

Use a logical support containing the effective pair. Put an X error on each of its eight remaining data qubits. A data flip can be put before all, after all or in either gap among the three Z interactions, using a data idle fault or a Pauli with identity on the other wire at a CNOT. The reset and measurement layers also have the specified idle noise. A data X propagates to a Z target without spreading back, and does not propagate from the target of an X-check CNOT. The eight locations are on distinct data wires. They can be chosen separately from the ancilla-only fault. Only sites in the effective pair could collide at the second CNOT. For a last-pair attack choosing a flip at a boundary Z interaction or in the reset or measurement layer also avoids the fourth CNOT. All these elementary faults are allowed in the stated model.

Let the boundary of a pair consist of opposite checks meeting it exactly once. If the relative order is constant on the boundary, put all eight flips on the corresponding side of the cycle. No current measurement changes, since the logical has zero syndrome. The data end the cycle with the logical, possibly times the check itself. All subsequent stabilizers and the final parity tests are unchanged, but some logical outcome flips. This construction in an interior cycle has nine faults. Thus both the first and last pairs at every check must have **mixed** boundary signs in any counterexample to $d_{\rm circ}\le9$.

## 3. Local counting certificate

Associate the following integer with a gate in layer $t$ having label $f$. Rows are indexed by $t=0,\ldots,6$ and columns by $f=0,\ldots,3$.

$$
P=\begin{pmatrix}
-13&0&0&0\\
-13&5&0&0\\
-1&5&17&0\\
5&11&11&5\\
0&17&5&-1\\
0&0&5&-13\\
0&0&0&-13
\end{pmatrix}.
$$

Sum the six entries of each wire. Every data-wire sum is nonpositive. Every check-wire sum satisfying the mixed boundary condition is nonnegative. The two total sums count exactly the same gates with exactly the same labels. Therefore every sum vanishes.

Here are explicit finite tests for the inequalities and equality conditions. On data wires loop over the 20 type words and seven choices of the idle layer. Compute each $f$ by counting preceding opposite letters. Exactly 48 cases have score zero. In these cases each adjacent pair of ranks $(0,1),(2,3),(4,5)$ has opposite letters. On a check wire assign nine incoming bits to $K_{3,3}$, with 1 indicating that the opposite check acts earlier. Then its incidence labels are the six vertex degrees in these bits. Loop over all $2^9$ choices, all $6!$ orders and the seven gaps. Retain only mixed boundaries at both ends and $f\le t\le f+3$ at each site. The latter bound allows the two other same-type gates and a possible idle slot before this gate. There are 14,112 possibilities and 1,296 zero-score cases. The integer assertions in the first two functions of [audit.py](audit.py) verify the bounds and the patterns in the theorem.

In either reading direction replace $f$ by the number earlier in that direction, hence by $3-f$ for the reverse direction. The first site has label zero. The second has label one with a unique earlier opposite check $d$ on the boundary. Its other intersection with this check wire is at rank 5 for a pair in different blocks and at rank 4 for a pair in the same block. In the same-block case the pattern in this reading direction is $011123$. These facts are also checked exhaustively. In the $011123$ case the second gate has time 1 and therefore data rank 1 since it has label one. The multiplicities on the block of the two extreme gates are $(0,1,3)$ in this case and $(0,2,3)$ in the other case. Indeed the degrees on the two blocks sum to the same value. The complementary block then has degrees $(1,1,2)$ or $(1,2,2)$ respectively.

## 4. Repairing the single discrepancy

Read forward for the first-pair attack and backward for the last-pair attack. The baseline places all eight other errors before the three opposite interactions in the forward attack and after them in the backward attack. This leaves just the discrepancy at $d$. Changing the placement of an error toggles a prefix of the three opposite interactions in the chosen reading direction. The reading direction is only a way of indexing locations in the given circuit.

Write $S$ for the other eight sites of one of the certified logicals. The following two tests suffice for the proof.

* If $t\in S$ meets $d$ first among opposite interactions, toggle that one interaction.
* If $t\in S$ meets opposite checks in order $e,d,b$ and another $s\in S$ meets $e$ first, toggle the first two at $t$ and the first at $s$. The two changes at $e$ cancel.

Both moves change timing only, preserve the nine-fault cost and remove the discrepancy. They apply even when an opposite check meets the logical four times. The two sites in the second test must belong to the **same** logical. No claim that these tests detect every attack is needed.

## 5. From the local tests to a finite proof

[encoding.py](encoding.py) imposes necessary clauses only. Typing and indexing of its literals are as follows.

| Literal | Interpretation |
| --- | --- |
| b | Relative order of an overlapping X and Z check, shared by their two intersections |
| L | Check has forward pattern $011123$ |
| en, nx | The given incidence is first, respectively second, on its check in the indicated reading direction |
| deg | The incidence has label one in that reading direction |
| pn | The incidence has data rank 1 in that reading direction |
| el | The given check is the first of its type at this data qubit in that direction |
| w | This check starts in this direction with the indicated ordered pair and the given minority check |

Here en and nx use variable tag r, pn uses p and deg uses degone. Direction 0 is forward and 1 is backward. The first incidence on its check is exactly label zero, hence also the first at its data qubit. Label one occurs at data ranks 1 and 2. Its unique earlier opposite is first of its type. These observations give the data clauses. The check clauses use the degree lists in section 3. For example, an incoming edge at a label-one vertex ends at label 2 or 3. The label-2 case requires pattern $011123$ and the label-one vertex on the block of the extremes, as is seen from the two block lists. The other intersection at rank 4 or 5 and the same-block restriction give the boundary clauses.

The w variables are conjunctions of first site, second site and the incoming boundary sign. The minority check is indexed by its untranslated Z cell relative to the reference X check. All transports from this reference use translations and the inversion with block exchange. The two repair routines forbid an active w together with a successful repair. The second routine explicitly selects the second site from words already containing the first repair site. No assumption of existence of a global schedule for every satisfying assignment is made.

**Why one may impose a period on the auxiliary variables.** Suppose the data orders alone have a given period. Then b, all data ranks, first-of-type predicates, incidence labels, the extreme sites and each check pattern already repeat. For the remaining per-check choices, take one representative per orbit of checks and copy its choices of second and penultimate sites over that orbit. This is legitimate in the relaxed formula. The only variables which could depend on that choice are nx and w. Each clause involving such choices belongs to a **single** check, with all other inputs determined by the data orders. All logical tests translate with the check. There is no constraint relating the choices at two different checks. This step constructs a periodic assignment to the necessary clauses, without inferring a periodic physical schedule.

Every nonzero subgroup of $G$ contains a subgroup of order 3 or 5. The 3-torsion is a plane over the field of three elements, with four lines generated by $(0,1),(5,0),(5,1),(5,2)$. The unique subgroup of order 5 is generated by $(3,0)$. The five cell indices are therefore 1, 15, 16, 17, 9. [generate.py](generate.py) identifies variables along each such orbit by moving the anchor to its least cell, translating all other absolute indices by the same shift. Relative indices and directions are unchanged. Each quotient is inconsistent.

| Shift | Variables | Clauses | Verified empty clause ID |
| --- | ---: | ---: | ---: |
| 1 | 6,285 | 117,900 | 460,230 |
| 9 | 3,771 | 72,336 | 230,473 |
| 15 | 6,285 | 120,204 | 374,112 |
| 16 | 6,285 | 121,052 | 634,631 |
| 17 | 6,285 | 121,052 | 605,691 |

[check.cpp](check.cpp) verifies the LRAT additions by reverse unit propagation, retaining proved lemmas even after deletion messages. Every step assumes the negation of the proposed lemma and requires a conflict using previously available clauses only. It accepts only after proving the empty clause. The five contradictions prove the theorem. The empty-clause IDs are run-specific.

## 6. Independent controls and remaining question

[replay.py](replay.py) enumerates the 8,496 valid uniform schedules and propagates one explicit attack for each through six cycles. 7,056 admit the common-side test, 1,360 additional cases admit one repair, and the remaining 80 admit two. The program checks opposite-ancilla outcomes every cycle and nontrivial logical residue. This is a control for the physical interpretation, separate from the five contradictions.

For an arbitrary aperiodic array of data orders, the unrestricted necessary formula has not been decided here. A satisfying assignment alone would not establish distance ten. A valid schedule and a full circuit-distance lower bound would still be required. Conversely, a checked contradiction of the unrestricted necessary formula would settle nonexistence.
