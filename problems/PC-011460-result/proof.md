# All sequential nondisturbance complexes with minimal nonfaces of size at most four

A realization theorem with one common instrument assignment on faces and instrument-independent impossibility on every nonface, through rank four of the minimal obstructions.

A transient qubit feeds a classical register. Parity-conditioned word laws agree on the required shorter records, yet full NSIT would fix a nonzero effect confined to the qubit. Equality in a channel contraction forbids this. Direct sums combine arbitrarily many overlapping obstructions.

## One forbidden set

Let $`k=3`$ or $`4`$. Use a direct sum of a transient qubit T and one-dimensional flags labeled by binary words $`w`$ with $`|w|\le k-2`$ (set D). On flags all k observables read their corresponding bit. Put $`h=k-|w|`$. For each possible first measurement $`i`$ introduce a word law uniform on

```math
0<h<k,\qquad w_i=h\bmod 2.
```

Equivalently the bits other than i have an odd number of zeros, with the all-zero full word removed if present. Before removal the other bits are uniform subject to this parity and bit i is free. Thus the laws agree on every marginal of size at most $`k-2`$, since at least one parity bit is missing. Removing a common atom preserves agreement. Their mean weights are $`3/2`$ and $`16/7`$, strictly above $`k-2`$. Every supported word with bit i reset to zero belongs to D.

On T turn each law into a word POVM as follows. Mix the scalar law times identity with weight $`1/20`$ of a common uniform law on zero and the k singletons times identity (original weight $`19/20`$). Add $`\epsilon R_j`$ to singleton j and subtract $`\epsilon\sum_j R_j`$ from zero, where $`R_j=\cos(j\pi/(k+1))Z+\sin(j\pi/(k+1))X`$, $`j=1,\ldots,k`$, $`\epsilon=1/10000`$. All effects are positive by the norm bound $`k\epsilon<1/[20(k+1)]`$. Agreement on small marginals persists. Define $`Q_j`$ on T by the corresponding bit marginal. Each pair has noncommuting effects, and the sum of the one-effects strictly exceeds $`(k-2)I`$ there. This follows even on dropping the common law's positive contribution and subtracting $`k\epsilon`$.

The chosen instrument measures the direct-sum label first. On flags it reads without change. On T, when asked for i, use word POVM i, announce its i bit and prepare the flag with that bit set to zero. In any distinct sequence the outcomes on T have exactly the word marginal for the first index. For sequences of length at most $`k-1`$, deletion of the first leaves at most $`k-2`$ indices and hence gives the correct common marginal. Deleting later indices just marginalizes the word. This proves simultaneous all-order NSIT on all proper subsets, including arbitrary input coherences.

## No alternative instruments can repair the full set

Assume full NSIT and fix one complete order. Its one-site marginals imply expected weight above $`k-2`$ on T. Some omission i therefore gives a nonzero effect E for all remaining bits to be one in the inherited order. NSIT identifies it with the effect of that shorter experiment and, by prepending i, implies $`\Lambda_i^*(E)=E`$. It vanishes on every flag since at least one of the remaining bits there is zero with certainty. Positivity then confines E to T.

For any Kraus family $`K_l`$ of the outcome-resolved instrument i, every $`K_l`$ preserves the top eigenspace of E by equality in $`E\le\|E\|I`$ and trace preservation. If that space is T, the restricted qubit channel fixes every other bit effect by pair NSIT. Two nonparallel Pauli directions are fixed, which forces each restricted Kraus operator scalar. Indeed the two eigenspaces of each fixed Pauli are separately invariant by the same maximum argument, applied also to its negative.

Otherwise take its top unit vector $`e`$ and orthogonal partner $`f`$ in T. Write $`K_l e=a_l e`$, $`K_l f=b_l e+d_l f+g_l`$ with $`g_l`$ on the flags. Trace preservation gives $`\sum|a_l|^2=1`$, $`\sum\bar a_l b_l=0`$. Some other bit effect has nonzero $`ef`$ entry since the others do not mutually commute. Its fixed $`ef`$ entry implies $`\sum\bar a_l d_l=1`$, since it has no flag cross terms. Cauchy and $`\sum\|K_l f\|^2=1`$ force $`d_l=a_l`$, $`b_l=g_l=0`$. In both cases each outcome effect of i is scalar on T, contradicting its prescribed marginal.

## Combining obstructions

For a two-element forbidden set use incompatible sharp X and Z measurements (a channel measuring X cannot preserve both Z eigenlines unless its outcome effects are Z diagonal). Take one direct-sum block per minimal nonface. Outside the designated indices in each block use a constant outcome and identity channel. Include the block label in every outcome. The face instruments first read the common label then use the block prescription. Conversely any full NSIT implementation on a forbidden set must preserve each block because the other observables' label projections are fixed, so every Kraus operator preserves each block. Restriction contradicts the single-block proof. The empty list of obstructions needs only constant observables.

For $`k=5`$ the unmodified parity law has mean $`5/2<3`$. The crucial high-weight implication then fails. This limits the present proof only.

## Context and sources

The state-independent sequential criterion comes from the nondisturbance framework of 1812.02346 and the card. The construction uses instruments and proves the quantifier over alternative implementations. Static joint measurability alone would not establish this.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11460) · [arXiv 1812.02346](https://arxiv.org/abs/1812.02346)
