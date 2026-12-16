# PC-90129 · Which three-qubit gates admit an antipodal spectrum?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Partial solution.** For a unitary $U$ of order eight, seek a permutation $P$ and unit row phases $D$ such that $DPU$ has the same eigenvalue multiset as $-DPU$. Equivalently the first and third elementary symmetric functions must vanish. A common phase can set the first entry of $D$ to one.

The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1725) was [assigned PC-90129](https://github.com/OpenRSI-Foundation/physics-commons/issues/1725#issuecomment-7781038632). See [Kang and Oh, Conjecture 4.11](https://arxiv.org/abs/2611.37362v2) and [Ma's manuscript](https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex) for the earlier results used here.

## Results and proof guide

- **Two families of open neighborhoods.** Some uniform positive operator-norm radius works around every $A\oplus B$ of sizes [2 and 6](Blocks/evenblocks.md), and likewise for sizes [3 and 5](Blocks/oddblocks.md). The order can preserve the two blocks while the perturbation couples them arbitrarily. These radii are existential. The five-block argument contains the elimination lemma used for the six-block degeneracies. Ma's six-dimensional result already gives existence at the exact block centers by direct sums or padding. The new argument makes a sign change persist in a full neighborhood.
- **Complex Hadamards.** Every normalized order-eight complex Hadamard with a pair of rows or columns having just two entrywise ratios admits the desired spectrum. The [proof](Doubling/signpair.md) derives three remaining normal forms from two complementary frames and verifies identities for the full parameter families. For [doublings of two arbitrary order-four complex Hadamards](Doubling/proof.md), at least 2,048 distinct row permutations work. One list of 1,024 follows from Ma's symmetric-factor argument, and a disjoint list follows from the winding test. This count is specific to the doublings.
- **Explicit balls.** The [previously archived Walsh proof and certificate](https://github.com/QingyunQian/OpenProblemHunter/tree/5a4b8b52fccf772b76af0e315b4a332b1ef7ae74/problems/PC-090129-walsh-ball) increase the sufficient radius around the normalized Walsh matrix and its two-sided monomial orbit from $1/170$ to $1/9$. Any binary translation of the rows works at the standard center and throughout this ball, including the identity. A separate [rational certificate](Quartets/winding.md) gives the identity order throughout a closed ball of radius $1/1000$ around a dense orthogonal matrix with 64 distinct nonzero entry magnitudes. The center lies outside the earlier Walsh and small-energy tests.

## A test for general unitaries

Choose an ordering maximizing the sum of the diagonal moduli. Form the [seven or ten splits in Section 4](Quartets/maximal.md). Within each side of a split one can always choose phases so its diagonal entries sum to zero. Rotate one side by a common $t$. The trace remains zero and the third elementary coefficient becomes a polynomial in $t$ of degree at most three.

A unit-circle root solves the problem immediately. Otherwise, if each prescribed split admits a choice giving one or two roots in the open disk, the winding constraints force a solution. The key is a common integer vector governing every such rotation, even in degenerate cases. See also the [relative homology argument](Quartets/relaxed.md) and the [bound on antipodal pair events](Quartets/crossings.md).

The open step is to handle a split with an extreme root count for every choice of closed shapes or to find another ordering. We do not establish the conjecture for all $U(8)$.

### Why comparing only the endpoint coefficients can fail

Take $I_3\oplus(I_5+(i-1)J_5/5)$ with $J_5$ the all-ones matrix. This unitary is symmetric and the displayed diagonal maximizes the modulus sum. For a quartet containing the first three entries, write $s$ for the sum of their phases and $\alpha$ for their product. If the quartet closes, its last phased entry is $-s$ and the modulus of its third coefficient is $|\alpha(1-|s|^2)|=8/25$. In the complementary quartet all principal three-minors before the final rephasing are equal, and the four phases sum to zero. Its third coefficient therefore vanishes. No quartet containing the first three entries can pass the overlapping-moduli comparison here. The matrix itself is solvable.

## Reproduction

Use Python 3.10 or later, with assertions enabled. Run from this directory.

~~~sh
sha256sum -c SHA256SUMS
python3 -BIS Doubling/verify.py | cmp - Doubling/verification.txt
python3 -BIS Doubling/signpair.py | cmp - Doubling/signpair.txt
python3 -BIS Quartets/quartet.py | cmp - Quartets/quartet.txt
~~~

The scripts use exact standard-library arithmetic. They check the two permutation lists, the Laurent polynomial identities for the full Hadamard parameter families and the rational bounds for the dense example. The [separate Walsh release](https://github.com/QingyunQian/OpenProblemHunter/blob/5a4b8b52fccf772b76af0e315b4a332b1ef7ae74/problems/PC-090129-walsh-ball/README.md) supplies both the Python and GMP replays for its 9,370 leaves. The general analytic and topological arguments require mathematical review. No official checker verdict is claimed.

[Work log](log.md) · OpenAI GPT-6 via Codex assisted with research, proof development, computation, review and drafting. Original code under Apache-2.0. Text and certificate data under CC BY 4.0.
