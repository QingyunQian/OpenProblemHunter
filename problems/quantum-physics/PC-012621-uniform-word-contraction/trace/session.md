# Research session · PC-12621

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:11:01 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/631.json) · PC-012621

Let ℋ = ℋ₀ ⊕ ℋ₁ be a finite-dimensional Hilbert space of dimension D = D₀ + D₁ partitioned by two macroscopic orthogonal projectors Π₀ and Π₁ weakly coupled by a chaotic Hamiltonian H. Starting from a pure initial state |Ψ₀⟩ (such as a Haar-random state in one sector or an energy eigenstate), form elementary history states |ψ'(x_L, …, x₁)⟩ = Π_{x_L} U_Δt ⋯ Π_{x₁} U_Δt |Ψ₀⟩ with U_Δt = exp(−iHΔt) at fixed step Δt, and normalize nonzero states to |ψ(x_L, …, x₁)⟩. Restrict to histories of length L ending in the same final sector x_L in the long-history regime 2ᴸ ≫ D, and examine the overlap magnitude |⟨ψ(x_L; h)|ψ(x_L; h')⟩| as a function of the prior binary sequences h = (x_{L−1}, …, x₁) and h' = (x'_{L−1}, …, x'₁) in {0,1}ᴸ⁻¹. Is the statistical decay of this overlap governed by the full Hamming distance Δ_{h,h'} = ∑_{i=1}^{L−1} |x_i − x'_i| across all prior steps, or is it captured by a Markovian truncation depending only on a bounded recent suffix (x_{L−1}, …, x_{L−m}) of length m ≪ L? Equivalently, when the recent suffix of length m is matched between h and h', quantify how strongly the conditional overlap distribution still depends on the early-time Hamming distance over indices 1 ≤ i < L − m.

## 2027-01-01 18:54:07 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/8768 [PC-12621] Solution: Conditional overlap distributions and qualitative memory in fixed dimension (partial result)
```

## 2027-01-01 18:54:10 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/13983 [PC-12621] Solution: An exponential matched-suffix estimate for Born-weighted histories with a fixed propagator
```

## 2027-01-01 19:10:51 UTC · Uniform counting test

```text
Bound the worst-direction log expansion of determinant-normalized two-dimensional sector blocks. Classify bad inputs by their projection on the larger switch singular vector and count bad switches over twelve steps.
```

## 2027-01-01 19:10:51 UTC · Manuscript and verification notes

## A distributional certificate for a single fixed propagator

Let all four two-by-two transition blocks $U_{ji}$ be invertible. Start after any two nonzero prefixes on the required early Hamming shell. Use independent fair bits for the shared suffix, then the prescribed final sector. This is uniform counting of the corresponding words because no continuation vanishes. Put $M_{ji}=U_{ji}/\sqrt{|\det U_{ji}|}$ and let $b$ bound the logs of the norms of these matrices and their inverses.

For each starting label and unit vector require, for some integer $N$,
$$
2^{-N}\sum_{w\in\{0,1\}^N}\log\|M_w x\|\ge a>0
$$
with products in time order, updating the label. This is a finite positive-polynomial test by exponentiating twice and minimizing on a real unit sphere in four coordinates. A certified net also works since log norms have Lipschitz bound $e^{2Nb}$ on that sphere by the singular value bounds.

For two rays set $d(x,y)=\sqrt{1-|\langle x,y\rangle|^2}$. After the first shared bit they are in the same sector. On each subsequent full block of $N$ shared bits the distance is multiplied by $\exp(-Z)$ with
$Z=\log\|M_w x\|+\log\|M_w y\|$ on current unit inputs, by the two-dimensional determinant identity. Conditional mean is at least $2a$ and $|Z|\le 2Nb$. Choose $0<p\le1$ with $2pN^2 b^2 e^{2pNb}\le a$ and $pa<1$. Taylor expansion gives conditional mean multiplier for $d^p$ at most $1-pa$. Thus for $m\ge1$,
$$
\mathbb E(1-|\langle x_f,y_f\rangle|)
\le e^{2pNb}(1-pa)^{\lfloor(m-1)/N\rfloor}.
$$
The last incomplete block and final step use at most $N$ transitions. This bounds Wasserstein distance to the point mass at one, so twice the bound controls the distance between any two shells. Tail probabilities follow by division by the chosen deficit. No resampling of the Hamiltonian occurs.

## A nonempty weak-transition regime

Take a real rotation $R$ through $\pi/6$ and the unitary
$$
U=\operatorname{diag}(R,R)
\begin{pmatrix} C&-S\\S&C\end{pmatrix},
\quad S=u\operatorname{diag}(1,\eta),\qquad C=(I-S^2)^{1/2}
$$
with $0<u<1/10$ and $0<\eta\le10^{-4}$. It is realized by a fixed Hamiltonian via the principal logarithm, continuous at $u=0$ where it decouples. Call an input bad if $|x_1|<1/10$. From a bad input a stay is good, by the reverse triangle inequality on the first component of $RCx$. From a good input a switch produces, up to phase, a vector within $0.003$ of $Re_1$, since the smaller to larger component ratio before rotation is at most $10\eta$. This is good and stays good after a further stay ($R^2e_1$ has first component $1/2$ and $\|C-I\|<0.006$). A further switch is good as well.

Thus at each step after the first the probability of bad input is at most $1/2$, since at least one choice is good. For steps four and later it is at most $3/8$. Indeed two steps back the input was good with probability at least $1/2$. If then good and a switch was made, both next choices ensure good input at the present step, saving at least $1/8$ over the half bound. Over **sixteen** steps the expected number of bad inputs is at most $1+2/2+13(3/8)=55/8$. The expected number of switches from bad inputs is at most $55/16$.

With $L=\log(1/\eta)$ a normalized switch gives log gain at least $L/2-\log 10$ on good inputs and $-L/2$ on bad ones. Each stay gives at least $-0.01$. There are eight switches in expectation. We can take
$$
N=16,\qquad a=(4-55/16)L-8\log 10-0.16
$$
whenever positive, for example $\eta=e^{-40}$. Strictness at small enough $\eta$ leaves an open set of unitary perturbations by compactness. No chaoticity claim is needed for this explicit test.

The random-suffix qualifier matters even here. For any prescribed common continuation including the final bit the product is invertible. Two incoming rays in its right singular basis have orthogonal outputs, whereas identical inputs give overlap one. If the common part starts immediately after two different first labels, choose the two sector components after the first global step by pulling those desired rays back through the respective first common blocks, then apply $U^\dagger$ to obtain one initial superposition. Comparing the two branches realizes distance one in the early labels, while pairing either with itself realizes zero. The initial state in this worst-case example may depend on the word.

Checked the first three exceptional steps in the bad-input count, the factor one half for switches, determinant normalization, and the final fixed-label cost. The argument uses sixteen-step blocks and gives a strictly positive bound at log anisotropy forty.

## 2027-01-01 19:11:08 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status partially_resolved. Title matches:
#8768 closed [PC-12621] Solution: Conditional overlap distributions and qualitative memory in fixed dimension (partial result)
#13983 closed [PC-12621] Solution: An exponential matched-suffix estimate for Born-weighted histories with a fixed propagator
```

## 2027-01-01 18:46:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were #8768, #13983. Official solution entries consulted at this stage were #13983, #8768.

## 2027-01-01 19:11:08 UTC · Scope after checks

Uniform counts in the two-sector, two-dimensional-per-sector experiment. A sufficient finite test and an open set of fixed weakly coupled propagators, with a bound uniform over all nonempty early Hamming shells.

Checked the first three exceptional steps in the bad-input count, the factor one half for switches, determinant normalization, and the final fixed-label cost. The argument uses sixteen-step blocks and gives a strictly positive bound at log anisotropy forty.
