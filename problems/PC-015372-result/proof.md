# Accuracy and required gap are independent selectors even for one fixed state

The joint selection problem for the stated gate proxies. I give a finite characterization of the filtration, exact steps of macroscopic height, and states for which simultaneously increasing the two parameters both admits and excludes entire neighborhoods of decompositions.

For any two fixed tolerances strictly between zero and one half, in increasing order, one can choose two increasing extensive gap requirements so that neither acceptable set contains the other. The coarse change survives a fixed perturbation of the component vectors. No universal tradeoff preserving the selected set is possible.

## Exact filtration

For a pair let $`f_j`$ and $`g_j`$ be the largest half expectation difference and largest average absolute cross amplitude, respectively, at budget at most $`j`$. These profiles are attained by compactness and become one at a finite synthesis budget. For integer required gap $`B\ge1`$ acceptance of a pair at tolerance $`e`$ is equivalent to

```math
e\in\bigcup_{j\ge1}[1-f_j,\infty)\cap(-\infty,g_{j+B-1}).
```

Indeed $`C_D\le j`$ and $`C_I\ge j+B`$ suffice, and one can take $`j=C_D`$ for necessity. Intersect over all pairs. This gives a finite profile rule for any state and decomposition, including the strict endpoint convention. Profiles can be computed in principle by polynomial quantifier elimination over the real and imaginary gate entries for algebraic inputs. The rule does not imply a common tradeoff across different decompositions.

## Incomparable choices

Fix $`0<e_1<e_2<1/2`$ and any $`h`$ strictly between them. Use two registers. On the first choose

```math
a=|0^{8m}\rangle,\qquad
 b=h|1^{2m}0^{6m}\rangle+\sqrt{1-h^2}|1^{8m}\rangle.
```

On the second take $`c,d`$ the all-zero and all-one words on $`4m`$ bits. Write $`P=(a+b)/\sqrt2`$, $`Q=(c+d)/\sqrt2`$. The same vector $`P\otimes Q`$ has decompositions

```math
\mathcal A=(aQ,bQ),\qquad \mathcal B=(Pc,Pd)
```

with equal weights. For both, one Z distinguishes exactly. A budget of $`j`$ gates can touch at most $`2j`$ bits, even with all-to-all connectivity and an arbitrary common spectator. In the first pair neither word can contribute to the cross amplitudes below $`m`$ gates. Below $`4m`$ only the short word can contribute, giving average at most $`h`$. This is attained from $`m`$ onward by paired X flips. At $`4m`$ the long flip achieves at least $`\sqrt{1-h^2}>1/2`$. In the second pair a transition requires and is achieved by $`2m`$ gates. Thus for $`0<e<1/2`$ the gaps are

```math
D_{\mathcal A}(e)=\begin{cases}m-1&e\le h,\\4m-1&e>h,\end{cases}
 \qquad D_{\mathcal B}(e)=2m-1 .
```

At $`(e_1,\lfloor3m/2\rfloor)`$ only the second of these two passes, while at $`(e_2,3m)`$ only the first passes for large $`m`$. The construction works even for arbitrarily close fixed tolerances. The two frames have all cross overlaps of modulus $`1/2`$.

Every profile changes by at most $`2\eta`$ when each input vector changes by at most $`\eta`$ in norm, including arbitrary phases chosen before comparison. This follows by expanding matrix elements and taking maxima. Choose $`2\eta`$ smaller than $`e_1,h-e_1,e_2-h,\sqrt{1-h^2}-e_2,1-e_2`$. The same pass and fail comparisons persist throughout those neighborhoods among orthogonal decompositions of the given state. Taking additional tensor factors with independently placed transition levels gives arbitrarily many distinct jumps in the collection of profiles for a single state.

## Product versus random

For comparison take $`a=0^N`$ in ket notation and $`b`$ Haar in its orthogonal complement, dimension $`d-1`$ with $`d=2^N`$. A reflection testing whether the first $`r`$ bits are zero attains half-difference $`1-p`$ where $`\mathbb E p=(2^{N-r}-1)/(d-1)`$. For fixed $`e`$ choose $`2^{-r}<e/2`$. The variance of this projection weight is at most $`1/d`$ by the uniform complex sphere second moment. Thus the distinguishability cost is bounded in probability by a constant depending only on $`e`$, since the reflection acts on fixed $`r`$ bits.

For a fixed circuit either cross amplitude has probability at most $`(1-e^2/4)^{d-2}`$ of exceeding $`e/2`$, by the same sphere law. A gate net at radius $`e/(2j)`$ per gate has at most $`(C N^2(Cj/e)^{32})^j`$ words by coordinate covering of two-qubit unitaries. Telescoping and a union bound show that the interference cost exceeds $`c_e 2^N/N`$ with probability tending to one for sufficiently small $`c_e>0`$. An upper bound $`O(\operatorname{poly}(N)2^N)`$ follows by preparing the pair by two-level eliminations and conjugating a swap. Thus in this family all tolerances in any fixed compact subinterval of $`(0,1/2)`$ pass sub-$`2^N/N`$ gaps with high probability by monotonicity. This stability contrasts with the exact discontinuities above.

## Context and sources

The question and definitions are from Riedel and Taylor–McCulloch. The example combines a variable-amplitude early transition with a second record of fixed cost. No earlier Commons answer was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15372) · [arXiv 2506.15663](https://arxiv.org/abs/2506.15663) · [arXiv 2308.04494](https://arxiv.org/abs/2308.04494)
