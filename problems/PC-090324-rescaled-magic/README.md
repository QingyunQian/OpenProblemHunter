# Decoding the factory noise before grouping by field symbol

For [PC-90324](https://github.com/OpenRSI-Foundation/physics-commons/issues/2944), put

$$
u=1-2p,\quad s=(1+u^8)/2,\quad e=(1-u^4)^2/(4s),\quad
\delta=\frac{42 h(e)}{\ln4095},
$$

where $h$ denotes binary entropy in nats. For $`0<p\le1/50`$ we obtain

$$
D_T(\rho_p)\ \ge\ \frac{s}{42}\left[\frac{58-189\delta}{131}\right]_+ .
$$

In particular $`D_T(\rho_{0.01})>0.00781596`$ and $`D_T(\rho_{0.02})>0.00314953`$. The first improves the guarantee of [#3135](https://github.com/OpenRSI-Foundation/physics-commons/issues/3135) by more than 40 percent. Reflection by a free $Z$ gives the corresponding high-$`p`$ bounds. We derive no matching converse.

## Inputs from the prior construction

We use the [pinned construction of Zhang and Cui](https://github.com/DelicateNorman/pc-90324/blob/605c3818a767624109af9a8350f1971be99b07bc/submission/proof.md), §§2–6. In particular:

* The eight-input parity factory succeeds with probability $s$. The accepted CCZ has linear Z faults on its three legs, with marginal $e$ on each. Accepted trials are independent conditional on the flag pattern. Within a trial no independence across legs is needed.
* Three encoded registers over $`F=\mathbb F_{4096}`$ use $N$ physical positions and $K$ logical symbols each. A physical phase at position $j$ is the sign of $`\operatorname{Tr}_{F/\mathbb F_2}(w_j x y z)`$ with $`w_j\ne0`$. Its fixed implementation consumes 42 accepted CCZ states. Without faults the logical phase layer and the four-bit packing give $4K$ perfect CCZ resources.
* Translation readout on each register gives the $`F`$-linear syndrome of a phase word in $F^N$ (all binary trace tests on a field-linear space determine all the field tests). Every set of $D=b-K-2g+1$ columns is independent by interpolation. At tower genus $g$, $K/g\to\beta$, $b/g\to64/3$, $`N/g\le63-\beta+o(1)`$, and $`N=\Theta(g)`$ for $`0<\beta<58/3`$.

The old decoder protects against a worst-case fraction of nonzero symbols. Our change uses a typical set of the original binary factory legs and independent field rescalings across positions.

## The rescaling

At each position choose independent uniform $`a_j,b_j\in F^\times`$ with fresh choices at distinct positions. Before the fixed phase, replace the three registers locally by

$$
(a_j x,\ b_j y,\ (a_jb_j)^{-1} z),
$$

and undo afterwards. These invertible binary maps are Clifford operations. The intended phase is invariant. In each register separately the unscaled phase error is a known linear function of its 42 binary fault indicators at that position, by the trace pairing and CCZ injection rule. Conjugation multiplies that symbol by the corresponding scalar. In each register the scalars are independent uniform nonzero field elements, independent of the unscaled faults. The three scalar lists need not be jointly independent.

Fix a register. For any $`\zeta>0`$ take a typical list of $42N$ Bernoulli-$`e`$ bits of size at most $`\exp[42N(h(e)+\zeta)]`$ with exponentially small miss probability. This follows by bounding empirical frequency in a fixed small interval and counting types. Map to unscaled error words and remove duplicates. Decode by matching the measured syndrome against the known rescaled list, with an arbitrary fallback on ties or no match.

Condition on any true listed word. For a different unscaled word, let $J$ be the nonempty support of the difference. If $`|J|\le D`$ the syndromes cannot agree. Otherwise expose all the scalars except those on any $D$ coordinates of $J$. Equality specifies at most one assignment of the remaining $D$ scaled differences, by independence of the corresponding columns. Its probability is at most $4095^{-D}$. Thus the block error averaged over rescalings is exponentially small if

$$
\liminf D/N>\delta.
$$

Indeed choose $\zeta$ sufficiently small and sum over competitors, then over the three registers. The estimate is on average over actual faults and choices, so one fixed triple of scalar lists per block size works. Alternatively it suffices to sample the scalars as part of the protocol. There is no charge of additional magic.

## Rate

It suffices to choose $`(58/3-\beta)/(63-\beta)>\delta`$. When the claimed rate is positive let $\beta$ approach $`(58/3-63\delta)/(1-\delta)`$ from below. The resulting guaranteed $K/N$ approaches $`(58-189\delta)/131`$. The internal seed and harvesting step of #3135 remain unchanged: use a vanishing fraction of raw inputs to prepare one T seed of vanishing error, then each correct CCZ gives two net T outputs while returning the seed. For $n$ raw inputs choose tower genus of order $\sqrt n$ and use full blocks from a fixed quota slightly below $sn/8$ accepted factories. All shortages and atypical blocks together have vanishing probability by concentration and the union bound. The single seed error counts once by trace norm contraction. Padding shortage cases by stabilizer outputs and discarding surplus yields a deterministic tensor length at every strict rate below $`sK/(42N)`$ in the limit. This proves the stated bound in the whole-output sense.

Run **python3 -IB check.py**. It counts all 256 factory patterns, verifies the flag probabilities, and certifies rate floors by rational logarithm intervals using the atanh series with geometric tail. It does not simulate the asymptotic code.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
