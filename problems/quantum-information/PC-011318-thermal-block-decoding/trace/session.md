# Research session · PC-11318

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:11:01 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/565.json) · PC-011318

Consider a spatially local, translation-invariant chaotic quantum system in one spatial dimension with reflection symmetry of the Hamiltonian and equilibrium state, or in higher dimensions with spatial isotropy of both, prepared in a short-range entangled state with nearly uniform energy density and evolved under a time-independent Hamiltonian that thermalizes it. In the regime of linear growth in time for the von Neumann entanglement entropy of a large spatial region, divide the entropy production rate by the boundary area and by the equilibrium thermal entropy density at the same energy density to define the entanglement velocity v_E. For an interval, v_E = (dS/dt)/(2 s_th), with s_th the thermal entropy density. At the same equilibrium energy density, consider all bounded, operator-norm-one local probe pairs whose finite supports and operators are held fixed as time and separation grow. In each direction obtain the asymptotic ballistic speed from a fixed nonzero order-one squared-commutator contour for each pair admitting such a well-defined front, and take the supremum of these speeds after the individual large-time limits. Assume these contour speeds are well defined within the front crossover and that the supremum exists and is finite. By the specified spatial symmetry, the directional suprema coincide, and their common value is v_B. The symmetry requirement is motivated by asymmetric butterfly speeds such as those of Zhang and Khemani (arXiv:1909.03988). Mezei and Stanford (arXiv:1608.05101) discuss the emergent light-cone speed v_LC. Whenever both the entanglement speed and the thermal butterfly speed defined here are well defined, must v_E <= v_B hold?

## 2027-01-01 18:54:23 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/3925 [PC-11318] Solution: A thermal commutator tail bound on the entanglement velocity of an individual quench
```

## 2027-01-01 18:54:27 UTC · Previous submission

```text
https://github.com/OpenRSI-Foundation/physics-commons/issues/13686 [PC-11318] Solution: Sublinear integrated commutator tails suffice for almost every random product quench
```

## 2027-01-01 19:06:50 UTC · Literature search and source inspection

```text
entangling power unitary Schmidt strength operator entropy increase maximum entanglement tracial input
ancilla assisted entangling capacity gate Schmidt strength bipartite weak dimension entropy
https://arxiv.org/abs/1507.07775
https://arxiv.org/abs/math-ph/0506030
The disentangling power of unitaries (https://www.sciencedirect.com/science/article/abs/pii/S0375960107001648)
Chapter 3. The Entangling Capacity of Quantum Gates (https://mattleifer.info/wordpress/wp-content/uploads/2008/11/mleiferthesis.pdf#page=86)
Operator Entanglement and Scrambling Preview | Quantum Mechanics (https://qm.qft.org/many-body/operator-entanglement-scrambling/)
Before we start with the examples let us (https://www.mpq.mpg.de/6098285/MPQ-282.pdf#page=33)
Matrix realignment and partial-transpose approach to entangling power of quantum evolutions (https://www.researchgate.net/publication/2200658_Matrix_realignment_and_partial-transpose_approach_to_entangling
PHYSICAL REVIEW RESEARCH 2, 043126 (2020) (https://chaos.if.uj.edu.pl/~karol/pdf/JMZL20.pdf#page=4)
Construction and Local Equivalence of Dual-Unitary Operators: From Dynamical Maps to Quantum Combinatorial Designs (https://www.researchgate.net/publication/366453802_Construction_and_Local_Equivalence_of_
PHYSICAL REVIEW A 67, 042323 ~2003! (https://research-management.mq.edu.au/ws/portalfiles/portal/62177039/Publisher%20version%20%28open%20access%29.pdf#page=2)
```

## 2027-01-01 19:07:30 UTC · Literature search and source inspection

```text
thermofield double canonical purification Gibbs spin chain area law reflected entropy arxiv exponential clustering 1D
minimally entangled typical thermal states Gibbs sampling White METTS arxiv
https://arxiv.org/abs/0704.3906
Minimally entangled typical quantum states at finite temperature (https://arxiv.org/abs/0902.4475)
Minimally Entangled Typical Thermal State Algorithms (https://arxiv.org/abs/1002.1305)
Minimally entangled typical thermal state algorithms (https://iopscience.iop.org/article/10.1088/1367-2630/12/5/055026)
Neural network representation for minimally entangled typical thermal states (https://arxiv.org/abs/2204.11904)
# Minimally entangled typical quantum states at finite temperature (https://arxiv.org/pdf/0902.4475#page=1)
Improving matrix product state methods for long-range interactions (https://escholarship.org/content/qt68v9k4hh/qt68v9k4hh_noSplash_5f8e3751eb02edce5fec4052b9ffbac5.pdf#page=44)
Symmetric minimally entangled typical thermal states for canonical and grand-canonical ensembles (https://arxiv.org/abs/1701.03872)
Barthel group (https://barthel.phy.duke.edu/index_nojs.py?deflate=0602077_2305.19440_1407.0066_2407.21006_1701.03872_2303.08910_1512.04238_1804.09163_2411.19100_1301.2246_0905.0669_0802.3774_1508.03295_051
```

## 2027-01-01 19:09:05 UTC · Finite-temperature extension

```text
Read the interval-swap bound, variance lemma and window localization of #3925 and the random input statement of #13686. Combine separate block estimates by strong subadditivity on the unmeasured thermofield double, then measure the reference.
```

## 2027-01-01 19:09:05 UTC · Manuscript and verification notes

## Setting and assertion

Use a translation-invariant finite-range spin chain of fixed dimension $d$, finite $\beta\ge0$, thermal entropy density $s>0$, and natural logs. On large finite open chains purify the Gibbs state by vectorizing $\rho^{1/2}$. Measure each reference site in a fixed product basis. Conditioned on the full outcome $Z$ this gives a pure minimally entangled typical thermal state (METTS). Evolve the physical sites only. Work in the bulk thermodynamic limit at fixed region and time, or take corresponding upper limits of finite-volume ensemble bounds.

For unitary one-site Weyl bases define
$$
D=\sum_{|m|>r}(|m|-r)\sum_{P,Q}
\operatorname{Tr}\rho\,|[P_0,U^\dagger Q_m U]|^2,\quad
r=\lceil vt\rceil.
$$
Suppose $D=o(t)$ on a sequence tending to infinity. Then for intervals of length much larger than $t$ the mean of $(S_Z(I,t)-2sr)_+$ is $o(t)$ along that sequence. This implies the speed bound $v_E\le v$ almost surely for any specified such sequence of intervals with existing speed, by Markov's inequality and Fatou applied to exceedance indicators. It also applies with the long-interval limit first if that limit exists. Apply to countably many $v$ decreasing to the butterfly speed if the tail test holds there.

## A uniform bound for paired intervals

For any physical interval $B$ with matching reference $B'$, initially $S(BB')\le C_\beta$. To see this split the Hamiltonian across the two boundaries as $H_0+\sum_j L_j\otimes R_j$ with $H_0$ decoupled and $\sum_j\|L_j\|\|R_j\|=J_0=O(1)$. Expand $e^{-\beta H/2}$ by Duhamel about $H_0$. The sum of products of left and right Hilbert–Schmidt norms is bounded by
$\sqrt{Z_0}\exp(\beta J_0/2)$, by Schatten Hölder with exponents $2/u_i$ on imaginary-time fractions $u_i$ and the simplex factorial. The partition ratio satisfies $Z_0/Z\le e^{\beta J_0}$. Thus the Schmidt coefficient sum of the normalized vector is bounded by $e^{\beta J_0}$. Rényi entropy of order one half bounds the ordinary entropy. In particular measuring the reference gives mean initial interval entropy $O(1)$ by local measurement monotonicity across this paired cut.

## Recover one block at a time

Use the window reduction in [#3925, Sections 2–4](https://github.com/DTitovAI/physics-commons-research/blob/a69467c6aad49d8ba4f3d824e530bd85f4d3d44a/pc-11318-thermal-front/proof.md). Delete couplings across both cuts and undo the resulting separate evolution at the output, which leaves interval entropy invariant. Up to $o(1)$ entropy error uniformly in the input, this leaves two disjoint relative gates on windows of half-width $n=\lceil at\rceil$ for $a$ sufficiently above the Lieb–Robinson speed and $v$. This uses the summable shell estimate of Section 3 there, so no error proportional to the entire interval length occurs.

At either cut call the inside half-window $L$. Partition its portion at least $r$ sites behind the cut into disjoint intervals $B$ of length $k$ specified below, dropping a remainder shorter than $k$. Put $D_B$ equal to the sum of thermal squares in the assertion over input sites in $B$ and output sites on the opposite side. Counting pairs gives $\sum_B D_B\le D$. Equations (4), (7) and the channel following (7) of #3925 give, separately for each block, a channel on $L$ recovering the pre-gate $B$ with trace distance at most
$$
e_B=\min(1,C\sqrt{D_B}+C e^{-ct})
$$
even jointly with $B'$. Specifically (4) uses just the pairs involving the swapped interval, so one keeps that sum before replacing it by the global bound. The second window is initialized independently with the rotated thermal marginal. The physical input has exactly the required Gibbs marginal before reference measurement, and the other cut acts on neither $L$ nor $B'$. This uses the [interval variance lemma](https://github.com/DTitovAI/physics-commons-research/blob/a69467c6aad49d8ba4f3d824e530bd85f4d3d44a/pc-11318-thermal-front/variance.md).

Choose the block length adaptively by
$$
k=\max(1,\lfloor\sqrt{t/(1+D)}\rfloor).
$$
Then $k\to\infty$, $k=o(t)$ and $\sum_B k e_B=o(t)$ by Cauchy–Schwarz. Conditional entropy continuity and data processing imply for the unmeasured output
$$
S(B'|L)\le S_{\rm in}(B'|B)+O(1+k e_B)
\le -S_{\rm in}(B)+O_\beta(1+k e_B).
$$
No simultaneous decoding is required. If $F$ is the union of these reference blocks, strong subadditivity gives
$$
S(F|L)\le -s(n-r)+o(t),
$$
using $S_{\rm in}(B)=sk+o(k)$ and $O(t/k)$ blocks. The physical marginal of $L$ has entropy at most $sn+o(t)$ by Section 3 of #3925 (also by stationarity followed by the cut evolution, with only bounded input mutual information across the far endpoint in the window estimate). Consequently $S(FL)\le sr+o(t)$.

## Measurement and the two cuts

Measurement of $F$ is rank one. Purify $FL$ by its complement. The average conditional entropy on $L$ after measuring $F$ equals the average conditional entropy on this complement, at most its original entropy $S(FL)$. Measuring the other reference sites only decreases the average by concavity. This already gives the mean bound by subadditivity with the unchanged middle.

To justify the positive-part version, an additional concentration argument is needed. For the purifying complement of $FL$, its unmeasured entropy spectrum is that of $FL$. The following simpler argument uses a smaller strip.

Checked summed pair multiplicities, the block length condition kD=o(t), upper limits in physical volume and rank-one measurement concavity.

## 2027-01-01 19:09:44 UTC · Completed spectral tail proof

```text
Here is the stronger tail argument. Both $L$ and $F$ have entropy density $s$ even in any component of a binary decomposition with weight bounded below. One way to verify the needed property is to assume ordinary thermal energy concentration on intervals, which we include explicitly. It holds for exponentially clustering Gibbs states by summing connected correlations of local energy terms. For $F$ this is the transpose Gibbs marginal. For $L$ before window approximation it is the restriction of $U_0^\dagger \rho U_0$, by stationarity, where $U_0$ is the evolution with the cut deleted. The unrotated state is bounded above by a constant times the product of the two isolated Gibbs states by the cut comparison in the cited variance lemma. The product is invariant under $U_0$. Cutting once more at the far endpoint gives domination of the marginal by a constant times the open interval Gibbs state. The window approximation changes trace norm by exponentially little. The analogous direct domination holds on $F$. These statements concern one cut at a time.

For detail, on either region of length $m$ the probability outside an arbitrarily narrow fixed energy-density band about the thermal energy tends to zero. The isolated Gibbs state on that band has eigenvalues between $\exp[-m(s\pm\epsilon)]$ with the two signs understood as endpoints, by the Gibbs formula and thermodynamic pressure limit. Equivalently one can take this elementary Gibbs typicality as the thermal hypothesis. Domination plus a vanishing trace error implies negligible mass outside the band, and on any projector of rank at most $e^{m(s-2\epsilon)}$, by splitting the dominating Gibbs state into the band and its tail. Both facts pass to a positive-weight component by division by its weight. Pinching into the band and its complement gives the entropy upper bound and dropping the few largest eigenvalues gives the lower bound. Let $\epsilon$ decrease to zero.

Split $FL$ spectrally at eigenvalue $e^{-sr-\delta t}$ for fixed $\delta>0$. In every component with limiting positive probability the entropy is at least $sr-o(t)$ by Araki–Lieb and the preceding marginal argument. In the small-eigenvalue component of positive limiting weight $p$ it is at least $sr+\delta t+\log(p/2)$ by normalization. This contradicts the upper bound on $S(FL)$ along any such subsequence. Hence the small-eigenvalue weight vanishes.

Truncate the pure vector in Schmidt rank across $FL$ versus its complement at that threshold and normalize. The trace distance is $o(1)$ and rank at most $e^{sr+\delta t}$. After **all** local rank-one reference measurements each remaining pure vector has Schmidt rank at most this across $L$ versus the rest. The original ensemble therefore has mean positive excess above $sr+\delta t$ of order $o(t)$, by trace distance contraction for the flagged measurement and entropy continuity in dimension $d^n$ (the probability-weighted sum of conditional trace distances is at most twice the flagged distance). Let $\delta\downarrow0$. Sum the two cut bounds, the unchanged middle and the shell errors. This proves the stated assertion.
```

## 2027-01-01 19:11:06 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status partially_resolved. Title matches:
#13686 closed [PC-11318] Solution: Sublinear integrated commutator tails suffice for almost every random product quench
#4563 closed [Challenge] PC-11318: One-dimensional translation invariance does not select a left or right butterfly front
#3925 closed [PC-11318] Solution: A thermal commutator tail bound on the entanglement velocity of an individual quench
```

## 2027-01-01 18:46:57 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were #3925, #13686. Official solution entries consulted at this stage were #13686, #3925.

## 2027-01-01 19:11:08 UTC · Scope after checks

A sufficient front condition at any fixed finite inverse temperature for one-dimensional pure-state quenches prepared by measuring a canonical Gibbs purification in a product basis.

Checked summed pair multiplicities, the block length condition kD=o(t), upper limits in physical volume and rank-one measurement concavity.
