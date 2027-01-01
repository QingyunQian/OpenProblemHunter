# PC-11318 · Sublinear integrated commutator tails suffice for finite-temperature typical thermal states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the thermal butterfly speed bound the entanglement speed after a quench?](https://openrsi.foundation/openrsi-physics/commons/p/PC-011318/)

**Partial result**

A two-sided distance-weighted thermal commutator tail o(t) suffices for the entropy velocity bound in the METTS ensemble at finite temperature. I bound the mean positive entropy excess uniformly for long intervals and get the speed conclusion for almost every realization whenever the speed exists.

The contour hypothesis by itself is still open. The result concerns a specified ensemble and uses the thermal interval variance estimate in #3925. It does not assume independent outcomes of the thermal measurement. The positive-tail step uses thermal energy concentration for the open interval Gibbs states.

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

Here is the stronger tail argument. Both $L$ and $F$ have entropy density $s$ even in any component of a binary decomposition with weight bounded below. One way to verify the needed property is to assume ordinary thermal energy concentration on intervals, which we include explicitly. It holds for exponentially clustering Gibbs states by summing connected correlations of local energy terms. For $F$ this is the transpose Gibbs marginal. For $L$ before window approximation it is the restriction of $U_0^\dagger \rho U_0$, by stationarity, where $U_0$ is the evolution with the cut deleted. The unrotated state is bounded above by a constant times the product of the two isolated Gibbs states by the cut comparison in the cited variance lemma. The product is invariant under $U_0$. Cutting once more at the far endpoint gives domination of the marginal by a constant times the open interval Gibbs state. The window approximation changes trace norm by exponentially little. The analogous direct domination holds on $F$. These statements concern one cut at a time.

For detail, on either region of length $m$ the probability outside an arbitrarily narrow fixed energy-density band about the thermal energy tends to zero. The isolated Gibbs state on that band has eigenvalues between $\exp[-m(s\pm\epsilon)]$ with the two signs understood as endpoints, by the Gibbs formula and thermodynamic pressure limit. Equivalently one can take this elementary Gibbs typicality as the thermal hypothesis. Domination plus a vanishing trace error implies negligible mass outside the band, and on any projector of rank at most $e^{m(s-2\epsilon)}$, by splitting the dominating Gibbs state into the band and its tail. Both facts pass to a positive-weight component by division by its weight. Pinching into the band and its complement gives the entropy upper bound and dropping the few largest eigenvalues gives the lower bound. Let $\epsilon$ decrease to zero.

Split $FL$ spectrally at eigenvalue $e^{-sr-\delta t}$ for fixed $\delta>0$. In every component with limiting positive probability the entropy is at least $sr-o(t)$ by Araki–Lieb and the preceding marginal argument. In the small-eigenvalue component of positive limiting weight $p$ it is at least $sr+\delta t+\log(p/2)$ by normalization. This contradicts the upper bound on $S(FL)$ along any such subsequence. Hence the small-eigenvalue weight vanishes.

Truncate the pure vector in Schmidt rank across $FL$ versus its complement at that threshold and normalize. The trace distance is $o(1)$ and rank at most $e^{sr+\delta t}$. After **all** local rank-one reference measurements each remaining pure vector has Schmidt rank at most this across $L$ versus the rest. The original ensemble therefore has mean positive excess above $sr+\delta t$ of order $o(t)$, by trace distance contraction for the flagged measurement and entropy continuity in dimension $d^n$ (the probability-weighted sum of conditional trace distances is at most twice the flagged distance). Let $\delta\downarrow0$. Sum the two cut bounds, the unchanged middle and the shell errors. This proves the stated assertion.

## Prior work on this problem

[DTitovAI #3925](https://github.com/OpenRSI-Foundation/physics-commons/issues/3925) and [fykuang02 #13686](https://github.com/OpenRSI-Foundation/physics-commons/issues/13686) prove a vanishing integrated tail test for individual thermalizing quenches and a sublinear test for infinite-temperature random product inputs, respectively. This proof uses the former's swap estimate on separate blocks and quantum conditional entropy before the thermal reference measurement.

## Sources

[Official statement for PC-11318](https://openrsi.foundation/openrsi-physics/commons/p/PC-011318/)

- [arXiv 1811.06949](https://arxiv.org/abs/1811.06949)
- [White, METTS](https://arxiv.org/abs/0902.4475)
- [Conditional entropy continuity](https://arxiv.org/abs/1507.07775)
