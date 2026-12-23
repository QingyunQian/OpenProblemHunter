# An adaptive lower exponent from a coherence hidden in every Pauli basis

For [PC-90299](https://github.com/OpenRSI-Foundation/physics-commons/issues/2885), at any sufficiently small fixed trace-distance tolerance and $0<\alpha<1$, we prove

$$
\liminf_N N^{-1}\log_2 n^{\rm adapt}_{\rm P}(N,\lceil 2^{\alpha N}\rceil,\varepsilon)
\ \ge\ \alpha\log_2 10+(1-\alpha)\log_2(3/2).
$$

This strengthens the proposal's maximum of $1+2\alpha$ and $\alpha\log_2 10$ for every $\alpha$ strictly between $\log(4/3)/\log(5/3)=0.56317079\ldots$ and one. At $\alpha=3/4$ the new bound is $2.6376867\ldots$ instead of $2.5$. It also applies to nonadaptive protocols. This addresses the explicit interval-narrowing milestone, on the opposite side from [#3121](https://github.com/OpenRSI-Foundation/physics-commons/issues/3121).

## A low-rank background for an off-diagonal signal

Write $N=m+l$, $D=2^m$, $L=2^l$. On the last $l$ sites choose product vectors $u,v$ made of the opposite pure qubit states on the Bloch axis $(1,1,1)/\sqrt3$. They are orthogonal. For **every** product Pauli outcome ket $y$,

$$
|\langle y|u\rangle\langle v|y\rangle|^2=6^{-l},
$$

since each site's two probabilities have product $1/6$. In particular the measurement setting cannot eliminate the attenuation.

There exists a state $\omega$ of rank $O(l+1)$ with diagonal at least $1/(8L)$ at every such $y$. Average $C(l+1)$ independent Haar projectors. For fixed $y$ the squared overlap is at least $1/(2L)$ with probability $(1-1/(2L))^{L-1}\ge1/2$. By a binomial tail bound at least a quarter succeed simultaneously at each of the $6^l$ kets with positive probability for a sufficiently large absolute $C$. Fix this background, even allowing the algorithm to know it.

For Hermitian contractions $H$ on the first $m$ sites define

$$
\rho_H=\frac{I_D\otimes\omega}{2D}+\frac{I_D\otimes(uu^*+vv^*)+H\otimes(uv^*+vu^*)}{4D}.
$$

These are densities by diagonalizing the last flip in the two-dimensional subspace. Their rank is at most $D(\operatorname{rank}\omega+2)$ and half trace distance between two of them equals $\|H-H'\|_1/(4D)$. Choose $m=\lfloor \alpha N-2\log_2 N\rfloor$ for all large $N$. This meets the rank budget.

## A shell packing

Use the full-weight-band idea of [Acharya et al.](https://arxiv.org/pdf/2507.22001) with the following Gaussian variant. Let $w=\lfloor0.9m\rfloor$, $M=\binom mw3^w$. Draw

$$
G=M^{-1/2}\sum_{|P|=w}g_P P
$$

with independent standard real normal coefficients over phase-free Pauli strings. With probability bounded below, $\|G\|\le 10$ and $\max |g_P|\le m$. For detail, [Bandeira, Boedihardjo and van Handel, Corollary 2.2](https://arxiv.org/pdf/2108.06312) gives

$$
\mathbb E\|G\|\le2+C(D/M)^{1/4}(\log D)^{3/4}.
$$

Indeed the variance parameter is one by $P^2=I$, the covariance norm is $D/M$ by Hilbert–Schmidt orthogonality of the vectorized coefficients, and the free comparison norm is at most two by the creation plus annihilation representation with coefficient sum of squares identity. Since $M/D$ grows exponentially, Markov and the scalar Gaussian tail bound suffice.

Condition on these two good events. Two independent coefficient vectors have squared Euclidean distance at least $M$ except with probability exponentially small in $M$ by the lower tail of twice a chi-square variable, with conditioning costing a constant factor. A union bound therefore gives a deterministic packing of $\exp(cM)$ contractions $H=G/10$. For distinct members, $\operatorname{tr}(H-H')^2\ge D/100$ and $\|H-H'\|\le2$, so half trace distances of the embedded states are at least $1/800$. Take $\varepsilon<1/1600$.

## Information per full outcome record

In any selected basis let $x,y$ denote the two parts of the outcome. The distribution $P_0$ for $H=0$ has each mass at least $1/(16DL)$. The change from $P_0$ equals

$$
\frac{\langle x|H|x\rangle}{2D}\Re\left(\langle y|u\rangle\langle v|y\rangle\right).
$$

Thus, in nats,

$$
D_{\rm KL}(P_H\|P_0)\le\chi^2(P_H,P_0)
\le4(2/3)^l\,D^{-1}\sum_x|\langle x|H|x\rangle|^2
\le 4(2/3)^l m^2 3^{-w}.
$$

For the last step exactly $\binom mw$ Paulis in the shell match the chosen axes. Their diagonal sign functions are orthogonal Walsh characters, and the bound on the Gaussian coordinates holds for the whole packing. In particular all individual outcomes have been accounted for, not just the parity.

Use the uniform prior on the packing. Given any adaptive transcript and next setting, mutual information in the outcome is at most the posterior average divergence to $P_0$ for that setting. Private randomness and the settings themselves add no information conditional on the past. Summing by the chain rule and applying Fano to nearest-neighbor decoding gives a necessary copy count

$$
\Omega\left((3/2)^l\binom mw 9^w/m^2\right).
$$

Stirling gives $\binom mw9^w=10^{m-o(m)}$, proving the claim. The optimal exponent and any adaptive advantage are not determined here.

Run **python3 -IB check.py** for exact attenuation and Walsh identities and illustrative exponents. The packing and background existence arguments are probabilistic proofs, with no assumption of efficient sampling or reconstruction.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
