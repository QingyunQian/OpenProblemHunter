# PC-91695 · An exact single-batch test for all adaptive distillation protocols and a spread-uniform cap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is Reed–Muller distillation optimal among all stabilizer protocols for fifteen T states of unequal quality?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091695/)

**Partial result**

At cap 1/100 a protocol beating Reed–Muller exists if and only if one permutation-averaged, clean-error-free stabilizer branch beats it on the single batch (δ/r,δ,…,δ). Each branch gives a quadratic sign test in the low rate. At every cap at most 2^−64 Reed–Muller wins for all finite r with the same cap bound.

The finite quadratic family at 1/100 is not enumerated. The small-cap theorem uses the cubic branch classification specified in the problem.

## What suffices at the actual cap

Let $0<d\le1/100$, $r\ge1$, $m=d/r$, and $p_*=(m,d,\ldots,d)$. For every pure 16-qubit stabilizer vector $v$, use its first 15 legs as the input legs of a Kraus operator via vectorization, with the last leg the output. Normalize the Hilbert–Schmidt norm to one. For a flipped pattern $S$, write $a_S$ for the squared norm on that input and $b_S$ for the squared overlap of the output with $Z|T\rangle$. Put $A_j,B_j$ equal to the respective **sums** over weight $j$. Define
$$
 L(A)=\sum_{j=0}^{15} A_j z^j\left(1-\frac j{15}+\frac j{15}\frac{x}{z}\right),\quad
 z=\frac d{1-d},\quad x=\frac m{1-m}.
$$
Use $R$ for the weight enumerator of the accepted Reed–Muller patterns and $R_o$ for its odd part.

**Criterion.** Reed–Muller is minimax among the protocols in the question iff every $v$ with $B_0=0$ satisfies
$$
 L(B)L(R)-L(A)L(R_o)\ge0.
$$
The expression is quadratic or lower in $x$ at fixed $d$. Checking all finite spreads for one branch needs only the endpoints of $[0,z]$ and any interior minimum. A negative value at zero persists at positive $x$.

## Strictness of the bottleneck

Use unnormalized odds weights, and write $N,D$ for the odd and total accepted polynomials. For any batch of minimum $l$, put $b=\min(d,rl)/(1-\min(d,rl))$. Hold one minimum fixed. Replace all fourteen other odds $y_i$ by $b$, using stars for the resulting polynomials. Among the 35 triples of nonzero four-bit labels summing to zero, each nonminimum index lies on six avoiding the designated minimum. For such a triple the loss from $b^3$ is at least $b^2/3$ times the sum of its three deficits. Thus
$$
 N_*-N\ge2b^2\sum_i(b-y_i),\quad
 D_*-D\le95 b^2\sum_i(b-y_i),\quad N_*\le470b^3.
$$
The latter bounds follow by including every subset of size at least three in the derivative and numerator, respectively, at $b\le1/99$. Since $D_*\ge1$ and $95\cdot470/99^3<2$, the ratio increases strictly unless all these odds already equal $b$.

For $l\le m$ scale all probabilities along $(l,rl,\ldots,rl)$. The logarithmic derivative with respect to $l$ of each odds factor, in log-log units, lies between 1 and $100/99$. Hence $d\log N/d\log l\ge3$, whereas $d\log D/d\log l\le(100/99)1422 b^3<1$. The loss increases strictly. Above $m$, only the low probability changes. Its contribution to $N$ is at most $7b^3+\sum_{j\ge4}\binom{14}{j-1}b^j<12b^3$, whereas $N\ge28 b^3$ from triples avoiding it. Thus the logarithmic derivative of $N$ is below one and that of $D$ is nonnegative. This proves uniqueness up to permutation, including $r=1$.

## Why a branch beating this one batch suffices

Stabilizer circuits refined by measurement results and computational-basis measurements on discarded qubits have pure stabilizer Choi vectors on each nonzero branch, by applying them to half Bell pairs. Conversely, prepare $v$ and postselect Bell projections onto its input legs. The resulting fixed scale cancels in the conditional error. Random input permutations give the displayed $L$ formula by counting the probability $j/15$ that the exceptional input belongs to the error pattern.

A finite-loss protocol must have zero accepted error on the clean input by taking equal rates to zero. Positivity imposes this on each branch of positive weight. Permutation averaging preserves a worst-case upper bound by averaging the linear inequalities between error and acceptance. At $p_*$ the symmetrized error is an acceptance-weighted average. This proves necessity of a strictly better branch for any strict improvement.

Conversely, dilute such a symmetrized branch into Reed–Muller with a small positive randomization probability. In a neighborhood of all permutations of $p_*$ the branch itself has strictly smaller loss than the benchmark maximum. Elsewhere the benchmark has strict slack on compact sets. At minimum $l\downarrow0$ the new branch's unconditioned error divided by $l$ is bounded by $15r$ after physical normalization, since at least one flip is needed. The base acceptance is bounded below by $(1-d)^{15}$, and its loss tends uniformly to zero there. Thus the mixture loss converges uniformly to the base loss as the mixing weight goes to zero. Choose that weight sufficiently small off the neighborhoods. On the neighborhoods use continuity and compactness away from zero to obtain a strict improvement in the supremum. No positive success requirement on the better branch at the clean point was used.

## A uniform interval in the cap

Use the branch classification stated on the problem page from Gao, Yuan and Yao, including the exclusion of cubic suppression on 14 inputs. Write $j,k$ for the first accepting and first harmful weights. There is a harmful pattern of weight at most 14. Indeed the contraction with the bad output cannot vanish, as a stabilizer marginal is mixed maximally or pure stabilizer. If only the all-flipped pattern contributed, the contracted vector would be a conjugated product of 15 magic states. But at least 14 independent stabilizers of $v$ act trivially on the last leg, by the two-bit Pauli restriction map, and such a product is no nonidentity Pauli eigenvector.

Prefixing a minimum accepting pattern gives clean acceptance and order at least $k-j$. Order four would give cubic order after mixing one input maximally. In the cubic case the classified rule is Reed–Muller up to the stated equivalences. If $j>0$, a harmful triple through a prefixed position would give an original harmful pattern of weight at most $j+1$. Thus the only remaining competitors have $k-j\le2$.

Every nonzero $b_S$ is at least $2^{-48}$. It is a 16-qubit stabilizer projector expectation on a product of equatorial magic states, conjugating input legs. Its Pauli expansion gives $2^{24}b_S\in\mathbb Z[\sqrt2]$. Galois conjugation flips the signs of all nonzero one-site transverse expectations and again gives a physical product-state probability in $[0,1]$. Taking the nonzero integer norm proves the bound. Since $\sum A_j=1$ and $k\le14$,
$$
 L(B)/L(A)\ge 2^{-48}z^{k-j}/15\ge2^{-48} z^2/15 .
$$
Reed–Muller gives at most $470z^3$, strictly smaller for $d\le2^{-64}$. The proof is uniform even as $r$ becomes arbitrarily large. The overlap floor is too small to conclude at the requested cap.

Run [test.py](../test.py) to reconstruct the count and the numerical constants by exact rational arithmetic.

## Prior work on this problem

None

## Sources

[Official statement for PC-91695](https://openrsi.foundation/openrsi-physics/commons/p/PC-091695/)

- [Yang, heterogeneous inputs](https://arxiv.org/abs/2612.45627)
- [Gao, Yuan and Yao, cubic classification as specified in the question](https://arxiv.org/abs/2612.10263)
