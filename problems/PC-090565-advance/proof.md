# The exact conditional Schmidt rank of a measured qubit strip

[PC-90565](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90565) · [Prior result #4828](https://github.com/OpenRSI-Foundation/physics-commons/issues/4828) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/aa71402d89fb6ec3e79ed9a9c173c4b5cf3fb7b2/problems/PC-090565-qubit-strip)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For each fixed circuit depth D and L divisible by six with L/3 at least 8D+4, the conditional Schmidt rank is exactly 2^((2D−1)L) almost surely, simultaneously for all records. A quantitative fraction-of-rank tail also holds. The largest Schmidt weight remains uncontrolled on the requested exponential scale.

## Argument

Let $w=L/3$ and $s=2D-1$. The [prior lower bound #4828](https://github.com/OpenRSI-Foundation/physics-commons/issues/4828) certifies one transmitted qubit per row. We saturate the cut bound, including the last projection's loss of one channel. See [Liu et al.](https://arxiv.org/abs/2608.12255) for the entropy question.

### Upper bound

Cut between two measured columns at an even bond strictly inside the strip. Each of the first $D-1$ crossing gates per row has operator Schmidt rank at most four. The last crossing gates, after contracting the final vertical circuits against the specified measured outputs, have joint rank at most $2^L$ across the cut **as a bra on the two input columns**. Indeed the vertical layers act within columns, and neither of these columns has a subsequent horizontal interaction. Equivalently use the Schmidt decomposition of this bra. All other maps act separately on the two sides. The product bound is $4^{(D-1)L}2^L$.

### Achieving the cut

Set the vertical gates to identity. In each row prepare Bell pairs on all first odd bonds. Use SWAP on the next $2D-2$ horizontal layers. In the bulk immediately before the last even layer we have Bell links
$$
 (j,j+2s-1),\qquad j\ {\rm odd}.
$$
Indeed the left and right partners move outward by one site each per swap layer. The width assumption keeps the construction away from end reflections. On the last even layer swap at both strip boundaries, with flips on the measured outputs as needed. This moves pre-layer sites $w+1,2w$ into A and C respectively, and makes pre-layer sites $w,2w+1$ single measured inputs. Project the internal even bonds onto Bell bras by choosing Bell readout gates for the given outcomes.

There are exactly s odd starts $j\le w+1$ with $j+2s-1\ge w+2$. Each Bell link so started enters an internal even site e and continues through its measured pair to start $e+1$, advancing by $2s$, until the first even endpoint at least $2w$. The s residue classes of odd starts modulo $2s$ are distinct. The ending site is in C after the swaps, and the paths never encounter either single measured input. The two single measured inputs have their Bell partners outside the measured strip on the corresponding nearby side. All remaining unmeasured Bell links are internal to one side. Thus contraction produces s independent Bell pairs across the cut, up to local Paulis. Every record has nonzero probability, in fact $2^{-w}$ per row since each internal readout is a fresh Bell swap and the two single measurements have independent fair values. For $D=1$ the same path count holds.

The unnormalized amplitude matrix X has polynomial entries in the gates. A nonzero maximal minor at this choice is nonzero almost surely by real analyticity on the connected unitary product. Intersect the finitely many full-measure events.

### A quantitative upgrade

For any $1\le k\le L$ set $m=Dk(2L-1)$, $r=2^{sk}$. Then
$$
 \Pr_{U,b}\{\lambda_{r/2+1}<2^{-324m}\}\le2^{-10m},
$$
where eigenvalues are in descending order. As in #4828 fix gates disjoint from these k top rows, and for each record let M be the maximal Frobenius norm of X over the other gates. Split at most DL vertical boundary gates of a maximizer into product Paulis of coefficient sum at most four each. Some choice leaves a lower-region vector of norm at least $4^{-DL}M$, by the triangle inequality and contraction on the upper side. Set the upper factors to identity and run the new program there. At that tuple $\|X\|_F^2\ge2^{-4DL-kw}M^2$, and the normalized eigenvalues are r equal replicas of one law divided by r, so $e_r(\lambda)\ge r^{-r}$ by selecting one entry per replica.

For the vector of r-minors its squared norm is $\|X\|_F^{2r}e_r$. Apply the negative moment bound (1) of #4828 with degree r per gate and exponent $1/(2r)$. For M positive the Haar probability that $e_r<2^{-160mr}$ is at most $2^{12m+(4DL+kw+sk)/4-40m}$. Born weighting and summing costs at most $16^m$ by the linear gate evaluation estimate of #4828, leaving less than $2^{-10m}$. If $\lambda_{r/2+1}<2^{-324m}$, use the proven rank cap $2^{sL}\le2^{2m}$. The elementary symmetric sum uses at least $r/2$ tail entries. By splitting the expansion according to their number, and bounding the other elementary sums by one, it is at most $(r+1)2^{-161mr}<2^{-160mr}$. This proves the claim. Zero-mass records do not contribute.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
