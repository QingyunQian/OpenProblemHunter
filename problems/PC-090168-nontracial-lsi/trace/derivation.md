# PC-90168 · How to check the weighted interpolation argument

This note was prepared for the revision of [#2175](https://github.com/OpenRSI-Foundation/physics-commons/issues/2175). It explains the parameter choices in [the proof](../proof.md). The contemporaneous evidence consists of the dated [session events](session.jsonl). The mathematical explanations below are retrospective.

## What was recorded on 17 December 2026

| UTC | Original event | What it establishes |
|---|---|---|
| 06:18–06:19 | [Search and two source reads](session.jsonl#L1-L3) | Fang's tracial block comparison and measurement argument were inspected. |
| 06:22:42 | [Progress excerpt](session.jsonl#L4) | The least eigenvalue had entered a block estimate with a two-variable remainder. |
| 06:22:51–06:24:38 | [Exploratory code and numerical results](session.jsonl#L5-L6) | The tested slope already had the two reciprocal-weight corrections below. Holding the slope at its interval endpoint instead made a required margin negative. |
| 06:25–06:28 | [Interval certificates and matrix diagnostics](session.jsonl#L7-L14) | The two scalar checks and complex tests were developed before the proof was written out. |
| 06:29:02 | [First proof write](session.jsonl#L15) | Sections 1–3, including (1), the weighted anchor, the trace expansion and the target corrected slope. |
| 06:29:40 | [Next proof write](session.jsonl#L16) | Section 4, including the reciprocal factors, tile estimates, (4), the derivative and (5). |
| 06:31–06:36 | [Progress excerpt, last proof section and checks](session.jsonl#L17-L20) | The two directions were kept separate until the logarithms combined. Both certificate programs and the diagnostic were run together. |

The first record containing the full matrix formulas is the pair of proof writes. The earlier scalar experiment records their consequences. There is no separate timestamped record of each algebraic step before those writes.

## Why (1) has this anchor

Use the notation of Sections 2–4. On a cut, the contraction against the square root of the single-site state has coefficients $w_i=\sqrt{p_i}$. Its norm is bounded by $T=\sum_i w_i m_{ii}$. To telescope, an ordered block must be charged half the log of the probability at each of its two indices. This gives $\log(w_iw_j)$ in (1). For a normalized diagonal array proportional to $w$, the right side vanishes. Matching its direction on the block diagonal makes the direct-sum entropy charges cancel at the anchor.

More explicitly, write $A_{ii}=b w_i Y_i$ with $Y_i$ aligned to $X_{ii}$. Then $c^2=\|X-A\|_2^2=(T-b)^2+1-T^2$. To compare the remaining gap to the binary problem of mass $s$, impose $1-T^2=(1-s)c^2$. The positive residual projection $T-b=\sqrt{s}\,c$ selects $b=T-\sqrt{s}\,c$. This is positive exactly in the branch $T>\sqrt{s}$. These equations give the same norm and projection as adding a residual of length $c$ in the rare coordinate of a scalar vector $bw$. They impose no support constraint on the actual residual matrix.

## Why the two directions receive different factors

In the Hermitian dilation the residual and its adjoint will contribute two logarithms. To recover the charge in (1), impose $D_{ij}D_{ji}=w_iw_j$. At the right boundary the anchor multiplies a tile by $bP_{ij}$ in one direction and by $bP_{ji}$ in the other, where $P_{ij}=(1-t)w_i+t w_j$. For fixed product of the two denominators, the product of the two ratios is fixed. Their squared sum is minimized by equating them. Solving gives
$$
 D_{ij}^2=w_iw_j P_{ij}/P_{ji},\qquad
 (P_{ij}/D_{ij})^2=P_{ij}P_{ji}/(w_iw_j).
$$
This balances the anchor term alone. The remaining inverse-weight cost must still be bounded separately.

## Checking the right boundary (4)

Split $K_tY$ into $(1-t)\widehat A Y+tY\widehat A$ and $tY\widehat R$. The first term on tile $(i,j)$ costs at most $bP_{ij}q_{ij}/D_{ij}$ in Frobenius norm. Squaring and summing uses $\sum q_{ij}^2=2c^2$. For the second, the scalar dilation of the matrix of residual block norms has operator norm at most $c$. The scalar matrix of block operator norms of $Y$ has Frobenius norm $(\sum q_{ij}^2/D_{ij}^2)^{1/2}$. Divide their product by $\sqrt{2}c$ and apply the triangle inequality. These are precisely the two terms of (4).

With $u=\max(w_i/w_j,w_j/w_i)$ the first squared cost becomes $1+t(1-t)(u-1)^2/u$. Pairing the second squared cost with its reverse gives $s(D_{ij}^{-2}+D_{ji}^{-2})/2\le (1+u^{-2})/2$. The tangent upper bound for the square root at one yields the extra slope
$$
 \frac{(u-1)^2}{2u}-\frac{k}{4}(1-u^{-2}).
$$
Convexity puts its maximum at 1 or $r$. The original scratch program uses the names d and eta for $(r-1)^2/r$ and $(1-r^{-2})/4$. Its mode 0 uses $k+\max(0,d/2-k\,\mathrm{eta})$. At $r=2$ the recorded near-zero margin is 0.22554, compared to −0.41348 for constant endpoint mode 1. This experiment distinguishes the estimates. Only the exact certificates establish the scalar inequality.

## Checking the derivative (5)

Set $F(x)=\||K_t|^xY(x)\|_2^2$. At a generic $t$, work on the support of $K_t$, which contains $\widehat R$ by the two-eigenbasis argument in (2). Equality at zero lets us differentiate the upper bound from the right. Write $B=b(1+tk')$. Then
$$
 F'(0+)=\langle\widehat R,\log|K_t|^2\,\widehat R\rangle
 +2\Re\langle\widehat R,Y'(0)\rangle\le 2c^2\log B^2.
$$
For singular values $\lambda>0$ of one block $W$ with $m=\|W\|_2$, the second term on this block is
$$
 -2\sum_{\lambda>0}\lambda^2\log(D_{ij}\lambda/m)
 =-\mathcal H(W)-m^2\log D_{ij}^2 .
$$
Zero singular values remain zero. The two copies give twice the entropy and the sum of the two log factors. Dividing by two restores exactly $\log(w_iw_j)$ through the product constraint. Rearranging gives (5). The last paragraph of Section 4 shows how (5) inserted into (2) restores the original diagonal charges, before Section 5 applies the binary estimate.
