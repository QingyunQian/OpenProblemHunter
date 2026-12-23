# PC-90515 · Open sets requiring exactly six phase masks

**Partial result.** Let $`F_{jk}=(-i)^{jk}/2`$ for $`0\le j,k<4`$, and use the fixed optical order in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3814). Let $P$ swap the last two ports and $X$ shift ports cyclically by one. If a target has the form

$$
U=D_L X^a P X^b D_R \exp(iH),\qquad H=H^\dagger,\qquad \|H\|_F\le 1/22,
$$

where $`D_L,D_R`$ are arbitrary phase masks, then **its minimum mask count is six**. The norm is the unnormalized Frobenius norm. The sixteen central permutations are distinct. Shifts in this statement describe target matrices. The implementation uses only phase masks and identical copies of $F$.

[Álvarez-Vizoso and Barral](https://arxiv.org/pdf/2510.19397v3), Eq. (5) and note 74, give the five-mask obstruction and six-mask attainability at the swap. The proposal covers the permutation orbit. We supply a regular exact setting and a uniform radius in every unitary direction. This excludes a continuous family of possible counterexamples to six-mask universality. The global question remains open.

## A regular setting

Write $`z=\exp(i\pi/12)`$ and $`u=(1+i\sqrt{2})/\sqrt{3}`$. Use the following rows of diagonal entries, in time order starting with the input mask.

| Mask | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| 1 | 1 | 1 | 1 | 1 |
| 2 | 1 | $u$ | 1 | $\bar u$ |
| 3 | 1 | $z^{-4}$ | $z^8$ | $z^{12}$ |
| 4 | 1 | $i\bar u$ | 1 | $iu$ |
| 5 | 1 | $z^9$ | $z^6$ | $z^3$ |
| 6 | $z^{-4}$ | $z^5$ | $z^{11}$ | $z^{-4}$ |

Let $`M(x)`$ add the 24 independent real phases $x$ to this setting. Use Euclidean input metric and the Frobenius metric on the tangent space. If $r$ ranges over the four rows of each input-to-mask prefix, stopping immediately before that mask, then the corresponding columns of the differential after left multiplication by $M^\dagger$ are $i r^\dagger r$. Thus their real Gram entries are $`|r s^\dagger|^2`$.

The exact script **verify.py** checks $`M(0)=P`$ and the least of the **16 output singular values** squared is greater than $21/100$. It forms the 24 by 24 Gram matrix in $`\mathbb Q(\sqrt2,\sqrt3,i)`$. Eight roots are zero by the dimension of the output tangent space. Newton identities compute the monic polynomial $p$ of the other sixteen roots including any additional zeros. All coefficients of $`p(21/100-y)`$ are positive, excluding roots at or below the threshold. Run **python3 verify.py** without optimization. **check.txt** records the full exact coefficients. No fit tolerance is used in this certificate.

## Quantitative lifting

Split the product $M=LR$ between masks 3 and 4, assigning the intervening fixed mixer to either side. Use the isometric moving frame

$$
J(x)\,v=L^\dagger(dM[v])R^\dagger=L^\dagger dL[v]+dR[v]R^\dagger.
$$

We need a Lipschitz bound on $J$ in operator norm. On either side label the three masks by increasing distance from the split. Their columns in this frame are skew diagonal variations conjugated by the intervening factors. Mask 1 in this local numbering has a fixed frame, mask 2 depends only on mask 1, and mask 3 only on masks 1 and 2. A variation of a conjugator contributes a commutator. For skew-Hermitian $A,B$,

$$
\|[A,B]\|_F\le\sqrt2\|A\|_F\|B\|_F
$$

by diagonalizing one and bounding pairwise eigenvalue differences. Hence on a single side, writing $`h_j,v_j`$ for the phase vectors of the respective masks, the variation of $Jv$ along $h$ is bounded by

$$
\sqrt{2}\left(\|h_1\|\|v_2\|+(\|h_1\|+\|h_2\|)\|v_3\|\right).
$$

The spectral norm of the two by two lower triangular all-ones-on-and-below-diagonal matrix is $`\phi=(1+\sqrt5)/2`$. Summing both sides by Cauchy–Schwarz and integrating yields

$$
\|J(x)-J(y)\|_{\rm op}\le C\|x-y\|,\qquad C=\sqrt2\,\phi .
$$

This estimate also holds with any fixed unitary mixers.

Put $\sigma=\sqrt{21/100}$. At phase radius $r$ the least output singular value is at least $\sigma-Cr$. A unit-speed target curve starting at $P$ has a lift from the origin by applying the right inverse $`J^*(JJ^*)^{-1}`$ to the target velocity in the moving frame. More explicitly, for target $`V(t)`$ solve

$$
x'=J^*(JJ^*)^{-1}\bigl(L^\dagger V'V^\dagger L\bigr).
$$

This is a smooth ODE in the full-rank region for a smooth curve. It gives $M'=V'V^\dagger M$ and thus $M=V$ by uniqueness. While $`r=\|x\|<\sigma/C`$, the speed is at most $`1/(\sigma-Cr)`$, so

$$
                    \sigma r-Cr^2/2\le t.
$$

For any total length strictly below $`\sigma^2/(2C)`$ the lift stays in a compact sub-ball of the full-rank region and continues to the endpoint. This threshold exceeds $1/22$ since $`100\sqrt2(1+\sqrt5)<462`$. Use the constant-speed exponential curve, reparametrized by length.

The same reasoning covers perturbed fixed mixers. If the sum of the five Frobenius errors is $\delta$, the output at zero phase displacement moves by at most $\delta$. In the split frame each of the six Jacobian blocks changes by at most $2\delta$ in operator norm by telescoping the conjugators. Thus when $`\sigma>2\sqrt6\,\delta`$ a geodesic ball of radius strictly below $`(\sigma-2\sqrt6\,\delta)^2/(2C)`$ about the perturbed output is still reachable with six masks. We use the ideal mixers for the minimum-count assertion.

## Sharpness and symmetry

For five masks absorb the endpoint diagonals and use $F^2$ equal to reversal to put the remaining product in the form $`W=C_1 D C_2`$ with circulant unitaries $`C_1,C_2`$. As in Eq. (5) of the cited paper, $`g(W)=\operatorname{tr}(W X W^\dagger X)=0`$, since both circulants commute with $X$ and two shifts have zero diagonal. For any endpoint rephasing $Q$ of $P$ exactly one term contributes to the trace, so $`|g(Q)|=1`$. Telescoping and Cauchy–Schwarz give $`1\le4\|Q-W\|_F`$. A target within geodesic radius $1/22$ of $P$ has chord distance at most $`1/22<1/4`$ and cannot be realized with five masks.

For any depth with at least two masks, an input or output shift can be moved through the endpoint diagonal by permuting its phases, then through the adjacent Fourier matrix as a phase ramp. Endpoint phases are free. Thus left and right shifts and phases preserve both depth sets and distances. The two cyclic groups have trivial intersection after one is conjugated by $P$ because the unique order-two elements differ. This gives sixteen permutations. Finally any circuit of two to four masks can be padded one layer at a time using $B F B F B=e^{i\pi/4}F$ with $`B_{kk}=e^{i\pi k^2/4}`$, by completing the square in the four-term sum. A single diagonal can use four Fourier mixers with identity intermediate masks since $F^4=I$. This proves minimality throughout the claimed neighborhoods.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
