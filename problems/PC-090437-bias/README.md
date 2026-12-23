# A 0.027-bit erasure allowance and independent bias parameters

For [PC-90437](https://github.com/OpenRSI-Foundation/physics-commons/issues/3561) let $A,B$ be the two binary channels with uniform inputs, $C$ the parity channel and $`I_J`$ their Holevo informations in bits. Put $`s_J=1-I_J`$. We prove

$$
 I_C\ge I_A I_B-\tfrac{27}{250}\min(I_A I_B,s_A s_B).
$$

Thus the additive allowance in the conjectured entropy upper bound is at most $0.027$ bit in all dimensions, giving $0.777$ at the midpoint. This reduces the allowance in [#4176](https://github.com/OpenRSI-Foundation/physics-commons/issues/4176) by ten percent. See also [#4109](https://github.com/OpenRSI-Foundation/physics-commons/issues/4109). We additionally generalize the response inequality to unequal biases. The new numerical constant uses the equal-bias specialization and a stronger quadrature certificate.

## 1. Inputs and notation

We use Sections 2–3 of [the pinned proof in #4176](https://github.com/DTitovAI/physics-commons-research/blob/3a55dd179dc27199b9f6cdbb6f55786035984211/pc-90437-parity/proof.md). In brief, for signals $S\pm D$ work on the support of $S$, define $`\mathcal L_\delta(P)`$ as the weighted average of left and right multiplication by $P$ with weights $`(1\pm\delta)/2`$, and write

$$
 f_A(t,\delta)=\frac{1-t^2}2\sum_{\epsilon=\pm1}
 \langle D,\mathcal L_\delta(S+\epsilon tD)^{-1}D\rangle_{\rm HS},
 \quad F_A(t)=\int_0^1 f_A(t,\delta)\,d\delta .
$$

Use $T\pm E$ on the second side and $S\otimes T\pm D\otimes E$ for parity. The cited response representation gives a probability law on $`[0,1]`$ for each channel such that

$$
 F_J(t)=\mathbb E_J\frac{a(1-t^2)}{1-t^2 a},\qquad
 I_J=\mathbb E_J[a h(a)],\qquad
 h(a)=\sum_{j\ge0}\frac{a^j}{(2j+1)(2j+2)\ln2}.
$$

In particular $`h(1)=1`$. These follow by spectral decomposition of the normalized multiplication operator and integration of the entropy Hessian. We also use the common-parameter tensor identity (5) there: the split integral of the tensor quadratic form equals the integral of the product with the same split parameter. This identity applies for positive definite base points and Hermitian directions, which holds at all biases used here. Each $`f_J`$ increases weakly with $\delta$ by pairing transposed entries in the eigenbasis of its base point.

## 2. An unequal-bias comparison

For $`0\le u,v<1`$,

$$
 F_C(uv)\ge\int_0^1 f_A(u,\delta)f_B(v,\delta)\,d\delta
 \ge F_A(u)F_B(v). \tag{1}
$$

The last step is positive association. By the tensor identity, for the first it suffices to compare the inverses of the four joint base operators for $`(S\pm uD)\otimes(T\pm vE)`$. Normalize by congruence with $`\mathcal L_\delta(S\otimes T)^{-1/2}`$. Write $X,Y,Z$ for the normalized coefficients of $D\otimes T,S\otimes E,D\otimes E$. For product of signs $q=\pm1$ put

$$
 P=(1+qZ)/2,\quad Q=1-P,\quad R=(X+qY)/2,\quad W=(X-qY)/2.
$$

Positivity at endpoint biases implies $-P\le R\le P$ and $-Q\le W\le Q$. The two normalized operators are $K\pm B$ where

$$
 K=(1+uv)P+(1-uv)Q,\qquad B=(u+v)R+(u-v)W.
$$

A block matrix estimate gives

$$
 BK^{-1}B\le (u+v)^2P/(1+uv)+(u-v)^2Q/(1-uv).
$$

Indeed $`\left(\begin{smallmatrix}P&R\\R&P\end{smallmatrix}\right)`$ and its $Q,W$ analogue are positive. In the first scale the two block coordinates by $`(u+v)/\sqrt{1+uv}`$ and $\sqrt{1+uv}$, and in the second by $`(u-v)/\sqrt{1-uv}`$ and $\sqrt{1-uv}$. Add and take the Schur complement.

Consequently $`K-BK^{-1}B\ge(1-u^2)(1-v^2)(1-quvZ)/(1-u^2v^2)`$. The average of $`(K\pm B)^{-1}`$ is $`(K-BK^{-1}B)^{-1}`$ by congruence and the scalar even resolvent identity. Invert the bound, average in $q$ to remove the sign reversal and undo the congruence. The prefactors give (1). In particular the lower bound at each output bias can be optimized over its factorizations, which is useful if the inputs have very different responses.

## 3. Rational quadrature certificate

Take $t=0.84$, $w=0.609$, $v=0.38$, $c=0.892$, all exact rationals. We prove on the whole unit square

$$
 h(a)\ge w+v\frac{1-t^2}{1-t^2a},\qquad
 w+v\frac{(1-t)^2}{(1-ta)(1-tb)}\ge c h(a)h(b). \tag{2}
$$

The enclosed `check.py` is a finite rational proof of the coefficient signs. Here is its specification. Bound $\ln2$ between $l=0.693147$ and $u=0.693148$ using the first nine terms of $`2\operatorname{atanh}(1/3)`$ and a geometric tail. Let $`H_-`$ keep powers 0 through 47 of $h$ using $u$ in the denominator. For $`H_+`$ keep powers 0 through 31 using $l$ and place the remaining mass up to one at power 32. The latter mass is positive. Increasing early coefficients and moving all tails down to 32 gives $`H_-\le h\le H_+`$.

For a polynomial with coefficients $`p_j`$ use Bernstein coefficients of order $N$ given by $`\sum_{j\le i}p_j\binom ij/\binom Nj`$ at index $i$, by binomial factorial moments. For $`(H_--w)(1-t^2a)-v(1-t^2)`$ the minimum coefficient at order 128 exceeds $0.00008$. For $`(1-ta)H_+`$ and $1-ta$ denote the order-384 coefficients by $`a_i,b_i`$. Every tensor coefficient

$$
 w b_i b_j+v(1-t)^2-c a_i a_j
$$

is positive, with minimum above $0.000003$ at $`(384,233)`$ and its exchange. Bernstein basis functions are nonnegative, proving (2) after division by positive denominators. The search trace records lower degrees that did not certify positivity. The final checker uses no floating-point decisions.

## 4. Conclusion

Apply the first inequality of (2) to $C$ to obtain $`I_C\ge w F_C(0)+v F_C(t)`$. Use (1) with biases zero and then $\sqrt t,\sqrt t$. Average the second inequality of (2) times $ab$ over independent input spectral laws. This gives $`I_C\ge c I_A I_B`$. By binary channel duality ([Hirche and Reeb, equations 43–46](https://arxiv.org/abs/1706.09752)), replacing both inputs by dual channels preserves $`I_C-I_A I_B`$ and exchanges each $`I_J`$ of the inputs with $`1-I_J`$. This yields the minimum in the theorem. The two products have minimum at most $1/4$ by geometric mean, giving $`(1-c)/4=27/1000`$. The sharp conjecture would remove this allowance.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
