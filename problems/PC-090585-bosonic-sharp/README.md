# PC-90585 | Sharp reverse log-Sobolev constant of one oscillator

We solve the one-mode density optimization for every $`\beta>0`$ and $`0<p<1`$, including attainment. We also get the same sharp constant for arbitrary correlated states diagonal in the product number basis. General quantum tensorization and the separate bounded-observable threshold remain open here.

## Formula

Use $t=1/p$, $z=e^{-\beta}$, $A=\sqrt z$, $B=1/A$ and define

$$
 f(x)=\frac{A^{1-t}(Bx)^t+(Bx)^{1-t}A^t-A-Bx}{4t(t-1)},\qquad
 g(x)=x\log(x/z)+(1-x)\log((1-x)/(1-z)).
$$

Then

$$
 \boxed{\displaystyle\alpha_p^{(1)}=\min_{z\le x\le1} R(x)},\qquad
 R(x)=f(x)/g(x),\quad R(z)=(1-z)B/2,\quad R(1)=f(1)/\beta .
$$

This involves at most **two** interior stationary points. Only the endpoint $1$ and the first stationary point, if any, need to be compared. An interior minimum gives a hotter thermal optimizer with ratio of successive probabilities $x$. When the endpoint wins, any nonzero displacement of equilibrium is an optimizer on the actual density domain. Thus no minimizing sequence of unbounded-energy states is required.

The [problem and proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3874) give the paired kernel and thermal trials. [Beigi and Rahimi-Keshari](https://arxiv.org/pdf/2311.09572), Theorem 1, Section 3 and Eq. (34), provide the forward meta-inequality and the classical tail method we adapt below. The issue with direct forward arguments is the negative exponent. We prove a weighted rearrangement for the *difference* of form and entropy using ladder flux and a convex perspective. It works directly for the spectral series.

## 1. The scalar minimization

Both functions vanish to order two at $z$. The quotient of second derivatives is

$$
 H(x)=\frac{f''(x)}{g''(x)}
 =\frac B4(1-x)\big[(x/z)^{t-1}+(x/z)^{-t}\big],\qquad
 g''(x)=\frac1{x(1-x)} .
$$

Thus $R$ extends as stated and is positive on the compact interval. On $`(0,z]`$, $H$ decreases strictly. Integrating twice from $z$ shows $`R(x)>H(z)`$ for $`x<z`$. Immediately to the right of $z$, $H$ decreases, and $`R(x)<H(z)`$. This proves that the minimum equals the infimum over all $`0<x<1`$, $x\ne z$.

Here is a root-count certificate. Put $a=t-1$, $b=t$. For $x\ge a/b$, $`H'<0`$. Otherwise its sign equals the sign of

$$
 (a+b)\log(x/z)+\log(a-bx)-\log(b-ax).
$$

The derivative of this expression with respect to $\log x$ is
$`(a+b)-(b^2-a^2)x/[(a-bx)(b-ax)]`$, strictly decreasing. Hence $H'$ has at most two zeros on $`(z,1)`$. For $J=f'/g'$ on this interval, $`(H g'-f')'=H'g'`$. The expression in parentheses vanishes at $z$, and its zeros inside the interval are precisely those of $J'$. Rolle's theorem gives at most two. Repeating with $`(Jg-f)'=J'g`$ gives the same count for $R'$. As $R'$ starts negative and is negative near 1 (where $`g'\to+\infty`$), only the first root can give a local minimum, including the possibility of a tangency. More explicitly, a tangency followed by a change to positive would require a third root to return to negative.

Write $\alpha$ for the boxed value. A geometric law $`(1-x)x^i`$ on the number basis has energy form $`f(x)/(1-x)`$ and relative entropy $`g(x)/(1-x)`$, with finite jumps and mean for every $`0<x<1`$. This proves sharpness from above and gives the key inequality $`\alpha\beta\le f(1)`$.

## 2. A passive rearrangement with an energy credit

Let $`r_0\ge r_1\ge\cdots>0`$ be the eigenvalues of an admissible state, $`u_i`$ corresponding eigenvectors, $`M_{ij}=|\langle u_i,a u_j\rangle|^2`$ and $`E=\langle N\rangle_\rho`$. Write $\rho^\downarrow$ for the same eigenvalues on the number basis in this order. Finite mean implies finite entropy by the Gibbs bound, and

$$
 D=\beta E-S(\rho)-\log(1-z),\qquad
 \mathcal E_p=\sum_{ij}M_{ij}r_i f(r_j/r_i).
$$

The second identity is precisely the problem's pairing. The positive eigenvectors are in both form domains. By Parseval the row and column totals at index $i$ are $`1+\|a u_i\|^2`$ and $`\|a u_i\|^2`$, respectively. In particular

$$
 \sum_{i\le k<j}M_{ij}-\sum_{j\le k<i}M_{ij}=k+1 .
$$

These two sums are finite for fixed $k$. The mean $E$ is at least $`\sum_i i r_i`$ since every rank-$`k`$ projection has mass at most $`\sum_{i<k}r_i`$ (diagonalize the state and use weights in $`[0,1]`$ summing to $`k`$). Apply this to the first $k$ number levels and sum the complementary masses over $k\ge1$.

Expand $f$ at 1. The affine contribution to $`\mathcal E_p-\alpha\beta E`$ is

$$
 (f(1)-\alpha\beta)E+f(1)-f'(1).
$$

It cannot increase on passing to $\rho^\downarrow$. Taylor's integral remainder, multiplied by $`r_i`$, is

$$
 \int_0^1 f''(s)(s r_i-r_j)_+\,ds
 +\int_1^\infty f''(s)(r_j-s r_i)_+\,ds .
$$

The second term vanishes on every passive ladder edge. For $`0<s<1`$ and $`i<j`$ we have

$$
 (s r_i-r_j)_+\ge \sum_{k=i}^{j-1}(s r_k-r_{k+1})_+ .
$$

Indeed for three decreasing entries $u,v,w$, if both short differences are positive their sum is $`su-w-(1-s)v`$, and if only one is positive it is bounded by $su-w$. Iterate. Multiplying by $`M_{ij}`$, summing and using the prefix flux gives a lower bound
$`\sum_k(k+1)(s r_k-r_{k+1})_+`$, exactly the passive sum. All remainder exchanges use Tonelli, and the affine pieces are integrable by finite mean. In particular the passive form is finite, which also implies finite individual positive jump sums after adding back the finite linear terms. Since entropy is unchanged,

$$
 \mathcal E_p(\rho)-\alpha D(\rho\Vert\sigma_\beta)
 \ \ge\ \mathcal E_p(\rho^\downarrow)-\alpha D(\rho^\downarrow\Vert\sigma_\beta).
$$

No division by the passive entropy cost is needed, even at equilibrium.

## 3. Tails and attainment

For any positive probability sequence of finite mean put $`s_l=\sum_{i\ge l}r_i`$, $`x_l=s_{l+1}/s_l`$. For the corresponding number-diagonal state,

$$
 \mathcal E_p=\sum_l\sum_{i\ge l}r_i f(r_{i+1}/r_i)
 \ge\sum_l s_l f(x_l)\ge\alpha\sum_l s_l g(x_l)=\alpha D.
$$

The first inequality is Jensen with weights $`r_i/s_l`$. For the identity, expand $`s_l g(x_l)`$ as
$`r_l\log r_l+s_{l+1}\log s_{l+1}-s_l\log s_l-r_l\log(1-z)+\beta s_{l+1}`$.
Sum and use $`s_l\log s_l\to0`$. This completes the lower bound.

If $`R(1)`$ minimizes, use the Weyl displacement $`W(v)`$ with $`W(v)^*aW(v)=a+vI`$ for $v\ne0$ (equivalently translate the oscillator position and momentum). In the displaced Gibbs eigenbasis the only additional entries of the ladder are the diagonal $v$. Thus both jump sums remain finite, the form increases from zero by $`|v|^2 f(1)`$ and the relative entropy by $`\beta |v|^2`$. This proves attainment at the endpoint too.

For several modes diagonal in the joint number basis, the form of each ladder is the average one-coordinate form conditional on **all** the other coordinates, by homogeneity. Apply the tail argument conditionally. The sum of the conditional relative entropies dominates the joint relative entropy to the product Gibbs law by the chain rule and convexity (conditioning on the preceding coordinates alone gives equality in the chain rule). A single hotter trial mode with the others at equilibrium gives the reverse infimum bound, including the endpoint by a limit. This extension allows arbitrary classical correlations.

## Reproduction

Run `python3 -I -B verify.py` and `python3 -I -B audit.py`. The first tests the hinge and flux steps with exact rational data. The second independently evaluates the original jumps, the reduced quotient and the tail identity. Numerical checks are illustrative. The proof uses no floating-point decisions.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
