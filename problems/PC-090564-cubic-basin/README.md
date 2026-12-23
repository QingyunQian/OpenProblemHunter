# A full complex neighborhood of the cubic ququint states

For [PC-90564](https://github.com/OpenRSI-Foundation/physics-commons/issues/4133) let $u_x=\chi(x^3)/5$ on $\mathbb F_{25}$, where $\chi(x)=\exp(2\pi i\operatorname{Tr}(x)/5)$. We prove the quantitative bound

$$
 r=\sqrt{1-|\langle u,c\rangle|^2}\le 9/100
 \quad\Longrightarrow\quad
 P(c)\ge\frac{49+3r^2}{625}. \tag{1}
$$

It holds around the entire Clifford orbit by Pauli permutation invariance. There is no sparsity, realness or flatness assumption on the perturbation. Thus a counterexample must have squared overlap below $0.9919$ with every such center. We also compute the full projective quadratic form. This is local progress on the numerical conjecture of [Knipfer et al.](https://arxiv.org/abs/2607.07197). Other partial directions include [sparse support certificates](https://gist.github.com/Smart-turtle/4b0e69a4fc08476f5167f87966df57d0) and [projection tests](https://gist.github.com/Magicalliuning/abfa3db86e72842829b1ba5f143d4fc7).

## 1. Separating the axes

Write $d=25$, $\mathbb E$ for uniform field average, and adjust the overall phase so

$$
 c_x=d^{-1/2}\chi(x^3)(s+v_x),\quad s=\sqrt{1-r^2},\quad
 \mathbb E v=0,\quad \mathbb E |v|^2=r^2 .
$$

Put $z=s+v$ and

$$
 T_{a,h}=\mathbb E_x\chi(ahx)z_x\bar z_{x+a}\bar z_{x+h}z_{x+a+h}.
$$

Fourier Parseval on the autocorrelation of $\bar c_{x+a}c_x$ gives $d^2 P=\sum_{a,h}|T_{a,h}|^2$: the cubic mixed difference has linear coefficient $6ah=ah$ and its constant phase drops out. The field trace pairing enumerates the same characters as the dot product in the problem.

Let $p=|z|^2-1$, $D=\mathbb E p^2$, $C_a=\mathbb E_x p_x p_{x+a}$. On the axes $T_{a,0}=1+C_a$, and $\sum C_a=0$. Their union contributes

$$
 2d-1-2D+2\sum_a C_a^2-D^2\ge49-2D-D^2.
$$

By $\|v\|_\infty\le5r$ and the centering of $|v|^2-r^2$, $\sqrt D\le (2+5r)r$.

## 2. The off-axis linearization

Use counting norm over $a,h\ne0$. The constant term vanishes. Write the linear term as $s^3 L$ with $v=R+iI$ for real $R,I$. For $w=ah$ set $A=\chi(-wa)$, $B=\chi(-wh)$ and $\widehat R(w)=\mathbb E_x\chi(wx)R_x$, similarly for $I$. Then

$$
 L_{a,h}=(1+A)(1+B)\widehat R(w)+i(1-A)(1-B)\widehat I(w).
$$

The mixed term must be retained. With $\theta_x=2\pi\operatorname{Tr}(wx)/5$, the Hermitian Gram matrix at $w\ne0$ is

$$
 \begin{pmatrix}U&-iV\\iV&U+16\end{pmatrix},
 \quad U=88+4\sum_{ah=w}\cos\theta_a\cos\theta_h,\qquad
 V=4\sum_{ah=w}\sin\theta_a\sin\theta_h .
$$

Both individual cosine sums are $-1$. The complete table is

| $U$ | $V$ | count |
|---|---|---|
| 64 | 0 | 6 |
| 104 | 0 | 6 |
| 104 | $+8\sqrt5,-8\sqrt5$ | 3 each |
| 114 | $+6\sqrt5,-6\sqrt5$ | 3 each |

For reproducibility, represent the field by $t^2=2$ with trace twice the constant term. For each nonzero $w$ enumerate the 24 solutions $ah=w$. Use $4\cos(2\pi j/5)$ equal to $4,\sqrt5-1,-1-\sqrt5$ at $0,\pm1,\pm2$ respectively, and the cosine difference identity for the sine products. The table gives $(U-64)(U+16-64)\ge V^2$, hence $\|L\|\ge8r$ by Parseval. Including the axes, the quadratic form of $625P-49$ is the sum of these blocks with 8 subtracted from the real-coordinate diagonal, since $D=4\mathbb E R^2+O(r^3)$.

## 3. Controlling the higher terms

For a pair of adjacent corners, fix the corresponding displacement, say $a$, and sum squares over $h$. Translation of the base point only adds a phase. The frequencies $ah$ are distinct, so Parseval bounds the sum by $\mathbb E_x|v_x v_{x+a}|^2$. The sum over $a$ is at most $d r^4$. For opposite corners the displacement is $a+h$ or $a-h$ up to sign. Fixing it and $ah$ gives at most two solutions by the quadratic equation. The same bound therefore holds with a factor two. Together the six pair terms have norm at most $(20+2\sqrt{50})r^2$.

For any three corners, square the average using Jensen. In the sum over $x,a,h$ the three chosen sites give an invertible change of variables, so the squared norm is at most $d^2 r^6$. For the last, four-corner term use Cauchy–Schwarz on the two diagonals. The squared average is bounded by $F(a+h)F(a-h)$ with $F(b)=\mathbb E_x|v_x v_{x+b}|^2$. The displacements are independent coordinates and $\sum F=d r^4$, giving norm at most $d r^4$.

Thus the off-axis norm is at least

$$
 r[8(1-2r^2)-34.2r-100r^2-25r^3]=r B(r).
$$

Here $s^3\ge1-2r^2$ and the other powers of $s$ cost at most one. At $r=9/100$, $B(r)>0$ and

$$
 B(r)^2-2(2+5r)^2-r^2(2+5r)^4>3.
$$

The same holds below this radius by monotonicity. Combining with the axes gives (1).

Run `python3 check.py` for the exact field table, mixed block tests, diagonal multiplicities and rational radius estimate. The development trace includes a discarded cancellation attempt. The final proof keeps the nonzero off-diagonal entries. It leaves states outside the certified neighborhoods unresolved.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
