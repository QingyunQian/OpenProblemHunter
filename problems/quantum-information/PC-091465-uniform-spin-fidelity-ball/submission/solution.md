# PC-91465 · A parent-independent fidelity ball for every rotationally covariant channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can rotationally covariant spin noise decrease fidelity-based total anticoherence?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091465/)

**Partial result**

For every $7\le t<N$ and every covariant CPTP map the desired inequality holds if $\|(t+1)R_t\rho-I\|_{\rm HS}\le 1/[16(2t+1)t(t+1)]$. It is strict for a noncentral marginal and a nonidentity channel in this ball. The proof compares the loss of squared multipliers with the movement after a possible spin reversal, uniformly in the parent size.

This covers all noise vertices on a small explicit ball. The unrestricted input-state question remains open.

## Reduction and normalization

Use the Choi vertices and multiplier normalization of the companion note, §§1–2. Write $D=N(N+2)$ and $x=K(K+1)/D$ for a vertex $K$. Its real multiplier on tensor rank $l$ is

$$a_l(K)=\sum_{j=0}^l(-1)^j{l\choose j}{l+j\choose j}
 \prod_{h=0}^{j-1}\frac{x-h(h+1)/D}{1-h(h+2)/D}.$$

In particular $a_l(K)=a_K(l)$ and $a_1=1-2x$. All multipliers are bounded in modulus by one by unitality and trace preservation on the parent. Under reduction the surviving ranks have these same multipliers, by multiplicity one and equivariance. No positive extension of this action to all marginal states is assumed.

Here are two bounds needed when the channel approaches the identity or spin reversal arbitrarily closely as $N$ grows. Set $z=\min(x,1-x)$ and $b_l=a_l$ if $x\le 1/2$, $b_l=(-1)^l a_l$ otherwise. For $1\le l\le t$ we show

$$1-b_l^2\ge \frac{3z}{2(2l+1)},\qquad 0\le1-b_l\le 3t(t+1)z. \tag{1}$$

## A uniform lower bound by squaring in the dual index

Use inner product with weights $(2K+1)/(N+1)^2$ on the physical grid. Then $\langle a_i,a_j\rangle=\delta_{ij}/(2i+1)$. Indeed the superoperator Hilbert–Schmidt product of vertices $i,j$ is the Choi Hilbert–Schmidt product by reshuffling. Their unnormalized Choi matrices are disjoint projectors times $(N+1)/(2i+1)$ and $(N+1)/(2j+1)$, and the spectral sum uses self-duality above.

The product $a_i a_j$ expands in these functions with nonnegative coefficients $p_{ij}^h$ summing to one. This is simply composition of the two parent channels with vertex indices $i,j$, followed by decomposition in the Choi simplex, again by self-duality. Orthogonality gives $p_{ll}^j=(2j+1)p_{jl}^l/(2l+1)$.

Multiplication by $a_1$ is tridiagonal by degree and orthogonality,

$$a_1 a_l=L_l a_{l-1}+y_l a_l+U_l a_{l+1},$$

$$U_l=\frac{l+1}{2l+1}\left(1-\frac{l(l+2)}D\right),\quad
L_l=\frac{l}{2l+1}\left(1-\frac{l^2-1}D\right),\quad y_l=l(l+1)/D.$$

The upper coefficient follows by leading powers, the lower by self-adjointness of multiplication, the middle by evaluation at $K=0$. Missing boundary terms vanish. Twice applying this recurrence and using $a_1^2=L_1+y_1a_1+U_1a_2$ gives, with $d_l=l(l+1)$,

$$p_{2l}^l=\frac{L_lU_{l-1}+U_lL_{l+1}+y_l^2-L_1-y_1y_l}{U_1}
=\frac{d_l(D-3d_l+3)^2}{D(D-3)(4d_l-3)}.$$

Now $1-a_l^2=\sum_j p_{ll}^j(1-a_j)$. Retain just $j=1,2$. We have $1-a_1=2x\ge2z$ and

$$1-a_2=\frac{6x(1-x-1/D)}{1-3/D}\ge\frac52 z,$$

since $D(1-x)\ge N\ge8$ and $x(1-x)\ge z/2$. Also $p_{2l}^l\ge(1-3y_l)_+^2/4$ and $p_{1l}^l=y_l$. Thus $(2l+1)(1-a_l^2)$ is at least

$$z\left[6y_l+\frac{25}{8}(1-3y_l)_+^2\right]\ge 3z/2$$

by minimizing this elementary piecewise quadratic.

## Movement upper bound

Let $T=t(t+1)$. If $3Tz\ge2$ the bound is immediate. Exclude $K=0$, which is trivial. If $x\le1/2$, $z\ge 2/D$, so in the remaining case $D>3T$. If $x>1/2$, $z\ge1/(N+2)$ implies $N+2>3T/2$, hence again $D>3T$ and $y_i\le z$ for $0\le i<t$. The recurrence after the sign change reads

$$U_i(b_{i+1}-b_i)-L_i(b_i-b_{i-1})
=(-2z+2\mathbf1_{x>1/2}y_i)b_i.$$

The right side has magnitude at most $2z$. Multiply by $2i+1$ and telescope from 0 through $j-1$. The flux factors match exactly, giving

$$j(1-(j^2-1)/D)|b_j-b_{j-1}|\le 2zj^2.$$

Since the parenthesis is at least $2/3$, summing even gives $|b_l-1|\le 3l(l+1)z/2$. This proves (1).

## From the gap to fidelity

Put $X=(t+1)R_t\rho-I$ and $q=\|X\|_{\rm HS}$. Call $Y$ the corresponding centered and scaled output, spin-reversed when $x>1/2$. Spin reversal is unitary conjugation of the transpose and preserves the spectrum. Its rank factors are $(-1)^l$. Consequently $\|Y\|_{\rm HS}\le q$. By (1) and orthogonal tensor decomposition,

$$q^2-\|Y\|_{\rm HS}^2\ge 3zq^2/[2(2t+1)],\qquad \|Y-X\|_{\rm HS}\le 3Tzq.$$

Write $\sqrt{1+u}=1+u/2-u^2/8+g(u)$. On $|u|\le q\le1/4$, $|g'(u)|\le q |u|$ because $g'(0)=g''(0)=0$ and $|g'''|=(3/8)(1+u)^{-5/2}<1$. On the segment $Z$ from $X$ to $Y$, $\|g'(Z)\|_{\rm HS}\le q^2$. Integrate the trace derivative $\operatorname{Tr}(g'(Z)(Y-X))$ along the segment. We obtain

$$\operatorname{Tr}\sqrt{I+Y}-\operatorname{Tr}\sqrt{I+X}
\ge zq^2\left[\frac{3}{16(2t+1)}-3Tq\right].$$

This is nonnegative on the stated ball and strictly positive for $K>0$, $q>0$ even on its boundary by the strict derivative bound. Concavity of the trace square root gives the result for mixtures of the **original** vertex outputs, since each comparison is spectral. Rescaling and squaring preserve it. The identity and central marginal cases have equality.

## Verification and comparison

The script factors the middle coefficient symbolically and checks the two bounds, the diagonal product identities and the recurrence directly from exact terminating sums on finite grids, including $N=321$. The inequalities above supply the general proof. The radius is deliberately conservative. The earlier quadrupole study has a larger region for that restricted family. The point here is simultaneous coverage of all vertex indices and parent sizes, without a channel-dependent cutoff.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091465/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13440)

[Denis et al.](https://arxiv.org/abs/2605.29436) · [Companion proof, §§1–2](https://raw.githubusercontent.com/aenictusGitHub/mixed-spin-anticoherence/598ab874dfa5c1d492c67c2960e4dd44e3ded3b6/su2-order-six-monotonicity/proof.pdf) · [Quadrupole result](https://github.com/OpenRSI-Foundation/physics-commons/issues/15469)

## Previous submissions

[Issue 15469](https://github.com/OpenRSI-Foundation/physics-commons/issues/15469) treats quadrupole noise, including a larger spectral neighborhood for that family. This proof uses the proposer’s Racah representation and gives a uniform ball across all channels.
