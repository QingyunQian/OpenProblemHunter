# Bounding the thermal quartic response from both sides

For [PC-90161](https://github.com/OpenRSI-Foundation/physics-commons/issues/1897), with the phases differentiated at fixed couplings, I obtain

$$
  0.0206399051 < A_* \le 0.08543 .
$$

This leaves the sharp constant open. The upper bound holds for both symmetry conventions, all finite dimensions and all positive finite inverse temperatures. The lower example uses the real convention.

## Inputs and changes

I use the pencil, moment formula and sorted rapidity estimate of [Akhmerov, Eqs. (28), (36), (49), (114), (125)](https://arxiv.org/pdf/2610.18980v1). I build on Zhang and Cui's [graph and clipping argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/f4c7da087b296fb6ba1a84b38c42f8288319fe2e/josephson/matrix.md), [comparison](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/f4c7da087b296fb6ba1a84b38c42f8288319fe2e/josephson/comparison.md) and [example](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/f4c7da087b296fb6ba1a84b38c42f8288319fe2e/josephson/example.md). Their proposed bounds are $0.02063885<A_*\le 0.0857$.

The new ingredient is a tunable analytic multiplier. Its boundary cost is quadratic in the tuning parameter while it can reduce the sample coefficients to first order. I also use samples at three nodes in addition to the anchor, allow the anchor to move, and superpose certificates with repeated sample nodes. A linear program suggested the twenty rational rows in [weights.txt](weights.txt). The proof below uses their exact values only. Independently I reoptimized a larger physical instance.

## From a common scatterer to clipped inequalities

Write $S(r)$ for the problem's reduced scatterer at frequency $\pi r/\beta$. Use $V=JSJ$, $A=(S-V)/2$. They are analytic contractions on the open right half-plane. Indeed with $z=\pi r/\beta$ and $R=(zI+ih+LL^\dagger)^{-1}$, the inverse exists by the positive real part and
$I-S^\dagger S=4\operatorname{Re}(z)\,Q^\dagger L^\dagger R^\dagger R L Q\succeq0$.
Here $Q$ is unitary and commutes with $J$.

At a positive real frequency sort all $T_i=1-\mu_i^2$ decreasingly, including multiplicities and zeros. Put $q_i=\operatorname{artanh}\sqrt{T_i}$. The cited rapidity bound applies to each sorted channel, including at crossings. Duplicating transmissions and adding constant zeros preserves the bound. For descending singular values of $A$, we need
$$
 \tanh(q_i/2)\le s_i(A)\le\sqrt{T_i}.
$$
For clarity, the graph isometry is the vertical stack of $I,S$ times $(I+S^\dagger S)^{-1/2}$. Compressing $\operatorname{diag}(J,J)$ yields the normalized pencil with eigenvalues $\mu_i$. The involution maps this graph onto the graph of $V$. Taking the complementary coordinates gives, up to right multiplication by $J$,
$$
 K=(I+SS^\dagger)^{-1/2}(V-S)(I+V^\dagger V)^{-1/2}.
$$
The complementary Gram matrix has eigenvalues $1-\mu_i^2$, so $s_i(K)=\sqrt{T_i}$. Undoing the normalizations gives $s_i(A)\le s_i(K)$. Conversely restrict unit $x$ to the right singular subspace of $A$ from index $i$ onward. For unit $y$, set $t_0=|y^\dagger A x|\le s_i(A)$. The norms $\|S^\dagger y\|,\|Vx\|\le1$ sum to at least $2t_0$. Convexity and monotonicity of $\log(1+u^2)$ on that interval show that
$$
 \frac{2t_0}{\sqrt{1+\|S^\dagger y\|^2}\sqrt{1+\|Vx\|^2}}
 \le \frac{2t_0}{1+t_0^2}.
$$
The left side tests $K$ on the transformed vectors $(I+V^\dagger V)^{1/2}x$ and $(I+SS^\dagger)^{1/2}y$. Min-max gives the other inequality since $2t_0/(1+t_0^2)$ increases to 1.

### Weighted interpolation

Use one row of the table. Denote its anchor by $H$, its distinct larger odd samples by $j$, and its scalar parameters by $q,t$ (unrelated to the rapidities). Set
$$
 v_j=\frac{j-H}{j+H},\qquad B(z)=\prod_j\frac{v_j-z}{1-v_jz},\qquad
 g(z)=1-\frac{tz}{1-qz}.
$$
Integrate $B(0)A(H(1+z)/(1-z))g(z)^2/(zB(z))$ counterclockwise on a circle enclosing all the nodes inside the disk, dividing by $2\pi\mathrm i$. The norm is at most $B(0)$ times the mean of $|g|^2$ on the circle divided by the minimum of $|B|$. As the radius approaches one, this minimum tends to one, and the mean tends to $1+t^2/(1-q^2)$ by the geometric series. The residues at zero and the nodes therefore give
$$
 \left\|A(H)-\sum_j p_j A(j)\right\|\le b,\qquad
 b=B(0)\left(1+\frac{t^2}{1-q^2}\right),\qquad
 p_j=(1-v_j^2)g(v_j)^2\prod_{m\ne j}\frac{v_m(1-v_jv_m)}{v_m-v_j}.
$$
No equality of singular vectors is needed. For the positive prices $k_j$ and cap $M$ in that row write $\lambda=1/\sum_j(p_j^2/k_j)$. Then
$$
 \sum_i\min\left(M,\lambda[\tanh(q_i(H)/2)-b]_+^2\right)
 \le\sum_{j,i}\min\left(M,k_j T_i(j)\right). \tag{1}
$$
In each $A(j)$ remove the directions with $k_j s_i^2\ge M$ by SVD, leaving $U_j$. If the removed ranks sum to $d$, the first at most $d$ terms on the left cost at most $dM$. Singular-value min-max bounds the remaining sum by $\lambda\|\sum p_jU_j\|_F^2\le\sum k_j\|U_j\|_F^2$. Indeed the discarded sum has rank at most $d$, and the interpolation residual has norm at most $b$. The graph inequalities then give (1), also if $d$ exceeds the channel count.

## Comparison certificate

Take $C=36181/50000$. At every odd $r$ begin with $f_r(q_i)=T_i^2-CT_i$. For each row with mixture weight $s>0$, subtract $s$ times the left summand of (1) at $H$ and add $s$ times each right summand at its own $j$. These changes increase the total weakly after summing channels and frequencies.

For $r_m=2m+1$ define
$$
 H_m(a)=\sum_{n\ge m} f_{r_n}([\log(a/r_n)]_+),\qquad a\ge1 .
$$
The sums on compact intervals are finite. Let $F=H_0$ and let $G$ be $aH_1'(a)$ with **all subtracted anchor terms omitted**. This omission only increases the derivative. Both [upper.py](upper.py) and [cross.py](cross.py) certify $F\le0$ and $G\le0$ wherever the derivatives exist.

To see why this suffices, consider $r>1$ and keep omitting the subtracted terms. Along this path $u=[(a^2-r^2)/(a^2+r^2)]_+$ and $T=u^2$. At active nodes the log derivative has the sign of
$$
 2T-C+\sum_{\text{unsaturated at }r} s k_r.
$$
If there is any unsaturated price then $T\le \max(M/k_r)$ over rows pricing this node. The exact table satisfies $2\max(M/k_r)+\sum s k_r<C$ at every priced node. Thus all positive derivatives come before all negative ones as $r$ increases, because $T$ decreases along the comparison path. Every suffix sum of derivatives is nonpositive. Restoring the subtracted terms can only decrease it. By continuity and piecewise smoothness $H_m$ is nonincreasing for every $m\ge1$.

For an actual sorted rapidity sequence write $a_m=r_m e^{q_m}$. Equation (125) implies $a_{m+1}\ge a_m$, hence
$$
 f_{r_m}(q_m)=H_m(a_m)-H_{m+1}(a_m)
 \le H_m(a_m)-H_{m+1}(a_{m+1}).
$$
Beyond the last priced node $|H_m(a_m)|\le(1+C)\sum_{n\ge m}T_n$ along this channel by iteration of the speed bound. This vanishes since $S=Q+O(1/r)$, so $A=O(1/r)$ and the graph estimate gives $T=O(1/r^2)$. Telescoping and using $F\le0$ proves $M_2\le CM_1$ after summing channels and undoing (1). For $M_1>0$ this gives $\alpha_r\le 3C/2-1=8543/100000$.

### Continuous bounds and infinite range

Write $P(u)=u^4-Cu^2$, $\mathcal D=(1-u^2)d/du$. The unmodified summands are $P$ and $\mathcal DP$, omitting $r=1$ for the latter. For $1\le a\le3$, only $r=1$ can contribute to $F$ and $T\le16/25<C$. For $a\le6$ all terms in $G$ have $T\le9/25<C/2$ and there are no prices.

On a subinterval $[x,y]$ of an odd cell the main checker uses the chord error for each unmodified sum. For either polynomial $p$, the second derivative with respect to $a$ is $(\mathcal D^2-\mathcal D)p/a^2$. The numerators have absolute bounds 4 and 16 respectively on $[0,1]$. For $n$ possible terms the upper estimate is the larger endpoint sum plus $n(y-x)^2/(8x^2)$ times the bound. Endpoint terms round upward in units of $10^{-16}$ and each newly active endpoint contributes zero. To check the polynomial bounds, the degree $d$ Bernstein coefficients for $u^j$ are $\binom{k}{j}/\binom{d}{j}$, $k=0,\ldots,d$, so the maximum absolute coefficient bounds the absolute value. For $F$ the positive changes use $y$, while the subtractions use $x$ with $\tanh(\log(a/H)/2)=(a-H)/(a+H)$ at active anchors. For $G$ the price derivative costs at most $2sk_j u(y)$ unless already strictly saturated at $x$. This covers both limits at changes of formula. Bisection covers 1,468 intervals through 1101.

For $a\ge1101$ use $u(z)=(1-z^2)/(1+z^2)$ on $[0,1]$, extending $p(u(z))$ by zero beyond 1. Both integrals equal
$$
 I=(32-9\pi)/12-C(2-\pi/2)<-1/10000.
$$
Integrate the powers of $u$ by $z=\tan\theta$. For the second polynomial use $\mathcal DP=-z(d/dz)P(u(z))$ and integrate by parts. The rational test uses the alternating series for Machin's formula $\pi=16\arctan(1/5)-4\arctan(1/239)$, with 10 and 5 terms respectively giving a lower bound on $\pi$.

The derivative of each extended integrand has total variation at most $5\|p'\|_\infty+2\|p''\|_\infty<144$. Indeed $|u'|\le2$, the variation of $u'$ on $[0,1]$ is at most 4 because it changes monotonicity once, and $|u'(1)|=1$ bounds the endpoint jump factor. The integral midpoint error per cell of length $d$ is bounded by $d^2/8$ times the derivative variation there, using the second derivative measure and the kernel equal to half the squared distance to the nearer edge. Thus with $d=2/a$ the unscaled sum is bounded by $I/d+144d/8$. The $r=1$ derivative dropped in $G$ is positive at these scales and all price derivatives vanish. Even adding all positive caps to either sum gives
$$
 -a/20000+36/a+323049827/10^{11}<0 .
$$

A second implementation [cross.py](cross.py) uses the residues in the right half-plane directly. The absolute value of each coefficient there is
$$
 B(0)\frac{4Hj}{j^2-H^2}
 \left(\frac{j+H-(q+t)(j-H)}{j+H-q(j-H)}\right)^2
 \prod_{m\ne j}\left|\frac{m+j}{m-j}\right|.
$$
It uses Arb interval Taylor expansions of each unmodified sum about each cell midpoint through the linear term, enclosing the second Taylor coefficient on the entire interval. It encloses the clipped terms by interval operations, including both price derivatives at possible switches. For the far range it bounds variation by integrating the absolute second derivative over 1,024 cells and adding the endpoint jump. The resulting bounds below 3.57 and 11.56 allow the midpoint tail test from 301. This independently checks the two continuous signs on 573 subintervals plus the tail. The main certificate also checks the table's slope conditions.

## A physical lower witness

Use the real chiral rank-one construction with $\beta=\pi$, now with **17** pairs of orbitals. Take the signed integers $E_j$ and positive integers $W_j$ in [lower.py](lower.py). Put $e_j=E_j/10^6$, $w_j=W_j/10^6$, $v_j=\sqrt{w_j}$, $D_e=\mathrm{diag}(e_j)$ and
$$
 h=\begin{pmatrix}0&D_e\\D_e&0\end{pmatrix},\qquad
 L=\begin{pmatrix}v&0\\0&v\end{pmatrix}.
$$
The two contacts are real, disjoint and independent of phase. At odd $r$ set $a=\sum r w_j/(r^2+e_j^2)$ and $c=\sum e_j w_j/(r^2+e_j^2)$. The contact resolvent $L^\dagger(rI+ih)^{-1}L$ has diagonal $a$ and off-diagonal $-ic$. Its Cayley transform has eigenvalues $s=(1-a+ic)/(1+a-ic)$ and $\bar s$ in the even and odd basis, where $J$ exchanges the two components. The two transmissions coincide at
$$
 T=1-\frac{|1+s^2|^2}{(1+|s|^2)^2}=\frac{4c^2}{(1+a^2+c^2)^2}.
$$
The common multiplicity cancels. For the first $2^{18}$ nodes the code accumulates the rational expressions with integers, flooring $10^{19}T$ and $10^{19}T^2$ separately and allowing one unit per term for upper endpoints. The first omitted node is $R=524289$. For $r\ge R$, $|c|\le B/r^2$ with
$$
 B=|\sum w_j e_j|+R^{-2}|\sum w_j e_j^3|+R^{-4}\sum w_j|e_j|^5
$$
by $1/(1+x)=1-x+x^2/(1+x)$. Since $0\le T^2\le T\le4c^2$, both tails are at most $4B^2(R^{-4}+R^{-3}/6)$ by integral comparison on the step-two grid. The lower moment is strictly positive. Substitution of the outward bounds into the ratio yields
$$
 0.0206399051<\alpha_r(\pi)<0.0206399055.
$$

For a separate diagnostic, reorder the BdG matrix by grouping electron first and hole second sublattices together. The off-diagonal block has rows of blocks $(D_e,vv^T)$ and $(e^{-i\phi}vv^T,-D_e)$. Its singular values are the positive energies. [spectrum.py](spectrum.py) evaluates the original free energy at 70 decimal digits, using phase steps $10^{-6}$ and $10^{-9}$ and twice each step to isolate the quartic coefficient. The latter returns $\alpha_r\simeq0.02063990517213433$. This diagnostic does not enter either inequality.
