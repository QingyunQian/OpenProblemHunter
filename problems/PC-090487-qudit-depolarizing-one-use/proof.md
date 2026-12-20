# Exact one-use optimization and the rank-two positivity frontier for all qudit depolarizing channels

Qingyun Qian and Huai-Ming Yu

## Statement and normalization

Use replacement probability $p$, dimension $d\ge3$, and $a=1-p,\ b=p/d$. We work in **nats** until conversion. For $0<p<1$ put $A=a/b$. For integer $2\le j\le d$ define
$$
D_j(A)=\frac{(A+j)\ln(A+j)-(A+1/j)\ln(A+1/j)}{\ln j}-(j+1/j).
$$
Our result for **one use** is
$$
\boxed{ Q^{(1)}(\mathcal D_{d,p})
=\frac{b}{\ln 2}\max\left(\{0\}\cup\{(A-d-D_j(A))\ln j: 2\le j\le d\}\right). } \tag{1}
$$
Thus a normalized projector always optimizes. Moreover the one-use positivity frontier is exactly the rank-two crossing $p_2(d)$, the unique solution of $A-d=D_2(A)$ with $A>d$. For $d=3$ the replacement threshold is strictly between $0.29106723603$ and $0.29106723604$. This agrees with the earlier positive rank-two witness at $0.2910672$ [1] and distinguishes the root from the approximate $0.2914077$ mentioned in the problem. Endpoints $p=0,1$ have values $\log_2 d,0$.

A rank-two input as a lower bound is prior work. The main issue here is the upper bound over **all spectra**. The unassisted regularized capacity and its positivity frontier can be larger. We do not use any claimed multi-use threshold as a premise.

## 1. Pair variation

By unitary covariance take a diagonal input with probability vector $\lambda$. The receiver spectrum is $a\lambda_i+b$. Purifying in the eigenbasis gives a joint reference-output state
$$
a|\sqrt\lambda\rangle\langle\sqrt\lambda|+b\,\mathrm{diag}(\lambda)\otimes I_d,\qquad
|\sqrt\lambda\rangle=\sum_i\sqrt{\lambda_i}|ii\rangle.
$$
Its spectrum consists of $d-1$ copies of each $b\lambda_i$, and a block $b\,\mathrm{diag}(\lambda)+a vv^\dagger$ with $v_i=\sqrt{\lambda_i}$. The block has the same spectrum as $L\,\mathrm{diag}(\lambda)L$ for $L=(bI+a\mathbf1\mathbf1^\top)^{1/2}$ by exchanging the two factors of a Gram matrix. Thus the exchange spectrum has an affine matrix realization even when some input eigenvalues are zero.

Fix the other eigenvalues and set $\lambda_1=x(1+r),\ \lambda_2=x(1-r)$, where $0<x\le1/2$, $0\le r\le1$. Write
$$
B=a+b/x,\qquad t=a/B,\qquad
g(u)=\ln2-h((1-u)/2)=\sum_{m\ge1}w_m u^{2m},\quad w_m=\frac1{2m(2m-1)}
$$
with $h$ binary entropy in nats. The receiver entropy loss from $r=0$ is $2xB g(tr)$. The exchange entropy is even in $r$. For the coherent information $I$ we have
$$
\frac{I(r)-I(0)}{2x}=\sum_{m\ge1}w_m (M_m-V_m) r^{2m},\qquad
V_m=B t^{2m}=a t^{2m-1}. \tag{2}
$$
Here $M_m$ are normalized exchange loss coefficients. We need three properties:
$$
M_m^2\le M_{m-1}M_{m+1}\quad(m\ge2),\qquad
M_m\ge p,\qquad M_1\le p+b\,\ell(z),\quad
z=2a/b,\quad \ell(z)=(1+1/z)\ln(1+z)-1. \tag{3}
$$

## 2. Proof of (3)

For the first inequality we spell out the entropy moment argument (related to Frenkel [2], also used in our Pauli analysis [3]). Write the affine exchange matrix as $U+rH$, restricting to the support of $U$. We have $U\pm H\ge0$, $\operatorname{Tr}U=1$, $\operatorname{Tr}H=0$. For $s\ge0$ put $K_s=(U+sI)^{-1/2}H(U+sI)^{-1/2}$. Integrating scalar log determinants and canceling equal traces and dimensions gives the even entropy loss as
$$
-\tfrac12\int_0^\infty\ln\det(I-r^2 K_s^2)\,ds .
$$
Indeed $\int_0^R\ln(s+u)\,ds=(R+u)\ln(R+u)-u\ln u-R$. The spectrum of $K_s$ lies in $[-1,1]$, so the expansion has nonnegative terms.

The function $F(y)=\operatorname{Tr}(H-yU)_+$ is convex by maximizing the trace pairing over effects. It is $-y$ for $y\le-1$ and zero for $y\ge1$. Hence $F(y)=\int(u-y)_+d\mu(u)$ for its second derivative measure $\mu$, a probability on $[-1,1]$. Negating $H$ reflects this measure. For $y>0$, the count of eigenvalues of $K_s$ above $y$ is the count of eigenvalues of $H-yU$ above $sy$ by congruence. Integrating in $s$ gives $F(y)/y$. Using also the negative tail, integration of the layer counts gives
$$
\int_0^\infty\operatorname{Tr}K_s^{2m}\,ds
=\int\!d\mu(u)\,2m\int_0^{|u|}y^{2m-2}(|u|-y)\,dy
=\frac{\int u^{2m}\,d\mu(u)}{2m-1}.
$$
Thus $M_m=(2x)^{-1}\int u^{2m}d\mu(u)$ and Cauchy–Schwarz yields log convexity. The total measure after rescaling need not be one. All expansions extend to $r=1$ by continuity and monotone convergence.

For the size estimates use the explicit block. The off-diagonal basis positions contribute $(d-1)b$ to each $M_m$. In the remaining block the ratio of determinants after adding $sI$, at $r$ versus zero, equals $1-r^2 J(s)$, where
$$
J(s)=\frac{bx}{s+bx}\frac{(b+2a_s)x}{s+(b+2a_s)x},
\qquad a_s=\frac{a}{1+a\sum_{i\ge3}\lambda_i/(s+b\lambda_i)}.
$$
This follows from the matrix determinant lemma: after removing the common factors, the pair contributes
$(s+b\lambda_1)(s+b\lambda_2)+a_s[s(\lambda_1+\lambda_2)+2b\lambda_1\lambda_2]$.
Use $s>0$ to avoid singularities. Consequently
$$
M_m=(d-1)b+\frac{2m-1}{x}\int_0^\infty J(s)^m\,ds.
$$
The lower comparison $a_s\ge0$ gives the missing $b$ by integrating $(bx/(s+bx))^{2m}$. For $m=1$ use $a_s\le a$ and integrate the product by partial fractions, giving an upper contribution $b(1+1/z)\ln(1+z)$. This proves (3).

## 3. A scalar tail estimate

We show that whenever $V_1\le p+b\ell(z)$,
$$
\sum_{m\ge2}w_m V_m < p\sum_{m\ge2} w_m. \tag{4}
$$
Define $R(t)=[g(t)/t^2-1/2]/(\ln2-1/2)$, the weighted average of $t^{2m-2}$ for $m\ge2$. We need $V_1 R(t)<p$. The hypotheses imply
$$
zt/2\le d+\ell(z),\quad z\ge 4t/(1-t),\quad V_1/p=zt/(2d).
$$
The second follows from $x\le1/2$. We use that $\ell$ increases, $\ell(z)/z$ decreases (integrate $(1-u)/(1+zu)$ over $0\le u\le1$), and $z\ell'(z)=1-\ln(1+z)/z<1$.

**Small $t$.** For $0<t\le3/4$ we have $R(t)<t^2$. If $zt^3\ge2d$, then $z\ge6/t^3$ and
$$
1-t^2\le 2\ell(z)/(zt)\le t^2\ell(6/t^3)/3.
$$
This is impossible. The right side is increasing, since for $u\ge128/9$ we have $2\ell(u)>3>3u\ell'(u)$. At $t=3/4$ the right side is less than $3/8$ using $3/2<\ell(128/9)<2$, whereas the left is $7/16$. Hence $V_1t^2<p$.

**Large $t$.** For $3/4\le t<1$ set $y=(1-t)/2\le1/8$, $z_0=4t/(1-t)\ge12$. We have
$$
\frac{p}{V_1}\ge 1-\frac{2\ell(z)}{zt}
\ge 1-\frac{y\ell(z_0)}{t^2}.
$$
It suffices to show
$$
h(y)/y-4(1-y)\ln2>(\ln2-1/2)\ell(z_0),
$$
by the formula for $R(t)$. Put $L_0=\ln(1/y)$. Since $1+z_0<2/y$ and $\ln(1+z_0)/z_0\le\ln(13)/12<0.22$, we have $\ell(z_0)<L_0$ using $\ln2<0.70$. Also $h(y)/y\ge L_0+1-y$. It remains to check $0.8L_0>1.8(1-y)$, which holds at $1/8$ by $\ln2>0.69$ and strengthens as $y$ decreases. This proves (4).

## 4. Endpoint principle and optimizer

If $M_1<V_1$, log convexity of $M_m/V_m$ implies it can cross one at most once from below, by monotonicity of successive ratios. Hence in (2) the coefficient signs can only go from negative to positive. If $m_0$ is the last negative index, divide the derivative by $r^{2m_0-1}$ to get a nondecreasing function on $(0,1)$, so the maximum is at an endpoint. The all-negative case is immediate.

If $M_1\ge V_1$, (3) allows (4). For any $r<1$, weighting the tail by $1-r^{2m}$ can only decrease the weighted average of $V_m$ because the weights added are increasing in $m$ and $V_m$ decreases (pairwise covariance inequality). Since $M_m\ge p$, the tail of (2) at 1 strictly exceeds its value at $r$. The first term also favors 1.

Choose a maximizing spectrum with smallest sum of squared eigenvalues, possible by compactness. If two distinct positive entries exist then $0<r<1$. In the first case the series strictly decreases before any turn and strictly increases after it, so no interior value is a maximum (the derivative after division is strictly increasing if any positive term occurs). In the second case merging strictly improves. Thus all positive entries are equal.

For a rank-$j$ flat spectrum the receiver eigenvalues are $a/j+b$ on $j$ sites and $b$ otherwise. The nonzero exchange eigenvalues are $a+b/j$ once and $b/j$ with multiplicity $jd-1$. Subtracting entropies yields (1). Rank one gives zero.

## 5. Positivity reduces to rank two

For $p\ge1/2$ the channel is antidegradable by the standard symmetric cloning bound [4]. For $p<1/2$, $A>d$. For any $3\le j\le d$, $D_j(A)-D_2(A)$ increases in $A$ on $[j,\infty)$. Indeed
$$
D_j'(A)=\frac{\ln(A+j)-\ln(A+1/j)}{\ln j}
=\frac1{\ln j}\int_0^{\ln j}\left(\frac{e^s}{A+e^s}+\frac{e^{-s}}{A+e^{-s}}\right)ds.
$$
The integrand increases with $s$ for $A>1$ (differentiate, or write it as $(2+2A\cosh s)/(1+A^2+2A\cosh s)$). Its average therefore increases with $j$.

It remains to compare at $A=j$. For $3\le j\le63$ the supplied rational interval certificate gives $D_j(j)>D_2(j)$ by direct substitution. For $j\ge64$,
$$
D_j(j)\ge (j-1/j)/\ln j-2/j,\qquad
D_2(j)\le \frac{3(1+\ln(j+2))}{2\ln2}-5/2<2.5\ln j.
$$
Use the derivative of $u\ln u$ on the two integration intervals. The first bound exceeds $2.5\ln j$ since $j>3\ln^2 j$ at 64 and $j/\ln^2 j$ is increasing thereon. Hence only rank two is needed for positivity. Finally $D_2(d)>0$ by the lower derivative bound at $d+1/2$, $D_2'(A)<1$ for $A\ge3$, and $D_2(A)=O(\ln A)$. The crossing is unique. The script brackets it for $d=3$ using the same rational logarithm enclosures.

## Sources

- [PC-90487](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90487)
- [Proposal #3639](https://github.com/OpenRSI-Foundation/physics-commons/issues/3639)
- [1] [Earlier two-dimensional witness for qutrits](https://doi.org/10.5281/zenodo.23492159)
- [2] [Frenkel, integral entropy formula](https://arxiv.org/abs/2208.12194)
- [3] [Our Pauli one-use analysis, #4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332)
- [4] [Cerf, asymmetric cloning in any dimension](https://arxiv.org/abs/quant-ph/9805024)
- [5] [QIQCOP, higher-dimensional depolarizing channels](https://qiqc-op.com/problem/op_6690dfacb75e8dc0/)
- [6] [Related low-noise capacity result](https://arxiv.org/abs/2612.20522v2)
