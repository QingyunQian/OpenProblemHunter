# PC-91140 · Sharp joint error allocation on expanding ice-flow backgrounds and improved unrestricted bounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[How accurately must flow direction be measured to resolve ice thickness near zero basal slip?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091140/)

**Partial result**

I give joint direction and elevation tests for every limiting thickness peak. For an interval of nonconstant sinusoidal limiting slopes the tests are necessary and sufficient after optimization over all peak positions and microstructures. Finite network flows construct asymptotically optimal pairs. This improves the unrestricted lower bound of #12548 at every positive tolerance ratio, and improves its unrestricted upper bound on an open interval about the crossover of the two powers.

This is partial progress. The unrestricted liminf and limsup are enclosed more tightly but their equality is unresolved. The matching criterion concerns sequences whose common limiting slope is prescribed, without a prescribed convergence rate.

## 1. Bounds and a class with an exact answer

Use $h=\epsilon^{1/4}$, direction tolerance $\kappa h^3$, and denote the two unrestricted limits in PC-91140 by $C_-,C_+$. The errors are pairwise as in the question. For $0<k\le 11/25$, $p\ge1/2$ sufficiently close to $1/2$, put
$$
 \lambda(x)=e^{k(1-x)},\qquad H_e=p^{-3/5} e^{-k/5}.
$$
Let $D_*(p,k)$ be the largest $D>0$ satisfying for **every** $0\le u\le1$
$$
 D^3(1-u^2/3)
 \ \le\ \frac25 H_e^2\int_0^1
       \min\left(\kappa\lambda(x),\,\frac{\lambda(x)^2}{2Dpu}\right)dx. \tag{1}
$$
An entry with $u=0$ in the denominator is interpreted as infinity. The admissible set has a positive finite endpoint by continuity and strict monotonicity of the left side in $D$.

**Sharp class result.** Among sequences with both slopes $P_i=-\nabla S_i$ converging uniformly to the slope of
$$
            S_0=-px+\frac{pk}{4\pi^2}\cos(2\pi y),
$$
the sharp asymptotic upper bound on $\|\delta H\|_\infty/h$ is $D_*(p,k)$ and is attainable along all small $h$ in the limit. No rate of convergence of the background slopes is assumed.

**Unrestricted result.** In particular $C_-\ge D_*(1/2,11/25)$. For an upper bound take
$$
 M=\frac54\,2^{6/5}(\sqrt5/2)^{2/5},\quad
 a_v(x)=\begin{cases}-2&x<v,\\2&x\ge v,\end{cases}
 \quad L_v(x)=\exp\left(\int_x^1 a_v(s)\,ds\right).
$$
Then $D=C_+$ must satisfy for some single $v\in[0,1]$ and every $0\le u\le1$
$$
 D^3(1-u^2/3)
 \le \frac25 M\,e^{0.8(2v-1)}
       \int_0^1 \min\left(\kappa L_v(x),\frac{L_v(x)^2}{D u}\right)dx. \tag{2}
$$
All the integrals in (1)–(2) involve just exponentials on intervals. Section 6 compares these bounds with [Ma, #12548](https://github.com/yuema137/physics-commons-tasks/blob/709be14fa02d7692847d8c4527727fed7d806523/results/pc-091140-slip-contrast/proof.txt).

## 2. The joint upper test

Take a sequence whose normalized peak tends to $D>0$, with the first thickness larger there. Use the compactness and local reduction of Ma §§1–2, based on [Zhang and Cui, §§5–8](https://github.com/DelicateNorman/ice-direction/blob/cdfad75f31c0d0484c7a2b1f292e633287f03ea2/proof.md). Denote the limiting peak downstream position by $X$, the peak values by subscript $o$, and use
$$
 q=Q_x,\quad p=P_x,\quad r=P_y/p,\quad m=|Q| .
$$
In this section $p$ may vary. Along the limiting streamline ending at the peak set
$$
 K(x)=\frac{q(x)}{q_o}(1+r^2),\qquad
 Z(x)=\frac{q(x)^2}{p(x)q_o^2}(1+r^2).
$$
The limiting slip is zero at the peak. In the scaled label $z=(\ell-\ell_{\rm peak})/(h q_o)$, where $\ell_y=q_1,\ \ell_x=-q_1 r_1$, there are nonnegative $1/4$-Lipschitz functions $b_i$ with $b_2(0)-b_1(0)=D$. Write $F=b_2^2-b_1^2$. For every even trapezoid $T$ of compact support the two primitive estimates can be taken **jointly**:
$$
 \frac{5}{2 H_o^2}\left|\int TF\right|
 \le\int_0^X
       \min(\kappa K(x)\|T'\|_1,\, Z(x)\|T''\|_{\rm TV})\,dx . \tag{3}
$$

Here are details of the joint step. Start with a smooth test and the exact identity
$$
 (q_1-q_2)/q_1=-\partial_\ell\int_0^{x_h}q_2(r_1-r_2)\,dx
$$
on a streamline of the first flow, with $x_h$ the evaluation position. Divide by $h^2$. In the thin average over $x_h$ of width $h^{3/2}$ at the peak, the left side tends in distributions to $5F/(2H_o^2)$ as in Ma §2. This uses the zero-slip quadratic flux deficit and eliminates the direct slope error by integration by parts against $\delta S$ of size $h^4$. On any fixed subinterval of the path the right side pairs with the test at cost at most $\int\kappa K\|T'\|_1+o(1)$ by the angle bound. On the same subinterval write $U=\delta S$ in $(x,\ell)$ coordinates. Exactly,
$$
            r_1-r_2=-[q_1(1+r_1 r_2)U_\ell-r_2 U_x]/p_1 .
$$
Integrating by parts in $x$ costs $O(h^4)$ inside the integral, including at the new endpoints, using the uniform first derivative bounds. Moving one label derivative outside the coefficient has the same error. After the outer derivative in the test and the division by $h^2$, these errors are $O(h)$. The remaining cost is $\int Z\|T''\|_1+o(1)$. For any fixed finite partition choose the better estimate on each piece before summing, then refine the partition by continuity. Varying the upper endpoint over the thin average has vanishing effect by the first bound. Approximation by mollification gives (3) for trapezoids.

For $u>0$ take $T$ to be the average of the indicators $|z|\le2D v$ over $1-u\le v\le1+u$. It has derivative norm two and second derivative total variation $1/(Du)$, also when $u=1$. If $c=b_1(0)$ then on $|z|\le4D$,
$$
           F(z)\ge (2c+D)(D-|z|/2).
$$
Averaging the integrals of this lower bound gives $\int TF\ge 2D^3(1-u^2/3)$. Equation (3) yields
$$
    D^3(1-u^2/3)\le \frac25 H_o^2 \int_0^X
             \min\left(\kappa K(x),\frac{Z(x)}{2D u}\right)dx. \tag{4}
$$
The endpoint $u=0$ follows by continuity.

For (2) use Ma §3. In detail, $|P_y|\le1/4$ from the mean-zero condition and transverse Lipschitz bound, so $n_x\ge2/\sqrt5$. Along the streamline $m(x)=m(0)\exp(-\int_0^x a)$ with $|a|\le1/p\le2$ by the divergence equation and the Hessian bound, and $m(0)=(4/5)/n_x(0)$. Consequently
$$
 H_o^2\le 2^{6/5}(\sqrt5/2)^{2/5}e^{-(2/5)\int_0^X a}.
$$
Also $K=(m/m_o)/(n_x n_{xo})$, $Z=(m/m_o)^2/(p n_{xo}^2)$. Prepend a zero part to $a$ to reach total duration one. At fixed $\int a$ every tail integral is simultaneously maximized by $a_v$ with that total, by bounding the integral on the prefix below by minus twice its length and on the suffix above by twice its length. The integrand is increasing in the tail exponential. This proves (2) with the same $v$ for all tests.

## 3. The central outlet maximizes the joint test for the sine family

For the stated limiting slope, $p$ is constant,
$$
 r=\frac{k}{2\pi}\sin(2\pi y),\qquad
 q_0=\frac{4/5}{\cosh(kx)+\cos(2\pi y)\sinh(kx)} .
$$
This is forced by transport and the inlet. Along characteristics $\tan(\pi y)$ grows by the factor $e^{kx}$. Write $w$ for the fraction $\tan^2(\pi y)/(1+\tan^2(\pi y))$ at the peak, including its continuous value one. In the backward distance $v=X-x$ the ratio $q/q_o$ is
$$
 R(v)=e^{kv}(1-w+w e^{-2kv}),\qquad q_o=(4/5)/R(X).
$$
The zero-slip peak thus has
$$
 H_o^2=p^{-6/5} R(X)^{-2/5}(1+r_o^2)^{-2/5}.
$$
Moreover $r^2\le (k/\pi)^2 w$. Indeed the upstream fraction is $w e^{-2kv}/(1-w+w e^{-2kv})\le w$, and $r^2$ is $(k/\pi)^2$ times that fraction times its complement.

Let $g(v)=\min(\kappa e^{kv}, e^{2kv}/(2Dpu))$. The integrand in (4) is bounded by $(1+(k/\pi)^2 w)(1-w+w e^{-2kv})g(v)$. The weighted mean of $e^{-2kv}$ on $[0,X]$ with weight $g$ is at most $e^{-kX}$, since $g(v)/e^{kv}$ is nondecreasing and the mean with weight $e^{kv}$ is exactly $e^{-kX}$. Relative to the central streamline at the same $X$, the right side of (4) is thus at most the factor
$$
 (1+(k/\pi)^2 w)\frac{1-w+w e^{-kX}}{(1-w+w e^{-2kX})^{2/5}}
 \le (1+(k/\pi)^2 w)(1-w+w e^{-kX})^{1/5}.
$$
The inequality is the quadratic mean bound. For $X\ge1/2$ this is at most one because $(k/\pi)^2\le(1-e^{-k/2})/5$ in our range. The central expression $e^{-2kX/5}\int_0^X g$ increases in $X$ since $\int_0^X g\le Xg(X)$. For $X<1/2$ use $\int_0^X g\le X\int_0^1 g$ and $(1+(k/\pi)^2)e^{2k/5}/2<1$ to compare directly to the central outlet. This proves necessity of (1) for every peak.

## 4. The capacity problem and exact allocation

Take $D$ strictly below the endpoint of (1). We will produce smooth fast-phase potentials $U(x,z)$, periodic in $z$ with period $8D$, satisfying
$$
 |U|<1,\qquad |U_z|<\kappa p/\lambda(x),\qquad
 \int_0^1 c(x) U_{zz}(x,z)\,dx=D^2 T_{\rm sm}(z),\quad
 c(x)=\frac{2H_e^2}{5p}\lambda(x)^2. \tag{5}
$$
Here $T_{\rm sm}$ is an arbitrarily slight even mollification of the periodic triangle $T(z)=1-|z|/(2D)$ on $|z|\le4D$. Its first primitive on $0\le z\le4D$, including the factor $D^2$, is the nonnegative parabola
$$
                       f(z)=D^2 z-D z^2/4 .
$$
For a subset of this interval of length $4Du$, the integral of $f$ is largest on the central interval of that length, where it equals $4Du\,D^3(1-u^2/3)$. A derivative $U_z$ may supply at most $\kappa p/\lambda$ at any point and at most two in total on a rising half-period. Multiplying (1) by $4Du$ gives precisely these subset capacity inequalities after integration with $c(x)$.

For a finite construction take a smooth nonnegative partition of unity $\psi_j(x)$ with small support diameters. Put $c_j=\int c\psi_j$ and $d_j=\min_{\operatorname{supp}\psi_j}\kappa p/\lambda$. Discard zero terms. The strict inequalities in (1) persist after replacing the continuous capacities by
$$
             \sum_j c_j\min((1-\delta)d_j,\ 2(1-\delta)/(4Du))
$$
for a small fixed $\delta>0$ and fine partition, by uniform slack on $[0,1]$. Partition the phase half-period into equal cells $I$. Send demand $\int_I f$ from the source to each cell, then to the groups $j$ with edge capacities $c_j(1-\delta)d_j |I|$, then to the sink with capacities $2c_j(1-\delta)$. A cut indexed by source-side cells of total length $4Du$ costs at least the total demand precisely when the demand on those cells is bounded by $\sum_j c_j\min((1-\delta)d_j4Du,2(1-\delta))$. This holds by the centered interval test above. Max-flow min-cut therefore supplies all demand.

Divide the cell-to-group flows by $c_j |I|$ to define nonnegative step functions $v_j$. Each has integral at most $2(1-\delta)$ and pointwise bound $(1-\delta)d_j$. Their weighted sum is the cell average of $f$. Take a weak-star convergent subsequence in $L^\infty$ as the mesh vanishes. The bounds persist and the weighted sum equals $f$. Extend by negative half-period translation. The periodic primitives can be centered to have absolute value at most $1-\delta$ since each rises then falls by at most $2(1-\delta)$. Smooth these primitives by the same even periodic mollifier and combine with $\psi_j(x)$. Their weighted derivative sum is the smoothed signed extension of $f$. Differentiating once more proves (5). This allocation allows different parts of the streamline to supply different parts of the phase waveform.

## 5. Lifting the allocation to admissible ice fields

We detail how to adapt Ma §§4–5 to (5). First take $p>1/2$ close to $1/2$. Use the zero-slip background
$$
 H_0=[q_0/((4/5)p^3(1+r^2))]^{1/5},\qquad V_0=t_0^3H_0^4,\qquad
 t_0=p\sqrt{1+r^2}.
$$
It has strict margins for $0<k\le11/25$ and $p<0.51$. Indeed $1.2<H_0<1.68$, $|\partial_x\log q_0|\le k$, $|\partial_y\log q_0|\le2\pi\sinh k$, and $|\partial_y\log(1+r^2)|\le k^2/(2\pi)$. Hence
$$
 |\nabla H_0|\le(1.68/5)\sqrt{k^2+(2\pi\sinh k+k^2/(2\pi))^2}<0.99.
$$
On the central line the gradient has size at most $1.68 k/5$. Also $\|\nabla^2 S_0\|\le pk$.

Use the reference flux label $l=\psi_0/q_e$ with $q_e=q_0(1,0)$ and $l=0$ on the central line. There $|\nabla l|=\lambda(x)$. Choose a smooth cutoff $0\le\chi\le1$ supported in a narrow fixed label chart, equal to one near zero. Define
$$
               S_{1,2}=S_0\pm (h^4/2)\chi(l)U(x,l/h).
$$
The elevation constraint is immediate. The direction contrast divided by $h^3$ is at most $\chi|U_z||\nabla l|/t_0+O(h)$ since the label gradient is normal to the reference flow. The strict margins in (5) and a sufficiently narrow fixed chart give the required bound. Slope and Hessian perturbations are $O(h^3)$ and $O(h^2)$.

Solve the exact scalar downstream transport equations from the given inlet. With slow coordinates $(x,l)$ and independent phase $z$, the leading relative difference of the magnitudes is
$$
 \frac{m_1-m_2}{m_0 h^2}
  =\chi(l)\int_0^x\frac{q_0^2(1+r^2)}{p q_e^2}
                  U_{zz}(s,z)\,ds+O(h),
$$
where the coefficients follow the fixed reference label. Indeed $\partial_x(q_i/q_0)|_l=-q_e^{-1}\partial_l[q_i(r_i-r)]$ and the first change of $r_i$ is $\mp h^3\chi q_0(1+r^2)U_z/(2p q_e)$. Replacing $\partial_l$ by $\partial_l+h^{-1}\partial_z$ gives smooth lifted transport coefficients of orders $h^3,h^2$ and a zeroth-order coefficient of order $h^2$. Smooth dependence of characteristics on this fixed interval proves the expansion with first slow and phase derivatives. Restriction to $z=l/h$ solves the physical equations, with the cutoff making the chart periodic by gluing to the reference flow.

Let $F$ be the leading right side times $(2/5)H_0^2$. By (5) at the central outlet $F=D^2 T_{\rm sm}(z)$. Take a smooth positive $G_0(x)$ equal to $(1+\tau)D$ there, with arbitrarily small fixed $\tau>0$, such that
$$
                    G_0^2>|F|,\qquad G_0>2|\nabla l|\,|F_z|
$$
on the chart. This is possible at the outlet since $|T_{\rm sm}'|\le 1/(2D)$, then by continuity near it after narrowing the chart, and by choosing $G_0$ large elsewhere. The cutoff only reduces both absolute values. Put $b_{1,2}=(G_0\mp F/G_0)/2$. They are positive and $4|\nabla l|\,|\partial_z b_i|<1$ with uniform slack.

Write $m_i=m_0+h^2 m_i^{(2)}+O(h^3)$ in the lifted variables. Set the common speed $V=V_0+h^2 V_2$ by
$$
             H_0 V_2=m_i^{(2)}+2t_0^3 H_0^3 b_i^2 .
$$
The two formulas agree since $b_2^2-b_1^2=F$. Solve $H_i V-t_i^3H_i^5/5=m_i$ on the smaller branch via $H_i=(V/t_i^3)^{1/4}-hY_i$. The deficit from the maximum divided by $h^2$ yields a smooth equation with simple positive root $Y_i=b_i$ at zero. The implicit function theorem gives $H_i=H_0-h b_i+O(h^2)$ and $B_i=V/(t_i H_i)^3-H_i=4h b_i+O(h^2)$ with first slow and phase derivatives. The slip gradients have strict margin by construction. The fast thickness gradient costs at most $1/4$ inside the narrow chart where $|\nabla H_0|<0.3$, and vanishes outside. Thus the exact fields meet all value, gradient, transport and inlet conditions. Their central normalized contrast tends to $D T_{\rm sm}(0)/(1+\tau)$. Let the smoothing and $\tau$ decrease, then take $D$ up to its endpoint by a diagonal choice valid for all sufficiently small $h$. The case $p=1/2$ follows by also taking $p\downarrow1/2$ diagonally. Strict inequalities below the endpoint persist by continuity.

## 6. Strict improvements

Ma's earlier sufficient condition (6) at $k=2/5$ is
$$
 D^3<\frac25 H_e^2\int_0^1
         \min\left(\kappa\lambda,\,3\lambda^2/(4Dp)\right)dx .
$$
It implies (1) at that $k$ by $3u-u^3\le2$. At fixed $D,u,p$ the right side of (1) increases strictly with $k$. Indeed for $v=1-x$ the two entries have logarithmic derivatives $v,2v$ before the prefactor $e^{-2k/5}$. Their minimum is increasing in $v$, so its weighted mean of $v$ is at least $1/2$. Differentiation almost everywhere gives logarithmic growth at least $1/10$ after the prefactor. Thus increasing $k$ to $11/25$ strictly improves even the earlier integral lower criterion at every $\kappa>0$.

For the upper bound, optimizing $u=0$ and $u=1$ separately in (2) recovers the two earlier upper inequalities (or strengthens the second by the minimum). Write
$$
 J_j=\max_v e^{0.8(2v-1)}\int_0^1 L_v(x)^j\,dx,\qquad
 D_c^4=(3/10) M\,2J_2,\qquad D_c^3=(2/5) M\,\kappa_c J_1.
$$
At the old crossover $(D_c,\kappa_c)$ equality in the old fourth-power bound requires a $J_2$ maximizer and $L_v(x)\le\kappa_c D_c$ almost everywhere. But $\kappa_c D_c=1.5J_2/J_1<5.9$, whereas the peak of $L_v$ at any such maximizer exceeds $6.3$. Indeed $J_1\ge e-1>1.7$ by $v=1/2$. With $t=e^{-4v}$ the second objective is
$$
     \tfrac14 e^{-0.8}t^{-2/5}[e^4(2t-t^2)-1].
$$
Its derivative is positive for $t\le3/4$ by direct differentiation, so the maximizing peak $e^2\sqrt t$ exceeds $6.3$. Also $J_2\le e^{3.2}(3/4)^{3/5}(5/4)/4<25(0.85)(1.25)/4$ by maximizing $t^{3/5}(2-t)$. This proves the claimed strict gap. Compactness of the interval of $v$ and continuity preserve strict improvement on a neighborhood of $\kappa_c$.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091140/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10093)

[Zhang and Cui, §§5–8](https://github.com/DelicateNorman/ice-direction/blob/cdfad75f31c0d0484c7a2b1f292e633287f03ea2/proof.md) derive the scaling and flux-coordinate estimates. [Ma, #12548](https://github.com/yuema137/physics-commons-tasks/blob/709be14fa02d7692847d8c4527727fed7d806523/results/pc-091140-slip-contrast/proof.txt) gives the thin-layer reduction, separate primitive bounds and triangular-wave construction used here. [McGeorge et al.](https://arxiv.org/abs/2108.00854) provide the physical inversion context.

## Previous submissions

[Ma #12548](https://github.com/OpenRSI-Foundation/physics-commons/issues/12548) established the thin layer estimates and a triangular contrast lower construction. This work takes the two tests jointly, solves an allocation problem for the full triangle primitive, and attains the resulting joint criterion in the indicated slope class.
