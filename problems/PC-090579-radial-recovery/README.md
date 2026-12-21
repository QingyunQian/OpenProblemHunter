# Exact zero-point energy for two electrons with a radial density in three dimensions

**Theorem.** For every density in [PC-90579](https://github.com/OpenRSI-Foundation/physics-commons/issues/4118), the proposed limit holds. If $r=|x|$, $s=f(r)$, $d=r+s$, $b=-f'(r)$ and $\mu=\rho/2$, the answer is
$$
 \frac12\int_{\mathbb R^3}
 \left[\sqrt{2(b+1/b)/d^3}+2\sqrt{(r/s+s/r)/d^3}\right]\mu(x)\,dx .
$$

The recovery uses one noisy observation shared between **two copies of the first marginal on a patch**. We draw from the posterior twice and send only the second draw through the co-motion map. This preserves both marginals exactly and permits optimizing the distribution of the displacement in graph coordinates. Separate physical-coordinate smoothing suffices on a small remainder.

[Colombo, Di Marino and Stra](https://arxiv.org/abs/2106.06282) established the semiclassical lower-bound framework and the one-dimensional two-electron recovery. Fixed-marginal smoothing has been developed by [Cotar, Friesecke and Klüppelberg](https://arxiv.org/abs/1706.05676) and [Bindini](https://arxiv.org/abs/1901.07407). We give the estimates needed here, including the sharp kinetic limit for the shared observation and control where the graph coordinates degenerate.

## 1. Radial geometry

Regard $\mu$ as a probability density. The mass reflection defining $f$ is a smooth decreasing involution of the positive half-line with
$$
 b=\frac{r^2 e^{-V(r)}}{s^2 e^{-V(s)}}.
$$
The smooth involution $T(x)=-sx/r$ off the origin preserves $\mu$. Also $d$ is bounded below by a positive constant $d_*$, since $d$ tends to infinity at either end. Define the bounded radial dual by $u'(r)=-1/d^2$, normalized by $2u(r_*)=1/(2r_*)$ at the fixed radius $f(r_*)=r_*$. Integrability of this derivative at infinity follows from $d\ge r$. Differentiation gives $u(r)+u(f(r))=1/d$. At fixed $r>0$ the derivative in $t$ of $1/(r+t)-u(r)-u(t)$ is negative before $t=f(r)$ and positive afterwards. Thus $W(x,y)=1/|x-y|-u(x)-u(y)\ge0$ by the triangle inequality and continuity at zero, with the usual infinite collision cost. At positive radii equality requires $y=T(x)$. This also proves uniqueness of the optimal plan, since neither marginal has an atom at zero. For any other symmetric optimal dual with equality along the graph the same derivative is forced locally: upper and lower differences at $x,x'$ follow by pairing with $T(x)$ and $T(x')$, respectively, and agree to first order. This identifies the smooth representative on the punctured space.

Here are useful global bounds. We have $cr\le V'(r)\le Cr$. For $s\ge1$, comparison with $e^{-V(s)-cs(t-s)}$ above $s$ gives
$$
 \int_s^\infty t^2 e^{-V(t)}dt\le C_1 s e^{-V(s)}.
$$
As $r\downarrow0$ that integral is comparable to $r^3$ by mass reflection, so $b=O(1/(rs))$. As $r\to\infty$, the tail above $r$ is comparable to $s^3$ and at least $c_1 r e^{-V(r)}$ by integration over $[r,r+1/r]$. Hence $b=O(rs)$ there, bounded by Gaussian decay of the tail. In particular
$$
 |u'|\le C_2,\qquad \|D^2 u(x)\|\le C_2(1+1/r) \tag{1}
$$
by $u''=2(1-b)/d^3$ and the tangential derivative $u'/r$.

Write $A=DT(x)$ and $C_y=D^2_{yy}W(x,T(x))$. In radial and two transverse directions these are diagonal, with entries
$$
 a=(b,-s/r,-s/r),\qquad c_y=d^{-3}(2/b,r/s,r/s).
$$
Indeed the Coulomb $yy$ entries are $d^{-3}(2,-1,-1)$, from which we subtract the Hessian of $u$ at radius $s$. The full Hessian $H$ kills the tangent vectors $(v,Av)$, by differentiation of the zero gradient along the graph. Thus
$$
 H=B^t C_y B,\qquad B=(-A,\ I).
$$
The three positive eigenvalues are $(1+a_i^2)c_{y,i}$, proving the displayed integrand. It is integrable. Both $b$ and $s/r$ have finite $\mu$ integrals by the above bounds, $s=O(\sqrt{1+|\log r|})$ at zero from the tail upper estimate and the radial volume element. Their reciprocals have the same respective integrals by the involution. This proves finiteness even before taking square roots since $d\ge d_*$.

## 2. Energy and lower bound

Put $\delta=\lambda^{-1/4}$. For a joint density $p$ with marginals $\mu$ the scaled excess is
$$
 E_\delta(p)=\frac{\delta^2}{2}\int|\nabla\sqrt p|^2+\delta^{-2}\int Wp. \tag{2}
$$
The spin-summed squared modulus of any admissible state gives a lower bound on its scaled excess via (2), by the gradient inequality for the norm of a vector. Conversely symmetrizing $p$ under particle exchange does not increase (2), by convexity of $|\nabla p|^2/p$ with the usual zero convention. The square root of this symmetric density times a normalized spin singlet is one admissible pure state. We can therefore construct nonsymmetric joint densities in the upper bound. For subdensities, the same expression is homogeneous and subadditive.

A bounded-energy sequence is tight by its marginals, and every weak limit is the unique optimal graph plan by lower semicontinuity of $W$ and $\int Wp=O(\delta^2)$. For any smooth compactly supported vector field $F$ with $|F|^2\le2W$, expanding the square of $\delta\nabla\sqrt p+\delta^{-1} F\sqrt p$ gives
$$
 E_\delta(p)\ge\tfrac12\int(\operatorname{div} F)p .
$$
Choose a smooth cutoff $0\le\chi(x)\le1$ compactly supported off zero, $0<\eta<1$, and near the graph take
$$
 F(x,y)=(1-\eta)\chi(x) H(x)^{1/2}(0,y-T(x)).
$$
Multiply by a smooth cutoff in $y-T(x)$ equal to one near zero and supported in a sufficiently small ball. The square root is smooth there by constant rank and the positive spectral gap on this compact patch. The required inequality follows from the uniform quadratic expansion with positive definite $C_y$, using the slack $1-\eta$. On the graph the divergence equals $(1-\eta)\chi\operatorname{Tr}\sqrt H$ because $(v,w)-(0,w-Av)$ is tangent. Take weak limits, exhaust the punctured space and let $\eta\downarrow0$. This proves the lower bound.

## 3. Sharp smoothing on a compact patch

Let $h$ be a smooth nonnegative subdensity supported in a compact patch off zero with $\sqrt h\in H^1$. Let $k$ be a smooth probability density positive in a ball, zero outside its closure, with smooth square root. Write $k_\delta(v)=\delta^{-3}k(v/\delta)$ and $H_\delta=h*k_\delta$. The joint density
$$
 g_\delta(x,z)=h(x)h(z)\int
 \frac{k_\delta(w-x)k_\delta(w-z)}{H_\delta(w)}\,dw \tag{3}
$$
has both marginals $h$ by direct integration. Zero denominators contribute zero. Equivalently mix two independent posterior draws with the observation measure $H_\delta(w)dw$. Its support has $|x-z|\le 2R\delta$ for kernel radius $R$. Let $p_\delta$ be the pushforward by $(x,z)\mapsto(x,T(z))$. Its marginals are $h$ and $T_\#h$. Set
$$
 l(q)=\int k(v)k(v-q)\,dv,\qquad
 M=I+A^{-1}A^{-t},\quad K=A^t C_y A .
$$
We will prove
$$
 \lim_{\delta\downarrow0}E_\delta(p_\delta)=
 \int h(x)\left[
 \tfrac12\int (\nabla\sqrt l)^t M(x)\nabla\sqrt l\,dq+
 \tfrac12\int q^t K(x)q\,l(q)\,dq\right]dx . \tag{4}
$$

**Interior calculation.** In coordinates $q=(z-x)/\delta$ write $a_\delta=\delta^3 g_\delta(x,x+\delta q)$. Its formula is
$$
 a_\delta=h(x)h(x+\delta q)\int
 \frac{k(v)k(v-q)}{H_\delta(x+\delta v)}\,dv.
$$
On compact subsets of $h(x)>0$ denominators are bounded below for small $\delta$, uniformly on the kernel support. There $a_\delta\to h(x)l(q)$ with first derivatives. The scaled gradients of the square root in the original $x,z$ slots, after absorbing the volume factor, are
$$
 \delta\nabla_x\sqrt{a_\delta}-\nabla_q\sqrt{a_\delta},\qquad
 \nabla_q\sqrt{a_\delta}.
$$
After changing $z$ to $y=T(z)$ the second expression becomes
$$
 DT(z)^{-t}\left(\nabla_q\sqrt{a_\delta}-
 \tfrac\delta2\sqrt{a_\delta}\,\nabla\log|\det DT(z)|\right),
$$
where the gradient of the log determinant is in $z$. These expressions converge almost everywhere on this interior to the two terms giving the kinetic form in (4). To justify integration even near zeros of $l$, write $\sqrt{a_\delta}$ as the $L^2(dv)$ norm of the square root of the integrand including the prefactors. Its first derivatives are bounded by the corresponding derivative norms, uniformly bounded on that interior by smoothness of $\sqrt k$ and the positive lower bounds. Outside $|q|<2R$ both kernels have no common interior. This proves dominated convergence. Also $\delta^{-2}W(x,T(x+\delta q))\to q^t K(x)q/2$ uniformly on the compact patch for bounded $q$.

**No kinetic loss at patch edges.** For a set $E$ of $x$ values and $E^a$ its closed $a$-neighborhood, the mixture in (3) and Cauchy–Schwarz give
$$
 \delta^2\int_{x\in E} (|\nabla_x\sqrt{g_\delta}|^2+
 |\nabla_z\sqrt{g_\delta}|^2)\,dx\,dz
 \le 4\delta^2\int|\nabla\sqrt h|^2+
 4\left(\int|\nabla\sqrt k|^2\right)\int_{E^{2R\delta}} h . \tag{5}
$$
Indeed for the first derivative apply the gradient inequality for a mixture and differentiate only $\sqrt{h(x)k_\delta(w-x)}$, as the posterior normalization depends on $w$ alone. Integrating the other posterior gives one. The product rule squared costs a factor two. For the second derivative replace the restriction by $z\in E^{2R\delta}$ before integrating out the first posterior and use the same estimate. This norm inequality also gives weak Sobolev derivatives by viewing the square root as a Hilbert-space norm. All coordinate change factors on the patch are bounded and the Jacobian correction has scaled squared norm $O(\delta^2)$.

Apply (5) to $E=\{h\le\tau\}$. First send $\delta$ to zero with $\tau>0$ fixed. The limiting upper bound for this part is at most a patch constant times $\int_{h\le\tau}h$, tending to zero as $\tau\downarrow0$. The potential part has the same control directly from its uniform bound and the first marginal. This finishes (4).

## 4. Optimizing the interior cost

Freeze $M,K$ at a patch center. They are diagonal in the same orthonormal frame, with entries $M_i=1+a_i^{-2}$ and $K_i=a_i^2 c_{y,i}$. For a centered Gaussian $l$ with variances $v_i$ in that frame the cost inside (4) is
$$
 \sum_i\left(\frac{M_i}{8v_i}+\frac{K_i v_i}{2}\right).
$$
Choose $v_i=\frac12\sqrt{M_i/K_i}$. The value is $\frac12\sum_i\sqrt{M_iK_i}=\frac12\operatorname{Tr}\sqrt H$. This $l$ would be obtained from a Gaussian observation kernel $k$ with variances $v_i/2$.

We may approximate this cost arbitrarily closely with the compact kernels used in (3). Multiply the Gaussian square root by smooth cutoffs equal to one up to radius $R/2$, positive inside radius $R$, vanishing beyond it, with gradient bounded by a constant times $1/R$, and renormalize. For the resulting kernels $k_R$, the density, its gradient and $|\nabla\sqrt{k_R}|^2$ have common bounds of the form $C e^{-c|v|^2}$ for all large $R$. The autocorrelations $l_R$ and their gradients converge pointwise to those of the positive Gaussian $l$. Moreover
$$
 |\nabla\sqrt{l_R(q)}|^2
 \le \int k_R(v)|\nabla\sqrt{k_R}(v-q)|^2\,dv
$$
by the norm inequality. The right side and $l_R$ have Gaussian envelopes. Thus both terms in (4) converge by domination. Once the compact kernel has been fixed, the cost and target are continuous functions of the base point. For any tolerance $\eta>0$ each center has a neighborhood on which its chosen kernel costs at most $\frac12\operatorname{Tr}\sqrt H(x)+\eta$.

## 5. A bound independent of the cutoff for the remainder

Suppose the unused part of the first marginal is $h_0\le\mu$ and put $h_1=T_\#h_0\le\mu$. Assume both square roots have finite Dirichlet integral, as arranged below. Write $m_0=\int h_0=\int h_1$. Start with the graph subplan $(x,T(x))_\# h_0$, meaning the law of $(x,T(x))$ with $x$ of density $h_0$. In each physical coordinate independently, given its old value $a$, draw $w$ with density $k_\delta(w-a)$, then draw $a'$ with posterior density
$$
 \frac{h_i(a') k_\delta(w-a')}{(h_i*k_\delta)(w)}.
$$
Here a single fixed smooth compact kernel of radius one suffices. Each new marginal is exactly $h_i$, and each displacement is at most $2\delta$. Call the new joint density $p_{0,\delta}$. Its support stays off collisions for $4\delta<d_*/2$. The same product-rule estimate as in (5), now mixing over the two possibly correlated observations and using their individual marginals, gives
$$
 \delta^2\int|\nabla\sqrt{p_{0,\delta}}|^2
 \le 2\delta^2\sum_{i=0}^1\int|\nabla\sqrt{h_i}|^2+
 4m_0\int|\nabla\sqrt k|^2 .
$$
For the potential use a Taylor expansion from the old graph point. The Coulomb Hessian is uniformly bounded on the connecting segment. Each dual remainder at an old point $a\ne0$ is bounded by $C\delta^2(1+1/|a|)$. Indeed for $|a|\ge4\delta$ this follows from (1), and otherwise Lipschitz continuity bounds the remainder by $C\delta\le4C\delta^2/|a|$. All first derivatives cancel at the old graph point. Consequently
$$
 \limsup_{\delta\downarrow0} E_\delta(p_{0,\delta})
 \le C_3\sum_{i=0}^1\int(1+1/|a|)h_i(a)\,da . \tag{6}
$$
The constant is independent of the division into patches. The derivatives of the cutoff densities need only be finite for each fixed division.

## 6. Assembly and order of limits

Exhaust the punctured space by compact annuli. For a given annulus take a finite family of the neighborhoods of Section 4 covering it. Use nonnegative smooth functions $\theta_j$ compactly supported in those patches, together with $\theta_0$ vanishing on the annulus and one near zero and infinity, with $\sum_{j\ge0}\theta_j^2=1$. Such a family is obtained from nonnegative bump functions covering the annulus and a smooth function for the complement, dividing each by the square root of their sum of squares. Put $h_j=\theta_j^2\mu$. For the remainder of Section 5 use $h_0$ and its image $\theta_0(T(\cdot))^2\mu$ (the latter is denoted $h_1$ only within Section 5). Their square roots are in $H^1$ since the cutoffs are constant at both ends and $\sqrt\mu$ has finite Dirichlet integral.

Sum the patch plans from Section 3 and the remainder plan. The marginals are exactly $\mu$ and $T_\#\mu=\mu$ at every sufficiently small $\delta$. Symmetrize and use the singlet of Section 2. First send $\delta$ to zero for this **fixed finite family**. By subadditivity, (4) and (6), the upper limit is at most
$$
 Z[\rho]+\eta+
 C_3\int\left(2+1/|x|+1/|T(x)|\right)\theta_0(x)^2\mu(x)\,dx.
$$
The weight is integrable by invariance of $\mu$ and local integrability at the origin. Exhausting by annuli kills the last term by domination, independently of patch refinements. Letting $\eta$ tend to zero proves the matching upper bound. Combined with Section 2 this gives the asserted limit for the full radial class.

## Checks

Run `python3 check.py` using standard Python 3. The script checks the directional Hessian blocks, covariance balance and a discrete posterior marginal identity with exact rational arithmetic. It also compares independent derivative formulas on the Gaussian example using floating point. The proof above does not use numerical convergence.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
