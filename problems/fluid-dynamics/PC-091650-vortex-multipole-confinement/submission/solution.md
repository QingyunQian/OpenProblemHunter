# PC-91650 · Multipole bounds on the all-time diameter of a single Euler patch

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can the diameter of one smooth planar Euler vortex patch tend to infinity?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091650/)

**Partial result**

For m-fold symmetric patches with bounded absolute m-th moment the diameter is O(1+t^(1/(m+2))). For arbitrary patches, saturation of the quarter-power bound requires either loss of second-moment tightness or a persistent time-averaged quadrupole. An unconditional bound on the asymptotic growth coefficient tends to zero at the disk.

The extra moment condition for the improved exponents is not automatic. Neither boundedness of all diameters nor an example escaping above every threshold follows.

## A hierarchy of confinement bounds for one patch

Place the conserved centroid at zero. Let $R(t)=\sup_{x\in D_t}|x|$ and $R_*=\max_{0\le s\le t}R(s)$. In complex coordinates write
$$
 M_j(s)=\int_{D_s} z^j\,dA,\quad B_m(t)=\max_{0\le s\le t}\int_{D_s}|z|^m\,dA,
 \qquad J=\int_{D_s}|z|^2\,dA.
$$
Here $M_1=0$, and $J$ and area $A$ are constant by antisymmetry of Biot–Savart, orthogonality to the relative position, and incompressibility. For an open patch, $\operatorname{diam}(D_s)$ lies between $R(s)$ and $2R(s)$ by averaging distances from any point to the patch. All moments on finite time intervals are finite. Indeed the velocity is bounded by splitting its kernel at unit distance, and the flow is continuous.

**Theorem.** For every integer $m\ge2$ there is a numerical $C_m$ such that
$$
 R_*^{m+2}\le C_m\left(R(0)^{m+2}+t B_m(t)+
 \sum_{j=2}^{m-1} R_*^{m-j}\int_0^t |M_j(s)|\,ds\right).          \tag{1}
$$
In particular
$$
 R_*\le C_m\left(R(0)+(t B_m(t))^{1/(m+2)}
 +\sum_{j=2}^{m-1}\left(\int_0^t |M_j(s)|\,ds\right)^{1/(j+2)}\right)
$$
by bounding the largest term on the right of (1). The $m=2$ scale is known from [Cao, Fan and Wang](https://arxiv.org/pdf/2609.16869). The new feature is the separate dependence on lower complex moments, which permits cancellations unavailable in absolute moments.

* For $m$-fold rotational symmetry about the centroid, all the lower moments in (1) vanish by uniqueness and rotation covariance. If the absolute $m$-th moment stays bounded, the diameter is $O(1+t^{1/(m+2)})$. For instance, bounded third absolute moment and zero quadrupole give the exponent $1/5$.
* More generally set
$$
 E_\infty=\lim_{b\to\infty}\sup_{s\ge0}\int_{D_s\cap\{|z|>b\}} |z|^2\,dA,
 \qquad Q_\infty=\limsup_{t\to\infty}\frac1t\int_0^t|M_2(s)|\,ds .
$$
Then
$$
 \limsup_{t\to\infty} R_*^4/t\le C (E_\infty+Q_\infty).         \tag{2}
$$
Thus saturation even along a subsequence requires loss of uniform second-moment tightness or a persistent time-averaged quadrupole.
* Without any moment hypothesis, writing $J_0=A^2/(2\pi)$ for the equal-area disk inertia,
$$
 \limsup_{t\to\infty}R_*^4/t\le C\left(J-J_0+\sqrt{J^2-J_0^2}\right).  \tag{3}
$$
In particular the bound vanishes continuously at the disk, even at fixed area.

### Moment estimate

Use the symmetrized high-moment method of Cao, Fan and Wang, modifying the spacing and subtracting all lower multipoles. Fix the final horizon $t$, put $a=m+2$ and let
$$
 H_n(s)=\int_{D_s}|z|^{an+m}\,dA,\qquad 0\le s\le t.
$$
For $n\ge1$, $b=an+m$, differentiation along the flow and symmetrization express $H_n'$ as $b/(4\pi)$ times the double integral over the patch of
$$
 K=(|x|^{b-2}-|y|^{b-2})\frac{[x,y]}{|x-y|^2},\qquad [x,y]=\operatorname{Im}(\bar x y).
$$
Indeed $x\cdot(x-y)^\perp=[x,y]$. This differentiation uses only the integrability of the velocity kernel on bounded sets. Subtract the symmetric kernels
$$
 K_j=\operatorname{Im}\left(|x|^{b-2}(y/x)^j+|y|^{b-2}(x/y)^j\right),\qquad 1\le j<m.
$$
Zero coordinates are handled by continuity of the separate terms. Since $b-2-j>0$, the absolute value of the double integral of $K_j$ is at most
$$
 2|M_j(s)|\int_{D_s}|x|^{b-2-j}\,dA
 \le 2|M_j(s)| R_*^{m-j}H_{n-1}(s).                           \tag{4}
$$

Assume $r=|x|\ge |y|>0$, $w=y/x$, $q=|w|$. Off the diagonal the residual divided by $r^{b-2}$ equals
$$
 (1-q^{b-2})\,\operatorname{Im}\frac{w^m}{1-w}
 +\sum_{j=1}^{m-1}(q^{b-2-2j}-q^{b-2})\operatorname{Im}w^j .  \tag{5}
$$
This is the finite geometric identity for $w/(1-w)$, using $\operatorname{Im}w^{-j}=-q^{-2j}\operatorname{Im}w^j$. For $q<1$,
$$
 \frac{1-q^{b-2}}{1-q}\le 2a\sum_{\ell=0}^{n-1}q^{a\ell}.
$$
Indeed $b-2\le2an$ and the sum of $2an$ successive powers can be bounded in blocks of length $a$. Each remaining term of (5) has size at most $q^{b-2-j}\le q^m$ since $b\ge2m+2$. At $q=1$ the residual vanishes. Restoring the scale, symmetry yields
$$
 |K-\sum_{j=1}^{m-1}K_j|
 \le C_m\sum_{\ell=0}^{n-1}|x|^{a(n-1-\ell)+m}|y|^{a\ell+m}.
$$
Consequently, with $P(s)=\sum_{j=2}^{m-1}R_*^{m-j}|M_j(s)|$,
$$
 |H_n'|\le c_m n\left(\sum_{\ell=0}^{n-1} H_\ell H_{n-1-\ell}+P H_{n-1}\right).
$$

### Summing without loss of the exponent

Put $B=B_m(t)$ and $Y(s)=R(0)^a+c_m\int_0^s (B+P(v))\,dv$. For Catalan numbers $C_0'=1$, $C_n'=\sum_{\ell=0}^{n-1}C_\ell' C_{n-1-\ell}'$, induction gives
$$
 H_n(s)\le B C_n' Y(s)^n .
$$
The initial inequality is immediate. The convolution term is bounded by $B^2 C_n'Y^{n-1}$ and the other term by $P B C_n'Y^{n-1}$ since $C_{n-1}'\le C_n'$. The derivative of the proposed bound thus suffices. Since $C_n'=\binom{2n}{n}/(n+1)\le4^n$, taking $n$-th roots gives $R(s)^a\le4Y(s)$. The limit uses the essential supremum for the positive measure $|z|^m\mathbf1_{D_s}dA$, equal to the geometric outer radius by openness. Maximizing proves (1).

For (2) use $m=3$ and split $B_3(t)\le bJ+R_* E_b$, where $E_b$ denotes the supremum before taking the limit in $E_\infty$. If $R_*$ is bounded (2) holds. Otherwise $R_*\to\infty$ by monotonicity. Divide (1) by $tR_*$, take a limsup and then send $b\to\infty$.

Finally, for the centroid disk of radius $r_0=\sqrt{A/\pi}$, subtract $r_0^2$ from the inertia integrand on both sets before taking the difference. On the symmetric difference both signed contributions are nonnegative, giving $E_b(1-r_0^2/b^2)\le J-J_0$ for $b>r_0$. For the real second-moment matrix $S=\int_{D_s}xx^\top dA$, $4\det S=J^2-|M_2|^2$. The area-preserving linear map $(\det S)^{1/4}S^{-1/2}$ sends the patch to one of inertia $2\sqrt{\det S}$, at least $J_0$ by the same disk comparison. These bounds in (2) prove (3).

The finite excursions in [Fan, Guo and Luo](https://arxiv.org/abs/2611.23059v1) use initial domains depending on the target diameter. The bounds here constrain one trajectory on its entire time axis. They still allow slower permanent escape, so the existence question remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091650/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16460)

[PC-091650, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/4582.json) · [Cao, Fan and Wang, Theorem 1.1 and Lemma 2.2](https://arxiv.org/pdf/2609.16869) · [Fan, Guo and Luo](https://arxiv.org/abs/2611.23059v1)

## Prior work on this problem

Cao, Fan and Wang obtained the quarter-power bound by a moment convolution. Fan, Guo and Luo obtained arbitrarily large finite excursions with target-dependent initial data. The proof here subtracts lower complex multipoles in a modified convolution to control the growth of an individual patch.
