# A necessary growth rate for distant thermal correlations in PC-90202

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

This is a partial result for [the strictly uniform field problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1992). It strengthens [#2276](https://github.com/OpenRSI-Foundation/physics-commons/issues/2276) in the region where the full overlap is still unknown. The new bound uses ordinary one-spin thermal means and connected two-spin correlations at **one sign** of an auxiliary probe. Its left side always uses the original model **without** the probe.

## 1. Statement

Use [the proposers' gauge reduction](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/22810929ccd4cb3d39592ef2b541f9dd3ab9a289/xy/reduction.md). Sample $A,\psi$ as in the question. With $B_{ij}=A_{ij}-\psi_i+\psi_j$ and $\phi_i=-\psi_i$, the angles $\phi_i$ are independent Haar variables independent of $B$. This follows from invariance of the normalized joint law under arbitrary site gauge rotations. Write $r_i=e^{i\phi_i}$, $\tau_i=\mathrm i r_i$, $s_i=e^{i(\theta_i-\psi_i)}$, $M=N^{-1}\sum_i s_i=Q_L$, and use planar real dot products. At fixed $B$ the field is $h r_i$ and the coupling is the XY interaction with bond phases $B$. Keep $0<h,\beta<\infty$ fixed.

Write $\langle\cdot\rangle_t$ for the Gibbs law with extra energy $-tN a\cdot M$, where $a$ is a fixed unit vector. Denote by $\mathbb E$ the disorder expectation, including independent resamplings where relevant. Set $U_i=\tau_i\cdot s_i$, $u_i(\phi)=\langle U_i\rangle_t$. For $R\ge0$ let $B_R(i)$ be the periodic sup-norm ball and $b=|B_R(i)|$. Define
$$
 \chi_R(t)=\frac1N\sum_i\sum_{j\notin B_R(i)}
 \mathbb E\big[\operatorname{Cov}_t(U_i,U_j)^2\big],\quad
 \mathcal R_R(t,p)=\frac1N\sum_i\mathbb E
 [(u_i(\phi)-u_i(\phi^{i,R,p}))^2] .
$$
Here $\mathbb E$ in the second formula averages the **square**. In $\phi^{i,R,p}$ refresh only sites outside $B_R(i)$ independently with probability $p$ by new independent Haar angles, leaving $B$ fixed. In particular the observed local axis $\tau_i$ is unchanged.

For $t>0$ define
$$
 K=\begin{cases}
 \lfloor\min\{L^{1/3},t^{-1/5}\}\rfloor & d=3,\\
 \lfloor\log\log(\min\{L,t^{-1/2}\})\rfloor & d=4.
 \end{cases}
$$
**Theorem.** For $K$ sufficiently large and $N=L^d$, there is a constant $C$ depending only on $d,\beta,h$ such that
$$
 \boxed{\displaystyle
 q_L:=\mathbb E\langle |M|^2\rangle_0
 \ \le\ C\left[\frac{1}{Nt}+\frac{1}{t\sqrt{NK}}
 +\sqrt{\frac bK}
 +\min\left\{\frac{\chi_R(t)}K,\ \mathcal R_R(t,1/K)\right\}^{1/4}\right].} \tag{1}
$$
All bounds hold even for arbitrary fixed $B$ with expectations then only over the angles. By global rotation the two right-side measurements are independent of the choice of $a$ after angle averaging.

**Consequence.** Suppose $q_L\ge\delta>0$ on a subsequence. In dimension three take $t=\Lambda N^{-5/9}$ with $\Lambda\ge1$ a sufficiently large fixed constant depending on $\delta,\beta,h$. In dimension four take $t=N^{-1/2}$. Then on that subsequence, for all sufficiently large sizes, one can take $R=\lfloor c K^{1/d}\rfloor$ with a sufficiently small fixed $c>0$ and obtain **both**
$$
 \chi_R(t)\ge c'K,\qquad \mathcal R_R(t,1/K)\ge c'
 \tag{2}
$$
for some $c'>0$. Indeed $K\sim\Lambda^{-1/5}N^{1/9}$ in three dimensions, so the second term in (1) tends to $\Lambda^{-9/10}$. In four dimensions $K\sim\log\log N$ and that term tends to zero. The third term can be made small since $b\le(2R+1)^d$.

Thus the three-dimensional obstruction requires a response to refreshing a fraction of order $N^{-1/9}$ of the fields, with the entire neighborhood of radius of order $N^{1/27}$ kept fixed. Both measurements concern the auxiliary system. We do not prove their smallness at general low temperature.

## 2. A variance estimate with a rate

Put $F_t=\beta^{-1}\log Z_t$ for the total free energy convention with positive sign, and $f=(F_t-F_{-t})/2$. At fixed $B$ expand $f$ in the product Fourier basis, with indices $\nu\in\mathbb Z^N$ and support sizes $s(\nu)=|\{i:\nu_i\ne0\}|$. Only indices with odd total frequency occur, since $F_t(\phi+\pi)=F_{-t}(\phi)$. Write $D_i f=f-\mathbb E_{\phi_i}f$. Our target is
$$
 V:=N^{-1}\mathbb E f^2\le C/K. \tag{3}
$$
The bound
$$
 A:=N^{-1}\sum_i\mathbb E|D_i f|^2
 =N^{-1}\sum_\nu s(\nu)\mathbb E_B|\widehat f(\nu)|^2\le4h^2
$$
follows by single-site resampling. Thus supports larger than $K$ cost at most $4h^2/K$ in (3).

### Three dimensions

The new device is to leave narrow gaps between the observed cubes and randomize their positions. Take $\ell=\lfloor K^3/8\rfloor$ and $w=\lfloor\ell/(100d K)\rfloor$. In each cyclic coordinate divide the $L$ sites into $\lfloor L/\ell\rfloor$ intervals with lengths in $[\ell,2\ell]$, then translate the partition uniformly. This is possible since $K^3\le L$. Take Cartesian products and remove $w$ layers from both ends of each coordinate of each cell to form its core $C$. Let $E$ consist of sites outside the entire cell. At fixed partition project $F_t$ onto angles in $C\cup E$ by integrating over the gap in this cell, then take the odd part under simultaneous addition of $\pi$ in $C$ only. Denote this function by $H_C$.

For every placement,
$$
 \|H_C\|_\infty\le C_d\big(\ell^{d-1}/w+t\ell^d\big).
$$
Indeed apply the [spin twist of Zhang and Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/22810929ccd4cb3d39592ef2b541f9dd3ab9a289/xy/torque.md) with angles $\gamma_x=\pi(1-\operatorname{dist}_\infty(x,C)/w)_+$. Rotate spins and field directions by the same $\pm\gamma$. In the sum of the two energies, the excess of a bond is at most $(\gamma_x-\gamma_y)^2$. At most $C_d w\ell^{d-1}$ bonds meet the varying layer and the increment is at most $\pi/w$. The probe costs at most $4t$ per site of the cell. Cauchy–Schwarz in the spin integral bounds $2F_t(\phi)-F_t(\phi+\gamma)-F_t(\phi-\gamma)$ from above by the stated cost up to a fixed factor. Both rotations flip the core, leave the exterior fixed and preserve the integration over the gap. Applying the same estimate at the flipped input gives the two-sided bound.

A fixed index with at most $K$ active sites has probability at least $1-2dKw/\ell\ge1/2$ to miss every gap, by the union bound under translation. When this happens, odd total frequency implies an odd sum in at least one core. Its coefficient in $F_t$ then survives unchanged in that $H_C$, even if there are active sites in other cells. Parseval, summation over the at most $N/\ell^d$ cells and averaging the translations bound the low-support contribution to $V$ by
$$
 C_d\left(K^2/\ell+t^2\ell^3\right)\le C_d'/K
$$
since $t\le K^{-5}$. This proves (3) in dimension three on arbitrary tori.

### Four dimensions

We quantify the box argument in [Sections 1–2 of the previous proof](../alternative.md). Here are the details of the parameter choices. Write $U=\min(L,t^{-1/2})$. In the notation of that argument use
$$
 \eta=192/K,\quad q=\lceil\sqrt{8/\eta}\rceil,\quad
 k=\lceil K e^{48/\eta}\rceil,\qquad A_0=q^k
$$
for sufficiently large $K$. For a top cube of side $r=A_0 l$, keep the exterior of its radius-$r$ enlargement, and project onto each bottom cube of side $l$ together with this same exterior, taking the odd part on the bottom cube. For $8r\le U$, the sum of squared norms of these projections is at most
$$
 D_4^2 r^4(\eta+64 e^{48/\eta}/k)\le C r^4/K .
$$
This uses the conditional variance estimate in the linked proof, before the final choice of fixed scales. Its hypotheses are $q^2\ge8/\eta$, $4r\le L$ and $tr^2\le1$.

Take $2K^2$ successive scale pairs, starting at $l_1=16$ with $r_j=A_0l_j$ and $l_{j+1}=128r_j$. The logarithm of the largest top length is $O(K^3 e^{K/4}\log K)=o(\log U)$, so every scale fits. At most $\binom K2$ scales can have a support pair at distance in $[l_j/8,4r_j]$, since these intervals are disjoint. At every other scale there is a cluster of diameter less than $l_j/8$ with odd total frequency and with all other clusters at distance greater than $4r_j$. This follows by the triangle inequality for the relation of being within $l_j/8$ and the forbidden distance interval. Among all translates of the top cube at least $(r_j/2)^4$ place a chosen site of this cluster in the interior portion of some bottom cube with margin at least $l_j/8$. These placements capture the coefficient. Summing over translates, dividing by $r_j^4$ and averaging over scales gives $O(N/K)$ for the total squared low-support mass by Parseval. This proves (3) in the remaining dimension.

## 3. Linear estimate on the averaged one-site vector

For a probability measure $\nu$ on the unit circle let
$$
 Z_\nu(z)=\int e^{z\cdot s}\,d\nu(s),\qquad
 g_\nu(\alpha)=Z_\nu(r e^{\mathrm i\alpha}),\qquad r=\beta h>0.
$$
Use normalized angle measure and denote centering in $\alpha$ by $D_\alpha$. The following quantitative statement uses only the **averaged** vector:
$$
 \left|\int \nabla_z\log Z_\nu(r e^{\mathrm i\alpha})\,\frac{d\alpha}{2\pi}
 -\int \nabla_z\log Z_\mu(r e^{\mathrm i\alpha})\,\frac{d\alpha}{2\pi}\right|
 \le C_r\|D_\alpha(\log g_\nu-\log g_\mu)\|_2. \tag{4}
$$

First $\|g_\nu-g_\mu\|_2$ is at most a constant times the right-side norm. In fact for $l=D_\alpha\log g_\nu$ we have
$g_\nu=I_0(r)e^l/\int e^l$, where integrals use normalized angle measure. Here $|l|\le 2r$, so this map is Lipschitz in $L^2$ by the bounded scalar derivative of the exponential on the interval and the positive lower bound on the denominator.

Next the outward radial derivative of $Z_\nu$ on the circle is $\mathcal L g_\nu$, with self-adjoint Fourier multiplier $I'_{|n|}(r)/I_{|n|}(r)$. This follows by expanding $e^{r\cos\alpha}$ into its Fourier series. For $n\ge0$ this multiplier is bounded by $n/r+r/(2(n+1))$ by $I_n'=nI_n/r+I_{n+1}$ and termwise comparison of the positive power series. Thus $\|\mathcal L v\|_2\le C_r\|v\|_{H^1}$. In a unit direction $a$ the averaged derivative is
$$
 \int \frac{(a\cdot e_\alpha)\mathcal L g_\nu+
 (a\cdot \mathrm i e_\alpha)g_\nu'/r}{g_\nu}
 \,\frac{d\alpha}{2\pi},\qquad e_\alpha=e^{\mathrm i\alpha}.
$$
Subtract the corresponding expression for $\mu$. For the numerator difference with denominator $g_\nu$ move $\mathcal L$ by self-adjointness and the angular derivative by integration by parts onto the respective coefficients. Their $H^1$ norms are uniformly bounded since $e^{-r}\le g_\nu\le e^r$ and $|g_\nu'|\le r e^r$. The term involving the reciprocal difference is also bounded by $C_r\|g_\nu-g_\mu\|_2$, since each directional derivative of $Z_\mu$ is bounded by $e^r$. This proves (4).

At site $i$ fix all angles except $\phi_i$ and delete just its local term $h r_i$ from each probed system, leaving the probe present. Use as $\nu,\mu$ the resulting one-site laws for $+t,-t$. The centered log difference is $2\beta D_i f$ as a function of $\phi_i$. The averaged gradients in (4) give exactly the two one-site means averaged over this angle with their original Gibbs normalizations. By global rotation and Cauchy–Schwarz,
$$
 2|\mathbb E\langle a\cdot M\rangle_t|
 =|\mathbb E\langle a\cdot M\rangle_t-\mathbb E\langle a\cdot M\rangle_{-t}|
 \le C_{\beta,h}\sqrt A .
$$
For $X=a\cdot M$, Jensen and $e^{|x|}\le e^x+e^{-x}$ yield
$$
 \mathbb E\langle |X|\rangle_0
 \le \frac{\log 2}{\beta Nt}+
 \frac{\mathbb E(F_t-F_0)+\mathbb E|f|}{Nt}
 \le \frac{\log 2}{\beta Nt}+
 \mathbb E\langle X\rangle_t+\frac{\sqrt V}{t\sqrt N}.
$$
Here the excess of the maximum over the average of the two free energies is exactly $|f|$ and the last inequality uses convexity in the probe. Sum over the two coordinate directions, using $X^2\le|X|$. This bounds $q_L$ by a constant times the first two terms in (1) plus $\sqrt A$.

## 4. Far sites, one sign of the probe

Write $w_\nu=N^{-1}\mathbb E_B|\widehat f(\nu)|^2$, so that $\sum w_\nu=V$ and $\sum s w_\nu=A$. For each active $i$ let $m_i$ count the active sites outside $B_R(i)$, so $m_i\ge(s-b)_+$. Parseval and $\nu_i^2\ge1$ on the support give
$$
 \sum_\nu s(s-b)_+ w_\nu
 \le \frac1N\sum_i\sum_{j\notin B_R(i)}\mathbb E|\partial_i\partial_j f|^2
 \le \beta^2 h^4\chi_R(t).
$$
Indeed $\partial_i F_t=h u_i$ and $\partial_i\partial_j F_t=\beta h^2\operatorname{Cov}_t(U_i,U_j)$ for distinct sites. The squared norm for the half difference at the two probe signs is bounded by the average of their squared norms, which agree by the common rotation by $\pi$. Therefore
$$
 (A-bV)_+^2\le V\sum_\nu s(s-b)_+ w_\nu\le C\chi_R(t)/K .\tag{5}
$$

For the refresh test, the expected squared change of $\partial_i f$ equals twice its Fourier mass with weights $1-(1-1/K)^{m_i}$. To see this, condition on the refreshed set. A character contributes to the cross term exactly when all of its active sites avoid that set. As above the half difference costs at most the averaged squared changes of the two probe signs, equal by simultaneous rotation of both angle arrays. Thus
$$
 2\sum_\nu s\,\frac{(s-b)_+}{K+(s-b)_+}w_\nu
 \le \frac1N\sum_i\mathbb E|\partial_i f(\phi)-\partial_i f(\phi^{i,R,1/K})|^2
 \le h^2\mathcal R_R(t,1/K),
$$
using $1-(1-1/K)^m\ge m/(K+m)$. Cauchy–Schwarz, with $y=(s-b)_+$, gives
$$
 (A-bV)_+^2
 \le\left(\sum_\nu\frac{s y}{K+y}w_\nu\right)
      \left(\sum_{\nu:s>0}\frac{y(K+y)}{s}w_\nu\right)
 \le \tfrac12 h^2\mathcal R_R(t,1/K)(KV+A).
$$
Since $KV+A$ is bounded, this and (5) give (1). The estimate does not require a disorder stability assumption. Obtaining one sufficiently strong to force decay on the remaining parameter region is open.
