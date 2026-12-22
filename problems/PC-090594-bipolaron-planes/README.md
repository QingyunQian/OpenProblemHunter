# PC-90594 | Separating planes for the Fröhlich bipolaron

**Upper-side solution.** In the normalization $p^2=-\Delta$ in [PC-90594](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90594), for all $\alpha>0$,
$$
 E^{(2)}_U(\alpha)=2E^{(1)}(\alpha)
 \quad\text{if}\quad U/\alpha\ge (3+\sqrt{191})/2 .
$$
Thus $C^*\le(3+\sqrt{191})/4<4.21$, reaching the $C\le5$ milestone. Independently, $\nu_{\rm PT}\le(3+\sqrt{135/2})/2$. The problem accepts either side. We make no improvement to the binding lower bound.

We use [Frank, Lieb, Seiringer and Thomas (FLST), Lemma 2 and §2.1](https://arxiv.org/pdf/1004.4892). The change to the localization argument is to integrate over planes **without prescribing a gap**. An additive one-body price on the two sides controls even interactions at unequal times. Both its average and the exact kinetic price of the partition can be integrated in closed form.

## 1. A form bound in opposite half-spaces

Put $r=|x_1-x_2|$. Fix an oriented plane with unit normal $n$ and offset $c$. Write
$$
 a=x_1\cdot n-c,\qquad b=c-x_2\cdot n .
$$
On the product Dirichlet domain $a,b>0$ we claim
$$
 H^{(2)}_0+\frac{\alpha}{2}\left(\frac1a+\frac1b\right)
 \ \ge\ 2 E^{(1)}(\alpha). \tag{1}
$$
First restrict the electrons to bounded open boxes compactly inside the respective half-spaces (or bounded interior domains). For paths in these domains at any two times $s,t$,
$$
 \frac1{|x_1(s)-x_2(t)|}\le\frac1{a(s)+b(t)}
 \le\frac14\left(\frac1{a(s)}+\frac1{b(t)}\right).
$$
Use the Fröhlich vacuum Feynman–Kac formula, with the normalization of FLST (2.21) and open time interval for vacuum endpoints. See also [the general-domain semigroup formula](https://arxiv.org/pdf/2403.12147). The phonon exponent on $[0,T]^2$ is
$$
 \alpha\sum_{i,j=1}^2\int_0^T\int_0^T
 \frac{e^{-|s-t|}}{2|x_i(s)-x_j(t)|}\,ds\,dt .
$$
Indeed the Fourier transform of the squared form factor gives $1/|x-y|$ and time ordering supplies the half on symmetrizing. The two cross terms are bounded in sum by $(\alpha/2)\int_0^T(1/a(t)+1/b(t))dt$, since the kernel $e^{-|s-t|}/2$ integrates to at most one in either variable. Hence the positive potential in (1) cancels this entire upper bound. With positive, factorized electron test functions and phonon vacuum at both ends, the semigroup matrix element is bounded above by the product of the two one-polaron matrix elements. Killing at the respective boundaries factors as well.

For precision about taking the spectral bottom, use strictly positive bounded electron tests on the bounded domains. In real Gaussian field coordinates the vacuum is the constant one and the semigroup preserves positivity. This follows by the real field representation and the product formula with a real ultraviolet cutoff, then strong semigroup convergence on removal of the cutoff as in the Fröhlich form construction. For a positivity preserving semigroup and strictly positive vector $g$, its diagonal matrix element has logarithmic decay rate equal to the spectral bottom. In fact any vector $h$ with $|h|\le M g$ has diagonal element at most $M^2$ times that of $g$. Such vectors are dense by truncation, hence have spectral projections arbitrarily close to the bottom for suitable choices of $h$. The spectral theorem gives the assertion. The one-polaron factors are bounded by their full-space norm estimates. This proves (1) in interior domains. Exhaust the half-spaces and close the form. Equivalently apply it first to compact interior test vectors and approximate in the Dirichlet form norm. The inverse distances are form controlled by the one-dimensional Dirichlet Hardy inequality in the normal direction.

For the complementary near region we use the all-coupling FLST estimate (2.15),
$$
 H^{(2)}_0\ge 2E^{(1)}(\alpha)-A\alpha^2,\qquad A=7/3. \tag{2}
$$

## 2. Exact plane averages

Give $n$ uniform probability measure on the sphere and $c$ Lebesgue measure, with product denoted by $dP$. Use
$$
 h_P=\sqrt{360}\,\frac{a_+ b_+}{r^{5/2}},\qquad r>0.
$$
Then $\int h_P^2\,dP=1$. Indeed $v=n\cdot(x_1-x_2)/r$ has density $1/2$ on $[-1,1]$. For $v>0$ change from $c$ to $u=a/(rv)$, giving absolute Jacobian $rv$ and $b=rv(1-u)$ where both distances are positive. Thus the normalization integral is
$$
 180\int_0^1 v^5\,dv\int_0^1 u^2(1-u)^2\,du=1.
$$
Under $h_P^2dP$, $u,v$ are independent with densities $30u^2(1-u)^2,6v^5$ on $(0,1)$. It follows that
$$
 \int h_P^2/a\,dP=3/r,\quad
 \int h_P^2/a^2\,dP=15/r^2 ,
$$
and the same for $b$, with zero integrands outside the support. Thus the price in (1) averages to $3\alpha/r$.

With $\nabla=(\nabla_1,\nabla_2)$ the integrated kinetic price is
$$
 \int|\nabla h_P|^2dP
 =\int h_P^2(1/a^2+1/b^2)dP-|\nabla\log r^{5/2}|^2
 =\frac{35}{2r^2}. \tag{3}
$$
Indeed the raw functions $a_+b_+$ have $L^2(dP)$ norm $r^{5/2}/\sqrt{360}$. Differentiating their normalization subtracts the squared logarithmic norm gradient. The raw squared logarithmic gradient is $1/a^2+1/b^2$ since the two distances vary in separate particle coordinates. The subtracted term is $25/(2r^2)$ since $|\nabla r|^2=2$. Positive parts require only first weak derivatives and the functions vanish on the faces.

## 3. Mixing the two estimates

Set $x=\alpha r$, $\vartheta=\arctan(x/R)$ and use the quadratic partition
$$
 \cos\vartheta,\qquad \sin\vartheta\,h_P\quad(P\text{ integrated}).
$$
The IMS error is $2(\partial_r\vartheta)^2+(35/2)\sin^2\vartheta/r^2$ by (3) and $\int h_P\nabla h_P=0$. This identity follows by expanding the electron kinetic forms, with the field terms commuting with the partition multipliers. One may start on smooth electron test vectors away from the diagonal. The diagonal has zero local $H^1$ capacity in the three relative dimensions, as a cutoff on an $\varepsilon$-tube costs $O(\varepsilon)$ in squared gradient on compact sets. The localized vectors have zero trace on the plane faces. The resulting inequality extends by the Fröhlich form core and Coulomb form continuity.

Apply (2) to the first term and (1) to the plane terms. Since $r\partial_r\vartheta=\sin\vartheta\cos\vartheta$, in units $\alpha/r$ the total deficit below $2E^{(1)}$ is at most
$$
 A x\cos^2\vartheta+3\sin^2\vartheta+
 \frac{39}{2x}\sin^2\vartheta.
$$
Put $B=39/2$, $R=\sqrt{B/A}$. Substitution of $x=R\tan\vartheta$ makes this
$$
 2\sqrt{AB}\sin\vartheta\cos\vartheta+3\sin^2\vartheta
 \le \frac{3+\sqrt{9+4AB}}{2}.
$$
The right side is the larger eigenvalue of the symmetric two by two matrix with diagonal $0,3$ and off-diagonal $\sqrt{AB}$. For $A=7/3$ the radicand is $191$. Adding $U/r$ proves the lower energy inequality at the stated threshold. The opposite inequality is the usual two separated polarons trial bound (also used in FLST), so equality holds.

## 4. A PT-only variant

Write $D(\rho,\rho')$ for the Coulomb integral without a factor $1/2$. At $\alpha=1$ the one-particle energy satisfies $e_P\ge-1/8$. Indeed for a normalized orbital $\phi$, apply the relative-coordinate hydrogen bound $\langle1/r\rangle\le\|\nabla_{x_1-x_2}\Psi\|_2$ to $\Psi=\phi\otimes\phi$ (optimize the Coulomb strength in $-\Delta-g/r\ge-g^2/4$). The squared norm at fixed center of mass is at most $\|\nabla\phi\|_2^2/2$ by expanding $(\nabla_1-\nabla_2)/2$. Minimize $K-\sqrt{K/2}$ in $K\ge0$.

For a normalized two-body vector let $\rho_1,\rho_2$ be the unit-mass marginals. Their square-root kinetic energies are bounded by the respective particle kinetic energies by Cauchy–Schwarz. Since $D(\rho_1+\rho_2,\rho_1+\rho_2)\le2\sum_iD(\rho_i,\rho_i)$, the zero-repulsion PT functional is at least $8e_P\alpha^2$ by scaling. This gives the near deficit $6|e_P|\alpha^2\le3\alpha^2/4$ relative to $2e_P\alpha^2$. In opposite half-spaces the two self terms cost at least $2e_P\alpha^2$ together with their kinetic energies, and the cross term is bounded by the plane price in (1), now integrated against the marginal product.

For a quadratic partition, the original density is the probability-weighted average of the densities of the normalized pieces, with probabilities given by their squared norms. Convexity of the Coulomb quadratic form therefore bounds the original attractive term **from below** by the averaged attractive terms. The same IMS argument applies with $A=3/4$, giving $9+4AB=135/2$. Separated product trials give the matching no-binding equality above this PT threshold.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
