# PC-90594 | Separating planes for the Fröhlich bipolaron

**Upper-side solution.** In the normalization $p^2=-\Delta$ in [PC-90594](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90594), for all $`\alpha>0`$,

$$
 E^{(2)}_U(\alpha)=2E^{(1)}(\alpha)
 \quad\text{if}\quad U/\alpha\ge (3+\sqrt{191})/2 .
$$

Thus $`C^*\le(3+\sqrt{191})/4<4.21`$, reaching the $C\le5$ milestone and improving on the prior all-coupling no-binding records: [Bley (arXiv:1610.09700v4, Theorem 1.3 and Section 4)](https://arxiv.org/abs/1610.09700v4) proved $A\ge 25.9\alpha$ in the $p^2/2$ convention, which converts to $U\ge 25.9\sqrt{2}\,\alpha\approx 36.63\alpha$ and $`C^*\le 25.9/\sqrt{2}\approx 18.32`$ here; earlier, [Benguria and Bley (*J. Phys. A: Math. Theor.* 45, 045205, 2012)](https://doi.org/10.1088/1751-8113/45/4/045205) proved $U\ge 52.1\alpha$, improving on the $U\ge 53.2\alpha$ ($`C<26.6`$) bound of [Frank, Lieb, Seiringer and Thomas (FLST, arXiv:1004.4892, Theorem 2)](https://arxiv.org/abs/1004.4892). Independently, in the Pekar–Tomasevich (PT) model we obtain $`\nu_{\rm PT}\le(3+\sqrt{135/2})/2<5.61`$, improving on $`\nu_{\rm PT}\le 29.3`$ in [Benguria and Bley (2012)](https://doi.org/10.1088/1751-8113/45/4/045205) and $`\nu_c\le 29.4`$ in [FLST (arXiv:1004.4892, Section 5.2)](https://arxiv.org/abs/1004.4892). The problem accepts either side. We make no improvement to the binding lower bound.

We use [FLST (arXiv:1004.4892, Lemma 2 and §2.1)](https://arxiv.org/abs/1004.4892) and the general-domain Feynman–Kac formula of [Hinrichs and Matte (arXiv:2403.12147)](https://arxiv.org/abs/2403.12147). The change to the localization argument is to integrate over planes **without prescribing a gap**. An additive one-body price on the two sides controls even interactions at unequal times. Both its average and the exact kinetic price of the partition can be integrated in closed form.

## 1. A form bound in opposite half-spaces

Put $`r=|x_1-x_2|`$. Fix an oriented plane with unit normal $n$ and offset $c$. Write

$$
 a=x_1\cdot n-c,\qquad b=c-x_2\cdot n .
$$

On the product Dirichlet domain $`a,b>0`$ we claim

$$
 H^{(2)}_0+\frac{\alpha}{2}\left(\frac1a+\frac1b\right)
 \ \ge\ 2 E^{(1)}(\alpha). \tag{1}
$$

First restrict the electrons to bounded open convex boxes $`\Omega_1\times\Omega_2`$ compactly inside the respective half-spaces $`\{a>0\}\times\{b>0\}`$. For paths in these domains at any two times $s,t$,

$$
 \frac1{|x_1(s)-x_2(t)|}\le\frac1{a(s)+b(t)}
 \le\frac14\left(\frac1{a(s)}+\frac1{b(t)}\right).
$$

To apply the general-domain Fröhlich Feynman–Kac formula of [Hinrichs and Matte (arXiv:2403.12147, Theorem 3.11 and Examples 2.1, 3.9(a), and D.1)](https://arxiv.org/abs/2403.12147) in the $-\Delta$ convention of [FLST (arXiv:1004.4892, eqs. (1.1)–(1.5) and (2.21))](https://arxiv.org/abs/1004.4892), perform the unitary spatial rescaling $`x_j=\sqrt{2}\,\tilde{x}_j`$ ($`j=1,2`$) together with the unitary momentum dilation $\tilde{k}=\sqrt{2}\,k$ on $`L^2(\mathbb{R}^3)`$ (with $`\tilde{a}(\tilde{k})=2^{-3/4}a(\tilde{k}/\sqrt{2})`$, so $`[\tilde{a}(\tilde{k}),\tilde{a}^\dagger(\tilde{k}')]=\delta(\tilde{k}-\tilde{k}')`$). Under this rescaling:
- $`-\Delta_{x_j}=-\frac{1}{2}\Delta_{\tilde{x}_j}`$ and $`H_f=\int_{\mathbb{R}^3}dk\,a^\dagger(k)a(k)=\int_{\mathbb{R}^3}d\tilde{k}\,\tilde{a}^\dagger(\tilde{k})\tilde{a}(\tilde{k})=N`$ (the constant dispersion $\omega\equiv 1$ is invariant);
- the FLST interaction $`-\sqrt{\alpha}\sum_{j=1}^2\phi(x_j)`$, where $`\phi(x)=\frac{1}{\sqrt{2}\,\pi}\int_{\mathbb{R}^3}\frac{dk}{|k|}(e^{ik\cdot x}a(k)+e^{-ik\cdot x}a^\dagger(k))`$, transforms via $dk=2^{-3/2}d\tilde{k}$, $`|k|=|\tilde{k}|/\sqrt{2}`$, and $`a(k)=2^{3/4}\tilde{a}(\tilde{k})`$ into

  ```math
  -\frac{2^{-3/4}\sqrt{\alpha}}{\pi}\sum_{j=1}^2\int_{\mathbb{R}^3}\frac{d\tilde{k}}{|\tilde{k}|}\big(e^{i\tilde{k}\cdot\tilde{x}_j}\tilde{a}(\tilde{k})+e^{-i\tilde{k}\cdot\tilde{x}_j}\tilde{a}^\dagger(\tilde{k})\big),
  ```

  which equals the field interaction $`\varphi(v_{\tilde{x}})`$ of Hinrichs and Matte (Example 2.1, with $`v(\tilde{x},\tilde{k})=g\sum_{j=1}^2\frac{e^{-i\tilde{k}\cdot\tilde{x}_j}}{(2\pi)^{3/2}}\frac{2^{1/2}}{|\tilde{k}|}`$ and prefactor $`\frac{g\sqrt{2}}{(2\pi)^{3/2}}=\frac{g}{2\pi^{3/2}}`$) for

  ```math
  g=-2^{1/4}\sqrt{\pi\alpha}
  ```

  (matching the sign of $`-\sqrt{\alpha}\,\phi`$);
- writing $\tilde{c}=c/\sqrt{2}$, $`\tilde{a}=\tilde{x}_1\cdot n-\tilde{c}=a/\sqrt{2}`$, and $`\tilde{b}=\tilde{c}-\tilde{x}_2\cdot n=b/\sqrt{2}`$, the nonnegative potential $`\frac{\alpha}{2}(1/a+1/b)`$ becomes the smooth bounded nonnegative potential

  ```math
  \widetilde{V}(\tilde{x}_1,\tilde{x}_2)=\frac{\alpha}{2\sqrt{2}}\left(\frac{1}{\tilde{a}}+\frac{1}{\tilde{b}}\right)
  ```

  on the bounded open convex product box $`\widetilde{\Lambda}=(\Omega_1/\sqrt{2})\times(\Omega_2/\sqrt{2})\subset\mathbb{R}^6`$, which satisfies the intrinsic-distance Brownian tail condition (3.24) of Hinrichs and Matte by Example 3.9(a) (with $`c_{\widetilde{\Lambda}}=1`$), while $`V_-=0`$ and the coupling hypotheses of Section 2.2.1 restrict verbatim from $\mathbb{R}^6$ to $\widetilde{\Lambda}$;
- for vacuum endpoints $\Omega\in\mathcal{F}$ (where $`F_{T/2}(h)^*\Omega=\Omega`$, so $`\langle\Omega|W_{\sigma,T}(\tilde{x})^*\Omega\rangle_{\mathcal{F}}=e^{u_{\sigma,T}(\tilde{x})}`$), Example D.1 (eq. (D.1)) of Hinrichs and Matte gives the real-valued complex action for standard $`\mathbb{R}^6`$-Brownian motion $`\tilde{b}_t=(\tilde{b}_{1,t},\tilde{b}_{2,t})`$ (generator $`\frac{1}{2}\Delta_{\tilde{x}}`$) as

  ```math
  u_{\sigma,T}(\tilde{x})=2g^2\sum_{i,j=1}^2\int_0^T\int_0^s\frac{e^{-(s-r)}}{4\pi|\tilde{x}_i+\tilde{b}_{i,r}-\tilde{x}_j-\tilde{b}_{j,s}|}\,dr\,ds.
  ```

  Substituting $`2g^2/(4\pi)=\alpha/\sqrt{2}`$ and setting $`x_j(t)=\sqrt{2}(\tilde{x}_j+\tilde{b}_{j,t})`$ (which has generator $`\Delta_x`$, with $`|\tilde{x}_i+\tilde{b}_{i,r}-\tilde{x}_j-\tilde{b}_{j,s}|=|x_i(r)-x_j(s)|/\sqrt{2}`$) cancels $\sqrt{2}$ and, upon symmetrizing over $`(r,s)\in[0,T]^2`$, yields the FLST (2.21) phonon exponent on $`[0,T]^2`$ (with open time interval for vacuum endpoints):

$$
 \alpha\sum_{i,j=1}^2\int_0^T\int_0^T
 \frac{e^{-|s-t|}}{2|x_i(s)-x_j(t)|}\,ds\,dt .
$$

The two cross terms are bounded in sum by $`(\alpha/2)\int_0^T(1/a(t)+1/b(t))dt`$, since the kernel $`e^{-|s-t|}/2`$ integrates to at most one in either variable. Hence the positive potential in (1) cancels this entire upper bound. With positive, factorized electron test functions and phonon vacuum at both ends, the semigroup matrix element is bounded above by the product of the two one-polaron matrix elements. Killing at the respective boundaries factors as well.

For precision about taking the spectral bottom, use strictly positive bounded electron tests on the bounded domains. In real Gaussian field coordinates the vacuum is the constant one and the semigroup preserves positivity. This follows by the real field representation and the product formula with a real ultraviolet cutoff, then strong semigroup convergence on removal of the cutoff as in the Fröhlich form construction. For a positivity preserving semigroup and strictly positive vector $g$, its diagonal matrix element has logarithmic decay rate equal to the spectral bottom. In fact any vector $h$ with $`|h|\le M g`$ has diagonal element at most $M^2$ times that of $g$. Such vectors are dense by truncation, hence have spectral projections arbitrarily close to the bottom for suitable choices of $h$. The spectral theorem gives the assertion. The one-polaron factors are bounded by their full-space norm estimates. This proves (1) in interior domains. Exhaust the half-spaces and close the form. Equivalently apply it first to compact interior test vectors and approximate in the Dirichlet form norm. The inverse distances are form controlled by the one-dimensional Dirichlet Hardy inequality in the normal direction.

For the complementary near region we use the all-coupling FLST estimate (2.15),

$$
 H^{(2)}_0\ge 2E^{(1)}(\alpha)-A\alpha^2,\qquad A=7/3. \tag{2}
$$

## 2. Exact plane averages

Give $n$ uniform probability measure on the sphere and $c$ Lebesgue measure, with product denoted by $dP$. Use

$$
 h_P=\sqrt{360}\,\frac{a_+ b_+}{r^{5/2}},\qquad r>0.
$$

Then $`\int h_P^2\,dP=1`$. Indeed $`v=n\cdot(x_1-x_2)/r`$ has density $1/2$ on $`[-1,1]`$. For $`v>0`$ change from $c$ to $`u=a/(rv)`$, giving absolute Jacobian $rv$ and $`b=rv(1-u)`$ where both distances are positive. Thus the normalization integral is

$$
 180\int_0^1 v^5\,dv\int_0^1 u^2(1-u)^2\,du=1.
$$

Under $`h_P^2dP`$, $u,v$ are independent with densities $`30u^2(1-u)^2,6v^5`$ on $`(0,1)`$. It follows that

$$
 \int h_P^2/a\,dP=3/r,\quad
 \int h_P^2/a^2\,dP=15/r^2 ,
$$

and the same for $b$, with zero integrands outside the support. Thus the price in (1) averages to $3\alpha/r$.

With $`\nabla=(\nabla_1,\nabla_2)`$ the integrated kinetic price is

$$
 \int|\nabla h_P|^2dP
 =\int h_P^2(1/a^2+1/b^2)dP-|\nabla\log r^{5/2}|^2
 =\frac{35}{2r^2}. \tag{3}
$$

Indeed the raw functions $`a_+b_+`$ have $`L^2(dP)`$ norm $r^{5/2}/\sqrt{360}$. Differentiating their normalization subtracts the squared logarithmic norm gradient. The raw squared logarithmic gradient is $1/a^2+1/b^2$ since the two distances vary in separate particle coordinates. The subtracted term is $`25/(2r^2)`$ since $`|\nabla r|^2=2`$. Positive parts require only first weak derivatives and the functions vanish on the faces.

## 3. Mixing the two estimates

Set $x=\alpha r$, $`\vartheta=\arctan(x/R)`$ and use the quadratic partition

$$
 \cos\vartheta,\qquad \sin\vartheta\,h_P\quad(P\text{ integrated}).
$$

The IMS error is $`2(\partial_r\vartheta)^2+(35/2)\sin^2\vartheta/r^2`$ by (3) and $`\int h_P\nabla h_P=0`$. This identity follows by expanding the electron kinetic forms, with the field terms commuting with the partition multipliers. One may start on smooth electron test vectors away from the diagonal. The diagonal has zero local $H^1$ capacity in the three relative dimensions, as a cutoff on an $`\varepsilon`$-tube costs $`O(\varepsilon)`$ in squared gradient on compact sets. The localized vectors have zero trace on the plane faces. The resulting inequality extends by the Fröhlich form core and Coulomb form continuity.

Apply (2) to the first term and (1) to the plane terms. Since $`r\partial_r\vartheta=\sin\vartheta\cos\vartheta`$, in units $\alpha/r$ the total deficit below $`2E^{(1)}`$ is at most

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

Write $`D(\rho,\rho')`$ for the Coulomb integral without a factor $1/2$. At $\alpha=1$ the one-particle energy satisfies $`e_P\ge-1/8`$. Indeed for a normalized orbital $\phi$, apply the relative-coordinate hydrogen bound $`\langle1/r\rangle\le\|\nabla_{x_1-x_2}\Psi\|_2`$ to $\Psi=\phi\otimes\phi$ (optimize the Coulomb strength in $`-\Delta-g/r\ge-g^2/4`$). The squared norm at fixed center of mass is at most $`\|\nabla\phi\|_2^2/2`$ by expanding $`(\nabla_1-\nabla_2)/2`$. Minimize $K-\sqrt{K/2}$ in $K\ge0$.

For a normalized two-body vector let $`\rho_1,\rho_2`$ be the unit-mass marginals. Their square-root kinetic energies are bounded by the respective particle kinetic energies by Cauchy–Schwarz. Since $`D(\rho_1+\rho_2,\rho_1+\rho_2)\le2\sum_iD(\rho_i,\rho_i)`$, the zero-repulsion PT functional is at least $`8e_P\alpha^2`$ by scaling. This gives the near deficit $`6|e_P|\alpha^2\le3\alpha^2/4`$ relative to $`2e_P\alpha^2`$. In opposite half-spaces the two self terms cost at least $`2e_P\alpha^2`$ together with their kinetic energies, and the cross term is bounded by the plane price in (1), now integrated against the marginal product.

For a quadratic partition, the original density is the probability-weighted average of the densities of the normalized pieces, with probabilities given by their squared norms. Convexity of the Coulomb quadratic form therefore bounds the original attractive term **from below** by the averaged attractive terms. The same IMS argument applies with $A=3/4$, giving $9+4AB=135/2$ and hence $`\nu_{\rm PT}\le(3+\sqrt{135/2})/2<5.61`$ (improving on $`\nu_{\rm PT}\le 29.3`$ in [Benguria and Bley, *J. Phys. A: Math. Theor.* 45, 045205, 2012](https://doi.org/10.1088/1751-8113/45/4/045205) and $`\nu_c\le 29.4`$ in [FLST, arXiv:1004.4892, Section 5.2](https://arxiv.org/abs/1004.4892)). Separated product trials give the matching no-binding equality above this PT threshold.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [redacted session record](trace/session_trajectory_redacted.jsonl) and [research log](trace/log.md).
