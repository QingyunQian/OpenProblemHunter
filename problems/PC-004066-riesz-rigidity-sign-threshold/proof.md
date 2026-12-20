# A sign threshold for number rigidity in periodic and spatially averaged hard-wall Riesz gases

Qingyun Qian and Huai-Ming Yu

## 1. Statement

Fix $d\ge1$, $-2<s\le d-1$ and $0<\beta<\infty$. Take N particles in a cube of volume N. We address two ensembles.

* Periodic neutral Riesz periodization, with Fourier multiplier $c|k|^{s-d}$ at nonzero frequencies, $c>0$ normalized as in PC-4060.
* Hard walls, with Euclidean pair kernel and negative unit background in the cube. View from an independent uniformly chosen point in that cube.

Use $v(r)=r^{-s}$ for $s>0$, $-\log r$ for $s=0$ and $-r^{-s}$ otherwise. **For these ensembles every bulk limit is number-rigid exactly for $s\le0$.** For positive exponents we prove an insertion statement stronger than failure of rigidity. For nonpositive exponents we give tests converging in probability, without a variance claim for the final tests.

The positive-exponent proof stands alone. The remaining sections use the estimates and notation in Sections 2–4 of the linked PC-4060 companion, denoted by [F]. We give the additional arguments needed here, in particular the change of domain and the logarithmic endpoint. These arguments do not settle all the boundary conditions in the question.

## 2. Random relocation and the entropy of a forgotten label

Let $0<s<d$ and use labeled Lebesgue densities in the finite system. On a torus choose the pair kernel with mean zero and let H be the sum over distinct unordered pairs. For walls put $\lambda=1_\Lambda dx$ and use
$$H=\sum_{i<j}v(x_i-x_j)-\sum_i b(x_i)+B/2,\quad b(x)=\int v(x-y)d\lambda(y),\quad B=\int b\,d\lambda.$$
Both energies have a lower bound $-C N$. To see it, split the Gaussian heat representation at heat time one as in [F]. For walls the short pair term is positive and the short particle-background subtraction is bounded by $N\|U\|_1$. The long neutral quadratic form is positive, with self subtraction $O(N)$ since the Fourier weight is integrable near zero for $s>0$. For the torus the short mean subtraction is $O(N)$ over all pairs and the long self cost per particle is bounded by $C L^{-d}\sum_{k\ne0}|k|^{s-d}e^{-c'|k|^2}$ with a possible change of constants, $L=N^{1/d}$. This is bounded uniformly for large L. No limiting free energy is needed.

Use an independent uniform observation point u (also for the stationary torus). Keep u as a mark. Delete the particle with a uniform independent label J, replace that coordinate by an independent point uniform in $u+A$ reduced modulo the cube, where A is the unit observation cube, and then forget J. Modulo reduction is used to draw the new point even in the wall model. For bounded observations the wrap event vanishes as the volume grows. Denote the original joint law of mark and coordinates by P and the modified one by Q in this section.

The inserted point **averaged over u** is uniform on the original box and independent of the old configuration. The mean energy change for the torus is $-2\mathbb E H/N$. For walls, conditional on the old configuration and averaging u, J and the new point, the change is
$$-\frac{2H}{N}-\frac{1}{N^2}\sum_i b(x_i).$$
Indeed the new pairs contribute $(N-1)\sum_i b(x_i)/N^2$ on average, the deleted pairs remove $2\sum_{i<j}v_{ij}/N$, and the background change is $\sum_i b(x_i)/N-B/N$. Thus the mean increase is bounded in both settings.

Write h for differential entropy and use H with a subscript for discrete entropy. With Y the new coordinates and X the old ones,
$$
h(Y\mid u,J)=h(X_{-1})\ge h(X)-\log N.
$$
Here $X_{-1}$ omits one fixed label. Exchangeability, unit insertion volume and the conditional entropy bound on a domain of volume N give this inequality. Forgetting J increases the entropy by
$$I(J;Y\mid u)=\log N-H_{\rm disc}(J\mid Y,u)\ \ge\ \log N-\log 2.$$
Indeed the replaced label lies among the points of the translated cube modulo the box. Their mean count is $1+(N-1)/N$ by uniform translation, so Jensen bounds the mean log count. These finite entropies are well defined by boundedness of the original density at each finite N and integrability of the repulsion. Consequently
$$
D(Q\Vert P)=\beta(\mathbb E_Q H-\mathbb E_P H)+h(X)-h(Y\mid u)\le C_\beta.
$$
Keeping the label during the entropy comparison would lose a factor growing with volume.

Map both laws to the configuration viewed from u. For the torus take periodic images. The old removed particle is visible in a fixed bounded window with probability $O(1/N)$. The new one converges jointly to an independent uniform point of A alongside the original local limit. Data processing and lower semicontinuity give
$$D(\mathcal L(\Xi+\delta_U)\Vert\mathcal L(\Xi))\le C_\beta,\qquad U\sim{\rm Unif}(A)\ \text{independent}.$$
For any exterior count predictor, if its original error probability is p, its error after insertion is at least $1-p$. Binary data processing gives $C_\beta\ge(1-p)\log(1/p)-\log 2$. In particular $p\ge\min(1/2,\exp[-2(C_\beta+\log 2)])$. This covers the band in Shmalo's Theorem 1 and also positive exponents below that band.

## 3. Force estimates used for the other sign

Take $s\le0$, $\alpha=d-s$. We recall the notation precisely. For the finite field $F=\nabla v*\eta$ of the compensated configuration, take a finite list of real vector profiles p, Schwartz with compact Fourier support, and tests $u_R=R^{-d}p(\cdot/R)$ centered at the observer. Let A collect the integrals $\int u_R\cdot F$. Include the finite Taylor test list of [F, §3] in addition to the desired profiles. Let $D_i$ differentiate the particle positions along the ith test vector field. The identities and estimates of [F] are
$$D_i H=[(I+M)A]_i+B_i,\quad
\mathbb E\|M\|^2\le C R^{-\alpha},\quad
\mathbb E|B|\le C/R, \tag{1}$$
$$\mathbb E |D_i M|\le C R^{-d-1},\qquad
\mathbb E |D_i A|\le C R^{-s-2},$$
$$
\mathbb E\left[\theta(M)|A|^2/\sqrt{t^2+|A|^2}\right]\le C(R^{-1}+t^{-1}R^{-s-2}). \tag{2}
$$
The cutoff is one below norm $1/4$ and zero above $1/2$. For walls bounds on expectations mean limsup in volume at each fixed scale. The same convention applies to (1) with errors tending to zero in first moment. We record the details of this extension because uniform spatial averaging is essential.

### Averaged-wall version

Use $\eta=\mu-1_\Lambda dx$ on all space, and center the tests at u. Temporarily restrict u to points at distance at least $\sqrt L$ from the faces, losing vanishing probability. Stationarity in the limit follows by translating the observation point. The long heat energy is a positive quadratic integral with multiplier b, defined at zero by compensation. Indeed $\widehat\eta(k)=O_{N,L}(|k|)$, so the integral converges. To see the energy decomposition, apply finite heat cutoffs to the neutral quadratic form, subtract the self constants, and use the subtracted kernel $v(r)-v(1)$ at long heat times. The subtracted constant vanishes against total discrepancy zero, leaving only configuration-independent terms in the pair convention. The short background terms cost $O(N)$. Up to constants, the same short pair and long energy bounds as [F, §2] follow. For the trial law, partition the cube into N boxes of unit volume and uniformly bounded diameter. In each coordinate split into about the side length many slabs with balanced integer counts and thickness proportional to those counts, repeating in the transverse coordinates of each slab. More explicitly in dimension k divide the side-L transverse cube into $\lfloor L\rfloor$ slabs with counts differing by at most one, then subdivide their $(k-1)$-dimensional bases using their own counts. For a base of volume V with n assigned points, $n/V$ remains between dimension-dependent positive constants at each step since each share differs from equal division by less than one. At the last coordinate cut into the assigned number of intervals. This also gives the periodic bounds for noninteger L. The independent jitter in these boxes gives $\mathbb E|\widehat\eta(k)|^2\le C N\min(|k|^2,1)$ now for continuous k.

All spatial second-moment estimates follow after averaging u. For a convolution, enlarge its squared spatial integral to all space and use Plancherel divided by the volume of the permitted observation region. In particular for each fixed band-limited Schwartz h,
$$\sum_{r\ {\rm dyadic}\ge1}r^\alpha\mathbb E |h_r*\eta(u+y)|^2\le C_h \tag{3}$$
uniformly in the offset y, exactly as in [F, (2)]. Local count second moments at each offset are uniformly bounded by averaging the short energy. The bound also gives tightness. Local simplicity follows from entropy as in [F], averaging over disjoint translates of a fixed grid of observation boxes and then its offset. The limiting intensity is one, since (3) for a mass-one h forces the mean discrepancy to vanish by stationarity and passage of local first moments. These arguments apply as well to the positive powers above.

For (1), replace the transport test by one smoothly cut off outside radius $\sqrt L/2$ around u, unchanged within $\sqrt L/4$, so no particle crosses a wall. In the full-space discrepancy identity the linear term is integrated against $1_\Lambda dx$ instead of dx, which is immaterial on this support. The uncut Schwartz tests may be used in the resulting linear and symmetrized terms with vanishing errors at fixed R. Here are explicit controls. The difference profile and its first derivatives are $O_{R,K}(L^{-K})$ in every fixed weighted sup norm for any K. In the discrepancy double integral use $|z||\nabla v(z)|\le C(1+L^2)$ for separations in the cube and total variation at most $2N$. In the linear term move the gradient onto the test and bound the convolution of $|v|$ with this derivative by its local $L^1$ norm and polynomial growth at infinity, times $2N$. This also treats the one-dimensional log singularity distributionally. The full linear tests have particle derivatives bounded by the absolutely integrable Hessian multiplier on their frequency support. For each cutoff test the finite Gibbs identity [F, (6)] holds with u fixed, and the removed tails in derivatives or divergence are negligible by the same estimates.

The annular symmetrization in [F, §3] is exact on all space. Its estimates use (3) at the translated arguments, followed by Cauchy–Schwarz. The low Taylor remainder uses Plancherel in the observer variable on the entire space, with the same bound $C |y|^{2m+2}R^{\alpha-2}$ in scaled coordinates. The multiplier of the remainder cancels the singularity at zero. The coarse force itself is defined at finite volume using $\widehat\eta(0)=0$ and $\alpha<d+2$. At short scales integrate the displacement difference of the test over the observation point, bounded by $C|z|/R$ before division by volume. The global pair sum on any translated unit displacement box is bounded in expectation by $CN$, by partitioning into unit cubes and applying Cauchy–Schwarz to the sums of count products. This proves (1) and the derivative bounds. Using the same bounded tests in the Gibbs derivative gives (2).

## 4. An annular statistic

Choose a real even Schwartz function $\phi$ whose transform is smooth on an annulus with compact support there and normalize $\phi(0)=1$. In the list in (1) include the odd vector profile p specified by
$$\widehat p(-q)=-i q |q|^{\alpha-2}\widehat\phi(q)/c.$$
Thus for that row, denoted by a star,
$$A_* = R^{-s-1}X_R,\qquad X_R=\int\phi(x/R)d\eta(x)$$
in observer coordinates. This follows by multiplying the Fourier symbols, also for the periodized test. The statistics pass to each local limit at fixed R by Schwartz decay and bounded averaged counts. For the wall limit the background becomes all of space.

For $s<0$, put $t=\epsilon R^{-s-1}$ in (2). The probability that $|X_R|>\epsilon$ is bounded in limsup by
$$C[R^{-\alpha}+(\epsilon^{-1}+\epsilon^{-2})R^s].$$
This tends to zero. We address the borderline next.

## 5. Vanishing of the logarithmic stress after localization

Let $s=0$, so $\alpha=d$. Write $a_R=R A$, $b_R=R B$, $g_R=R u_R$ and denote the limiting stationary law by P. Equation (2) with $t=1/R$ implies
$$\limsup_L\mathbb E[\theta(M_R)|a_R|]\le C. \tag{4}$$
For each fixed finite collection of scales we use a temporary smooth localizing factor
$$\xi_K=\xi(\mu(w)/K),\qquad w(x)=(1+|x|^2)^{-p_0},$$
where $p_0>d+2$, $\xi$ is one up to one, zero above two and between zero and one. Use observer coordinates, with the periodic lift on the torus. For each fixed R the additional derivative along $g_R$ costs $O_R(1/K)$ in mean uniformly in large volumes, by bounded local first moments and the bounded periodized derivative. We claim
$$\lim_{R\to\infty}\sup_{K\ge1}\limsup_{L\to\infty}\mathbb E[\xi_K |b_R|]=0. \tag{5}$$

Here we spell out the order of limits in the stress estimate. In (3) fix the large Fourier ball used for the discrepancy replacements in [F] and put
$$e_r=r^d\mathbb E_P |h_r*(\Xi-dx)(0)|^2.$$
Then $\sum e_r<\infty$ by lower semicontinuity. For any fixed scale, localized quadratic expressions in Schwartz convolutions pass to P. Indeed on the support of the cutoff all local counts have a deterministic polynomial bound $2K/\inf_{\rm box}w$, giving uniform control of Schwartz tails. The cutoff itself passes in law by the uniform first moment bound on the tails of w. These observations also apply to products integrated against rapidly decreasing test functions. The short symmetrized term for the logarithm has bounded kernel near the diagonal after the displacement difference. For passage to P omit identical particle pairs. At a simple locally finite limiting configuration, distinct points in each compact set have positive minimum separation, so the localized functional is continuous there after spatial truncation with smooth cutoffs. Background integrals pass by boundedness near the diagonal. Tails are controlled by the same polynomial bounds. Thus no uniform integrability of unlocalized finite-volume pair counts is presumed.

For the lowest Taylor residual in [F], Cauchy–Schwarz puts the localization on the squared smoothed discrepancy factor only. For fixed R and scaled position y the limsup of this factor is bounded by $R^{-d} e_R$ by passage to P and stationarity. The other factor has the uniform bound $C(1+|y|^{2m+2})R^{d-2}$ from [F, (5)] including the annular coefficient difference. Integration against the Schwartz profile, with (3) for domination before passage, gives $C\sqrt{e_R}$ after multiplication by R. No limit of the unsmoothed infrared field is required.

For the intermediate annuli first take L to infinity at fixed R. The contribution in absolute first moment of each fixed r after multiplication by R is bounded by $C e_r$ by [F, (4)] under P. Thus all annuli $r\ge r_0$ cost at most $C\sum_{r\ge r_0}e_r$, uniformly in K. Each of the remaining finitely many annuli and the short contribution tends to zero **as a signed stress inside the absolute value**. We justify this cancellation next.

For a fixed kernel gradient f, expand the difference $g_R(x)-g_R(x-z)$ in the symmetric expression to first order. The mean absolute remainder is $O_f(1/R)$ by the integrated second derivative bound $C|z|^2/R$ and the reduced absolute pair measure under P. The weight $|z|^2|f(z)|$ is locally bounded for the logarithm and rapidly decreasing at infinity. Each leading component is the integral of $R^{-d}(\partial_i p_j)(x/R)$ against a stationary signed random measure of finite expected variation per unit volume. That measure is obtained by integrating $z_i f_j(z)$ against the pair discrepancy with one position x retained, excluding the particle diagonal. Smoothed signed densities give the same argument. Its expected local variation is finite since $|z||f(z)|$ is bounded near zero. Such integrals tend to zero in $L^1(P)$ because each derivative profile has zero integral. Indeed smooth the measure by a fixed unit-mass compact mollifier at cost $O(1/R)$ by translation of the test in $L^1$. For the resulting integrable stationary field use the mean ergodic theorem on dilated boxes and approximate the derivative profile by step functions in $L^1$. The invariant component cancels even for nonergodic P. One may first truncate the field to use the $L^2$ theorem and then remove that truncation in first moment. Bounding the remaining localization by one proves (5).

## 6. Logarithmic averaging without a moment assumption on the common field

Use n dyadic scales $R_j=2^{n+j}$, $1\le j\le n$. Set $Y=n^{-1}\sum_j X_{R_j}$ and $g=n^{-1}\sum_j g_{R_j,*}$. Cut off simultaneously by $\Theta=\prod_j\theta_j$, where $\theta_j$ is one up to norm $\delta_j=R_j^{-d/4}$ of $M_{R_j}$ and zero above $2\delta_j$, with derivative $O(1/\delta_j)$. The probability of any cutoff activity is $O(\sum_j R_j^{-d/2})$. On the support the matrix terms in the average cost at most $C n^{-1}\sum_j\delta_j$ in mean by (4) for large n. Use the finite Gibbs derivative along g with bounded test
$$Q=\xi_K\Theta\,Y/\sqrt{1+Y^2}.$$
The left side is $\beta\mathbb E[\xi_K\Theta Y^2/\sqrt{1+Y^2}]$ up to the matrix errors and stresses controlled by (5) in the specified order.

For detail on the right side, oddness and Schwartz decay of p give
$$
\int |g_{R_i,*}(x)|\,|\nabla\phi(x/R_j)/R_j|\,dx
\le C\min(R_i/R_j,(R_j/R_i)^d).
$$
Here the gradient denotes the derivative of the unscaled profile evaluated at the indicated argument. For $R_i>R_j$ use $|p(y)|\le C|y|$, essential also in dimension one. Unit intensity or the spatially averaged first moment gives the same bound for the expected absolute derivative of $X_{R_j}$ along $g_{R_i,*}$. Periodic images disappear at fixed n in the volume limit. Summing and dividing by $n^2$ costs $O(1/n)$. For derivatives of $M_{R_j}$ the same calculation gives an extra $R_j^{-d}$, since its entries are scaled linear statistics of Schwartz profiles. The cutoff derivative thus costs at most $C n^{-1}\sum_j R_j^{-d}/\delta_j$. The divergence term costs $O(n^{-1}\sum_j R_j^{-d/2})$ by (1) of [F] or (3) on the zero-integral derivative profile. For walls the integral of the cut-off divergence against the background is zero, and removal of transport tails is at fixed n. The derivative of $\xi_K$ disappears as K tends to infinity at fixed n.

Take volume to infinity first, then K to infinity and finally n to infinity. For a fixed positive threshold the bounded cutoff expectation controls the probability above threshold outside the exceptional events. The localizing cutoff fails with probability $O(1/K)$ by intensity bounds. Thus $Y\to0$ in probability under P, using convergence in law of the finite list of count tests and the open-event bound. This proves the needed small fluctuations at zero exponent.

## 7. From test functions to counts

The single-scale profiles for $s<0$ and the averaged profiles at zero both converge uniformly to one on bounded sets. Their centered linear statistics tend to zero in probability. Select a deterministic subsequence giving almost sure convergence. On any bounded Borel D the inner sum tends to the count by local finiteness. Subtract the exterior sum from the deterministic background integral along this subsequence to recover the count almost surely. The tests have integrable tails at each fixed scale. This proves number rigidity.

No argument here transfers an averaged-wall conclusion to an arbitrary prescribed observation point. Whether other selections can change the classification remains outside this result.

## Sources

- [PC-4066](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4066)
- [Our companion on the coarse field, §§2–4](https://github.com/QingyunQian/OpenProblemHunter/blob/0ab1ba09d7e13bda55de7ccb31df0b371a5ad608/problems/PC-004060-riesz-periodic-canonical-dlr/proof.md) and [submission #4396](https://github.com/OpenRSI-Foundation/physics-commons/issues/4396)
- [Shmalo, Number non-rigidity in bulk limits of canonical Riesz gases](https://zenodo.org/records/24768716)
- [Thoma on Coulomb non-rigidity](https://arxiv.org/abs/2303.11486)
- [Dereudre and Vasseur on circular Riesz gases](https://arxiv.org/abs/2104.09408)
- [Leblé on planar logarithmic rigidity](https://arxiv.org/abs/2410.04958)
- [Rigidity via optimal transport in one dimension](https://arxiv.org/abs/2510.17257)
