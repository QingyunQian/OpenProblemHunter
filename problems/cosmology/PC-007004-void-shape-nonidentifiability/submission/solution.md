# PC-7004 · Equal density, bias and three-point tracer laws can give different void ellipticity distributions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What sets the Lagrangian smoothing scale that predicts galaxy-void ellipticities?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007004/)

**Full solution**

There is no universal smoothing ratio determined by number density, bias and void definition. I construct two real-space samples with identical conditional tracer statistics through order three, identical void selections, radii, occupancies and underlying tidal fields at every smoothing scale, but different inertia ellipticity laws. Their exact distributions identify an additional four-tracer statistic. The separation persists under continuous position scatter and for arbitrarily large occupancies.

This is a negative result for the requested sample-independent determination and a constructive prediction with additional inputs. The counterexample uses an explicit spherical underdensity finder and stochastic tracer occupation. It does not refute a successful empirical fit in any specific VIDE sample, assign numerical ratios to those samples, or exclude useful calibrated models with additional assumptions on tracer statistics.

## Scope of the obstruction

If tracer bias means the usual bias relative to matter, even supplemented by the complete conditional mean intensity and all two- and three-point tracer statistics, the requested function of density, bias and finder does not exist. The difficulty survives knowledge of the underlying matter realization, the full count distribution of selected voids, and all radial moments of their members. If instead “bias” includes the complete conditional stochastic law of galaxy positions then there is sufficient input for a forward calculation. Even then there need not be a single smoothing radius that gives the full shape distribution.

## Same voids in the same matter realization

Use one fixed real-space counts-in-spheres finder. Test disjoint balls of radius $R$ around a prespecified sampling grid with spacing $L>2R$, keep the ones below a tracer-density threshold, and use all members for their shapes. The void volume is the ball volume, $R_{\rm eff}=R$. Use the equal-weight member centroid for the inertia calculation. A grid with random orientation and shift gives a stationary, isotropic experiment. Equivalently use a stationary isotropic separated process of test centres independent of the tracer marks. The grid and all matter data can be held common and conditioned on throughout.

Take any common initial density field, its evolved matter distribution and a common rule for which cells are underdense, for example a threshold on the enclosed matter contrast. In underdense test balls put $4K$ tracers. In the other test balls use a higher count. Choose the tracer threshold strictly between these counts in units of ball volume. Outside the test balls put the same tracer population in both catalogues. Counts and the outside population can be chosen so selected balls are genuinely underdense relative to the mean. For example take a nonzero underdense fraction below one, $12K$ in remaining balls and outside density $12K/(4\pi R^3/3)$. Thus the finder uses tracer counts only, and its selected centres and membership counts agree exactly. The matter rule is a way to generate a biased catalogue, not an additional input needed by the finder.

Choose unit vectors $n_1,\ldots,n_4$ to the vertices of a regular tetrahedron, so $\sum n_i=0$, $n_i\cdot n_j=-1/3$ for distinct indices and $\sum n_i n_i^T=(4/3)I$. In each selected ball choose a Haar rotation $U$ independently and fix $K$ distinct radii $0<r_j<R$. The member positions relative to the ball centre are
$$x_{ij}=r_j U s_i n_i,\qquad i=1,\ldots,4,\quad j=1,\ldots,K.$$
This is a stochastic occupation on four radial directions. Use two laws. Catalogue $+$ has uniform signs conditioned on $\prod_i s_i=1$ and catalogue $-$ has uniform signs conditioned on $\prod_i s_i=-1$. Different balls use independent marks.

For any specified subset of up to three signs the distribution is uniform under either conditioning. This follows by counting completions of a partial sign choice. Every product of up to three tagged tracer measures depends on at most three signs in any one ball, including tags in the same radial group. Consequently the two catalogues have identical conditional factorial moment measures through order three, conditional even on the matter field and the rotations. Their number density, tracer–matter cross correlations to arbitrary order in the matter variables with one tracer, ordinary scale-dependent bias, stochastic two-point power, tracer three-point function and response of mean counts to environment all agree. Outside and cross-ball terms agree by construction. They even have identical individual radii relative to the test centres. No information about which matter smoothing is physically optimal distinguishes them.

## Exact ellipticity laws

Let $h=\sum_i s_i n_i$, $\lambda=(4/3)\sum_j r_j^2$, $B=(\sum_j r_j)^2/(4K)$ and $u=(\sum_j r_j)^2/(K\sum_j r_j^2)$, with $0<u\le1$. The centroid is $Uh\sum_j r_j/(4K)$. Thus the centred second moment and inertia tensor are
$$Q=\sum(x-\bar x)(x-\bar x)^T=\lambda I-B Uh h^TU^T,\qquad
M={\rm tr}(Q)I-Q.$$
The eigenvalues of $M$ are $2\lambda$ along the centroid displacement and $2\lambda-B|h|^2$ twice transversely. If the centroid vanishes the three are equal. In the convention $\epsilon=1-(M_{\min}/M_{\max})^{1/4}$ this gives
$$\epsilon=1-\left(1-\frac{3u}{32}|h|^2\right)^{1/4}.$$
With no or all signs reversed $|h|^2=0$. With one or three reversed it is 4. With two reversed it is $4|n_i+n_j|^2=16/3$. Define
$$e_1=1-(1-3u/8)^{1/4},\qquad e_2=1-(1-u/2)^{1/4}.$$
Counting the sign assignments yields
$$P_+=\tfrac14\delta_0+\tfrac34\delta_{e_2},\qquad P_-=\delta_{e_1},\qquad 0<e_1<e_2.$$
The centred moment has the same ensemble mean in the two catalogues, yet the mean ellipticities differ. Strict convexity of $1-(1-x)^{1/4}$ implies $e_1<3e_2/4$. The difference also survives for other strictly monotone powers of the same eigenvalue ratio at the level of the full laws.

This gives a quantitative impossibility test for any common prediction $P$. The Kolmogorov distance between the two distributions is $3/4$, as seen at any threshold strictly between $e_1$ and $e_2$. By the triangle inequality at least one predicted CDF has supremum error at least $3/8$. This holds even for a shared model allowed to use all information just shown equal. Under the usual continuous, nondegenerate Gaussian tidal-eigenvalue law at finite smoothing, the standard nonconstant analytic axis-ratio map on the ordered, nondegenerate eigenvalue domain has no such atoms (a nontrivial analytic level set is null). The conditional tensor density puts zero probability on any fixed regular ratio and on repeated eigenvalues. In this setting even separate exact fits of the displayed discrete laws by that scalar smoothing family are impossible.

## Robustness and the additional input

The angular construction need not leave singular point patterns. Add independent smooth, isotropic displacements with compact support in a sufficiently small ball to each tracer. Keep a gap to the membership boundary. All the conditional equalities through order three persist by averaging the same displacement kernels. The eigenvalues are continuous in the positions, and $M_{\max}$ is bounded below in the original construction. Uniformly over rotations and signs, the new ellipticities remain in three disjoint intervals around $0,e_1,e_2$. The CDF difference of $3/4$ between the last two intervals survives. A common sufficiently small continuous affine tidal deformation is allowed too. Taking arbitrarily many distinct radii in, for example, $[R/3,R/2]$ keeps $u$ bounded away from zero. Dividing $M$ by $4K$ makes the perturbation bound uniform in $K$. There is no necessity for the effect to vanish with dense sampling of correlated directions. This is distinct from independent shot noise.

In this example the missing parameter can be isolated exactly. Use general sign law
$$\Pr(s_1,s_2,s_3,s_4)=2^{-4}(1+\tau s_1s_2s_3s_4),\qquad -1\le\tau\le1.$$
Here $\tau$ is a four-direction occupation correlation. It can be defined independently of the measured inertia, for instance in the tracer generation law or from the joint directions. In the unperturbed geometry the sign product equals the sign of $(x_{11}\cdot x_{21})(x_{31}\cdot x_{41})$, also unchanged under sufficiently small jitter. The distribution without a fit is $[(1+\tau)P_++(1-\tau)P_-]/2$. At a threshold $e_1<e_*<e_2$ the CDF is $(5-3\tau)/8$. If a particular template CDF $F_\alpha(e_*)$ is invertible in $\alpha$, a definition of effective smoothing by matching that quantile requires $\alpha=F_\cdot(e_*)^{-1}((5-3\tau)/8)$ when the value is in range. The same lower-order inputs permit the full interval of right-hand sides. Other loss functions need not return this value.

More generally, with a full conditional point law $\mathcal P(dX\mid\delta)$ and initial matter law $\mathcal P_m$, the stacked CDF is the expectation of $\sum_{V\in{\cal F}(X)}{\bf1}_{\epsilon(V)\le e}$ divided by the expectation of the number of selected voids, with both expectations over these laws and the specified finder $\mathcal F$. This formula includes shape-dependent selection. It can be evaluated with no shape fit when the occupation law is supplied, as the example demonstrates. Compressing the result to a best smoothing radius additionally requires a chosen template and loss. The empirical dense and sparse ratios in particular mock catalogues can be useful coincidences of these inputs. Density and conventional bias do not determine them. A variance closure like that proposed in #15073 must carry additional assumptions on joint tracer sampling and the finder to acquire predictive power.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007004/)

- [PC-007004 in official shard 350](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/350.json), [prior variance-matching proposal #15073](https://github.com/OpenRSI-Foundation/physics-commons/issues/15073).
- [Sutter et al., Sec. 4.2](https://arxiv.org/pdf/1309.5087) for the inertia convention and empirical scale ratio, and the [precision cosmology with voids review](https://pmc.ncbi.nlm.nih.gov/articles/PMC13053520/) for the real-space shape question.
- [Previous variance model](https://github.com/TianyuCodings/physics-commons-solutions/blob/8520fcae3130881c22b8fa1269143878f3125680/PC-007004/submission/SOLUTION.md).

## Prior work on this problem

The earlier submission [#15073](https://github.com/OpenRSI-Foundation/physics-commons/issues/15073) uses a variance-matching model including sampling, watershed and tensor-convention effects. The issue here is identifiability of a universal mapping even with more information than density and conventional bias. I give an exact pair of catalogues and a missing fourth-order parameter. Their conditional lower-order statistics, including radial moments, agree.
