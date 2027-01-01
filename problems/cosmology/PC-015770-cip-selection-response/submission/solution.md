# PC-15770 · A joint selection-response bound for compensated isocurvature in BOSS-like samples

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Compensated-isocurvature bias relation b_sigma(b_1) of the galaxy samples used in CIP searches](https://openrsi.foundation/openrsi-physics/commons/p/PC-015770/)

**Partial result**

The missing galaxy-selection responses occupy a calculable covariance ellipsoid when their conditional score norm is bounded. I derive the sharp cost to cancel every sample response, including shared calibration information, and an exact criterion for a robust finite amplitude conversion. The BOSS SGC high-redshift low-concentration prediction already crosses zero within the quoted one-sigma b1 range before adding galaxy-physics errors.

The BOSS conditioning calculation uses the specified halo fit as a sensitivity test. No actual selection-matched hydrodynamic response or bound on the score norm is inferred from the catalogue. The result states which calibration would be sufficient and what remains unconstrained.

## Separating what has to be calibrated

Normalize the perturbation by $\delta_b=\sigma$, $\delta_c=-(\Omega_b/\Omega_c)\sigma$. Then $\delta_{bc}=(\Omega_m/\Omega_c)\sigma$. A derivative with respect to that relative density is multiplied by $\Omega_m/\Omega_c$ to obtain the derivative with respect to $\sigma$, provided the physical mode is the same. This coordinate change does not turn a post-equality BAO response into the primordial separate-universe response.

Take a finite parent halo population with fiducial probability law $P(dh)$, using a fixed normalization to the unperturbed parent abundance. Let $h$ include redshift, mass, concentration, assembly information and survey region. Let the perturbed **unnormalized** abundance relative to this measure be $1+\sigma b_h(h)+o(\sigma)$. Let $m$ comprise the full galaxy marks of the halo, including all satellites, photometry and any independent targeting noise. For sample $i$ write $W_i(h,m)$ for its weighted selected count. Integrate all random marks in the conditional law $p(dm\mid h)$. Fixed survey cuts are kept the same in both universes. If an instrument or geometry response changes the weights explicitly, its known derivative is added below.

For a differentiable conditional mark law let $s=\partial_\sigma\log p_\sigma|_0$, so $E(s\mid h)=0$. Assume square integrability. Put $n_i=E W_i>0$. Then
$$b_{\sigma i}=b_i^0+\langle u_i,s\rangle,\quad
b_i^0=\frac{E[b_h W_i]+E[\partial_\sigma W_i]}{n_i},
\quad u_i=\frac{W_i-E(W_i\mid h)}{n_i}.$$
The bracket is expectation under the unperturbed joint law. This differentiation does not assume that the occupation is Poisson. For a deterministic moving threshold it is preferable to include the observable being thresholded in the mark law to avoid a distributional derivative of the weight. Conditioning on the entire halo removes the part already accounted for in $b_h$.

Even exact ordinary density bias and the entire unperturbed occupation law need not determine the last term. For any bounded mean-zero conditional $s$, replace $p$ by
$$p_\sigma(dm\mid h)=\frac{\exp(\sigma s(h,m))p(dm\mid h)}
{E[\exp(\sigma s)\mid h]}.$$
This retains all fiducial correlations. It can be applied at fixed ordinary density perturbation to leave its response at $\sigma=0$ unchanged. The total matter compensation is unaffected by reassigning observable galaxy marks. One can restrict the varying marks to luminosity and colors even at fixed mass. A single Bernoulli target with baseline probability $p_0\in(0,1)$ and log-odds slope $t$ changes its log abundance by $(1-p_0)t$ without any change of the fiducial lensing signal. Both signs are possible.

## A sharp joint uncertainty set

Suppose paired simulation or physical calibration imposes a budget $E s^2\le L^2$. This is the conditional Fisher information for the marks per parent in the $\sigma$ direction. Define
$$G_{ij}=\langle u_i,u_j\rangle
=\frac{E\,{\rm Cov}(W_i,W_j\mid h)}{n_i n_j}.$$
Then the set of possible bias vectors is
$$b^0+d,\qquad d\in{\rm range}(G),\quad d^TG^+d\le L^2.$$
For bounded weights this is exact. Indeed a specified $d$ has the conditional mean-zero solution $s_*=\sum_i(G^+d)_i u_i$. Its norm squared is $d^TG^+d$. Every other solution differs by a vector orthogonal to this span. The exponential construction attains it. For general square-integrable directions with no exponential moments one may use a quadratic-mean path instead or take the closure of bounded truncated and conditionally recentered scores. The finite-dimensional moment map is continuous, giving the same closed uncertainty set.

Additional measured responses $E(v_a s)=c_a$ with conditionally centered calibration weights $v_a$ are included without counting the same information twice. Let $H_{ab}=E(v_av_b)$ and $J_{ia}=E(u_i v_a)$. Provided $c$ is in the range of $H$ and $c^TH^+c\le L^2$, replace
$$b^0\to b^0+JH^+c,\qquad G\to G-JH^+J^T,\qquad L^2\to L^2-c^TH^+c.$$
This is orthogonal subtraction of the minimum-norm calibration score followed by projection of the remaining mark weights. No invertibility of overlapping survey cuts is needed. Noisy calibrations give a union over their joint uncertainty region. Different sky caps sharing the same physical response should use a common score space. For instance if the allowed score must be independent of cap at fixed physical halo and marks, project $u_i$ onto that restricted space **before** forming the Gram matrix.

For any contrast $w$, the sharp half-width is $L\sqrt{w^TGw}$. In particular all sample responses can be canceled simultaneously exactly when $b^0\in{\rm range}(G)$ and $L^2\ge(b^0)^TG^+b^0$. This is a joint condition. Individual intervals including zero are insufficient.

## BOSS conditioning

Use the four bias priors in Eq. (2.8) of the BOSS preprint and the low-concentration line $1.37-0.55b_1$ specified in the question. The images of the central values and their Gaussian prior standard deviations under that line alone are

| Sample | $b_1$ | Central response | Propagated standard deviation |
|---|---:|---:|---:|
| NGC z3 | $2.288\pm0.150$ | 0.11160 | 0.08250 |
| SGC z3 | $2.449\pm0.145$ | 0.02305 | 0.07975 |
| NGC z1 | $2.172\pm0.130$ | 0.17540 | 0.07150 |
| SGC z1 | $2.209\pm0.140$ | 0.15505 | 0.07700 |

For example the zero at $b_1=1.37/0.55$ lies inside the SGC z3 one-standard-deviation interval. Even fixing that bin at its central $b_1$, a selection response of only $-0.02305$ would remove the conversion. In the scalar budget model the critical score norm for this bin alone is $0.02305/\sqrt{G_{ii}}$ when $G_{ii}>0$. These are conditioning diagnostics. They exclude neither the all-halo nor the high-concentration fit and are **not** uncertainties for the true galaxy response.

## A quantitative decision for an amplitude bound

Let $\mathcal B$ denote the resulting compact joint calibration set, including the halo and ordinary-bias uncertainties one wishes to allow. Suppose the measured products obey a simultaneous bound $\|W^{1/2}(A b)\|_2\le U$, with $W$ positive definite on the measured space. Then the sharp worst-case conversion for this input is
$$|A|\le U/\rho,\qquad \rho=\min_{b\in\mathcal B}\|W^{1/2}b\|_2.$$
If $\rho=0$, that product constraint gives no finite robust limit. For a single ellipsoid the denominator can be computed by minimizing $\|W^{1/2}(b^0+G^{1/2}z)\|$ over $\|z\|\le L$. In a rank-deficient experiment replace zero by membership in the measurement null space. For a nonzero-centered data ellipsoid use the distance of $A W^{1/2}\mathcal B$ from its measured center at each trial amplitude. In the uncorrelated case one must construct the product region allowing the unmeasured signs. A simultaneous frequentist statement can allocate separate coverage errors to the product region and calibration set and use their union bound.

A calibration campaign can now target the missing directions. At matched initial phases vary $\sigma$ with opposite CDM shifts, rerun the selections on synthetic observed photometry, and difference the **fixed-cut** counts. In each halo stratum measure the derivative of conditional occupation separately from the abundance part. For step $h$ the central log-count difference has truncation at most $h^2\sup|(\log n_i)'''|/6$ if smooth, with sampling covariance obtained from paired realizations. This measures score projections directly and can replace an assumed global budget in the directions actually probed. For an amplitude target $A_*$ the campaign must certify $\rho>U/A_*$, rather than just a nonzero average slope of a fitted bias line. Actual selection-matched response data are still needed to make this certification.

[Supplementary check](../15770_check.py)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015770/)

- [Official PC-015770](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/788.json).
- [BOSS DR12 analysis, Eqs. (2.5), (2.8) and Fig. 3](https://arxiv.org/pdf/2302.01927), [hydrodynamical response](https://arxiv.org/abs/1907.04317).
- [DESI relative-density analysis](https://arxiv.org/abs/2609.10794).

## Prior work on this problem

The BOSS analysis established the product degeneracy and sensitivity to halo concentration. Hydrodynamical results motivate a separate galaxy-selection response. I give a sample-level joint uncertainty geometry, its attainable minimizers and a test for when the amplitude conversion fails. The issue search found a normalization challenge and no earlier solution for PC-15770.
