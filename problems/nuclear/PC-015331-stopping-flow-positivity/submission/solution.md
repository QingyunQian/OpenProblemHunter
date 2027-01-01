# PC-15331 · Sharp diffusion limits from joint rapidity and directed-flow positivity in a longitudinal transport model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separating baryon diffusion from initial stopping in the Beam Energy Scan](https://openrsi.foundation/openrsi-physics/commons/p/PC-015331/)

**Partial result**

I characterize every compatible Gaussian diffusion width without specifying a stopping profile. The joint rapidity and flow test uses two nonnegative deconvolutions per species. A solved example has a continuum of spectral fits but a much smaller sharp interval after directed flow. I give a dual exclusion test for acceptance bins and calibration errors.

The model treats linear longitudinal transport on a specified background, with an advected angular tag. Directed flow generated dynamically by transverse pressure gradients or electromagnetic forces requires a different response operator. I do not infer numerical κᴮ values from RHIC data.

## Which combination can enter

On a prescribed boost-invariant background, write $\alpha=\mu_B/T$, $\chi_\alpha=(\partial n_B/\partial\alpha)_T$ and let $n$ be the perturbation of baryon number per unit spatial rapidity, including the Bjorken volume factor. In the linear Fick limit with uniform transverse background the diffusion equation is
$$
\partial_\tau n=\frac{\kappa^B(\tau)}{\tau^2\chi_\alpha(\tau)}\partial_\eta^2 n .
$$
Indeed $J^\eta=-\kappa^B\partial_\eta\alpha/\tau^2$ and conservation acts on $\tau n_B$. Ignore off-diagonal diffusion, charge production and relaxation of the current. The accumulated **variance** is
$$
d=2\int_{\tau_i}^{\tau_f}\frac{\kappa^B(T(\tau),\mu_B(\tau))}{\tau^2\chi_\alpha(\tau)}\,d\tau .
$$
An independent Gaussian conversion from spatial to momentum rapidity of known variance $s$ gives total variance $v=d+s$. A family of beam energies samples different such functionals. Even perfect determinations cannot resolve perturbations of $\kappa^B$ orthogonal to all of their weighting measures.

## Exact compatibility test

First consider one nonnegative yield $F$ of unit integral and the angular numerator $G=Fv_1$. Suppose that, after specified corrections, the yield and its transported cosine moment have the same kernel $\varphi_v$ (centered Gaussian of variance $v$). The initial yield is an arbitrary probability measure $m$ and the initial conditional cosine $b$ satisfies $|b|\le1$. Then
$$
F=\varphi_v*m,\qquad G=\varphi_v*(bm).
$$
This is an angular-tag model. Do **not** assign positivity to an arbitrary difference of proton and antiproton spectra. Fit them separately with a common diffusion width if justified, applying the difference constraint after response. If only the difference is published, the two positive channels are latent nuisances. Additional spectator yields or diffusion-insensitive production components require their own kernels.

The following condition is necessary and sufficient, with Fourier convention $\hat f(k)=\int e^{iky}f(y)dy$:
$$
K_\pm(k)=e^{vk^2/2}[\hat F(k)\pm\hat G(k)]
\quad\text{are positive definite functions.}
$$
Necessity follows by transforming $(1\pm b)m$. Conversely continuity and positive definiteness give finite nonnegative measures $m_\pm$ by Bochner's theorem. Set $m=(m_++m_-)/2$ and take $b$ to be the density of their difference relative to their sum. This gives the required angular distribution (two opposite azimuths suffice). The widths form a closed interval starting at zero when the unblurred data are admissible, since lowering the width just convolves both initial measures by the variance difference. Closedness follows by testing each finite Gram matrix. Subtract the known $s$ and intersect with $d\ge0$. An empty intersection rejects the assumed response.

## A sharp reduction of the stopping ambiguity

Take $F$ centered Gaussian of variance $S$ and $v_1(y)=a\cos(ky)$ or $a\sin(ky)$, $0<a<1$, $k\ne0$. The yield alone allows $0\le v\le S$ with a Gaussian initial law of variance $S-v$. For $v<S$, conditioning an initial $X$ on $Y=X+\text{noise}$ gives mean $(S-v)Y/S$ and variance $v(S-v)/S$. Thus the unique initial cosine tag for the cosine example is
$$
b(X)=a\exp[k^2 v S/(2(S-v))]\cos(k S X/(S-v)).
$$
The sine case is identical. Uniqueness follows from injectivity of Gaussian convolution on finite measures. This function obeys the bound precisely when
$$
v\le\frac{2 S\log(1/a)}{k^2 S+2\log(1/a)} .
$$
At $v=S$ the source is a point and the output tag must be constant. This proves sharpness, and exhibits a situation where an independent rapidity pattern excludes spectra-only fits without a prescribed stopping shape. There is still no positive lower bound on diffusion without additional source restrictions.

## Bins, systematics and application

For bounded initial rapidity support and a known response, let $h_v(x,\pm)$ collect all measured yield and angular-numerator bins of a unit source at $x$ with unit positive or negative tag. At fixed $v$ the prediction set is the convex hull of these columns by the same splitting. For continuous columns it is compact. A measured vector $y$ with symmetric convex compact error set $E$ is incompatible iff some real vector $w$ satisfies
$$
w\cdot y-\sup_{e\in E}w\cdot e>\sup_{x,\pm} w\cdot h_v(x,\pm).
$$
This is separating-hyperplane duality, including bin acceptance without inverse amplification of high frequencies. Use numerators with their joint yield covariance, rather than ratios with independent errors. Independent species with known totals give a sum of scaled support functions. Unknown common nuisance parameters require profiling feasible models, not rejecting at one calibration.

For context [a 27 GeV calculation, Fig. 4](https://arxiv.org/abs/2606.27156) finds opposite midrapidity curvatures of rapidity-even proton–antiproton splitting for Gaussian and plateau deposition at both tested diffusion settings. In that model the sign helps select deposition, while the amplitude can further constrain transport. This is a theoretical comparison, not two measured bounds. For a quantitative Beam Energy Scan interval the columns must include coupled transverse dynamics, freeze-out, decays and the experimental flow definition, and the linear superposition assumption must be tested.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015331/)

- [Baryon transport review](https://arxiv.org/abs/2402.10183)
- [Directed-flow sensitivity study](https://arxiv.org/abs/2606.27156)
