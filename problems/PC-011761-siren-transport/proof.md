# What a spectral siren catalogue can identify

## Exact equivalence

Use a flat expanding background with strictly increasing luminosity distance $D(z)$. Compare a fitted background $\widetilde D$ and put $u(z)=\widetilde D^{-1}(D(z))$. Condition first on true distance. Let $F_z$ be the joint source distribution of component masses and dimensionless attributes, and $T_s$ multiply **both masses only** by $s$. The fitted source population
$$\widetilde F_{u(z)}=(T_{(1+z)/(1+u(z))})_*F_z$$
gives the identical conditional detector distribution. Conversely equality forces precisely this pushforward because scaling is invertible. The redshift intensities must obey $\widetilde r(u)u'=r(z)$, where $r$ includes the comoving volume derivative and observer time dilation. Thus the required change in intrinsic merger rate is determined, positive for increasing smooth maps and freely realizable if rate evolution is unconstrained. This is an iff statement for the latent observable intensity on covered support. Common selection and measurement kernels preserve equality, including the Poisson count normalization. Noninjective kernels or blind regions can add degeneracies.

Consequently a drift of all mass landmarks together is dangerous. Relative peak separations in log mass, mass ratios, dimensionless spin correlations and channel fractions cannot be changed by a common rescaling at matched distance. For a finite identifiable mixture of distinct lognormal channels, equality means equal fractions, widths and relative centers up to relabeling and redshift composition. Indeed the moment generating functions are sums of exponentials of quadratics; sorting by decreasing variance then mean and taking the large positive argument limit identifies the leading coefficient and term, then subtract and repeat. A new identifiable high-mass component or a changing mixture of fixed peaks alone cannot exactly imitate the drift. Unresolved features can still project onto it.

## An exact parametric bias

Use flat matter plus cosmological constant, $E(z;m)=\sqrt{1+m[(1+z)^3-1]}$, $D=(c/H_0)(1+z)\int_0^z dx/E(x;m)$. Take true $(70,.30)$ and fitted $(73.5,.33)$ in conventional Hubble units. Give the true mass distribution the common factor $s(z)=(1+u(z))/(1+z)$ relative to the fitted stationary one. Include landmarks at 10 and 35 solar masses and a cutoff, preserving dimensionless widths. With the rate freedom above the stationary model has an exact fit at the wrong cosmology. At redshifts .5, 1, 2, 4 the required drifts are respectively about 1.69, 2.77, 4.17, 5.56 percent. This is a modest smooth drift towards heavier remnants, as one might model from weaker winds at lower metallicity. An explicit phenomenological channel law with characteristic mass proportional to $(Z/Z_0)^{-0.1}$ realizes it for effective progenitor metallicity $Z/Z_0=s^{-10}$, about .58 at redshift four. This is a plausibility example, not a stellar-evolution calibration. The common drift assumption must be tested across channels. Independent delayed or dynamical populations need not obey it.

The bias is +5 percent in $H_0$ and $1.05 E(z;.33)/E(z;.30)-1$ in $H(z)$ at the **same numerical redshift**, about +8.50 percent at one and +9.99 percent at four. With a calibrated local template and a continuum of distances the wrongly stationary fit is identifiable within this two-parameter family: the feature fixes $u(D)$ and the first two low-redshift coefficients of $D(u)$ fix the parameters. This discrepancy survives arbitrarily many events and any common ET response. Flexible fitting without anchors can retain both solutions.

## Quantifying accuracy loss

For a local parametric analysis stack measured log feature centers in distance bins. Let $G$ be the derivative of the fitted log centers with respect to cosmology at fixed distance, $W$ the inverse noise covariance, $B$ the allowed population tangent matrix and $P$ the orthogonal projector onto the range of $W^{1/2}B$. Write $A=W^{1/2}G$, $F=A^T(I-P)A$. Linearized least squares gives
$$\mathrm{bias}=F^{-1}A^T(I-P)W^{1/2}d,\qquad\mathrm{Cov}=F^{-1}$$
for omitted true drift $d$, assuming full rank and correct covariance. These follow by profiling the nuisance coefficients. Use the score-space projection for a differentiable likelihood, closing the nuisance span for nonparametric fits. Lack of rank means no local regular identification in that direction. Accuracy is unchanged exactly when $PA=0$. For a tolerated standard-error factor $c_*>1$ in every contrast require
$$A^TPA\preceq(1-c_*^{-2}) A^TA.$$
An external anchor can be included as extra rows of the experiment. Arbitrary common shifts per bin absorb all the mass-redshift information. A flexible contrast basis orthogonal in the noise metric loses none if the common scale is calibrated. Constraining it incorrectly can restore precision while biasing the answer.

For a transparent ET-sized idealization assign 20000 independent events to each of five distance bins at redshifts .2, .5, 1, 2, 4 with known channel labels and log scatter .18, holding matter fraction fixed. For log $H_0$ the score of each center is $I/(I+(1+z)/E)$ with $I=\int_0^z dx/E$. The conditional standard error is .001264. Allowing free drift for half the events in each bin and anchoring the other half gives .001787 instead. These are illustrative Gaussian information limits, not ET precision forecasts. The exact equivalence needs no Gaussian approximation.

The script checks the redshift inversions at two quadrature resolutions and reproduces the information calculation.

## Observable selection and attribution

[Ezquiaga and Holz (2022)](https://doi.org/10.1103/PhysRevLett.129.061102) already identify coherent displacement of all mass features along the distance relation as the dangerous evolution. Profiling a Gaussian score over nuisance directions is standard Fisher information. The contribution here is the explicit pushforward equivalence for joint attributes, including the intensity Jacobian, and the worked tuned flat-cosmology example.

Selection alone need not break the equivalence. For example on the latent detector catalogue space let the two candidate finite intensity measures be $\lambda,\lambda'$ and let the known selection probability satisfy $0<\epsilon\le s\le1$ on their common analysis region. With perfect measurement of the selected marks, the observed measures are $s\lambda,s\lambda'$. For total variation **norm of signed measures**,
$$
 \epsilon\|\lambda-\lambda'\|\le\|s\lambda-s\lambda'\|\le\|\lambda-\lambda'\|.
$$
This follows by multiplying both Jordan parts by the same positive function. Thus on such a region exact equality is equivalent before and after selection, and a radius of ambiguity can inflate by at most $1/\epsilon$. A blind set permits an arbitrary additional finite rate there. Normalizing away the count permits an overall scale as well. A noisy likelihood need not be invertible. This is a stability statement under ideal observations, not a calibration of the five-bin numerical example. Its metallicity law is deliberately tuned. Realistic delayed or multiple formation channels, survey selection and the resulting ET-scale bias remain to be evaluated.
