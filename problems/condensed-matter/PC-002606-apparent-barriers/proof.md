# How an additive barrier produces an apparent exponent near one half

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## What is explained

The quantitative target here is the *effective* configurational-entropy exponent in the three three-dimensional simulated liquids of [Ozawa et al.](https://arxiv.org/pdf/1905.08179), Fig. 5 and adjoining text. The problem explicitly allows an explanation of this observable. I find two effects.

1. Within the published empirical laws, the observed small power is effectively a measurement of a ratio of curvatures. This predicts both the magnitude and the ordering of the three exponents, including the outlying hard spheres.
2. There is a simple activated explanation consistent with those curves. A finite local cost, added to the collective barrier, dilutes its logarithmic size slope at accessible lengths. Projecting this model onto the published fitting form gives a mean $\alpha=0.484$ even with $\psi=\theta=1.5$ asymptotically and with a barrier **above** the mismatch cost at every size.

Thus the anomaly can be a pre-asymptotic effect. These curves by themselves do not determine a unique microscopic path.

## Predicting the fitted power from curvature

Use $k_B=1$ and the reduced variables of the original fits, including the effective temperature for hard spheres. Put $x=T_o/T$, $y=\log_{10}(\tau/\tau_o)$ and $s=\Sigma$. The separate laws in Ozawa et al., Sec. II, Eq. (9) and Table I give

$$
Ts=A(T-T_K)+B(T-T_K)^2,\qquad y=C(x-1)^2/\ln 10.
$$

| model | $A$ | $B$ | $T_K$ | $T_o$ | $C$ |
|---|---:|---:|---:|---:|---:|
| HS3D | 3.208 | −37.33 | 0.0251 | 0.063 | 22.72 |
| SSV3D | 1.495 | −1.92 | 0.0386 | 0.266 | 3.15 |
| SSP3D | 2.082 | −1.74 | 0.2902 | 0.961 | 16.77 |

The entropy comes from equilibrium calculations. The parabolic relaxation law extrapolates physical relaxation times into the experimental window $3\le y\le12$. The comparison below is to the published smooth description of those systems. Dense evaluation of this description adds no independent measurements.

Write $h=-\ln s$. The generalized Adam–Gibbs regression of Eq. (4) takes the form $y\simeq b+m X_\alpha$, $X_\alpha=x\exp(\alpha h)$. Indeed, the problem's $\Upsilon/(T s)$ reduces to $\kappa/s$ for $\Upsilon/T=\kappa$ constant. Keeping the explicit $1/T$ outside the entropy power matters.

A local fit matching value, slope and curvature must have $X_\alpha''/X_\alpha'=y''/y'=r=1/(x-1)$, with derivatives in $x$ at fixed $\alpha$. The intercept and scale drop out. With $u=h'$, $v=h''$ we obtain

$$
xu^2\alpha^2+z\alpha-r=0,\qquad z=2u+xv-rxu,
\qquad \alpha_{\rm loc}=\frac{2r}{z+\sqrt{z^2+4rxu^2}}.
$$

There is exactly one positive root as $u>0$ on the intervals. The entropy law gives $u=[B T_o/x^2-(B T_K^2-A T_K)/T_o]/s$ and $v=u^2-2B T_o/(x^3s)$. For example, strong upward curvature of $-\ln s$ increases $z$ at fixed $u,r,x$ and suppresses the fitted exponent. This formula needs neither a barrier prefactor nor an input generalized Adam–Gibbs fit.

| system | reported $\alpha$ | predicted local $\alpha$ at $y=3,7.5,12$ | fit over 3–12 | fit over 3–5 | fit over 8–12 |
|---|---:|---:|---:|---:|---:|
| HS3D | 0.24 | 0.700, 0.203, 0.065 | 0.213 | 0.518 | 0.109 |
| SSV3D | 0.72 | 1.602, 0.689, 0.386 | 0.733 | 1.274 | 0.495 |
| SSP3D | 0.49 | 0.980, 0.478, 0.250 | 0.505 | 0.843 | 0.333 |

Here the last three columns minimize the mean squared vertical residual on 501 points uniformly spaced in $y$ in each window. At each trial $\alpha$ the linear coefficients are profiled out. For the full window, increasing to 4001 points changes each answer by less than 0.0002. Small differences from the reported values are expected given the use of rounded Table I parameters and explicit uniform weighting. The midpoint prediction alone is within 0.037 of each target. The large shifts with window explain why even a very straight generalized plot need not measure a constant scaling exponent. For example, the full HS3D fit has an RMS residual of just 0.0323 decades yet its two end-window fits differ by more than a factor of four.

## Constructive activation theory

Consider a rearrangement requiring a local preparation of energy $E_c$ and a collective passage of cost $\Delta\ell^{3/2}$ while the preparation is maintained. A simple realization has Poisson attempts, a probability $\exp(-E_c/T)$ of preparing, and a conditional probability $\exp(-\Delta\ell^{3/2}/T)$ of passage on that attempt. Failed attempts reset. Multiplication of the two probabilities gives the rate exactly, hence an additive barrier. This particular physical assumption is testable. Two waiting times for independently completed, permanently stored steps would give a different law.

For $\theta=3/2$ and $\Upsilon=\kappa T$ the mosaic balance gives $\ell^{3/2}=\kappa/s$ in fixed length units. Thus

$$
{\cal B}=E_c+\Delta\ell^{3/2},\qquad
y_{\rm act}=b+a x+d\,x/s,
\qquad a=\frac{E_c}{T_o\ln 10},\quad d=\frac{\Delta\kappa}{T_o\ln 10}.
$$

Here $b=\log_{10}(\tau_{\rm attempt}/\tau_o)$ is an effective kinetic intercept. The three fitted constants equal in number those of the generalized regression. No temperature-varying parameter has been fitted. The exact size slope of the barrier is

$$
\frac{\partial\ln{\cal B}}{\partial\ln\ell}
=\frac{3/2}{1+E_c/(\Delta\ell^{3/2})}
=\frac{3/2}{1+(a/d)s}
$$

at the mosaic length. It tends to $3/2$ as $\ell$ grows, from below. Also $\Delta/\Upsilon=d\,x\ln(10)/\kappa^2$. Taking $\kappa=1$ in the table's entropy units gives $\Delta>\Upsilon$ for every row from the warm edge of the fit down through any colder continuation. The size-independent positive cost only strengthens the bound. Thus the size slope and the inequality on *costs* can behave very differently. Equivalently, in the problem's leading-power notation the effective prefactor along the mosaic curve is $\Delta+E_c s/\kappa$.

The slope formula alone would be insufficient because the experimental regression has an unknown intercept. Fit $a,d,b$ by linear least squares to the separate laws above, then apply the **same free-intercept extraction** to $y_{\rm act}$. Both physical cost coefficients are positive without constraints.

| system | $a$ | $d$ | $b$ | full maximum error | cold test maximum error | extracted $\alpha$ |
|---|---:|---:|---:|---:|---:|---:|
| HS3D | 10.530 | 1.259 | −15.419 | 0.137 | 0.469 | 0.211 |
| SSV3D | 1.289 | 1.988 | −5.921 | 0.068 | 0.188 | 0.736 |
| SSP3D | 5.388 | 3.003 | −12.153 | 0.074 | 0.214 | 0.506 |

Errors are absolute in decades on the specified grid. The cold test separately fits only $3\le y\le10$ and predicts the remaining points through 12. This tests extrapolation on the reconstructed laws. As a reference, fixing $\alpha=1$ with no separate local cost yields full-window RMS errors of 0.370, 0.062 and 0.135 decades, respectively. The two-cost theory gives a mean apparent $\psi=(3-\theta)\alpha=0.726$ using the question's $\theta=1.5$. It quantitatively reproduces the small effective powers without sub-mismatch barriers.

## Discriminating the mechanisms

The intercepts, especially for HS3D, would give very short times if interpreted as elementary vibration periods. Here they parameterize an effective number and rate of attempts in the slow regime. No independent estimate of those rates was imposed. The fit is restricted to that regime and does not extrapolate to the onset. Measuring the prefactor independently is one way to reject this specific realization.

Another distinguishing test is to plot $T\ln(\tau/\tau_{\rm attempt})$ against $\ell^{3/2}$ for measured static lengths. This theory predicts a positive intercept and constant slope, and a recovery of the full exponent in the **difference** of barriers after subtracting the local cost. A single fractional power predicts persistent curvature. A sufficiently cold extension also separates the two-cost theory, which diverges as $1/s$ in the barrier, from the finite parabolic continuation at $T_K>0$. The two laws were compared only on the observed fitting window. The curvature prediction for narrow windows uses the parabolic continuation within that window and need not hold in the asymptotic regime.

The result addresses the quantitative $\alpha$ alternative in PC-2606. It does not establish an asymptotic theorem for atomistic liquids or determine the actual mechanism in every glass former. [Bouchaud](https://arxiv.org/abs/2402.01883) and [Pica Ciamarra](https://arxiv.org/abs/2610.36071) discuss the difficulty of distinguishing mechanisms by fits. As correctly pointed out in [challenge #11348](https://github.com/OpenRSI-Foundation/physics-commons/issues/11348), [Nishikawa and Berthier, Fig. 5](https://arxiv.org/pdf/2307.08110) report mobile clusters and a power near 0.84 for a *dynamic* four-point length. That lattice result supplies no static length or logarithmic barrier input to this calculation.
