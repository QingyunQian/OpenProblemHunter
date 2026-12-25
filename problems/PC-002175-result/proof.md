# A conditional excess identity and sharp stability for single-record Newtonian meters

**Partial result**. Partial, conditional result. The geometric free-fall mismatch supplies only $`E_\Delta`$. The rate and precision floor below require a single accessible classical field record, fresh locally unit-gain meters with real positive measurement amplitudes, the Newton-work phase and either least unconditional loss or saturation of the geometric lifetime in every resolved direction.

With those added postulates the rate is $`E_\Delta/\hbar`$ and the optimal potential-readout covariance is $`\hbar K/(2T)`$. The Gaussian monitoring model of [Tilloy and Diósi](https://arxiv.org/abs/1706.01856) already yields the rate with constant $`1/2`$ under least decoherence, as explained in [Diósi, Sec. IV.1](https://arxiv.org/pdf/2111.04604#page=3). The contribution here is a general-meter excess identity and its converse, a finite-outcome realization of every allowed covariance and score-information pair, and sharp stability bounds under approximate saturation.

## Geometry and the clock convention

Fix a common Newtonian chart at the boundary and smooth the sources on a fixed spatial scale. Let $`K`$ be the positive Newton Green operator with free-space kernel $`G/|x-y|`$, so the potential is $`-K\rho`$. Use a grounded finite volume and a finite set of field modes first, removing any constant gauge mode. Equivalently use the inverse of $`-\Delta/(4\pi G)`$ on the retained modes. For stationary branches $`\rho_i`$ write $`s_i=K^{1/2}\rho_i`$ and $`d=s_1-s_2`$. The mismatch of their free-fall prescriptions for transporting a clock is the acceleration difference $`\delta g`$. The energy convention is fixed by the ordinary quadratic Newton field energy, using its positive magnitude. Integration by parts gives


```math
E_\Delta=\frac1{8\pi G}\int|\delta g|^2\,dx=\frac12\|d\|^2.
```


Thus the Euclidean coordinates used below are the isometric coordinates of the geometric ambiguity. For a field specified by coordinates $`y`$ the potential is $`-K^{1/2}y`$ and the Newton test-source work is $`-s\cdot y`$. These two uses of the same metric fix the gain without a free force constant.

## Additional physical postulates

There is one classical field record accessible to material probes, including test masses. In each independent interval of length $`h`$, a branch with coordinate $`s`$ generates an outcome $`y`$ with density $`p_u(y)`$ at $`u=\sqrt h\,s`$. The integrated coordinate reading is $`\sqrt h\,y`$. Counting measure is allowed. Require zero mean at zero signal and local unit gain, $`\mathbb E_u y=u+O(|u|^2)`$. Assume regularity for the second-order expansions below, e.g. smooth square-root densities through order three in weighted $`L^2`$ with finite sixth moments uniformly near zero and differentiation under the integral. Take common positive support.

At a tick the branch Kraus amplitude is


```math
M_y(s)=\sqrt{p_{\sqrt h s}(y)}\,\exp(i\sqrt h\,s\cdot y/\hbar).
```


This is a normalized quantum instrument on orthogonal stationary source configurations. The first factor is the positive measurement amplitude, without an arbitrary outcome-dependent phase. The second uses precisely the Newton work of the field reading on matter. The instrument is defined before specifying its resolution. It makes no Gaussian assumption on the record and no assumption of mode independence. We use least **unconditional** loss among these calibrated comparisons. Below one can instead demand saturation of the geometric lifetime for all branch pairs and deduce the same meter properties.

## Exact excess over the geometric rate

Write $`l(y)=\nabla_u\log p_u(y)|_0`$ for the score, $`J=\mathbb E_0 ll^t`$, $`C=\mathbb E_0 yy^t`$. Local calibration gives $`\mathbb E_0 y l^t=1`$ (identity matrix). The off-diagonal multiplier is the integral of $`M_y(s_1)M_y(s_2)^*`$. In its real part the overlap of the square roots contributes $`1-h d^tJd/8+o(h)`$, by half the squared distance of two unit vectors. The cosine costs $`h d^tCd/(2\hbar^2)`$. In its imaginary part the first-order change of the square-root product is $`\sqrt h\,p_0(s_1+s_2)\cdot l/2`$, so the sine gives $`h(\|s_1\|^2-\|s_2\|^2)/(2\hbar)`$. This is the ordinary negative Newton self-energy phase, including its factor one half.

Multiplying ticks at fixed total time gives exponential decay. Completing the square gives the central identity


```math
\Gamma(d)=\frac18 d^tJd+\frac{1}{2\hbar^2}d^tCd
=\frac{E_\Delta}{\hbar}+
\frac18\mathbb E_0\big[d\cdot(l-2y/\hbar)\big]^2 .
```


It is important that the positive measurement and the work phase cannot be tuned independently once the accessible field is fixed. The equality condition for every pair spanning the resolved mode space is $`l=2y/\hbar`$ almost surely. On a smaller allowed difference space the condition applies to its projection. Calibration forces $`C=\hbar\,1/2`$ and $`J=2\,1/\hbar`$ on the resolved space in the equality case. The infimum is simultaneous in all directions. Gaussian shifts of covariance $`(\hbar/2)1`$ realize it. So do non-Gaussian meters, for example independent symmetric signs scaled by $`\sqrt{\hbar/2}`$ at zero, with exponential tilts proportional to $`\exp(2u\cdot y/\hbar)`$. The latter need only have unit response at zero. The score identity also controls departures from equality, since the excess in any direction is precisely its mean squared score defect divided by eight.

## Exact region and a quantitative converse

Work in finitely many resolved modes with the stated regularity and real amplitudes. This section uses the meter postulates, but does **not** impose least loss until the saturation step. Normalize the output and score by

```math
X=\sqrt{2/\hbar}\,y,\qquad Q=\sqrt{\hbar/2}\,l,\qquad
 A=\mathbb E XX^t=2C/\hbar,\quad B=\mathbb E QQ^t=\hbar J/2.
```

The mean vectors vanish and $`\mathbb E XQ^t=I`$. The exact region achievable by these two matrices is

```math
A\succ0,\qquad B\succeq A^{-1}.
```

Indeed every direction must have strictly positive output variance by the cross identity. Subtracting the linear projection $`A^{-1}X`$ from $`Q`$ gives covariance $`B-A^{-1}`$. This is the information inequality, and its necessity alone does not guarantee that the proposed score is a function of the observed output.

For sufficiency choose independent coordinates $`u_i`$ equal to $`0,\sqrt2,-\sqrt2`$ with probabilities $`1/2,1/4,1/4`$. Then $`z_i=u_i^2-1`$ have covariance identity and are orthogonal in expectation to every $`u_j`$. Take $`A=LL^t`$ for invertible $`L`$ and $`B-A^{-1}=RR^t`$. Set

```math
X=Lu,\qquad Q=L^{-t}u+Rz .
```

Now $`X`$ determines $`u`$ and hence $`Q`$. There is only one record. Restore dimensions and exponentially tilt the finite law of $`y`$ by $`\exp(\xi^t l(y))`$ divided by its normalizing sum. Its score at signal $`\xi=0`$ is exactly $`l`$, the derivative of the mean is identity there and all expansions are regular. This realizes every pair with at most $`3^n`$ outcomes in $`n`$ modes, including cases where the matrices do not commute. The normalized meter region is an exact statement about the local experiment, not its global gain for arbitrary finite signals.

For $`d\ne0`$ the preceding excess formula becomes

```math
\frac{\Gamma(d)}{E_\Delta/\hbar}-1
 =\frac{d^t(A+B-2I)d}{2\,d^td}.
```

Thus an upper ratio $`1+\epsilon`$ **for all directions** is equivalent to $`A+B\preceq2(1+\epsilon)I`$. It forces

```math
r_- I\preceq A,B\preceq r_+ I,\qquad
 r_\pm=1+\epsilon\pm\sqrt{\epsilon(2+\epsilon)},\qquad r_-r_+=1.
```

Indeed $`A+A^{-1}\preceq2(1+\epsilon)I`$, and the swapped inequality follows by inverting the original positive-definite order. Solve the scalar quadratic for each eigenvalue. In addition $`0\preceq B-A^{-1}\preceq2\epsilon I`$ controls the nonlinear score component. Both endpoint constants are attained by $`A=r_\pm I,\ B=A^{-1}`$, and the residual bound by $`A=I,B=(1+2\epsilon)I`$. No common eigenbasis was assumed. A single measured branch pair cannot imply this full matrix conclusion.

For locally unbiased stationary inference in the limiting experiment, the full-record information bound therefore guarantees covariance at least $`r_-\hbar I/(2T)`$ in source coordinates. The simple time average has covariance at most $`r_+\hbar I/(2T)`$. Multiplication on both sides by $`K^{1/2}`$ gives the corresponding potential bounds. These squeeze to the stated precision at saturation. The lower bound on estimator covariance and upper bound for this particular estimator have different quantifiers.

Conversely, without a rate budget, $`A=aI,B=a^{-1}I`$ allows arbitrarily small output variance as $`a\downarrow0`$ at diverging cost in dephasing. The geometry alone leaves this freedom even in the calibrated class. This explicitly locates the independent physical input in the comparison.

## Testability at exact saturation

For a stationary source over time $`T`$ the integrated field record converges to drift $`Ts`$ with covariance $`TC`$ by the independent-increment central limit theorem. Finite moments give the Lindeberg condition. The same computation on disjoint subintervals yields the Brownian record. The whole tick record has information $`T J+o(1)`$ for $`s`$ since each derivative with respect to $`s`$ supplies $`\sqrt h`$. By the score covariance inequality every locally unbiased estimate has covariance at least $`(\hbar/2T)1`$ at saturation. The time average attains this bound in the limit. A probe whose data are obtained by processing this common field and adding independent noise cannot do better since its score is a conditional expectation of the record score. This is where the single-field postulate enters. Biased estimators are not covered by that particular variance claim.

At saturation the potential time average therefore has covariance floor $`\hbar K/(2T)`$. To make the acceleration statement explicit in free space, average a unit component along $`e`$ with a spatial window $`w`$ normalized to integral one. Its optimal variance for estimating an arbitrary resolved field is


```math
\frac{2\pi\hbar G}{T}\int\frac{d^3 k}{(2\pi)^3}
|\widehat w(k)|^2\frac{(k\cdot e)^2}{|k|^2}.
```


This follows by differentiating the potential kernel, with the same projection if a cutoff is kept. For a radial window in the continuum it is $`2\pi\hbar G/(3T V_{\rm eff})`$ where $`V_{\rm eff}^{-1}=\int w^2`$. Thus the finite testability scale follows with a coefficient and a longitudinal projection. The three acceleration components are not independent white fields.

## Stochastic representation and limits of the implication

After removing the deterministic phase, the saturated unconditional map on the stationary configurations is exactly averaging a common random potential with integrated covariance $`\hbar K\,dt`$ for its Brownian increments. Indeed its phase difference has variance $`dt\,d^td/\hbar`$ and its characteristic function gives the required decay. The **accessible record** has half this covariance. Backaction and phase noise each supply half the dephasing at equality. Counting the whole effective noise as another independently available readout would change the model.

All free-space formulas can be read as quadratic forms on smooth smeared probes with finite Newton norm. The positive Fourier multiplier $`4\pi G/|k|^2`$ is locally integrable in three dimensions and smooth compact sources control the high frequencies. Spectral truncations converge on such probes by dominated convergence, and the Gaussian covariances on finite sets of probes are consistent. No pointwise potential noise variance is used.

Finally one can keep exactly the same free-fall mismatch and change the readout variance, for example by a Gaussian translation meter with $`C=c1`$ and $`J=c^{-1}1`$. The rate becomes $`(1/(8c)+c/(2\hbar^2))\|d\|^2`$. This illustrates why geometric mismatch alone cannot supply the stochastic premise. In this framework the two arguments are complementary. Saturation with the fixed Newton energy and work pairing entails the stated finite information and dephasing, while an arbitrary comparison need not saturate.

The accompanying rational examples check the square, the phase normalization, equality and strict excess, and a discrete Green identity.

## Context and sources

Diósi compares the two routes in arXiv:2111.04604. Tilloy and Diósi already obtain the Newton kernel by least decoherence in a continuous monitoring model, arXiv:1706.01856. I give a local statistical-experiment theorem with an exact excess identity, a converse calibration from the geometric lifetime, a precision bound and distinct record and dephasing noises.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2175) · [arXiv 2111.04604](https://arxiv.org/abs/2111.04604) · [arXiv 1706.01856](https://arxiv.org/abs/1706.01856)
