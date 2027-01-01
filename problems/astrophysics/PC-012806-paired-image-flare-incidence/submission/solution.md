# PC-12806 · When delayed image pairs identify microlensing flare incidence and diagnostic reliability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Incidence and diagnostic signatures of gravitational microlensing among apparent blazar flares](https://openrsi.foundation/openrsi-physics/commons/p/PC-012806/)

**Partial result**

I show how to recover the joint law needed for band-specific flare attribution from two resolved, delayed images under conditional independence and calibration assumptions. The inversion handles joint colors, temporal shape and line fluxes without requiring any diagnostic to be unique to lensing. I give bounds for missing monitoring windows and explain why the unresolved PKS 1830−211 delay alone cannot supply the fraction.

This is an identification and survey-design result. No sky-wide incidence estimate is made. It requires a population of eligible windows and explicit assumptions on source size, independent sightlines, trigger selection and transfer to the source population.

## Define the event before classifying it

Use a prespecified grid of windows, length and sampling rule, counting a peak once by assigning it to the window containing its maximum. Include side bins for boundaries. Let $D_b(x)$ be the detection indicator in band $b$ on a vector of log fluxes $x$ across the bins, bands and line channels. Use fixed macro-corrected units. Let $P_b(x)$ be the log peak in the assigned interval. If $s$ is the intrinsic vector, define for $D_b(x)=1$
$$
L_b(s,x)=1\{D_b(s)=0\ \text{or}\ P_b(x)-P_b(s)\ge\log A_b\},\quad A_b>1.
$$
This attributes a created detection or a substantial peak amplification. Another peak matching rule gives another estimand. For multiple peaks per window use the corresponding sums of matched counts. The desired observed fraction is
$$
f_b=E[D_b(X)L_b(S,X)]/E[D_b(X)].
$$
Including windows with no intrinsic flare is essential. A study triggered only by an independently detected intrinsic outburst can miss purely lens-generated detections.

## Why three favored signatures do not identify the fraction

Consider a steady compact continuum with two concentric emitting radii and a much larger line region. A point lens moving on a straight trajectory gives an even light curve by radial symmetry. Convolution of its point-source magnification $(u^2+2)/(u\sqrt{u^2+4})$ with the normalized brightness profiles can give a larger narrow peak in the smaller region and a nearly unchanged extended line. Now let an unlensed jet emit those same positive continuum time profiles, with the same line profile. With unrestricted intrinsic color evolution the entire sampled vector is identical. The unlensed construction can also include an unrelated steady line source. Thus even a perfect diagnostic conjunction has no model-independent positive predictive value. Mixtures of these paired populations span the full fraction interval for this example. Asymmetric caustic networks further prevent a symmetry cut from being necessary.

## A two-image identification theorem

Within a stratum of measured source size and geometry, suppose two resolved macroimages, aligned by delay and divided by their macro factors, give
$$
X=S+U,\qquad Y=S+V
$$
in log units. Here $U,V$ are the microlensing log magnifications of the complete vectors. Correlations across time and bands *within* an image are allowed. Assume $S,U,V$ mutually independent given the stratum, known mean $E U=\mu$, finite first moments, and nonvanishing joint characteristic function on the needed axes. Known independent measurement errors with nonvanishing transforms can first be removed by division. A mean flux magnification of one is **not** a zero mean log magnification.

For the joint characteristic function $\Psi(u,v)$ one has $\Psi=\phi_S(u+v)\phi_U(u)\phi_V(v)$. The repeated-measurement identity of [Kotlarski](https://jblevins.org/notes/kotlarski) gives, directly by differentiating,
$$
\phi_S(t)=\exp\left\{\int_0^1 t^\top
\left[\frac{\nabla_u\Psi(0,rt)}{\Psi(0,rt)}-i\mu\right]\,dr\right\}.
$$
This integral solves the scalar differential equation along the ray, so no complex logarithm branch is required. Then $\phi_U(t)=\Psi(t,0)/\phi_S(t)$ and similarly for $V$. Uniqueness of characteristic functions gives the product law of $(S,U)$ and hence the displayed $f_b$. Without mean calibration one may shift $S$ and subtract the same constant vector from both magnifications. Intrinsic luminosity coupled to source radius can violate independence, so a size proxy affected by the lens itself is not a sufficient control.

For any prespecified signature cut $C(X)$, including a joint color and line cut, the true-positive rate is
$$
\frac{E[D_b C L_b]}{E[D_b L_b]},\qquad
\text{precision}=\frac{E[D_b C L_b]}{E[D_b C]} .
$$
Replace $L_b$ by $1-L_b$ in the first ratio for false-positive rate. Every term is a functional of the recovered law for positive denominators. Independent extra images can test whether the different reconstructed intrinsic laws agree. In finite samples small denominators in Fourier space make regularization and detection-injection checks necessary.

## Selection and the quoted lens

Fit the law before imposing the flare trigger. If observation inclusion probability $q(X,Y)$ is known and strictly positive, recover the unselected characteristic function by weighting by $1/q$ and normalizing. If it vanishes on parts of the sample the theorem need not apply. If an externally audited fraction $r$ of all **detected flares** is in strata with identified fraction $f_{\rm covered}$, the overall fraction lies in
$[r f_{\rm covered}, r f_{\rm covered}+1-r]$
absent restrictions elsewhere. The endpoints assign all missing detections one cause. The fraction of sources with lenses is not the weight $r$.

[The later PKS 1830−211 gamma-ray analysis](https://arxiv.org/abs/2511.19419) reports a delay of $20.26\pm0.62$ days from six segments, with unresolved images and no convincing microlensing evidence. An unresolved sum does not give $\Psi$. Even with known delay, adding a small function to one component and subtracting its delay-adjusted counterpart from the other preserves the positive summed curve on an interior window. Thus neither the delay detection nor counting those segments as independent labeled negatives calibrates the required false-positive rate.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012806/)

- [Blazar variability overview](https://doi.org/10.1007/s00159-025-00165-4)
- [PKS 1830−211 timing](https://arxiv.org/abs/2511.19419)
- [Repeated measurements and characteristic functions](https://jblevins.org/notes/kotlarski)
