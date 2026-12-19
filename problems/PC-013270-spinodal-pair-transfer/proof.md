# A conserved pair contrast with explicit post-freeze-out attenuation

I give an existence answer for a specified baseline and response. The transfer coefficient can be measured in a transport calculation by tagging an injected harmonic. No single observed excess by itself establishes the equation of state.

## Matched event classes

Take a narrow centrality and orientation class and one emitting transverse annulus with outward flow. Fix $N$ net baryons in it, neglect antibaryons, and use full azimuth with cuts on rapidity and transverse momentum. Label the source azimuths $\theta_i$. On top of a uniform component put clumps of sizes $b_j$ with independent uniformly distributed centers and independent wrapped Gaussian displacements of angular variance parameter $w^2$. Total population, radial profiles, and one-particle distributions are fixed. Compare with the identical emitter without clumping, i.e. independent uniform positions. More generally a baseline can already have clumps, in which case take the difference of the pair signals.

For integer $k>0$ the expected cosine of the difference in azimuth times $k$ for a random ordered distinct pair is
$$C_k^{\rm source}=\frac{\sum_j b_j(b_j-1)}{N(N-1)}e^{-k^2 w^2}.$$
Only shared centers contribute. Counts may fluctuate by averaging the numerator and denominator with pair weights. The result does not rely on unconstrained Poisson baryon number. For a baseline with identical nonuniform independent singles one should subtract its product or use mixed events in the same orientation class. Correlated backgrounds require a matched dynamical control.

## A transport model that need not be dilute in collision count

At freeze-out emit the azimuth $\phi$ with conditional density proportional to $\exp[\kappa\cos(\phi-\theta)]$ at fixed transverse momentum, as for a radial Boltzmann boost with $\kappa=p_T\sinh\rho/T_f$. Its $k$th transfer is $a_k=I_k(\kappa)/I_0(\kappa)$, by the Fourier integral. Then evolve each tagged particle through independent angular diffusion of integrated diffusivity $D$, a Poisson number of deflections of mean $\nu$ with even one-kick angular law of Fourier coefficient $h_k$, and a complete isotropization probability $r$. These are a linear tracer transport model of scattering in a much larger unobserved medium. Each particle survives as an accepted measured proton with probability $p>0$ independently, including isospin randomization and efficiency. Retain the same response in the control. The resulting conditional first harmonic of order $k$ is
$$E[e^{ik\phi_{\rm out}}\mid\theta,\mathrm{accepted}]=B_k e^{ik\theta},\quad
B_k=(1-r)a_k e^{-k^2D-\nu(1-h_k)}.$$
This follows from convolution and the probability generating function of the collision count. More general independent isotropic decays multiply the transfer by their angular transform. A momentum window with varying coefficients requires averaging the complex single-particle coefficient over the accepted conditional spectrum before squaring for iid draws.

## Final observable and quantitative decision

For each event form $Q_k=\sum_{i=1}^M e^{ik\phi_i}$ from the $M$ accepted protons. Pool the numerators $|Q_k|^2-M$ and divide by the pooled $M(M-1)$. Subtract the identical statistic for the matched control. Its large-ensemble limit in this model is
$$\Delta_k=|B_k|^2 C_k^{\rm source}.$$
Both expected sums carry $p^2$ which cancels. The factorial subtraction eliminates self-pairs. Uniform singles give zero mixed-event mean. Even conditional on a fixed $M\ge2$ the accepted indices form a uniform subset so the same expectation holds. At fixed $M$ under the independent uniform null the variance per event is $1/[M(M-1)]$: distinct unordered pair cosines are uncorrelated including shared indices, with second moment $1/2$. For two independent equal-sized null ensembles of $E$ events the standard error of the difference is $\sqrt{2/[E M(M-1)]}$. For actual uncertainty use event-level fluctuations of numerator minus estimated ratio times denominator, retaining centrality bins.

For a nonzero test use $k=3$, $N=80$, eight groups of five with forty independent remaining baryons, $w=.15$, $\kappa=4$, $D=.015$, $\nu=3$, Gaussian kicks of width .2 and $r=.1$. The script computes the surviving contrast and null precision. These are illustrative inputs, not beam-energy calibration. The mechanism survives multiple collisions but vanishes at zero radial flow or complete isotropization. In a regime of known $B_k$, ratios of $\Delta_k/|B_k|^2$ at two harmonics give the clump width independently of the unknown pair fraction. This is an additional shape test.

For a correlated hadronic cascade inject a paired and an independently scrambled source with identical conserved quantities and matched smooth flow. Propagate both through freeze-out, decays, scattering and proton selection. Measure the change in distinct-pair harmonic and its covariance using paired events. Pair-dependent losses such as coalescence, common resonance parents, fluctuating triangular flow or global momentum conservation need this two-particle calibration. If the deviation from the predicted contrast after baseline subtraction is bounded by $e_k$, positivity is robust when $e_k<\Delta_k$. If the full response erases the relevant pair harmonic there is no such guarantee. This construction distinguishes the stated clumped and unclumped ensembles after explicit transport, without claiming a model-independent attribution to spinodal evolution.

## Independent null, multiplicity weighting and limits of the inference

For independent uniform phases write $X_e=|Q_k|^2-M_e=2\sum_{i<j}\cos k(\phi_i-\phi_j)$ and $D_e=M_e(M_e-1)$. Orthogonality gives $\operatorname{Var}(X_e\mid M_e)=4\binom{M_e}{2}/2=D_e$. Conditioning on the entire multiplicity sequence for independent events therefore gives exactly
$$
 \operatorname{Var}\left(\frac{\sum_e X_e}{\sum_e D_e}\,\middle|\,\{M_e\}\right)=\frac{1}{\sum_e D_e},
$$
when the denominator is positive and azimuths remain independent uniform after conditioning. For two independent samples add their two reciprocal denominators. With $M=32$ and a million events in each, the standard error is about $4.49\times10^{-5}$. The check enumerates all four-root phase assignments up to six particles. Their first and second circular moments vanish as in the continuous null, which suffices for all terms in $X_e^2$. These error bars do not apply to correlated control pairs.

Even a random common event plane can invalidate the interpretation. Take a uniform plane $\Psi$ and independent angles conditional on it with density $[1+2v\cos k(\phi-\Psi)]/(2\pi)$, $0\le v\le 1/2$. Singles are uniform after plane averaging, but the pair signal is $v^2$. For the calculated excess a change from zero to $v=\sqrt{\Delta_k}$ exactly mimics it. Thus ordinary mixing across unrelated planes can produce a false positive with no clumping. A shared random rotation of all final azimuths also leaves the pair signal unchanged even when the marginal first transfer averages to zero. This illustrates why a marginal one-particle response cannot replace a joint calibration.

[Randrup, Sec. III](https://arxiv.org/abs/nucl-th/0406031) already treats moving thermal clumps with transverse flow at different azimuths and compares two-proton correlations with mixed events. [The UrQMD comparison](https://arxiv.org/abs/2211.13200) finds only a small phase-transition imprint on momentum-space proton fluctuations. A proton count variance in a rapidity bin and the conditional azimuthal harmonic here are different projections. The added result is a harmonic-specific attenuation law and a conditional precision test in an independent tracer model. No calibrated cascade comparison with correlated backgrounds has been performed.
