# What the condensate density data certify

**Result.** For the measured equal-time density statistics, no frequency interval unconditionally requires an entangled *cross-horizon* pair. There is a finite-energy separable realization even of the entire positive definite density covariance, including a narrow correlation ridge. This conclusion concerns identification. It does not say that the realization is the state prepared in the experiment. Under frequency selection and the population assumptions of the experiment, two of the three spaced high-side tests in Fig. 6b of [Steinhauer](https://arxiv.org/pdf/1510.00621) remain positive after subtracting two plotted standard errors. These are different results for different sets of nuisance correlations. Even certifying output entanglement does not certify a vacuum input.

I quantify the ambiguity by computing the *least* occupation of unresolved counterpropagating modes needed by any model separable between the two sides, for the usual isolated packet statistics. This also gives a way to close the loophole.

## 1. What the apparatus measures

Use normalized packets on opposite sides, with target annihilators $a,b$ and opposite-wavevector companions $c,d$ respectively. Use orthogonal packets away from zero momentum, within the linear density approximation. Divide out the local Bogoliubov density factors. The complex Fourier amplitudes are
$$
 X=a+c^\dagger,\qquad Y=b+d^\dagger .
$$
This is the content of Eq. (1) and the three dropped terms immediately following it in the [experimental paper](https://arxiv.org/pdf/1510.00621). All first moments below have been removed. Write
$$
 s=\langle X^\dagger X\rangle=1+n_a+n_c+2\operatorname{Re}\langle ac\rangle,\quad
 t=\langle Y^\dagger Y\rangle,\quad C=|\langle XY\rangle|.
$$
The density factor multiplying the complex cross signal is $S_0=(U_H+V_H)(U_P+V_P)$ in that paper. In particular $s-1$ is an occupation estimate only under extra hypotheses. $[X,X^\dagger]=0$ even though $[a,a^\dagger]=1$. What matters is the unobserved conjugate data and how tightly they are constrained.

If the state is stationary and the packets are frequency resolved, the anomalous terms on a single side vanish unless the frequencies sum to zero. For opposite momenta in the same homogeneous fluid their sum contains twice the positive comoving frequency. The remote terms involving $c,d$ also average away when the corresponding sum or difference frequencies miss zero. This is the useful regime discussed by [Robertson, Michel and Parentani](https://arxiv.org/pdf/1705.06648), Sec. III, and in the [experimental response](https://arxiv.org/pdf/1609.09017). Here $s-1,t-1$ are upper bounds on $n_a,n_b$, even with ordinary incoherent excitations. Finite windows, a transient, or a phase-locked local drive need a quantitative leakage bound for this step. A fit of the background flow alone imposes no such bound on the state.

## 2. A sharp separable alternative

For the statistics $(s,t,C)$ and upper bounds $m_1,m_2$ on the two companion populations define
$$
 f(m)=(\sqrt{1+m}-\sqrt m)^2 .
$$
A state separable across $(a,c)|(b,d)$ exists **if and only if**
$$
 s\ge f(m_1),\qquad t\ge f(m_2),\qquad
 C^2\le[s-f(m_1)][t-f(m_2)].                                      \tag{1}
$$
This is a test of spatial separability. Violation alone need not single out $a,b$ among four modes.

**Necessity.** In a component of a separable mixture subtract the component means. For centered local occupations $x,m$, the magnitude of $\langle ac\rangle$ is at most the smaller of $\sqrt{x(1+m)}$ and $\sqrt{(1+x)m}$ by operator Cauchy–Schwarz. Thus the conditional density variance is at least $f(m)$. For $x\le m$ use $(\sqrt{1+m}-\sqrt{x})^2$, and for $x\ge m$ use $(\sqrt{1+x}-\sqrt m)^2$. Equality is attained at $x=m$. The function $f$ is decreasing and convex, so the mean conditional variance is at least $f(m_1)$ even with varying component temperatures, and likewise on side two. All cross correlation must come from component means. Classical Cauchy–Schwarz proves (1). The same argument holds for integral mixtures with finite moments.

**Sufficiency.** Independently prepare on each side a two-mode squeezed vacuum of the target with its own companion, with squeeze angle chosen for negative $\langle ac\rangle$, and local occupation $m_i=\sinh^2 r_i$. This gives density variance $e^{-2r_i}=f(m_i)$. Displace the targets alone by classical circular complex Gaussians $z_1,z_2$ of variances $s-f(m_1),t-f(m_2)$ with $\mathbb E z_1z_2=\langle XY\rangle$. Such variables exist precisely under (1), by correlating $z_2$ with the conjugate of $z_1$. This matches the data. The quantum resource used is *local* squeezing. A mixture solely of coherent states would instead require $s,t\ge1$ and $C^2\le(s-1)(t-1)$ and cannot explain an excess at equal calibrated powers. The distinction is material.

For the symmetric inference $s=t=1+n$, $m_1=m_2=m$, let $\delta=\max(C-n,0)$. The smallest common cap for a separable explanation is
$$
 m_*=\frac{\delta^2}{4(1-\delta)},\qquad 0\le\delta<1 .              \tag{2}
$$
This comes from inverting $f$. Every physical symmetric two-target inference satisfies $C^2\le n(n+1)$ and hence $\delta<1/2$ for finite $n$. Thus **less than 1/8 phonon per companion always suffices** to mimic these symmetric moments, including the ideal pure pair curve. The target occupations of the mimicking state differ from $n$. That is allowed because $n$ was extracted from the same density power. For large $n$ the mimicking target modes can be hot. Equation (2) is a companion cost, not a total energy bound.

**Multiple pixels and finite apertures.** For any finite set of independent commuting real density coordinates on the two sides, undo known local linear scaling and complete them locally to canonical coordinates. This is possible by extending each isotropic subspace to a symplectic basis, discarding redundant coordinates. For positive definite covariance $R$ in these coordinates, take independent local Gaussian packets of position variance $\epsilon<\lambda_{\min}(R)$ and momentum variance $1/(4\epsilon)$ with $[q,p]=i$. Classically displace their positions with covariance $R-\epsilon I$. This matches the *whole* measured block at once with a mixture of products. The argument includes subsequent Fourier windows, masks and projections on the diagonal band. Exact number constraints should be removed first or treated as limits up to observational error. The construction is for finite resolutions, and does not assign zero variance to an independent canonical coordinate. It applies to physical covariances compatible with the measured error region. Indefinite matrices produced by noise subtraction are not themselves states. In a finite linear lossless Bogoliubov evolution the initial covariance obtained by inverse propagation is positive and physical, so a specified background flow alone cannot exclude all such alternatives. One must constrain the inputs, the phases or the history. The construction is not a prediction of a stationary thermal bath.

## 3. What is positive in the published extraction?

Use the signs in the [paper, Figs. 5 and 6](https://arxiv.org/pdf/1510.00621). Let $D=-S_0^2\Delta$ denote the plotted excess, i.e. squared density cross amplitude less the scaled population product under that extraction. This definition uses the plotted ordinate, with the density factor included just once. In particular the inferred exterior population is used for the partner as well. Treating the three spaced vertical half bars in panel b as the assigned errors gives the following readings.

| $k_P\xi$ (approx.) | $10^3 D$ | $10^3$ half bar | ratio | $10^3(D-2\,\mathrm{bar})$ |
|---:|---:|---:|---:|---:|
|1.50|2.535|2.124|1.19|−1.712|
|3.00|2.708|1.243|2.18|0.222|
|4.49|2.255|0.988|2.28|0.279|

These are vector-figure readings, not independent reprocessing of individual shots. The script uses the bar endpoints in native, upward-positive coordinates (page 18). In b the $x$ coordinates 3334.69 and 4400.97 denote 0 and 6, the $y$ coordinates 1660.82 and 2084.39 denote 0 and 0.004. The vertical scale in a is 0 to 0.01 at 287.16 to 2243.05. Plotting precision does not set experimental precision.

If these are Gaussian standard errors with fixed calibration, for **only** three fixed one-sided comparisons a Bonferroni 95% cutoff is 2.128 standard errors, irrespective of correlations. The last two clear that illustrative cutoff, the first does not. This gives no simultaneous significance over a searched spectrum, no new independent confidence level for the experiment and no exclusion of a common fit or subtraction error. Even additive downward systematics of 0.00023 and 0.00028 respectively would remove the two-bar margins. Subtracting a homogeneous noise floor, determining the structure factors and their imaging gains (including the paper's 2.2 and 2.3 corrections), fitting the ridge direction and choosing windows are shared operations. A joint analysis would apply the same operations to resampled **whole images** with varied calibrations, retaining covariance between inferred powers and cross amplitude. The spectral widths debated by [Leonhardt](https://arxiv.org/pdf/1609.03803) and [Steinhauer](https://arxiv.org/pdf/1609.09017) are not automatically new independent sampling errors. Near the turning point one must apply the witness to the same normalized packets, folding the frequency and wave-number responses into both powers and the cross integral. A missing population point past the peak is not a measured zero.

For scale, in a near $k_P\xi=3$ the signal $A=S_0^2 C^2$ is about 0.00326 and the dashed $B=S_0^2 n^2$ about 0.000561. These knots on different curves have **nearby**, not identical abscissae (about 0.024 apart). Use b directly for the subtraction. For a matched packet with these nominal values, no companion leakage and exterior occupation $n$, the witness tolerates an interior/exterior ratio below $A/B\simeq5.81$. The physical symmetric condition $C^2\le n(n+1)$ would require $S_0\ge(A-B)/\sqrt B\simeq0.114$. Equation (2) gives $m_*=0.00516,0.00120,0.000289$ at illustrative $S_0=0.25,0.5,1$. These are sensitivity points, not three estimates of the density factor. At the first two nominal wavenumbers the script explicitly constructs physical four-mode covariances matching both powers and the complex correlation at each factor, and checks the uncertainty principle before and after transposition of the interior. Separability follows from the construction. No extrapolation of the dashed line to the third point is used.

## 4. From data to a pair witness

For calibrated intervals let $C_L$ be a lower bound on the magnitude of the normalized cross signal, $N_a,N_b$ upper bounds on the two target occupations and $L$ an upper bound on the magnitude of
$\langle a d^\dagger+c^\dagger b+c^\dagger d^\dagger\rangle$
including any additional cross leakage. Then a sufficient robust test is
$$
 C_L>L+\sqrt{N_aN_b}.                                              \tag{3}
$$
Indeed any separable target state obeys $|\langle ab\rangle|^2\le n_a n_b$ by applying classical Cauchy–Schwarz to the component means and using the nonnegative within-component occupations. Use a joint confidence region or simultaneous bounds. Violation of (3)'s strict inequality leaves the test inconclusive.

For example, with independent companion limits but no stationarity, the operator norm on the state (or a purification) gives $\sqrt{1+n_a}\le\sqrt{s}+\sqrt{m_1}$ from $a^\dagger=X^\dagger-c$. Use upper $s$ and analogously $t$. The three nuisance terms have total magnitude at most
$$
 \sqrt{N_a m_2}+\sqrt{m_1 N_b}
 +\min\{\sqrt{m_1(1+m_2)},\sqrt{m_2(1+m_1)}\}.
$$
This loose test targets $a,b$ directly. The sharper (1) concerns the entire sides. Measure frequency-resolved opposite branches, repeat with controlled time displacements or a phase-sensitive quadrature, and bound the cross-window kernel on the actual flow. This would test stationarity and local anomalous terms rather than assuming their absence.

## 5. Spontaneous versus stimulated

Even if the last two samples pass a validated (3), a vacuum input is a stronger claim. For a canonical two-port amplifier
$a=\sqrt{1+g}\,u+e^{i\theta}\sqrt g\,v^\dagger$
and $b$ with $u,v$ interchanged, thermal inputs of equal occupation $n_0$ give
$$
 n=n_0+(2n_0+1)g,\qquad |\langle ab\rangle|=(2n_0+1)\sqrt{g(1+g)} .
$$
At $n_0=0.05,g=0.5$ these are 0.600 and 0.953, entangled with nonzero seeding. A fixed coherent seed disappears on centering but contributes to total input occupation. Random classical seeds do not in general disappear. Classical waves can make a density ridge. Pure coherent-state mixtures at the **output** cannot violate the correctly calibrated target witness. A quantum amplifier acting on classical inputs has a commutator term and can violate it.

For known **target** moments the least centered input sum over *all* inverse two-port gains and phases is
$$
 \sqrt{(1+n_a+n_b)^2-4|\langle ab\rangle|^2}-1 .
$$
Indeed the inverse gives the sum plus one as $(1+n_a+n_b)\cosh(2r)-2|\langle ab\rangle|\sinh(2r)$ at the minimizing phase. Set $\tanh(2r)=2|\langle ab\rangle|/(1+n_a+n_b)$. Zero means vacuum is possible for the minimizing transformation, up to displacements. To certify vacuum for a given process one needs zero reconstructed **total** input populations with the independently calibrated scattering transformation, or correspondingly tight upper limits. Extra ports and loss require their own constraints. This inversion cannot be run on a cross density and a duplicated estimate of one population without further assumptions.

Thus the high-side excess is conditional evidence in the stationary, matched, equal-population reduction. There is no model-independent subset certifying nonseparable targets from those equal-time data, much less an exclusively vacuum seed. The [later stationarity study](https://arxiv.org/pdf/1910.09363) concerns a different protocol. Additional temporal data can restrict the nuisance class, but cannot be silently inserted as measurements of the individual packets in Fig. 6.
