# Long-lifetime reduction for static configurations in the pointer rest frame

Define the preferred inertial frame by the fixed spatial labels of the noise pointers. All histories below are at rest there. A laboratory moving through those labels samples different spatial correlations. The constant separation exponent cannot be used for terrestrial rotation or orbital drift. For Ωt ≪ 1 the exponent Γ[t − (1−exp(−Ωt))/Ω] starts as ΓΩt²/2, giving the stated short-time estimates at Ω = 10⁻⁶ s⁻¹.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10410#issuecomment-8120666033) discusses the limitation and motivates this revision.

Consider a nonrelativistic laboratory frame. I give an existence example with one free **time** scale. It deliberately trades rapid localization for especially conservative experimental margins. The result concerns the lifetime in the question's stated-regime sense. It would fail an additional demand that every macroscopic pointer collapse in, say, a millisecond.

## 1. Dynamics

Use nuclear positions and masses, with fixed Cartesian rms widths $r_j$ supplied by the equilibrium material, including zero-point motion. Use the stipulated 5 pm for Ge. They are external material constants, never functions of a state conditioned on a distant measurement. For free composite objects keep their internal material resolution. Include electronic mass with the corresponding atom or neglect it at relative mass-ratio accuracy. Let $\mu(x)$ be the mass density convolved nucleus by nucleus with these Gaussians. Real Coulomb coordinates $F_a$ are the components of $\mu$ in the real Hilbert norm
$$
\|f\|_C^2={G\over\hbar}\int {4\pi\over k^2}|\hat f(k)|^2 {d^3k\over(2\pi)^3}.
$$
Use any real orthonormal basis. Thus $\sum_a (\Delta F_a)^2/2=\Gamma=E_{\rm DP}/\hbar$. Translation rotates the channels. For finite mass with positive widths the sum of squares is bounded. One can first take finite projections, then complete in this norm. For example the field creation coefficient from an $n$-pointer-particle sector has norm at most $\sqrt{(n+1)\|\sum F_a^2\|}$, sufficient for the finite-time vacuum Dyson construction in the interaction picture with free damping (iterated creations and annihilations have factorial time denominators). Equivalent Gaussian formulas below also directly define the averaged channel.

Attach independent zero-frequency vacuum pointers $[q_a,p_b]=i\delta_{ab}$, $b=(q+ip)/\sqrt 2$, and use
$$
H'=H+\hbar\sqrt{\Omega}\sum F_a p_a,\qquad L_a=\sqrt{2\Omega}\, b_a.
$$
Postulate the following **physical conditional state** $D$, initially the prepared state times pointer vacuum. There is no need for an observer.
$$
dD=(-i[H',D]/\hbar+\sum\mathcal D[L_a]D)dt+
\sum(L_aD+DL_a^\dagger-\ell_aD)dW_a,\qquad
dY_a=\ell_a dt+dW_a ,
$$
where $\ell_a={\rm tr}((L_a+L_a^\dagger)D)$, $\mathcal D[L]D=LDL^\dagger-\{L^\dagger L,D\}/2$, and the innovations are independent standard real Wiener processes. This is normalized vacuum homodyne filtering, equivalently the limit of successive vacuum interactions followed by output quadrature projections and Born updating. It preserves positivity and trace. The matter state is the pointer trace. The record is an internal stochastic variable.

The unconditioned pointer momenta are free damped input quadratures, unaffected by matter since the interaction commutes with them. They commute at all time pairs (the damping does not rotate quadratures). Consequently the *entire* averaged matter channel, including noncommuting matter Hamiltonian evolution, is random Hamiltonian evolution with potential $\hbar\sum F_a\xi_a(t)$ and independent real Gaussian OU processes
$$
C(t)=(\Omega/2)e^{-\Omega |t|},\qquad S(\omega)={\Omega^2\over\Omega^2+\omega^2}.
$$
This follows by conditioning the interaction-picture Dyson product on the joint spectral measure of the free momenta. It also works with intermediate matter operations. For separated noninteracting systems each trajectory of this **averaged representation** factors into local unitaries with shared noise. Thus unobserved reduction cannot signal. The physical conditioned evolution is different from following a random phase.

## 2. Selection and lifetime

Take stable, distinguishable mass configurations with negligible tunnelling. Exact expressions hold for a discrete frozen model. In a narrow packet approximation the relevant condition is that within-branch Coulomb differences and free spreading have negligible effect over the observation time. In branch $j$ the coherent pointer has mean $q=F_j(1-e^{-\Omega t})/\sqrt{\Omega}$. The output has deterministic drift $2F_j(1-e^{-\Omega t})$. Branch weights therefore obey ordinary Bayesian updating of a mixture of Gaussian records, with initial weights the Born weights. Against each wrong branch the log likelihood ratio has drift integral $\int|\Delta\ell|^2dt/2$ and variance twice this. It diverges in favor of the sampled branch almost surely. This proves single-outcome selection with the Born probabilities for any finite distinct set. Equal mass distributions are unresolved as expected.

Put $s=\Omega t$, $z=1-e^{-s}$. The negative log of the averaged coherence is the Gaussian phase variance divided by two,
$$
D_{\rm tot}={\Gamma\over\Omega}(s-z).
$$
The negative log of the classical output Bhattacharyya overlap is $\int|\Delta\ell|^2dt/8=(\Gamma/\Omega)(s-z-z^2/2)$. The difference is exactly the overlap exponent of the remaining pointers. At $\Gamma/\Omega\le 0.01$, the two unit-exponent times are in $[1/\Gamma,1/\Gamma+1.5/\Omega]$, so even the output criterion agrees with Penrose to within 1.5%. For faster cats the initial dephasing is quadratic, and the initial information grows cubically. These departures matter. The late coherence rate alone was already accessible from exponential noise [in the frozen analysis](https://arxiv.org/abs/2406.18494).

## 3. A heating bound insensitive to the excitation spectrum

Let $B=\hbar\|\sum F_a^2\|$ on the accessible configuration space. Start with independent matter and stationary vacuum noise. Write $V(t)=\hbar\sum\xi_a(t)\langle F_a\rangle_t$ in the random Hamiltonian representation. Gaussian integration by parts gives
$$
|\mathbb E V(t)|\le 2B\int_0^t C(t-u)du=B(1-e^{-\Omega t}).
$$
Indeed a response derivative is the expectation of a commutator of the propagated $F_a(t)$ with $F_a(u)$ times $\pm i$. Insert a purification and use Cauchy–Schwarz on the two lists of vectors for the two products. This truncation-independent estimate does not assume a thermal phonon population. For fixed $H$, the mean total energy changes by $-\Omega\mathbb E V(t)dt$, by the OU equation and unitary evolution. Integrating and subtracting the interaction energy gives
$$
\mathbb E[H(t)-H(0)]\le B\Omega t .
$$
Here $H(t)$ denotes the measured internal plus mechanical energy. The bound applies to a closed heating sample, or add a passive calorimeter to $H$ with noise on the test sample. An initially correlated stationary preparation can add an endpoint transient bounded in mean by $2B$. This estimates power supplied by the new noise, not heat from work by an external drive.

Use the 17 kg Cu stage and order 10 pW/kg residual in [Vinante and Ulbricht](https://arxiv.org/abs/2109.14980). Model low-energy solid copper by impenetrable cores at separation $a=10^{-10}$ m, substantially below its nearest-neighbor distance. Take $R=10^{-12}$ m as a **lower bound** on the measured rms widths, not the smearing prescription. This is a conservative effective solid model. For the $k$-th neighbor, disjoint radius-$a/2$ balls imply $d_k\ge a(k^{1/3}-1)/2$, hence $d_k\ge ak^{1/3}/4$ for $k\ge8$. Gaussian interactions are at most the point interaction. With $N\le17\,{\rm kg}/(62\,{\rm u})$ and atomic masses at most $65\,{\rm u}$ (bulk natural-mass model),
$$
{B\over M}\le G(65\,{\rm u})\left[{1\over\sqrt\pi R}+{7+6N^{2/3}\over a}\right]<1.31\,10^{-7}\ {\rm J\,kg^{-1}} .
$$
At $0<\Omega\le10^{-6}\ {\rm s}^{-1}$ this is below 0.132 pW/kg in supplied power. Even doubling the packing term leaves ample room. This includes possible low acoustic frequencies and reciprocal-lattice contributions. Using a hard core is only needed for this deliberately coarse operator norm estimate. An expectation bound on $\sum F^2$ along the evolution suffices by the same argument.

## 4. Other checks at that same bandwidth

* **Radiation.** In the conventional leading stationary weak-noise search calculation, a transition of energy $E$ samples $S(E/\hbar)$. Include the quantized radiation field in $H$. For a cold passive system even the entire white energy-weighted transition sum per mass from the ground state is bounded by $G\hbar/(4\sqrt\pi R^3)$: evaluate $\hbar\sum [F_a,[H,F_a]]/2$ in expectation and integrate $4\pi e^{-R^2 k^2}d^3k/(2\pi)^3$. Minimal coupling leaves this double commutator unchanged. At finite temperature use the thermal sum with upward minus downward fluxes and divide by $1-\exp(-E_{\min}/k_BT)$ for upward events. For keV energies this correction is negligible. Restricting to gains at least 1 keV thus costs an additional factor at most $(\hbar\Omega/{\rm keV})^2$. Even giving every such energy increment to counted photons, the estimate is below $10^{-28}$ events per ten tonne-years. This covers the [xenon band](https://arxiv.org/abs/2506.05507) and the much harder Ge search. It is a bound for spontaneous excitation, with no reservoir of preloaded keV transitions, in the laboratory rest frame. One may halve the energy threshold to allow recoil or thermal energy uncertainty with negligible effect. This is not an all-orders statement about driven sources.
* **Force.** For a prescribed translating test mass the leading force-noise quadratic form samples the same spectrum times the squared Fourier derivative of its smeared density. For a fixed body each frequency is bounded by the white prediction. Even along moving paths the variance of a filtered linear force is bounded by the white value by $S\le1$ and Parseval. For the Au/Pt proof masses use the improved white bound of 82 fm quoted in the [heating paper](https://arxiv.org/abs/2109.14980). In the independent nuclear term (spacing much larger than width) the ratio at even 1 pm is below $0.00056$ in power, before temporal suppression. Bulk density corrections in this regime are of relative order $(r/\text{spacing})^3$ times geometric constants. At pm widths they cannot bridge three orders of magnitude. There is still nonzero low-frequency momentum diffusion.
* **Interference.** For any two prescribed paths the visibility exponent is bounded by the white one by the same quadratic-form inequality. Positivity of the Coulomb cross term gives the upper bound $GM^2T/(\sqrt\pi\hbar R)$, less than $10^{-4}$ even at $10^6$ u for 100 s with a 1 pm lower bound on internal widths. This envelope comfortably covers [143–197 kDa sodium clusters](https://www.nature.com/articles/s41586-025-09917-9) with percent-scale visibility uncertainties. Much lighter individual atoms have correspondingly smaller effects.

All figures use angular frequencies. The common sufficient interval is deliberately small and does not estimate the largest possible cutoff. The law is frame dependent and predicts long transients, especially at the upper end of the permitted mass range for the lifetime approximation. In particular for $\Omega=10^{-6}$ the stated 1.5% regime requires lifetimes at least $10^8$ seconds. The operational assumption is that branch densities persist that long, or are ideal stationary alternatives. No claim about rapid physiological reduction or a relativistic theory follows.
