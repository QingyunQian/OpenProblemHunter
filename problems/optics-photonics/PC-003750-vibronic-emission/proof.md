# A vibronic cavity fit and the ambiguity of excited-state relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## What the spectra establish

There is a quantitative fit in which the relative rates of $1'\to0'$ and $2'\to0'$ never change. In that fit their contribution to spectral redistribution is **zero**. The experimental fraction cannot be inferred from these spectra alone. In particular, comparing a field-weighted solution spectrum with a coupled spectrum does not isolate a change of branching ratios. Here is a fit to spectral intensities, followed by an exact reason for the ambiguity.

## Data and window

I use the public tables underlying [Ojambati et al., Fig. 1c and 3a](https://pmc.ncbi.nlm.nih.gov/articles/PMC6400948/), available from [Cambridge](https://api.repository.cam.ac.uk/server/api/core/bitstreams/8876b82f-c680-47f0-8223-4d715550535c/content). Their emission series used pulsed 590 nm excitation. The paper reports morphological changes of the gap, a dark-field shift from roughly 730 to 780 nm and an increase in brightness after about 20 s. Cavity detuning at each exposure was not independently specified by a simultaneous measurement in these tables.

The archive includes twelve traces at 0, 5, 15, 25, 55, 65, 70, 80, 90, 105, 120 and 150 seconds. I use the solution-filter control at all times, and start the coupled fit at 15 s, including the exposure just before the resolved doublet. The tabulated traces are offset for display. The 650 and 800 nm endpoints contain large excursions including negative intensities. I use 672–779 nm, taking every fifth tabulated wavelength (0.75 nm spacing), without baseline interpolation between traces. The solution emission is linearly interpolated onto this grid.

The solution absorption and emission maxima near the principal band are 646.65 and 667.6686 nm. As an energy estimate for the $0'\to1$ line, average the two photon energies and subtract the $1625\,{\rm cm^{-1}}$ quantum identified in the paper. This gives 1685.68 meV. The midpoint is an approximation to a zero-phonon energy, so I allow the line $X$ in the gap to lie in 1685–1715 meV, encompassing the paper's assignment near 730 nm. I hold the vibrational quantum fixed throughout.

## Open-system model

In the one-excitation description retain $|x\rangle=|e,0';0_{\rm ph}\rangle$ and $|c\rangle=|g,1;1_{\rm ph}\rangle$ coupled through a vibrational overlap included in $g$. Energies are relative to $|g,1;0_{\rm ph}\rangle$. The latter state relaxes to $|g,0;0_{\rm ph}\rangle$. The effective retarded propagator for emission into this channel is
$$
G(E)=(E-H)^{-1},\qquad
H=\begin{pmatrix}
C-i\kappa/2 & g\\ g & X-i\gamma/2
\end{pmatrix}.
$$
The widths include effective broadening. A Markov loss realization follows by coupling the two states to distinguishable sinks. This is a linear response approximation for the emission spectrum. The high-power photon counting experiment would require more excitation sectors. With incoherent preparation covariance $V$ integrated over an exposure, the detected spectral density per energy is proportional to $\kappa [G V G^\dagger]_{cc}$. This follows by Fourier transforming the decay after a preparation impulse and averaging its squared amplitude. For uncorrelated emission events, shifting the impulse time changes only a phase which cancels. The same expression holds for white stationary input over the spectral range.

Use $V_{cc}=1$, $V_{xx}=(u^2+v^2)/g^2$, and real $V_{cx}=u/g$. This is positive semidefinite. Physically the second reservoir describes incoherent broadband feeding of the metal mode, in addition to excitation of the molecular transition. A common excitation pathway can correlate them. The wavelength profile, apart from a positive scale and an additive display offset, is
$$
F(\lambda)=
\frac{(E-X+u)^2+(\gamma/2)^2+v^2}
{\lambda^2\left|(E-C+i\kappa/2)(E-X+i\gamma/2)-g^2\right|^2},
\qquad E=\frac{1239841.98}{\lambda}\ {\rm meV}
$$
for $\lambda$ in nm. The factor $\lambda^{-2}$ converts a density per energy into one per wavelength. The verifier also evaluates the matrix inverse directly for independent reservoirs.

The eigenvalues of $H$ are
$$
\frac{C+X}{2}-\frac{i(\kappa+\gamma)}4
\ \pm\sqrt{g^2+\frac{(C-X-i(\kappa-\gamma)/2)^2}{4}}.
$$
At zero detuning the real gap is $2\Re\sqrt{g^2-(\kappa-\gamma)^2/16}$. Maxima of the detected spectrum need not coincide with these real parts.

## Spectral test

I constrain $C$ to move monotonically red, fitting the first energy and nonnegative decrements. This is an inferred optical resonance, not a direct measurement of the dark-field peak. The initial value is in 1675–1705 meV. The fitted $g$ is allowed in 25–35 meV guided by the original peak fit. Widths are in meV. I compare three forms.

1. A solution-filter control $S_{\rm sol}(\lambda)/[(E-C)^2+(\kappa/2)^2]$ with $\kappa=130$ and an independently adjustable $C$ per trace. It is a Lorentzian control using the solution data, not a replication of the original near-field calculation.
2. A coupled response with a single common $u,v$ and $\kappa\in[60,130]$, $\gamma\in[30,110]$. The restriction on $\kappa$ selects a resolved-pole regime for the fitted parameters. It is a sensitivity choice.
3. Independent reservoirs, $u=0$, with a freely fitted nonnegative relative input amplitude $v$ per exposure and the same shared $X,g,\kappa,\gamma$. I repeat this fit allowing $\kappa$ up to 210.

For each parameter trial I eliminate the offset and nonnegative scale by linear least squares on alternating bins, weighting each trace by the reciprocal norm of its centered training data. I then predict the remaining bins with those same offsets and scales. The score is one minus held-out squared error divided by held-out variation about the training mean. This tests spectral interpolation. Adjacent bins are correlated and the score is not a prediction for a new cavity or a new detuning.

| model | $X$ | $g$ | $\kappa$ | $\gamma$ | real gap | mean held-out score, 15–150 s |
|---|---:|---:|---:|---:|---:|---:|
| solution filter | — | — |130| — | — |.775|
| common preparation |1688.62|35.00|130|54.26|58.87|.947|
| independent, variable input |1701.41|35.00|130|60.47|60.76|.967|
| same, wider loss interval |1698.19|29.31|170.59|41.66|0|.969|

The common preparation has $V_{xx}/V_{cc}=1.240$ and correlation .0611. Its ten fitted $C$ values are 1705, 1678, 1664, 1664, 1659, 1659, 1659, 1659, 1636 and 1636 meV to the nearest meV. This moves the resonance through the sideband and then red of it. At 55–90 s it resolves both maxima using unchanged preparation and relaxation. For comparison, the more flexible independent input fit captures the earlier split at 25 s. Selected maxima in nm follow, using prominence at least 1.8% of the profile range.

| time in s | data | common preparation | independent input, narrower loss range |
|---:|---|---|---|
|25|723.8, 750.8|723.8|720.1, 746.3|
|55|724.6, 753.1|726.1, 751.6|722.3, 750.8|
|65|726.1, 751.6|726.1, 751.6|723.1, 750.1|
|70|725.3, 754.6|726.8, 753.8|724.6, 753.8|
|80|725.3, 755.3|726.8, 753.8|725.3, 755.3|
|90|725.3, 756.1|726.8, 753.8|726.8|

The fit is approximate. Both restricted-width fits reach the upper bounds for $g,\kappa$. Neither describes all late structure, particularly the broad 150 s peak at 742.55 nm for which they predict a split. The filter describes the early unsplit curves well, with scores .968 and .973 at 0 and 5 s, but falls to .617 at 90 s. Allowing larger loss can remove the real pole gap while retaining similar spectra with two maxima. The data alone therefore do not tightly fix the damping parameters. The table is evidence for the sufficiency of a coupled sideband description over the resolved interval, not a unique pole reconstruction.

## Why branching rates are unidentifiable

Complete the model by adding hot states $|e,1'\rangle$ and $|e,2'\rangle$. A weak pulse deposits expected populations $p_1,p_2$. Each relaxes incoherently to the same bright state $|x\rangle$ at rate $r_j>0$. Integrating the influx gives
$$
\int_0^\infty \big(r_1 p_1 e^{-r_1 t}+r_2p_2 e^{-r_2t}\big)\,dt=p_1+p_2.
$$
Each arrival triggers the same optical propagator. Thus for every pair of positive rates the entire integrated molecular spectral term is unchanged, even in absolute units for fixed pump and collection. This applies directly to the independent-reservoir fits. For the correlated model the hot-state contribution can be confined to the independent $v^2$ term. The covariance can be decomposed into a rank-one shared preparation and that independent term. An altered relative allocation $p_1:p_2$ at fixed sum also cancels. A cascade with unit eventual arrival probability gives the same conclusion. The verifier checks representative ratios from .001 to 1000.

If other hot-state losses $\ell_j$ compete, the detected integrated molecular weight becomes proportional to $\sum_j p_j r_j/(r_j+\ell_j)$. Even for known $p_j$ a single sum generally leaves a continuum of rate pairs. With unknown pump coupling, a common change of that weight can also be absorbed into an input calibration. If distinct hot channels radiate before relaxing, the spectrum may carry additional information, but attribution then requires independently calibrated channel shapes and populations. The observations here do not force such an interpretation. An independently timed, state-selective measurement of the rise of the bright state would test the exponential influx above. It would probe precisely the part erased by time integration.

Consequently the observed red redistribution can arise from the coupled optical transfer at fixed relaxation, and zero is an admissible relaxation contribution. A measured nonzero fraction, or a definite ratio of $1'\to0'$ and $2'\to0'$ rates, cannot be assigned from this detuning series.
