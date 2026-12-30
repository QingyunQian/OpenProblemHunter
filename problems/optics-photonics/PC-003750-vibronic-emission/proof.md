# PC-3750 · Two preparation controls for the vibronic doublet and a conditional rate degeneracy

**Partial result.** The rate degeneracy assumes complete upstream relaxation with no upstream radiation. The common-preparation fit misses peak structure at 25, 105 and 150 s. Neither the strength of direct cavity feeding nor an experimental relaxation fraction has been established.

The revision adds molecular-only and uncoupled controls on the same wavelength split. Both can score well without reproducing the sequence of observed doublets.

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


## Common test

At 15–150 s use every second wavelength for training and the intervening wavelengths for testing. In all fits profile out one offset and a nonnegative scale per spectrum on the training set. Use the same decreasing cavity-center parametrization allowing zero steps. Neighboring wavelengths are correlated, so the test is interpolation within the measured spectra. Let \(A=E-C+i\kappa/2,\ B=E-X+i\gamma/2\).

* The earlier mixed model has score 0.94735. Its fitted C stays at 1658.63 meV from 70 to 105 s. It misses a second peak at 25, predicts one extra at 105 and misses the structure at 150. A stationary fitted C across these points is not a measurement of the tuning.
* Molecular injection with detection in the cavity gives \(|g|^2/(\lambda^2|AB-g^2|^2)\) by the off-diagonal resolvent. Its scale absorbs the constant numerator. The best of three starts reaches the upper X and g limits, 1715 and 35 meV. At 55, 65, 70, 80 and 90 s there is a single maximum between 727.55 and 728.30 nm. The mean score is 0.92992. The doublet in the original fit therefore depends on extra preparation freedom within this comparison.
* With g set to zero allow independent detected channels \(\lambda^{-2}(|A|^{-2}+b|B|^{-2})\), with the same center parametrization. At \(b=0.30034\) this reaches 0.92647. It misses the early 55 and 65 s doublets but does give two maxima at 70–90 s. Detection of both channels is an explicit alternative model.

## Rate identifiability

Suppose each prepared upper state j feeds the same bright propagator with rate \(r_j>0\) and no competing channel. Then the time-integrated feed is \(\int_0^\infty p_j r_j e^{-r_j t}dt=p_j\), so changing the rates alone contributes zero in this model. If emission competes with rate \(e_j\), the bright weight is instead \(p_j r_j/(r_j+e_j)\) and the radiated upstream weight is \(p_j e_j/(r_j+e_j)\). Even the integrated weights are invariant under common rescaling of both rates for that state if line shapes are held fixed. Neither upstream spectra nor independent feed strengths are fitted here. Widths of tens of meV imply time scales of tens of femtoseconds, which do not establish complete relaxation on the cited 0.3 ps scale for a different transition. Accordingly no unconditional zero contribution is inferred.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003750/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14248#issuecomment-8210787112) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e30754a66b53dc5c6c8492ff188be86bcc03e2a9/problems/optics-photonics/PC-003750-vibronic-emission) · [Sources and checks](README.md)


I thank [u9lyfish for independent checks and additional tests](https://github.com/OpenRSI-Foundation/physics-commons/issues/14248#issuecomment-8201472566), including blocked spectra and a gated measurement proposal. As the reviewer notes, the published text's 690 nm differs from the apparent solution peak near 668 nm. The cropped spectrum here begins above 672 nm and cannot resolve this difference.
