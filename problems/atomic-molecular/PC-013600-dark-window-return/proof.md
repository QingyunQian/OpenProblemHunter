# Two return kernels for chopped bosons and weakly illuminated fermionic NaK

The two null results probe different quantities. There is a coherent short-visit explanation of the **chopped** measurements in the literature. Applying it directly to a **continuous** box would miss the question of how the complex is removed. Below I derive the separate constraints, construct fits to the latter experiment and show an exact degeneracy. No unique microscopic lifetime or necessity for a particular new chemical channel follows.

## 1. What chopping measures

Consider first incoherent capture at a uniformly distributed phase with saturated removal in every bright part of a period. Let \(D\) be the bright duty, \(L=(1-D)/f\) the dark duration, \(X\ge0\) the time to return to trapped reactants absent removal, and \(d\) an independent dark removal rate. The fraction of captures recovered is exactly
\[
 u=(1-D){\mathbb E}\left[(1-X/L)_+e^{-dX}\right].
\]
Indeed a dark capture has a uniform remaining time on \([0,L]\). In this kinetic limit the normalized loss is \(1-u\). For \(d=0\) the function \(Lu/(1-D)\) is the integral of the return CDF up to \(L\). Its right derivative is that CDF, and convexity gives the sharp bound \(\mathbb E X\ge L[1-u/(1-D)]\), attained by a deterministic return. Also \(\Pr(X\le cL)\le ue^{dcL}/[(1-D)(1-c)]\) for \(0<c<1\). Thus a rare long-lived tail cannot by itself hide a large prompt component.

For exponential return of rate \(a\), set \(h=a+d\). Integration gives
\[
 u=(1-D)\frac a h\left[1-\frac{1-e^{-hL}}{hL}\right].
\]
At a fixed density profile with only two-body loss and cw surviving fraction \(w\), integrating the number equation gives \(N_{\rm mod}/N_{\rm cw}=1/[1-(1-w)u]\). This distinguishes the measured number change from a change in the rate.

Use the frequencies in [Gersema et al.](https://arxiv.org/pdf/2103.00510) Figs. 2–4. The last three columns are **conditional design thresholds** for at least 90% loss, not confidence limits from those figures. Time units are μs.

| species, kHz, \(D\) | \(L\) | visit mean | predicted \(u\), no dark loss | minimum mean at \(d=0\) | exponential minimum at \(d=0\) | required \(d\) at stated visit mean, per s |
|---|---:|---:|---:|---:|---:|---:|
| Na39K, 5, .50 | 100 | 6 | .470 | 80 | 215 | 657000 |
| Na39K, 5, .25 | 150 | 6 | .720 | 130 | 511 | 1077000 |
| Na87Rb, 1, .33 | 670 | 12.9 | .657 | 570 | 2015 | 440000 |
| Na87Rb, 1, .33 | 670 | 19 | .651 | 570 | 2015 | 299000 |

For Na39K at \(w=.2\) the predicted number gains are .603 and 1.358, far above the data near zero. The two NaRb entries use the experimental paper's input and the later Table I value respectively. At dark leakage below .005 W/cm², even a coefficient of 400 per second per W/cm² gives below 2 per second. The mechanical chopper is an additional control. Simply increasing absorption during an already saturated bright pulse cannot eliminate the predicted gains. The experimental authors' conservative lower estimates .35 ms and 1 ms are conditional on their rate model and their own gain limits.

There is a critical assumption here. With coherent quantum reflection one must sum **amplitudes** for repeated encounters. For example a stationary single return multiplier \(z\) including reflection and propagation gives the enhancement \(|1-z|^{-2}\) of the first-visit absorbed flux by the geometric series. This can compensate a reduced single-visit absorption. With chopping that scalar becomes a map between sidebands and the normalized signal need not even obey the kinetic bound \(1-u\le1\). [Jóźwiak and Karman](https://arxiv.org/pdf/2610.41075), Fig. 3(b,c), give explicit Floquet solutions at 0.5 and 0.3 μK for NaRb and bosonic NaK, including both NaK duties, with 19 and 6 μs round trips. Their low-energy van der Waals reflection and phase-dependent interference suffice to explain the bosonic observation. Their Fig. 3(d) is also a **modulated** calculation. It gives no stationary weak-light fit to Fig. 4(c) of Bause et al.

## 2. The stationary box tests a different transform

For homogeneous illumination let \(g=\gamma I\) and let \(G(t)\) be the independent probability of remaining in the apparatus to time \(t\). In the kinetic description the loss per capture is
\[
 p=1-\mathbb E[G(X)e^{-(g+d)X}].
\]
With walls and extra loss absent, \(p\ge .9\) requires \(\mathbb EX\ge\log(10)/g\) by Jensen, or \(9/g\) for exponential return. At .70 W/cm² and the benchmark coefficient 452 per second per W/cm² these are **7.28 and 28.45 ms**. For one 18 μs exponential visit the photon probability is only .00566. The numerator for photon removal in competing exponential hazards is the photon rate. The complementary numerator \(1/\tau\) gives return. This distinction is important when using the notation in Appendix C of [Bause et al.](https://arxiv.org/pdf/2103.00889).

The residence distribution matters even when its mean is known. To test the proposed p-wave recollisions take the field-free radial approximation in Appendix E. In their \(R_6,E_6\) units with \(E_6/k_B=11.4\) μK solve
\[
 w''+[\epsilon-2/x^2+1/x^6]w=0 .
\]
The inward unit-flux zero-energy seed is \(\sqrt{\pi x}H^{(1)}_{3/4}(1/(2x^2))/2\) up to phase. Match to incoming and outgoing unit-flux spherical Hankel waves. If the incoming amplitude is \(A\), transmission \(P=1/|A|^2\) is also the escape probability per visit by reciprocity. Take independent exponential short-range visits of mean \(\tau=18\) μs, no delay on reflection and phase randomization. Geometrically summing the Laplace transforms of these visits gives an exponential return of rate \(a(E)=P(E)/\tau\). The thermal energy density **conditional on capture** is proportional to
\[
 W(E)=e^{-E/k_BT}P(E)
\]
since the Maxwell square root cancels \(1/k\) in the incident partial rate. Thus the mean number of visits is \(\int e^{-E/k_BT}dE/\int W(E)dE\), and the required curve is
\[
 p(I)=1-\left\langle\int_0^\infty a(E)e^{-[a(E)+g+d]t}G(t)\,dt\right\rangle_W.
\]
An exponential evaluated at the mean visit count does not implement this average. The fast, high-energy transmitted pairs contribute disproportionately to recovery.

For ballistic loss I use the source's 60 μm radius and 75 μm height, uniform formation and independent Maxwell center-of-mass velocities of mass 126 u. Assume a falling, unconfined complex. For fixed velocity the vertical survival is the positive part of one minus the range of \(v_z s-g_\oplus s^2/2\), \(0\le s\le t\), divided by the height (i.e. \( [1-{\rm range}/H]_+\)). The horizontal factor is the normalized overlap of two disks separated by \(v_\perp t\), \(2[\arccos r-r\sqrt{1-r^2}]/\pi\), \(r=\min(1,v_\perp t/(2R))\). Average their product to obtain \(G(t)\). This first-exit calculation explicitly correlates the available irradiation time with the return time.

## 3. Check against the intensity scan

The verifier contains the ten plot centers and error-bar endpoints from Fig. 4(c) in the arXiv PDF (SHA-256 ced9f09cd53d7c0ef980b504511a21f1b4a14ce486a99c39cdf48277108bf74a). Reproduce by converting page 5 to SVG with pdftocairo, taking the vertical red segments in panel c in their native path coordinates. The logarithmic intensity ticks 1,10,100,1000 are at 158.423,181.700,204.973,228.251. Rate ticks 0,1,2 are at 23.500,53.961,84.422 in \(10^{-11}\ {\rm cm^3/s}\). Use the reported two-body fit bars after one-body removal, not raw decay slopes. Let \(b_i,\sigma_i\) be the measured coefficients and errors. Fit one common amplitude \(B=\sum b_ip_i/\sigma_i^2\,/\,\sum p_i^2/\sigma_i^2\). Report \(Q=\sum[(b_i-Bp_i)/\sigma_i]^2\) as a diagonal residual diagnostic. The plot spans .70 to 580 W/cm² although the body text describes up to 300. Halving the added intensities is checked separately.

| Model at representative 0.5 μK | weak loss | \(B\) | \(Q\) |
|---|---:|---:|---:|
| constant removal probability one | 1 | 1.66 | 7.56 |
| one statistical visit | .008 | 2.40 | 335.4 |
| exponential, 270 visits on average | .746 | 1.77 | 17.4 |
| energy-resolved returns, no wall exit | .346 | 1.84 | 128.0 |
| energy-resolved returns with exit | .449 | 1.84 | 86.0 |
| preceding row plus \(d=12000\ {\rm s}^{-1}\) | .928 | 1.70 | 6.03 |
| returns with exit, 40 times the optical coefficient | .930 | 1.69 | 6.54 |
| exponential, fitted 23.1 ms with exit | near saturation | 1.69 | 6.51 |

The thermal mean is 179 visits, about 3.2 ms, versus about 235 at \(E=k_BT\) in this integration and the paper's illustrative estimate 270. Even this millisecond mean leaves substantial recovery. A constant extra rate of \(1.17\times 10^4\ {\rm s}^{-1}\) minimizes the return-model cost. With \(12000\ {\rm s}^{-1}\) the weak prediction is 1.582 against \(1.585\pm.088\), rising to 1.699 at the top of the scan. For one statistical visit without recollisions the fitted extra rate rises to \(1.94\times10^5\ {\rm s}^{-1}\). The longer residence thus greatly lowers the required competing rate.

The original analysis gives a conditional 2.6 ms lower limit in the levitated geometry and 1.4 ms without levitation. My residence fits use a different first-exit model and a digitized scan. The free exponential fit has a shallow saturated side. A cost increase of 9 on its short side occurs near 5.29 ms. This is a sensitivity diagnostic, not a replacement confidence limit.

Halving added intensity gives costs 84.0 and 5.79 without and with the 12000 rate. Changing the residual intensity from .45 to .95 moves the unaugmented weak fraction from .409 to .484. For 0.3 and 1 μK the unaugmented costs are 41 and 162, with best extra rates about 5900 and 25500 per second. The radial flux, first-exit quadrature and thermal refinement checks are in the code. Raising the integration setting from 64 to 104 changes the .449 fraction by less than .00001. These are numerical checks, excluding uncertainty in the trap model. External-field changes to transmission, spatial correlations of intensity and wall encounters, and coherent phases are outside this kinetic fit.

Absolute normalization matters. The field-free p-wave capture estimate at 0.5 μK is 2.98 in the same units using \(6\pi\hbar P/(\mu k)\), compared with fitted scales near 1.7. Temperature, normalization and field dependence are therefore consequential. A very small optical coefficient around .21 also gives a low shape cost by leaving wall escape dominant, but demands \(B\simeq4.84\) and only 32% weak removal. It does not describe near-unit probability per capture. The shape alone cannot establish that normalization.

## 4. What additional loss would mean

With the residual box intensity \(I_b\) fixed and kill intensity \(I_k\) varied, the hazards depend on \(d+\gamma_b I_b+\gamma_k I_k\). There is an **exact invariance** \(d\mapsto d+\delta,\ \gamma_b\mapsto\gamma_b-\delta/I_b\) while both coefficients remain nonnegative. Even an arbitrarily precise kill scan at one background cannot break this degeneracy. A 40-fold increase of just the residual coefficient gives \(Q=6.04\). This need not be physically likely. It quantifies the ambiguity. At the nominal rates, within the specified incoherent model, an additional sink or a different return law is needed. Wall escape, modified complex residence, or excitation into unobserved states can all contribute. A unique spin mechanism, a universal visit-time multiplier and an unavoidable new chemical reaction are unsupported.

An independent change of background irradiance at fixed geometry and temperature tests the invariance. At very low light vary box height to isolate first exit, then measure the temperature dependence of the remaining loss. In the chopped case vary \(L\) and duty independently and test the convexity and derivative constraints in §1. Violation would directly falsify the uniform-phase kinetic interpretation even without measuring a complex lifetime.

[References and reproducibility](README.md)
