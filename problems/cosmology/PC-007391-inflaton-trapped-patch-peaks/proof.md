# PC-7391 · Fixed-box refinement separates the bulk peak from a moving boundary population

**Partial result.** This is a numerical resolution test in the reconstructed model. I withdraw the continuum no-peaks theorem and the claim of an uncalibrated prediction. It remains open whether all subsidiary peaks in the reference simulation have this origin.

The reviewer requested a fixed-volume test against Section VI. The new driver matches both initial field and velocity coefficients and separates conditional modes from maxima of the full histogram.

## Comparison to the published convergence statement

Section VI of [arXiv:2604.03628](https://arxiv.org/pdf/2604.03628) states that “increasing the resolution Npts does not affect the location of the peaks.” The Fig. 8 caption describes variation of both point count and comoving box size. A change in N alone specifies neither the spacing nor the modes held fixed in that comparison. The earlier Check 7 also changed both and did not isolate this issue.

Here take case 0 below with L=1.25, seed 8, cutoff 60, second-order stencil and final scale factor 977.66. Generate all integer modes with \(0<|2\pi n/L|\le60\), strictly below the coarsest Nyquist. The generator visits positive frequencies then the wrapped negatives in the same order among retained modes, skipping out-of-band indices before drawing. Conjugates are filled by symmetry. Using continuum frequency \(|k|\) in **both** initial amplitudes and velocities removes the prior mesh dependence of the dispersion in the initialization. The raw coefficients scale with the inverse FFT normalization \(N^3\). [refine.txt](refine.txt) includes spot checks of the normalized coefficients. Evolution keeps the discrete stencil.

Label sites with final field above 2.6848 as trapped. Among the others let n count trapped axial neighbours. The table uses modes of conditional field histograms with bin width 0.0005, and unconditional volume fractions in parentheses.

|N per side|bulk n=0|n=1|n=2|n=3|
|---|---|---|---|---|
|32|2.62025|2.62725 (0.10114)|2.63175 (0.07108)|2.63575 (0.04312)|
|64|2.61925|2.63575 (0.04830)|2.64225 (0.03359)|2.64675 (0.02425)|
|128|2.62025|2.64675 (0.02363)|2.65325 (0.01654)|2.65775 (0.01258)|

The n=1 peak moves by 0.011 on the final doubling while the dominant bulk peak returns to its first bin. Conversely the peak near 2.636 can be populated by different classes as resolution changes. The full histogram at 128 also has a local maximum at 2.63675. Tracking locations without the neighbor label therefore need not track the same population. This provides a possible reconciliation, not a determination of the cause in the authors' runs. The test uses a single seed and a separate solver. It does not address all initialization or finite-volume systematics.

A smooth initial density need not give a monotone density under a smooth flow. Even the identity map preserves any smooth bump away from a distinguished point. A local separatrix asymptotic cannot exclude such a bump. The earlier wall-thinning argument is a scaling hypothesis. The Crofton closure fixes its time shift from the observed bulk peak, so its outputs are only predicted lags relative to that peak. Neither argument is used for the direct refinement result.

### 1.1 Exact Four-Stage Large-NG Potential (`arXiv:2604.03628`, Sec. IV.B)

In Caravano, Franciolini, and Renaux-Petel (`arXiv:2410.23942`, `arXiv:2506.11795`, `arXiv:2604.03628`), the inflationary potential $V(\phi)$ is reverse-engineered (in reduced Planck units $M_{\mathrm{Pl}} = 1$) from a smooth piecewise-constant Hubble second slow-roll parameter $\eta_H(N) \equiv -\ddot{H}/(2H\dot{H}) = \epsilon - \frac{1}{2}\frac{d\ln\epsilon}{dN}$ via
$$
\frac{d\ln\epsilon}{dN} = 2\big(\epsilon - \eta_H(N)\big), \qquad
\frac{d\phi}{dN} = -\sqrt{2\epsilon}, \qquad
\frac{d\ln V}{dN} = -\frac{2\epsilon\big(3 - \eta_H(N)\big)}{3 - \epsilon},
$$
with the exact Klein–Gordon slope identity
$$
\frac{V'(\phi)}{V(\phi)} = -\frac{d\phi}{dN}\frac{3 - \eta_H(N)}{3 - \epsilon}.
$$
For the strongly non-Gaussian (`Large-NG`, USR–CR–SR) family in Table I and Sec. IV.B of `arXiv:2604.03628`, $\eta_H(N)$ undergoes three smooth $\tanh$ transitions of width $\delta N = 0.20$ connecting $\eta_{H,\mathrm{I}} = 0 \to \eta_{H,\mathrm{II}} = 8 \to \eta_{H,\mathrm{III}} = -5 \to \eta_{H,\mathrm{IV}} = 0$:
$$
\eta_H(N) = \frac{\eta_{\mathrm{II}}}{2}\left[1 + \tanh\!\left(\frac{N}{\delta N}\right)\right]
+ \frac{\eta_{\mathrm{III}} - \eta_{\mathrm{II}}}{2}\left[1 + \tanh\!\left(\frac{N - \Delta N}{\delta N}\right)\right]
- \frac{\eta_{\mathrm{III}}}{2}\left[1 + \tanh\!\left(\frac{N - (\Delta N + 1)}{\delta N}\right)\right],
$$
where $\Delta N = 0.86 + 0.088\log_{10}\mathcal{P}_{\zeta,\mathrm{tree}}^{\max}$, CMB anchor $\phi(N_{\mathrm{CMB}}=-7) = 3.5$, $d\phi/dN|_{N_{\mathrm{CMB}}} = -0.11313708$, $V(N_{\mathrm{CMB}}) = 3.176748\times 10^{-9}$ (fitted to the publicly released Zenodo benchmark data `doi:10.5281/zenodo.19387301` to $\mathrm{RMS}(\eta_H) = 8.2\times 10^{-5}$ and $\max|\Delta\phi| = 9.2\times 10^{-5}$ across $N\in[-7, 5]$).

For the primary benchmark $\mathcal{P}_{\zeta,\mathrm{tree}}^{\max} = 1$ (Case `-0`, $\Delta N = 0.86$) and the secondary benchmark $\mathcal{P}_{\zeta,\mathrm{tree}}^{\max} = 0.1$ (Case `-1`, $\Delta N = 0.772$), direct evaluation and exact Mukhanov–Sasaki integration give:
- **Local maximum (potential barrier):** $\phi_{\max} = 2.684832$, $V''(\phi_{\max})/H^2 = -30.74$, tachyonic Lyapunov exponent
  $$
  \frac{\lambda_+}{H} = -\frac{3}{2} + \sqrt{\frac{9}{4} - \frac{V''(\phi_{\max})}{H^2}} = 4.2439.
  $$
- **Local minimum (trapping well):** $\phi_{\min} = 2.700067$, $V''(\phi_{\min})/H^2 = +18.76$, underdamped oscillation frequency $\omega_{\min}/H = \sqrt{V''/H^2 - 9/4} = 4.0635$, full oscillation period $T_{\mathrm{osc}} = 2\pi H/\omega_{\min} = 1.5462$ $e$-folds.
- **Well-to-barrier field gap:** $\Delta\phi_{\mathrm{well}} \equiv \phi_{\min} - \phi_{\max} = 0.015235$.
- **Stage-IV slow-roll attractor ($\phi < 2.670$, $V''/H^2 \approx 0$):** constant velocity $|v_{\mathrm{SR}}| = |d\phi/dN|_{\mathrm{IV}} = 0.01809$ (Case `-0`, Zenodo value $0.01812$) and $0.03663$ (Case `-1`, Zenodo value $0.03640$).
- **Linear curvature spectrum peak (Mukhanov–Sasaki):** $\mathcal{P}_{\zeta,\mathrm{tree}}^{\max} = 0.9928$ at $k/k_{\mathrm{ref}} = 4.403$ (Case `-0`) and $0.0978$ at $k/k_{\mathrm{ref}} = 4.403$ (Case `-1`), reproducing the reference benchmark values ($0.988$ at $k/k_{\mathrm{ref}} = 4.37$).

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007391/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14334#issuecomment-8211914344) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4725df7d758a34517479e02a859a7c5314bd3228/problems/cosmology/PC-007391-inflaton-trapped-patch-peaks) · [Sources and checks](README.md)
