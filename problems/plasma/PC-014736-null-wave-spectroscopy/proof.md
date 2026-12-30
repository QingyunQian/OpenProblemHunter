# Which signatures of an oscillating null survive optically thin projection?

**Claim:** Partial result. This work quantifies height-resolved projected brightness and Doppler-centroid templates from the published spine time–distance cuts of Schiavo et al. (distinguishing trapped near-null \(P/2\) cavity oscillations near \(|z|\lesssim 0.5\text{–}0.65\) from outgoing period-\(P\) slow waves leaving the null in \(z=0.70\text{–}1.00\)), proves exact symmetry-forced Doppler zeros for the proper null, and formulates causal/energetic passivity inequalities for source discrimination. It remains a **partial result** because the non-uniqueness construction assumes an idealized lossless isometric converter with unobserved incoming channels, no explicit incoming MHD wave simulation is shown to reproduce these null patterns, and the causal/energetic discrimination tests are not evaluated quantitatively on the 3D null datacube.

## What to look for

Take the proper null and spine–fan perturbation in Schiavo et al. (S, equations 6–8 and Figs. 2, 7–13). Use their dimensionless units. The unperturbed field is \((x,y,-2z)\), density 1, pressure 0.005, and the perturbation is the curl of \(0.05\exp[-r^2/(2\cdot0.21^2)]\hat y\). An impulse produces repeated changes of sign of the central current. Distinguish the time between reversals from a full cycle \(P\). In particular, the late roots near 17.1, 20.5 and 24.2 give \(P\simeq7.1\), within S's quoted \(8.1\pm1.1\). Use the measured reversals in a particular event.

* **Waves leaving the null vs trapped cavity oscillations:** S's SPOD analysis (Figs. 7, 13–15 and Conclusions) cleanly separates two spatial regimes:
  1. **Waves leaving the null (period \(P\)):** Propagating slow magnetoacoustic waves of **period \(P\)** travel outward along both spine legs and in all fan directions (stronger near \(\pm x\) than \(\pm y\), SPOD modes 1–2, Figs. 7b, 7e, 13–15), accompanied by period-\(P\) fast waves outside \(|z|\approx 0.5\) (Fig. 7c) and a propagating **period-\(P\) Alfvén wave** along \(\pm y\) in the fan plane. After the fast transient (\(t\lesssim 10\)), seek outward slanted alternating bands of period \(P\) on both spine legs above the cavity (\(|z|>0.65\)) and expanding arcs in the fan. Fit arrival times to \(t_j+\int_0^s ds'/v_g(s')\) on each leg, allowing a common delay from the diffusion region. For a locally straight ray making angle \(\theta\) to the sightline, projected slope is \(v_g\sin\theta\). Outside equipartition the field-guided slow speed is approximately \(c_s=\sqrt{\gamma p/\rho}\), 0.0913 in the unperturbed plasma.
  2. **Trapped near-null cavity modes (period \(P/2\)):** S reports (Sec. III.2.1, Figs. 7c, 7f, 8 and Conclusions) that density and pressure depletions forming along the spine from \(t\ge 10\) onward create a trapped cavity bounded near \(|z|\approx 0.5\) supporting shorter-period **\(P/2\) standing/interfering waves** (SPOD modes 3–4) that decay rapidly outside \(|z|\approx 0.5\) (with analogous trapped \(P/2\) structure in the fan cavity). Thus a strong \(P/2\) brightness band is a **near-null cavity signature** (peaking around \(|z|\sim 0.35\text{–}0.45\)), whereas **waves actually leaving the null into \(|z|>0.65\) are dominated by the fundamental period \(P\)** (confirmed directly from Fig. 8 below).
* Along the selected fan directions near \(\pm y\), also seek the period-\(P\) Alfvén channel with little first-order emission modulation, transverse Doppler oscillation and, if the vortex is resolved across its width, opposite Doppler signs on its flanks. Its travel time scales with \(\int ds/v_A\) outside the coupling region. Unresolved opposite streams give extra line variance, potentially at twice the frequency. The field-aligned vorticity used in S measures a derivative of velocity; it does not determine the sign or magnitude of the line centroid, and there is no corresponding shear feature along the spine in this geometry.

## Image and spectrum, including zeros

For a thin, collisionally excited line with ionization equilibrium and fixed composition, set \(j=n_e^2G(T)\). A symmetric microscopic line gives exactly
\[
 I=\int j\,dl,\qquad V=I^{-1}\int j\,\mathbf n\cdot\mathbf v\,dl,\qquad
 W^2=\langle w_{\rm micro}^2+(\mathbf n\cdot\mathbf v-V)^2\rangle_j.
\]
Here \(\mathbf n\) points along positive measured velocity. Convolve the **numerator and denominator** separately for finite pixels. For zero background velocity the first variations are the emissivity-weighted averages of
\[
 (2-g)\rho'/\rho+g p'/p,\qquad \mathbf n\cdot\mathbf v',
 \quad g=d\log G/d\log T .
\]
An outgoing low-beta longitudinal traveling wave gives \(v_s'\simeq p'/(\rho c_s)\) for outward coordinate \(s\). The Doppler sign reverses on opposite legs, intensity has the same sign for equal compressions, and the adiabatic brightness coefficient is \(2+(\gamma-1)g\). A line with \(g=-3\) can therefore hide such a wave at \(\gamma=5/3\). A change in passband can invert the observed phase. A stationary foreground dilutes fractional intensity and centroid by the emitting fraction to first order.

There is a stronger prediction valid even beyond linear theory. The rotation \(R=\mathrm{diag}(-1,1,-1)\) preserves the equilibrium and vector potential above. For symmetric boundaries and the symmetry-preserving MHD solution, scalars are invariant and velocities rotate by \(R\). For **any** view in the \(xz\) plane, write a ray as \(y\hat y+b\hat e+l\mathbf n\) with \(\hat e\) in that plane perpendicular to \(\mathbf n\). The rotation sends \((b,l)\) to \((-b,-l)\). Thus \(I(y,-b)=I(y,b)\) and \(V(y,-b)=-V(y,b)\), so the entire projected \(y\) slit is Doppler-dark even for strong unresolved motions. The same result holds for reflection-symmetric PSFs and complete symmetric columns. Also, inversion combined with magnetic sign reversal leaves these data invariant (initial field odd in position). This gives even scalar images and opposite centroid signs at diametrically opposite pixels at **all** angles. Stratification, asymmetric obscuration or a different perturbation can break these selection rules.

## Numerical prediction from a published simulation

For reproducibility use S Fig. 8(a,b), positive spine, spanning **both** the near-null cavity region (\(z=0.20\text{–}0.65\)) and the exterior escaping-wave region above the cavity (\(z=0.70\text{–}1.00\)). These are time-dependent MHD data in a plot, not a 3D datacube. Decode red minus blue against the linear color bars, rejecting overplotted black trajectories. The pixel scales are 683 columns per 30 time units and about 152.5 rows per length unit. Evaluate \(j/j_0=\rho^{2-g}(p/0.005)^g\) for three power-law response templates (\(g=0,+1,-1\)). At each height fit an intercept, a secular linear term and both quadratures at periods \(P\) and \(P/2\) over \(t_{\rm start}\le t<29.83\) (last retained column 814).

### Height variation across the cavity boundary (\(z=0.20\) to \(1.00\), \(P=7.1\), \(t\ge 14\))

| height \(z\) | \(I_0\) (\(g=0\)): \(P\) | \(I_0\) (\(g=0\)): \(P/2\) | \(I_{+1}\) (\(g=+1\)): \(P\) | \(I_{+1}\) (\(g=+1\)): \(P/2\) | \(I_{-1}\) (\(g=-1\)): \(P\) | \(I_{-1}\) (\(g=-1\)): \(P/2\) | physical zone (cf. S Figs. 7–8) |
|---:|---:|---:|---:|---:|---:|---:|---|
| 0.20 | .0105 | .0531 | .0148 | .0957 | .0077 | .0257 | inner trapped \(P/2\) cavity |
| 0.30 | .0115 | .0709 | .0100 | .1231 | .0151 | .0357 | inner trapped \(P/2\) cavity |
| 0.40 | .0092 | .0792 | .0233 | .1332 | .0073 | .0412 | inner trapped \(P/2\) peak |
| 0.50 | .0141 | .0614 | .0262 | .1008 | .0071 | .0336 | cavity boundary (\(|z|\sim 0.5\)) |
| 0.55 | .0076 | .0576 | .0181 | .0947 | .0012 | .0315 | cavity boundary |
| 0.60 | .0317 | .0566 | .0541 | .0917 | .0149 | .0309 | transition (\(P\) rising) |
| 0.65 | .0542 | .0505 | .0895 | .0799 | .0275 | .0285 | crossover (\(P > P/2\)) |
| **0.70** | **.0696** | **.0369** | **.1114** | **.0569** | **.0385** | **.0218** | **exterior escaping slow wave** |
| **0.75** | **.0735** | **.0306** | **.1153** | **.0486** | **.0424** | **.0175** | **exterior escaping slow wave** |
| **0.80** | **.0732** | **.0333** | **.1108** | **.0524** | **.0446** | **.0192** | **exterior escaping slow wave** |
| **0.85** | **.0703** | **.0319** | **.1071** | **.0496** | **.0416** | **.0183** | **exterior escaping slow wave** |
| **0.90** | **.0724** | **.0315** | **.1110** | **.0484** | **.0419** | **.0184** | **exterior escaping slow wave** |
| **0.95** | **.0773** | **.0349** | **.1193** | **.0541** | **.0440** | **.0201** | **exterior escaping slow wave** |
| **1.00** | **.0798** | **.0390** | **.1238** | **.0599** | **.0453** | **.0229** | **exterior escaping slow wave** |

The spatial transition directly reflects S's physical decomposition (Figs. 7–8, Sec. III.2.1):
1. **Near-null trapped cavity (\(z=0.20\text{–}0.65\), step 0.025, \(t\ge 14\)):** Inside and adjacent to the density/pressure depletion boundary at \(|z|\approx 0.5\), the median amplitudes are **0.0141 (\(P\)) vs 0.0619 (\(P/2\))** for \(g=0\) (0.0198 vs 0.1086 for \(g=+1\); 0.0083 vs 0.0332 for \(g=-1\)). The strong \(P/2\) band peaks at \(z=0.40\) (0.0792) and corresponds to S's trapped/interfering \(P/2\) standing cavity modes (Figs. 7c, 7f) driven by the recurring depletions bounded near \(|z|\approx 0.5\). Its unwrapped phase slope gives an inflated apparent outward speed of 0.144 (phase RMS 0.105 rad; 0.116–0.149 across \(P=8.1\), pixel shifts \(\pm 1\), and \(t\ge 16\)), which reflects interference of cavity structure and moving depletions rather than a freely escaping slow wave.
2. **Exterior escaping-wave region (\(z=0.70\text{–}1.00\), step 0.025, \(t\ge 14\)):** Above \(z=0.65\) the hierarchy **reverses cleanly**. The trapped \(P/2\) amplitude drops by roughly a factor of two and stays at or below 0.039 across the entire band (median **0.0326** for \(g=0\), **0.0513** for \(g=+1\), **0.0185** for \(g=-1\)), while the **fundamental period-\(P\) amplitude rises to median 0.0733** for \(g=0\) (**0.1153** for \(g=+1\), **0.0432** for \(g=-1\)). Moreover, unlike the unstable fundamental inside the cavity, the **period-\(P\) phase in \(z=0.70\text{–}1.00\) propagates outward coherently at speed \(v_1 = 0.0833\)** (phase RMS 0.142 rad; \(0.0833\text{–}0.0835\) under \(\pm 1\) pixel shifts), closely matching the equilibrium slow magnetoacoustic speed \(c_s = 0.0913\) and identifying this **period-\(P\) band as the slow magnetoacoustic wave leaving the null** (matching S Figs. 7b, 7e and Conclusions item (ii)).

### Start-time and period sensitivity in the outer escaping zone (\(z=0.70\text{–}1.00\))

| fit (\(P\), \(t_{\rm start}\), pixel shift) | median \(I_0(P)\) | median \(I_0(P/2)\) | \(I_{+1}(P)\) / \(I_{+1}(P/2)\) | acoustic \(v(P)\) | outward \(v_1(I_0)\) (phase RMS) |
|---|---:|---:|---:|---:|---:|
| \(P=7.1,\ t\ge 14,\ \Delta=0\) | **.0733** | **.0326** | .1153 / .0513 | .00418 | .0833 (.142 rad) |
| \(P=7.1,\ t\ge 14,\ \Delta=\pm 1\) | .0732 | .0327 | .1134–.1151 / .0506–.0509 | .00414–.00417 | .0835 (.143–.145 rad) |
| \(P=8.1,\ t\ge 14,\ \Delta=0\) | .0856 | .0155 | .1339 / .0269 | .00483 | .0692 (.127 rad) |
| \(P=7.1,\ t\ge 15,\ \Delta=0\) | .0645 | .0181 | .1013 / .0303 | .00377 | .0783 (.105 rad) |
| \(P=7.1,\ t\ge 16,\ \Delta=0\) | .0585 | .0193 | .0859 / .0290 | .00321 | .0828 (.231 rad) |
| \(P=7.1,\ t\ge 17,\ \Delta=0\) | .0486 | .0304 | .0730 / .0492 | .00272 | .0889 (.209 rad) |
| \(P=7.1,\ t\ge 18,\ \Delta=0\) | .0384 | .0354 | .0588 / .0562 | .00226 | .0812 (.101 rad) |
| \(P=7.1,\ t\ge 20,\ \Delta=0\) | .0217 | .0277 | .0334 / .0430 | .00125 | .0694 (.586 rad) |

Because the oscillatory reconnection decays rapidly in time (S notes that pressure perturbations roughly halve each cycle) and the \(t\approx 5\) initial slow transient exits \(z=0.70\text{–}1.00\) near \(t\approx 14\text{–}16\), advancing \(t_{\rm start}\) monotonically reduces the fitted period-\(P\) amplitude (0.0733 at \(t\ge 14\) down to 0.0384 at \(t\ge 18\) and 0.0217 at \(t\ge 20\), where fewer than 1.4 cycles remain and the phase fit loses stability), while the period-\(P\) phase speed remains near \(0.078\text{–}0.089\) through \(t\ge 18\) and **\(I_0(P/2)\) stays at or below 0.036 (and \(\le 0.04\) everywhere in \(z=0.70\text{–}1.00\))** across all tested start times. Thus the escaping spine signature is the **period-\(P\) slow band**, whereas the prominent **\(P/2\) band is localized inside the near-null trapped cavity \(|z|\lesssim 0.65\)**.

### Finite-chord velocity and intensity projections (outer escaping \(P\) band vs inner cavity \(P/2\) band)

For a resolved one-leg view, we give two velocity closures: (i) the pure traveling acoustic relation yields median velocity amplitude **\(0.00418|\cos\theta|\)** for the outer escaping period-\(P\) wave (\(z=0.70\text{–}1.00\), \(t\ge 14\)) and \(0.00445|\cos\theta|\) for the inner cavity \(P/2\) oscillation (\(z=0.20\text{–}0.65\)); (ii) the straight-spine linear momentum equation \(i(2\pi q/P)\rho_0 u = -\partial_s \hat p\) (\(q=1\) for outer \(P\), \(q=2\) for inner \(P/2\)) integrated across a uniform-cross-section emitting cylinder of radius 0.05 along \(z = z_0 + \lambda\cdot 0.05\cot\theta\) (\(-1\le\lambda\le 1\)) gives:

| angle \(\theta\) | outer escaping \(P\) (\(z_0=0.85\)): \(I_0\) | outer \(v_{\rm mom}\) | outer \(\cos\Delta\phi\) | inner cavity \(P/2\) (\(z_0=0.425\)): \(I_0\) | inner \(v_{\rm mom}\) | inner \(\cos\Delta\phi\) |
|---:|---:|---:|---:|---:|---:|---:|
| 15° | .0357 | .00212 | .923 | .0255 | .00078 | .997 |
| 30° | .0596 | .00370 | .999 | .0612 | .00200 | .969 |
| 60° | .0686 | .00244 | .999 | .0740 | .00148 | .957 |
| 90° | .0703 | 0 | undefined | .0761 | 0 | undefined |

In the outer escaping band (\(z_0=0.85\)), the intensity and momentum-equation Doppler velocity are virtually perfectly in phase (\(\cos\Delta\phi = 0.999\) at \(30^\circ\text{–}60^\circ\)), consistent with a propagating outward slow wave. At small viewing angles, chord averaging across axial phase variations reduces the integrated amplitude even as \(|\cos\theta|\) increases. The opposite spine leg reverses the Doppler sign. These are forward predictions for specified response functions, aperture and linear velocity closures; pressure alone cannot give the full nonlinear velocity or thermal distribution on an arbitrary ray, and image quantization, overplots, broad passbands, unresolved strands and non-equilibrium ionization matter for absolute amplitudes.

## Discrimination and its limit (scope of partial result)

The above patterns locate a radiating region and test its orientation and clock, but do **not** by themselves identify the energy source. Kumar et al. show the relevant confounder: a passing fast front followed by outward slow waves on both open and fan structures. More generally, surround the null and conversion layer with a surface and decompose into incoming and outgoing characteristics on its regular exterior. For example along a slow ray \(a_\pm=(p'\pm\rho c_s v_s')/2\) have directed flux magnitudes \(a_\pm^2/(\rho c_s)\), obtained by multiplying the linear momentum and pressure equations by \(v_s'\) and \(p'/(\rho c_s^2)\), respectively. Include transverse magnetic and velocity fluctuations for Alfvén flux, oblique fast rays and unobserved directions in any balance.

1. Compare back-propagated launch times with independent sheet reversals (alternating jets or sheet orientations), and search the preceding incoming travel-time cones for a fast front or periodic driver. A missing precursor is informative only with an upper bound on its possible flux; reversals alone can be externally forced.
2. In a calibrated linear exterior let \(x,y\) denote flux-normalized incoming and outgoing histories, \(S\) the causal passive conversion operator with memory, and \(b\) known initial ringdown. A driven-only hypothesis predicts \(y=Sx+b\). For measurement operators \(H\) compare the outgoing data with the feasible set \(H(Sx+b)\) over incoming errors, hidden modes and calibration uncertainty; a residual outside that set rejects the driven-only hypothesis, and phase locking to independent reversals tests the oscillatory interpretation.
3. Without a calibrated conversion matrix, passivity still implies \(E_{\rm out}(\le T)\le E_{\rm in}(\le T)+U_{\rm initial}\) for all observed times \(T\) (including other pumps, boundary work and background-flow work on the right if allowed). A lower bound on outgoing energy exceeding this budget requires local power or an omitted pump, though an energy excess alone does not distinguish reconnection from other local pumps.
4. **Idealized non-uniqueness bound and explicit caveat:** With missing incoming channels, an **idealized lossless delayed isometric converter** emitting \(y(t)=Qx(t-\tau)\) onto an observed outgoing mode produces exterior outgoing traces identical to a local emitter with the same packet and zero input, preserving propagation, projection, harmonics and Doppler parity. **Limitation (why this submission is a partial result):** this non-uniqueness step relies on an idealized isometric converter — no explicit incoming MHD wave simulation at the Schiavo et al. 3D null has been constructed to reproduce these specific spine/fan harmonic and cavity patterns, and the quantitative causal/energetic discrimination tests (1–3) have not been evaluated on the full 3D MHD datacube of Schiavo et al. (which is not embedded in the published figures). Evaluating those tests on 3D MHD simulations of both internally triggered oscillatory reconnection and externally driven mode conversion remains open.
