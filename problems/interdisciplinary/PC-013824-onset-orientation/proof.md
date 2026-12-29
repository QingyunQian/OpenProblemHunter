# How orientation changes flatten the onset law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Result.** The proposed mechanism is quantitatively sufficient. In the forward experiment below, rotations of order 26 degrees give the observed joint radiation exponent. There is no unique attribution from this exponent. I exhibit a statistically different process with exactly the same single-ray radiation law and give a way to distinguish these processes with station groups. This is an angular-response calculation for a specified synthetic population. No Japanese waveforms were refit.

## Mechanism

Write $s,n$ for the catalogue slip unit vector and unit normal, $s\cdot n=0$, and $r$ for the unit ray. The signed normalized double-couple amplitude is
$$
 p=r^\top M r=2(r\cdot s)(r\cdot n),\qquad M=sn^\top+ns^\top.
$$
Predict with $R=|p|$. For the first tenth of a second replace $M$ by $UMU^\top$, one rotation per earthquake about a uniform axis by angle $\theta$. Write $a$ for the resulting signed pattern. In the absence of noise, the onset slope scales with $|a|$. At small rotation vector $\omega$,
$$
 a=p+\omega\cdot g+O(|\omega|^2),\quad
 g=2[(r\cdot n)s\times r+(r\cdot s)n\times r].
$$
At an ordinary node one of the two dot products vanishes but the angular derivative need not. At a lobe maximum $g=0$. This fills the weak rays preferentially. At the intersection of two nodal planes even the first-order filling vanishes. Replacing the pattern by a constant floor misses this distinction. The calculation uses exact rotations.

For any fixed ray the same $a$ is obtained by using $U^\top r$ in the catalogue pattern. Drawing a new rotation on every ray instead of every event therefore preserves the entire one-record law conditional on geometry and nuisance amplitudes, even after a local signal cut. It breaks the dependence across receivers. Neither a slope based on one-record moments nor a one-record histogram can by itself distinguish those mechanisms. Shared fitted event effects need not behave identically and are tested numerically.

## Reproduction of the measurement

[Ide and Yoshida](https://link.springer.com/article/10.1186/s40623-025-02357-9), Eqs. (2), (4)–(6), Sections 2.1–2.2 and 3.2–3.3, specify the observable, cuts and comparison. Their joint analysis has 26,673 records, 1,807 events, 778 stations and $c=0.463$. The following choices describe the synthetic design and distinguish it from the actual catalogue.

1. Use 778 sites on the first 778 positions of a $28\times28$ square grid of spacing 20 km, with independent uniform jitters up to 5 km per coordinate. Place 1,807 events uniformly in the interior square $[26,494]^2$ km, depth uniform from 1 to 30 km. Check that the nearest site is within 50 km and the largest azimuthal gap among the 110 nearest sites is below 180 degrees, hence also for the whole network. Independently retain potential picks among these sites with probability 0.227 before the instrument cuts. We model pick availability, not JMA analysts. Straight rays at 6 km/s give $T$ and $r$. Use $0.1<\log_{10}T<1.3$ (which also satisfies $T<25$ s) and $R\ge0.1$ from the **original** mechanism.
2. The base mechanisms are Haar distributed. A separate mixture uses random strike, near-vertical strike-slip or inclined thrusts with equal probabilities, dips $80^\circ$ or $40^\circ$ plus uniform deviations within $9^\circ$, and rakes $0^\circ$ or $90^\circ$ with Gaussian SD $12^\circ$. These bracket geometry sensitivity. They are not a fitted focal-mechanism distribution.
3. Generate vertical acceleration directly, equivalently difference its cumulative velocity sampled at 100 Hz. Use $t_i=i/100$, $i=0,\ldots,9$ from the exact pick. Let $h_i=t_i\sin(2\pi f t_i+\phi)$ for independent uniform $f$ from 9 to 25 Hz and uniform phase. Divide by $\sum t_i|h_i|/\sum t_i^2$ to give unit absolute slope. Multiply by
$$
 0.022\,G\,(T/5)^{-2.8}\,10^{0.372E+0.22S+0.345Z}\,a
$$
in slope units of $\mathrm{m\,s^{-3}}$. $E,S,Z$ are independent standard normals per event, station and record respectively. $G=1$ unless varied. This is an effective vertical response with projection and site amplification absorbed into the path and station model. Its travel exponent and scale are illustrative of Fig. 3. The independent choices of amplitude scatter and availability were adjusted in pilots for the order of the retained count and dispersions. No independent prediction of these nuisance parameters is claimed.
4. Add independent normal acceleration noise with SD $\sigma=10^{-5.65+0.32Z'}$ in SI units. Use a one-second independent noise estimate $\sigma_{\rm pre}=\sigma\sqrt{\chi^2_{99}/99}$. Keep $\sigma_{\rm pre}\le10^{-5}$ and the SD of the ten signed samples (divisor ten) at least $\sqrt{10}\sigma_{\rm pre}$. The square root in the paper is material. Fit $B=\sum_i t_i|\ddot u_i|/\sum_i t_i^2$.
5. Subtract an interpolated travel curve from $\log_{10} B$ using median values in 0.04-wide bins of $\log_{10}T$. Regress the residual on a constant, $\log_{10}R$, event and station terms. Add $1.38^2\sum E_{\mathrm{fit}}^2+1.97^2\sum S_{\mathrm{fit}}^2$ to the sum of squared residuals (a fixed damping convention, varied below). Do not penalize slope or intercept. Solve the sparse joint normal equations. We use no ABIC retuning. The simple fit omits the two sets of effects.

## Results and independent tests

For the same realizations within each of ten fresh catalogues, the following are averages. SD is the across-catalogue SD of the **joint** estimate, not an error bar on the published data.

| Rotation | Records | Simple | Joint | SD | Residual SD (dex) |
|---:|---:|---:|---:|---:|---:|
| 0° | 28,329 | 0.763 | 0.864 | 0.005 | 0.320 |
| 15° | 27,102 | 0.641 | 0.724 | 0.011 | 0.373 |
| 20° | 26,780 | 0.539 | 0.605 | 0.011 | 0.391 |
| 23° | 26,619 | 0.475 | 0.531 | 0.010 | 0.400 |
| 25° | 26,530 | 0.433 | 0.484 | 0.009 | 0.405 |
| 27° | 26,449 | 0.393 | 0.439 | 0.009 | 0.409 |
| 30° | 26,336 | 0.332 | 0.370 | 0.010 | 0.415 |
| 40° | 26,043 | 0.152 | 0.169 | 0.009 | 0.426 |

Interpolating the joint coefficient gives $25.93^\circ$. Freeze it at $26^\circ$ and generate **eight further catalogues**. The joint mean is 0.455 with SD 0.012 and range 0.442–0.476. Mean record count is 26,448. The raw travel-adjusted, residual, event and site SDs are 0.551, 0.406, 0.280 and 0.165 dex. The published counterparts are 0.559, 0.399, 0.279 and 0.172. The simple mean slope, **0.408**, is below the published 0.500 and even the order of the two slopes differs. This rules out treating these simulations as a fit to *all* summaries. Correlations among amplitudes, geometry and selection in the real catalogue are not established here.

In the six-catalogue dip/rake mixture the joint estimates at 20, 25 and 30 degrees are 0.599, 0.479 and 0.364. Limiting rotation to **slip alone**, with angle $\pm26^\circ$ about $n$, gives 0.622 in the eight new base catalogues. With both vectors rotated at 25 degrees, multiplying the signal by 0.4 or 3 changes the joint slope to 0.414 or 0.568. Removing the signal cut alone gives 0.663, and removing that cut at zero rotation gives 0.942. Changing the event/site penalties to squared pairs (0.65, 1.15) or (2.2, 2.9) gives 0.490 or 0.476 at 25 degrees. Thus signal selection assists flattening in this model, but fails by itself at the base scale. The angular calibration is conditional on that scale.

## A falsifiable distinction

Split stations for each event randomly into halves. Sum $\operatorname{sign}(p)g\,e_{ij}$ within each half, where $e_{ij}$ is the joint log residual. Concatenate these three-vectors across all earthquakes to obtain two vectors $V_1,V_2$. Use their normalized dot product. This targets the *orientation* of the pattern perturbation. At first order away from nodes the residual due to rotation is proportional to $g^\top\omega/p$, giving a positive-semidefinite matrix times the same rotation in each half before regression. The sign-weighted score avoids another near-node division. Finite rotations, nuisance fits and cuts are included in the synthetic test.

At 26 degrees the event model and the independent-ray model have joint slopes **0.455 and 0.454**, but mean scores **0.373 and −0.019**. The score ranges are disjoint over the eight fresh catalogues. The underlying radiation polarity flips on about 12% of retained rays in either model. Those are noiseless pattern signs. An observed-polarity test would require its own pick and polarity errors. Path correlations or errors of the common catalogue tensor can also produce coherent scores. The score is a test between the specified rivals, not a unique identifier of rupture complexity.

The measured exponent therefore needs neither a literal square-root radiation law nor a unique source mechanism. Misalignment at the onset can produce it, in concert with the specified cuts. Determining the actual share due to rupture rotation would require the event-wise angular information and independent constraints on focal mechanism and propagation errors.
