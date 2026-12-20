# A look-elsewhere-controlled separation certificate and matched-null catalogue calibration for gravitational-wave microlensing

## Scope and open physical problem (partial result)

This note presents a **partial / methodological result** for PC-11762: a generic look-elsewhere-controlled geometric separation test (with a Gaussian sufficient condition and a separate simple-pair power calculation) together with a finite-sample matched-null catalogue rank calibration that remains valid under non-Gaussian noise and glitch artefacts.

We state explicitly what remains **open**:
- This submission does **not** establish the full Einstein Telescope (ET) physical and signal-to-noise conditions across realistic **precessing, eccentric, higher-mode** binary waveforms and **embedded (macro-lensed)** lens environments.
- In particular, computing the worst-case post-fit waveform distance $\eta$ across full precessing/eccentric/higher-mode template banks (where orbital eccentricity and spin precession can strongly mimic wave-optics modulations; cf. Mishra & Ganguly, [arXiv:2512.02943](https://arxiv.org/abs/2512.02943)) and deriving an empirically justified ET fractional error budget $\epsilon$ (covering waveform systematics, detector calibration uncertainty, and coherent glitches) remain open.
- To illustrate concretely how the abstract certificate formula $\rho \ge (q + z_{\beta/M})/(\eta - \epsilon)$ evaluates on actual wave-optics numbers, we include in the final section and in `check.py` a **simplified non-precessing, circular, dominant-mode 2PN inspiral-only benchmark** using the ET-D sensitivity curve (Hild et al., [arXiv:1012.0908](https://arxiv.org/abs/1012.0908)) and the exact point-mass wave-optics amplification factor $F(w)$ (Takahashi & Nakamura, [arXiv:astro-ph/0305055](https://arxiv.org/abs/astro-ph/0305055)). This benchmark is explicitly an upper-bound illustration on $\eta$ (fitting precession, eccentricity, and higher modes can only decrease $\eta$ and raise the required SNR), not a solution to the full ET physical parameter-space problem.

## Physical setup and residual waveform distance

Work in the detector network observing band with live noise cross-spectral density matrix $S(f)$ and real inner product
$$(a, b) = 4\operatorname{Re}\int a(f)^\dagger S(f)^{-1} b(f)\, df$$
on independent channels. In a finite frequency representation, whiten so that any unit-norm noise projection has unit variance. A gravitational lens acts by the **same scalar** amplification factor $F(f)$ on both source polarizations prior to detector antenna response (including Earth rotation and inter-detector delays). In a full physical analysis, precession, eccentricity, higher harmonics, orientation, coalescence time, luminosity distance, and phase must be fitted on both hypotheses, with allowed calibration errors, waveform discrepancies, and coherent glitch families encoded either in the hypothesis sets or as norm radii. A null-stream veto alone does not reject coherent waveform mismodelling.

For an isolated point-mass lens of redshifted mass $M_{Lz} = M_L(1+z_L)$ and dimensionless source position $y$, let $w = 8\pi G M_{Lz} f / c^3$ and dimensionless Fermat delay $T(\mathbf{x}) = |\mathbf{x}-\mathbf{y}|^2/2 - \ln|\mathbf{x}|$; in the thin-screen wave-optics approximation, $F(w) = \frac{w}{2\pi i}\int e^{iwT(\mathbf{x})}\, d^2x$ evaluates analytically to (Takahashi & Nakamura, [arXiv:astro-ph/0305055](https://arxiv.org/abs/astro-ph/0305055), Eq. (17))
$$F(w) = \exp\!\left[\frac{\pi w}{4} + i\frac{w}{2}\!\left(\ln\frac{w}{2} - 2\phi_m(y)\right)\right]\Gamma\!\left(1 - \frac{i}{2}w\right){}_1F_1\!\left(\frac{i}{2}w, 1; \frac{i}{2}w y^2\right),$$
where $\phi_m(y) = (x_m - y)^2/2 - \ln x_m$ and $x_m = (y + \sqrt{y^2+4})/2$. For an embedded lens in a local macro patch, the quadratic term becomes $\mathbf{x}^T A \mathbf{x}/2 - \mathbf{y}^T\mathbf{x}$ with convergence/shear Jacobian $A$ and a mass-weighted sum of logarithms, compared against the smooth macro screen for a substructure claim. Time windowing is applied **after** propagation.

For a lensed signal $Fh$, define the post-fit network residual distance to the admissible unlensed family $\mathcal{H}_0$ by
$$d = \inf_{h_0 \in \mathcal{H}_0}\|Fh - h_0\|, \qquad d = \rho\,\eta,$$
where $\rho = \|Fh\|$ is the lensed network SNR. When a positive overall amplitude and global phase are freely fitted, $\eta = \sqrt{1 - \mathrm{FF}^2}$ in terms of the maximum normalized match (fitting factor) $\mathrm{FF}$; otherwise use the unnormalized distance $d/\rho$. At low $w$, a nearly constant filter is absorbed into distance and coalescence time/phase. For an interference pair with time delay $D$ and relative amplitude $b$, projecting out a single complex multiple of the primary gives residual norm
$$|b|\,\|h\|\sqrt{1 - \left|\langle e^{2\pi i f D}\rangle_{|h|^2/S}\right|^2},$$
and fitting additional intrinsic parameters can only decrease this distance. Hence even multiple interference fringes do not automatically guarantee separability, and at an exact intersection of admissible lensed and unlensed families no test can separate them under common noise.

## Computable look-elsewhere-controlled separation certificate

Cover the admissible unlensed signal set by $M$ closed balls $B(u_j, r_j)$ and the lensed region of interest by $K$ closed balls $B(v_i, s_i)$, with radii combining waveform-derivative mesh bounds and model/calibration error radii so that every continuous waveform between grid points lies inside its covering ball. For pairs with $D_{ij} = \|v_i - u_j\| > 0$, define unit directions $e_{ij} = (v_i - u_j)/D_{ij}$ and the minimax test statistic
$$T(x) = \max_{1 \le i \le K}\,\min_{1 \le j \le M}\bigl[(x - u_j, e_{ij}) - r_j\bigr].$$
Drop alternatives touching a null center or flag them as uncertifiable.

Let $z_p = \Phi^{-1}(1 - p)$ be the upper-tail standard normal quantile. Across $L$ trials with whitened Gaussian noise (evaluated over **all** searched windows prior to data-dependent trigger selection, using a predetermined or noise-independent bank), set threshold $q = z_{\alpha/(LK)}$.

- **Family false-alarm bound:** under any true null mean $\mu_0$ covered by some ball $B(u_{j^*}, r_{j^*})$, every $i$ satisfies $(\mu_0 - u_{j^*}, e_{ij^*}) \le r_{j^*}$, so $\min_j [(x - u_j, e_{ij}) - r_j] \le (n, e_{ij^*})$ where $(n, e_{ij^*}) \sim \mathcal{N}(0, 1)$. A union bound over the $K$ alternatives and $L$ trials gives familywise false-alarm probability $\le \alpha$ without requiring independence across bank points or trials.
- **Sufficient detection condition:** for any lensed mean $\mu_1 \in B(v_{i^*}, s_{i^*})$, $( \mu_1 - u_j, e_{i^* j} ) - r_j \ge D_{i^* j} - r_j - s_{i^*}$ for all $j$. A union bound over the $M$ null balls guarantees miss probability $\le \beta$ whenever
  $$\min_{1 \le j \le M}(D_{i^* j} - r_j - s_{i^*}) \ge q + z_{\beta/M}.$$
- **Sufficient SNR condition:** writing minimum center separation as $\rho\eta$ and maximum combined error radius ($r_j + s_i$) as $\rho\epsilon$, the sufficient condition requires
  $$\eta > \epsilon \qquad\text{and}\qquad \rho \ge \frac{q + z_{\beta/M}}{\eta - \epsilon}.$$
  If $\eta\le\epsilon$ the displayed sufficient condition fails. Even the pair realizing the minimum center distance need not realize the maximum combined radius. Overlap of a particular pair of covers also says nothing decisive about the actual families. Take singleton means $0$ and $0.015\rho$ on a whitened line with radii $0.01\rho$ each. The balls overlap at every positive SNR, yet the most powerful level-$\alpha$ test has power $\Phi(0.015\rho-z_\alpha)\to1$. If the **admissible families** share a mean under the same noise law, power there cannot exceed size. These are distinct statements.

### A sharper certificate using directional supports

For prespecified nonempty compact convex covers $U_j,V_i$ (including convex hulls in a finite sampled space), choose any fixed unit $e_{ij}$ and use $(x,e_{ij})-h_{U_j}(e_{ij})$ in the same max-min statistic, where $h_U(e)=\max_{u\in U}(u,e)$. The null mean term is again nonpositive for its covering $j$. For an alternative in $V_i$ the mean term is at least $-h_{V_i}(-e_{ij})-h_{U_j}(e_{ij})$. Thus the same two union bounds apply with this gap replacing the ball margin. If the covers are disjoint the best gap equals their distance. For closest points $u_*,v_*$ take $e=(v_*-u_*)/\|v_*-u_*\|$. Differentiating squared distance along every feasible segment at the minimum gives $(u-u_*,e)\le0$ and $(v-v_*,e)\ge0$, proving attainment. No direction beats this by Cauchy–Schwarz applied to the closest pair. This recovers the singleton separation above and can exploit thin waveform sets even when spherical outer bounds overlap. Intersection of outer convex hulls again only defeats this positive-margin argument. Directions must be selected independently of the test noise.

## Non-Gaussian matched-null catalogue calibration

Freeze the complete analysis pipeline and score $T$ (including vetoes, source selection, bank adaptation, and all lens families). Generate $B$ independent synthetic null catalogues matching the observing conditions, astrophysical foregrounds, search selection, waveform uncertainty, and non-Gaussian glitch statistics, and record the catalogue maximum score $\max T_b$ for each $b = 1, \ldots, B$. For an observed candidate score $t$, define
$$p_{\mathrm{cat}}(t) = \frac{1 + \#\{b : \max T_b \ge t\}}{B + 1}.$$
Under joint exchangeability with the all-null observed catalogue, the observed maximum has super-uniform rank (accounting conservatively for ties), controlling the catalogue familywise false-positive rate rigorously at finite $B$. For uncertain nuisance populations, take the supremum of valid $p$-values over the allowed laws (with a uniform interpolation bound if evaluated on a finite grid). Strong control in mixed catalogues additionally requires unchanged null statistics in the presence of added signals, or separate eventwise valid tests with multiplicity correction. Arbitrary unmodelled glitches can mimic any lensed mean exactly, precluding unconditional unique identification.

For population inference, estimate detection efficiency $e_i$ via independent lensed injections through the same frozen pipeline integrated over lens and source parameters. For independent trials with per-trial false-positive probability $b_i$, efficiency $e_i$, and lensing probability $f_i$, the detection probability is $(1 - f_i)b_i + f_i e_i$; fit the resulting count or marked-event likelihood incorporating calibration uncertainty rather than treating catalogue $p$-values as posterior probabilities. Converting detection counts to lens abundance additionally requires an optical-depth model and selection function.

## Simplified ET-D wave-optics benchmark (illustrative only)

To illustrate how the certificate formula $\rho \ge (q + z_{\beta/M})/(\eta - \epsilon)$ evaluates on concrete wave-optics mismatches—while keeping the full precessing/eccentric/higher-mode ET study explicitly open—`check.py` implements a self-contained simplified benchmark:

- **Sensitivity curve:** 57 log-log interpolation knots extracted directly from the official ET-D total strain ASD table (Hild et al., [arXiv:1012.0908](https://arxiv.org/abs/1012.0908) / ET-0000A-18, public Bilby mirror `ET_D_asd.txt`), verified against the full 3000-point curve on $[2, 2500]\text{ Hz}$ to $\le 1.3\%$ max ($0.53\%$ RMS) in ASD and $\le 0.4\%$ relative error in $\eta$.
- **Lensing amplification $F(w)$:** exact point-mass wave-optics $F(w)$ of [arXiv:astro-ph/0305055](https://arxiv.org/abs/astro-ph/0305055) Eq. (17), evaluated via the transformed Kummer ODE $v'' + v'/t + (2w + 2i + t^2)v = 0$ for $v(t) = e^{-it^2/2}{}_1F_1(iw/2, 1; it^2)$, cross-checked inside `check.py` against the direct Kummer power series ($< 10^{-12}$ at $w \in \{0.5, 2, 5\}$) and the geometric-optics limit ($4.08\times 10^{-5}$ at $w = 200$).
- **Simplified unlensed template:** non-spinning circular 2PN stationary-phase (TaylorF2) inspiral waveform (Buonanno et al., [arXiv:0907.0700](https://arxiv.org/abs/0907.0700), Sec. III.B) on $f \in [5\text{ Hz}, f_{\mathrm{ISCO}}]$, maximizing the ET-D noise-weighted match analytically over overall amplitude and $\phi_c$, via zero-padded FFT + local refinement over $t_c$, and via multi-start Nelder–Mead optimization over redshifted chirp mass $\mathcal{M}_z$ and symmetric mass ratio $\nu \in [0.05, 0.25]$.
- **Illustrative certificate parameters:** $L = 10^4$, $K = 200$, $M = 400$, $\alpha = 0.01$, $\beta = 0.1$ ($q = 5.7307$, $q + z_{\beta/M} = 9.2115$), comparing ideal $\epsilon = 0$ and an assumed illustrative fractional error radius $\epsilon = 0.02$.

| $M_{\mathrm{tot},z}$ ($M_\odot$) | $f_{\mathrm{ISCO}}$ (Hz) | $M_{Lz}$ ($M_\odot$) | $y$ | $w$ range | $\mathrm{FF}$ | $\eta = \sqrt{1-\mathrm{FF}^2}$ | $\rho_{\min}(\epsilon=0)$ | $\rho_{\min}(\epsilon=0.02)$ |
|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 60 | 73.3 | 10 | 2.0 | $[0.01, 0.09]$ | 0.99989 | 0.01501 | 613.69 | uncertifiable ($\eta \le 0.02$) |
| 60 | 73.3 | 30 | 1.5 | $[0.02, 0.27]$ | 0.99921 | 0.03970 | 232.01 | 467.52 |
| 60 | 73.3 | 100 | 1.0 | $[0.06, 0.91]$ | 0.99545 | 0.09528 | 96.68 | 122.36 |
| 60 | 73.3 | 100 | 0.3 | $[0.06, 0.91]$ | 0.99006 | 0.14065 | 65.49 | 76.35 |
| 60 | 73.3 | 300 | 1.0 | $[0.19, 2.72]$ | 0.98542 | 0.17016 | 54.14 | 61.35 |
| 60 | 73.3 | 300 | 0.5 | $[0.19, 2.72]$ | 0.98484 | 0.17344 | 53.11 | 60.03 |
| 60 | 73.3 | 1000 | 1.0 | $[0.62, 9.07]$ | 0.95736 | 0.28890 | 31.88 | 34.26 |
| 30 | 146.6 | 100 | 1.0 | $[0.06, 1.81]$ | 0.99471 | 0.10275 | 89.65 | 111.32 |
| 30 | 146.6 | 300 | 0.5 | $[0.19, 5.44]$ | 0.96893 | 0.24732 | 37.25 | 40.52 |
| 30 | 146.6 | 1000 | 0.5 | $[0.62, 18.14]$ | 0.93760 | 0.34773 | 26.49 | 28.11 |

**Caveat:** These numbers strictly illustrate the methodological formula in a simplified non-precessing circular 2PN inspiral-only subspace. Fitting spin precession, orbital eccentricity, higher harmonics, merger-ringdown, and macro-lens shear/convergence—and replacing the assumed $\epsilon = 0.02$ with a justified ET waveform and calibration error budget—will tighten separability further and remains open.
