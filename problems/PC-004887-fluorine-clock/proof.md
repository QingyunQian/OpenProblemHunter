# Memory, linewidth and exchange in a specified calcium fluoride thorium clock benchmark

## 1. Observable and answer

For [PC-4887](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4887) we calculate the optical Ramsey envelope for the stretched-like $5/2\to3/2$ branch of a nominal right-angle two-interstitial defect in $^{229}$Th:CaF$_2$. We set 77 K and 0.20 T. Our primary field points along [111]. A [001] control is particularly sensitive to crystal geometry.

**Main result.** With the field along [111], the 14-spin conditional calculation gives real coherence 0.320 at 0.2 ms against 0.204 for the same frozen spins. At 0.8 ms the ordering reverses, 0.026 against 0.196. Adding a frozen exterior gives measured half-height widths about 3.15 versus 3.68 kHz respectively for Gaussian resolution of standard deviation 500 Hz. Including the outer spins dynamically would change those numbers. We also give an exterior-independent comparison within the secular model. The spin-only rms spectral width lies between 1385.88 and 1385.96 Hz for the large lattice, **the same with and without flip-flops**. Motion first changes the real envelope at fourth order. We derive a sufficient condition for a narrower center-equivalent line, valid even for arbitrarily large dynamical baths, and an explicit estimate of quadrupole suppression of spin exchange.

![Ramsey envelopes and spectra of the finite spin cluster](clock.png)

A closed finite quantum bath gives a discrete spectrum. We therefore specify an rms width, a measured FWHM at stated resolution and a separate central-height diagnostic. No irreversible exponential linewidth is postulated. This is a prediction for a specified site model. An assignment of the dominant experimental center and the measured total line including strain are different questions.

## 2. Geometry, level choice and units

We use frequency Hamiltonians $H/h$ in Hz and dimensionless spin operators. The regular fluorines occupy positions $(i+1/2,j+1/2,k+1/2)a$ relative to substitutional Th, with $a=2.72325$ Å and $\gamma_F/(2\pi)=f_F=25166.2\times10^4/(2\pi)$ Hz/T, following [Fine, p. 4](https://arxiv.org/pdf/cond-mat/9707249#page=4). We add fluorines at $(1,0,0)a,(0,1,0)a$. We use the 90-degree motif and the calculated $V_{zz}=107.650$ V/Å$^2$, $\eta=0.173$ of [Rehn et al., Table I](https://arxiv.org/pdf/2607.12202#page=3). The dipole positions are **ideal** fluorite coordinates. We choose principal axes $x'=[110]$, $y'=[\bar110]$, $z=[001]$ normalized to unit length. This is an explicit benchmark convention. We do not infer a relaxed set of coordinates or the axis assignment from the two EFG invariants. Alternative site interpretations exist, e.g. [Wang and Zhao](https://arxiv.org/abs/2612.12630). Substituting measured axes and relaxed coordinates in the same calculation would be needed for a sample-specific inference.

Use the nominal spectroscopic values $\mu_g=0.360,\mu_e=-0.370$ in nuclear magnetons, $Q_g=3.11$ b, and $Q_e/Q_g=0.57003$ from the inputs discussed by [Thielking et al.](https://arxiv.org/pdf/1709.05325#page=7) and [Rehn et al.](https://arxiv.org/pdf/2607.12202#page=3). These are fixed benchmark inputs, without a claim of metrological precision. For $s=g,e$ use $I_s=5/2,3/2$ and diagonalize
$$
 K_s=\frac{u\,e Q_s V_{zz}}{4h I_s(2I_s-1)}
 [3I_z^2-I_s(I_s+1)+\eta(I_{x'}^2-I_{y'}^2)]
 -\frac{\mu_N}{h}\frac{\mu_s}{I_s}B\,\mathbf n\cdot\mathbf I.
$$
Here $u$ scales the quadrupole splitting and equals one ordinarily. Choose the eigenstate of greatest overlap with the positive stretched $z$ state in each manifold. At [111] the squared overlaps are 0.99907 and 0.99579. The resolved branches are well separated: the two other ground doublets are displaced by about 241 and 366 MHz, and the other isomer doublet by 232 MHz. The selected partners within the doublets are about 0.63 and 0.65 MHz away. At $u=0$ only, use positive stretched states along the bias field as a Zeeman control. This is a change in quantization and should not be interpreted as interpolation through crossings.

Take $\mathbf m_s=(\mu_s/I_s)\langle\mathbf I\rangle_s$ and $D(\mathbf r)=(1-3\hat{\mathbf r}\hat{\mathbf r}^{\,t})/|\mathbf r|^3$ where 1 denotes the identity matrix and positions are now in units of $a$. Put
$$
 A_{si}=c_T\mathbf m_s^t D(\mathbf r_i)\mathbf n,\quad
 b_{ij}=c_F\mathbf n^t D(\mathbf r_i-\mathbf r_j)\mathbf n,\quad
 c_T=\frac{\mu_0\mu_N f_F}{4\pi a^3},\quad c_F=\frac{\mu_0h f_F^2}{4\pi a^3}.
$$
Here $c_T=1001.69$ Hz, $c_F=5263.43$ Hz. At [001] the regular eight nearest fluorines are at the magic angle to the field and $\mathbf m_s$ is axial. Their longitudinal coupling vanishes. Relaxation of the ion positions could matter particularly strongly in this orientation.

## 3. Memory-preserving microscopic calculation

The fluorine Zeeman frequency is 8.01 MHz with $h f_F B/(k_B T)=4.99\times10^{-6}$. We take the high-spin-temperature state $1/2^N$, fix the central optical branch and retain the resonant fluorine dipolar terms. Use spin-$1/2$ operators in field axes and remove the common, commuting fluorine Zeeman term. Our conditional Hamiltonians are
$$
 H_s=J+\sum_i A_{si}S_i^z,\qquad
 J=\sum_{i<j} b_{ij}\left[S_i^zS_j^z-
 (S_i^+S_j^-+S_i^-S_j^+)/4\right].
$$
The optical pulse acts as the branch transition tensored with identity on the bath. The free induction envelope relative to the bare quadrupole and Zeeman frequency is
$$
 C(t)=2^{-N}\mathrm{Tr}(e^{2\pi i H_g t}e^{-2\pi i H_e t})
 =\sum_{jk}p_{jk}e^{-2\pi i(\epsilon^e_j-\epsilon^g_k)t},\quad
 p_{jk}=2^{-N}|\langle j_e|k_g\rangle|^2 .
$$
This follows by evolving the off-diagonal optical block on its two sides. The full conditional propagators retain memory, including correlations of the spins with the optical branch. There is no imposed correlation time or stochastic reset. With $a_i=A_{ei}-A_{gi}$, deleting just flip-flops gives $C_0(t)=\prod_i\cos(\pi a_i t)$ because the Ising terms cancel. A frozen configuration by itself has a frequency shift and no loss of contrast. The product describes ensemble dephasing.

For each core [bath.py](bath.py) diagonalizes both Hamiltonians in **every** total-fluorine-magnetization sector. We bin transition weights linearly at spacing 0.25 Hz over $\pm20$ kHz. The missing mass in the reported secular spectra is below $1.1\times10^{-5}$. The moments in §5 are tested on the unbinned, uncut sums. Halving the bin size for ten spins changes the listed widths by less than 0.01 Hz. We convolve with a normalized Gaussian of standard deviation $\sigma$ in frequency, equivalent to multiplying the coherence by $e^{-2\pi^2\sigma^2t^2}$. At multiple half-height intervals we report their outer span and flag the count. The width is not generally a sum of a static width, a dynamic width and an instrumental width.

## 4. Line shape, exterior, and quadrupole dependence

The ten-spin core consists of the two interstitials and the eight regular corners $(\pm1/2,\pm1/2,\pm1/2)$. Core A adds $(1.5,0.5,\pm0.5),(0.5,1.5,\pm0.5)$. Alternative B adds $(0.5,0.5,\pm1.5),(-0.5,-0.5,\pm1.5)$ instead. All couplings within each core are retained in §3. Widths below use $\sigma=500$ Hz. The envelope entries are dimensionless real parts before measurement smoothing.

| field | bath | $0.1$ ms | $0.2$ ms | $0.4$ ms | $0.8$ ms | $1.6$ ms | FWHM (Hz) |
|---|---|---:|---:|---:|---:|---:|---:|
|[111]|10 frozen|.69805|.20595|.00001|.23644|.23444|3541.42|
|[111]|10 evolving|.73106|.31987|.02585|.06710|.00591|2995.73|
|[111]|14 A frozen|.69604|.20359|.00001|.19553|.10102|3557.75|
|[111]|14 A evolving|.72932|.32041|.01538|.02590|−.00073|3020.55|
|[111]|14 B evolving|.72799|.32358|.02420|.00852|−.00198|2972.85|
|[001]|14 A frozen|.94582|.79553|.35434|.05693|.36114|1818.03|
|[001]|14 A evolving|.94638|.79923|.36814|.04734|.43384|1798.82|

**Decoupled static spectators only.** A separate test multiplies the core coherence by the frozen product for the other regular ions in a box of $24^3$ host sites. For this test we analyze the symmetric part of the line (real coherence). The [111] widths are 3679.63 Hz for everything frozen, 3148.31 Hz with ten evolving, 3148.22 Hz with core A, 3083.11 Hz with core B. For [001] the first three widths are 2072.24, 2064.60 and 2057.59 Hz. See [both box sizes](bulk_output.txt). Varying *which* spins evolve matters more than doubling the exterior box in this comparison. The factorization drops both exchange and the longitudinal core–exterior interaction. Being frozen alone would not justify it. In particular the near equality of the 10 and 14 A widths is **not** evidence of dynamical convergence. At $\sigma=200$ Hz the [111] core A frozen line has three separate half-height intervals while the evolving one has one. This change of shape and the reduction of the late revival provide discriminants beyond an apparent decay rate.

### A frozen shell with the longitudinal interaction retained

For a matched comparison keep the same fourteen locations of cluster A. Evolve the first ten and hold the four outer spins fixed. For each of their sixteen configurations $z\in\{-1/2,1/2\}^4$ add
$$
 \sum_{i\in C} \left(\sum_{j\in S}D_{ij}z_j\right) I_i^z+
 \left(\sum_{j\in S}A_{sj}z_j\right)1
$$
to **each** core Hamiltonian $H_s$, $s=g,e$. The shell–shell diagonal energy is a common scalar and cancels. The first term is common too but need not commute with exchange. Average the transition measures with weight $1/16$ before extracting the linewidth. Our control deletes only the first term. This is an interacting core with four decoupled static spectators. Neither calculation exchanges spins across the boundary.

For the same 500 Hz Gaussian standard deviation, [the shell calculation](exterior_test.py) gives the following results. The full fourteen-spin values use the earlier table.

| axis | model | real coherence at 0.2 ms | FWHM in Hz |
|---|---|---:|---:|
| [111] | decoupled shell | 0.316196 | 3011.52 |
| [111] | longitudinal shell | 0.304429 | 3095.68 |
| [111] | fourteen evolving | 0.32041 | 3020.55 |
| [001] | decoupled shell | 0.797227 | 1807.87 |
| [001] | longitudinal shell | 0.797232 | 1807.78 |
| [001] | fourteen evolving | 0.79923 | 1798.82 |

The [111] shift from the longitudinal shell alone is about +84.16 Hz. The further change on allowing all spins to evolve has opposite sign. The code checks total mass and unbinned second moments and compares 0.25 and 0.125 Hz grids. [Output](exterior.txt) includes the six times. These differences quantify sensitivity for this shell only. They give no bound on the omitted infinite-bath dynamics. All resolved linewidths and time traces here are finite-model results. Only the separate moment and coarse-resolution statements below are uniform in the exterior.

### Detuning test

For a different Th eigenstate $b'$ in manifold $s$ and selected state $b$, write
$$
 \mathbf t_i=c_T(\mu_s/I_s)\langle b'|\mathbf I|b\rangle^t D(\mathbf r_i)
$$
in bath axes, $\delta=\nu_{b'}-\nu_b$. Summing the first-order admixture probabilities for a maximally mixed fluorine gives the diagnostics
$$
 P_z=\sum_{i,b'}\frac{|t_{iz}|^2}{4\delta^2},\qquad
 P_{\rm flip}=\sum_{i,b'}\left[
 \frac{|t_{ix}-it_{iy}|^2}{8(\delta-f_F B)^2}
 +\frac{|t_{ix}+it_{iy}|^2}{8(\delta+f_F B)^2}\right].
$$
They follow by resolving the spin-$1/2$ matrix elements. They are off-resonant mixing estimates, not decay rates. [host.py](host.py) uses the full EFG eigenvectors in these expressions. The table is for [111] with the same ten-spin core. Widths use the full secular trace in §3.

| quadrupole scale $u$ | $P_{\rm flip,g}$ | $P_{\rm flip,e}$ | frozen FWHM (Hz) | evolving FWHM (Hz) | real $C(0.2\,{\rm ms})$ |
|---:|---:|---:|---:|---:|---:|
|0 (Zeeman control)|6.59e−9|1.28e−8|4939.4|4381.4|.07672|
|.01|8.83e−9|1.85e−8|3567.2|3028.5|.31112|
|.1|1.14e−9|2.44e−9|3546.6|3001.7|.31825|
|.5|2.75e−11|3.20e−10|3542.0|2996.4|.31968|
|1|6.84e−12|2.81e−10|3541.4|2995.7|.31987|
|2|1.36e−12|2.71e−10|3541.1|2995.4|.31996|

The splitting detunes inter-doublet exchange, while the field splits each Kramers pair. Within-doublet matrix elements need not vanish for nonzero asymmetry. Neither a universal inverse-square total linewidth nor monotonic protection near a crossing follows. Above half the nominal splitting the residual width is mostly controlled by longitudinal sensitivity and fluorine dynamics. A Zeeman-only tilted field also changes the quantization direction. The axial Zeeman control changes the ten-spin evolving width by just 2.27 Hz relative to the nominal axial value.

### Independent check without projecting the Th levels

[full.py](full.py) builds the 6144- and 4096-dimensional Hamiltonians for ten fluorines including $K_s$, the fluorine Zeeman energy, every Cartesian dipolar component $c_F\mathbf S_i^tD_{ij}\mathbf S_j$ and $c_T(\mu_s/I_s)\mathbf I^t D_i\mathbf S_i$. Diagonalize in both manifolds without making the secular approximation. Select the 1024 levels per side with branch projection greater than half. The least selected purity exceeds 0.99999996. The modeled optical operator is $|b_e\rangle\langle b_g|\otimes 1$. Contract the two exact eigenvector arrays through this operator and divide squared matrix elements by 1024. The excluded trace weight is below $9\times10^{-9}$ for either orientation. At $u=1$ the included spectrum's signed first moment relative to the bare branch is 0.0063 Hz for [111] and 0.0050 Hz for [001]. These are center-of-mass shifts, not peak shifts. Across the six tabulated test times from 0.05 to 1.6 ms the maximum real-coherence discrepancies from the conditional calculation are below $9\times10^{-5}$, and both FWHM differences at $\sigma=500$ Hz are below 0.01 Hz. This check is local to that core and field. It neither validates the external truncation nor estimates uncertainty in atomic positions.

## 5. Separating motion from static disorder without freezing the exterior

Let $M_j$ be the $j$th raw frequency moment in the secular model. Work with normalized Hilbert–Schmidt inner product. The self-adjoint superoperator $\mathcal L X=H_e X-X H_g$ has the Ramsey spectrum as its spectral measure at the identity. Its first two powers there are $V=\sum a_i S_i^z$ and $V^2+[J,V]$. The trace mean is zero. The diagonal and off-diagonal pieces are orthogonal, and distinct unordered exchanges are orthogonal. Consequently
$$
 M_2=\tfrac14\sum a_i^2,\qquad
 M_4^{(0)}=3M_2^2-\tfrac18\sum a_i^4,\qquad
 M_4-M_4^{(0)}=D_4=\tfrac1{32}\sum_{i<j}b_{ij}^2(a_i-a_j)^2.
$$
The factor $1/32$ comes from squared exchange amplitude $1/16$ and opposite-spin probability $1/2$. The leading change of real coherence from the frozen result is **positive**, $(2\pi t)^4D_4/24$ with error $O(t^6)$ at finite volume. The normalized shift autocorrelation under $J$ has initial curvature $-(2\pi)^2D_4/M_2$. Thus $t_c=\sqrt{M_2/D_4}/(2\pi)$ measures a memory scale by curvature, without assuming a specific correlation shape.

[bulk.py](bulk.py) uses zero-padded convolution of the **squared** kernel on regular sites and direct summation for interstitial pairs. For $a$ denoting the array of regular shift coefficients and $K_{ij}=b_{ij}^2$ with zero diagonal, the regular unordered sum before division by 32 is $\sum_i a_i^2(K1)_i-a^tKa$. A direct pair-sum check is included on small boxes. Here $k$ means $2k$ regular sites per edge and both interstitials included.

| field | $k$ | rms Hz | $D_4$ Hz$^4$ | $t_c$ µs |
|---|---:|---:|---:|---:|
|[111]|1|1331.16|1.330e13|58.10|
|[111]|4|1384.68|2.916e13|40.81|
|[111]|24|1385.88|2.936e13|40.70|
|[001]|1|516.01|9.380e10|268.14|
|[001]|4|686.16|7.045e12|41.14|
|[001]|24|689.74|7.161e12|41.02|

The squared norm of the point-dipole tensor is at most $4/r^6$. Assign each omitted regular site a unit cube centered on it. The omitted cubes lie outside radius $k$ and the ratio of a point's radius to the site's radius is at most $1+\sqrt3/(2k)$. The missing $M_2$ is therefore bounded by
$$
 c_T^2|\mathbf m_e-\mathbf m_g|^2\left(1+\frac{\sqrt3}{2k}\right)^6\frac{4\pi}{3k^3}.
$$
At $k=24$ this puts the large-lattice rms in [1385.88,1385.96] Hz for [111] and [689.73,689.89] Hz for [001], rounding outwards. The sums for $D_4$ are positive and converge by the squared row bound below. The memory times in the table are finite-box estimates. For [001] in particular, the small core misses most of $D_4$.

### A uniform narrowing test at low spectral resolution

Here is a separate all-bath result to check the sign of the effect without extrapolating the core FWHM. Convolve the normalized spectral measure with a Lorentzian of half-width $\alpha$ and define the relative center height
$$
 G_\alpha=\mathbb E\frac{\alpha^2}{\alpha^2+\nu^2}
 =2\pi\alpha\int_0^\infty e^{-2\pi\alpha t}\mathrm{Re}\, C(t)\,dt.
$$
The corresponding center-equivalent excess width is $2\alpha(1/G_\alpha-1)$, exactly the physical FWHM for an intrinsic centered Lorentzian. This definition for arbitrary spectra measures height, not the outer half-height crossing. We show a strict decrease for sufficiently coarse resolution, uniformly over every finite bath containing the $k=8$ box, with exchange on **all** pairs.

Set $M\ge\sqrt{M_2}$, $d_*^2\ge\sup_i\sum_{j\ne i} b_{ij}^2$, $h_*\ge\max_i|(A_{ei}+A_{gi})/2|$, and
$$
 u_r=\sqrt{r+1}(M+r\sqrt5\,d_*/4),\qquad
 R=M+\sqrt{u_1^2+u_2^2+4h_*^2}.
$$
Then $M_6\le R^2 M_4$. To see this write $\mathcal L=[(H_e+H_g)/2,\cdot]+\{V,\cdot\}/2$ and group orthonormal Pauli strings by weight $r$. The anticommutator raising block has norm at most $\sqrt{r+1}M$ by summing squared amplitudes of adding one new $Z$ and applying Cauchy–Schwarz over at most $r+1$ parents per output. For the commutator with $J$, a raising term uses an occupied site $i$ and a new site $j$. For a fixed parent and fixed pair the squared outgoing coefficients sum to at most $5b_{ij}^2/16$: one Pauli axis commutes, the other two have magnitudes at most $|b_{ij}|/2,|b_{ij}|/4$. An output has at most $r(r+1)$ ordered choices of the old and new sites, each fixing the parent string. This gives the remaining term in $u_r$. Lowering blocks are adjoints. With both sites occupied a nonzero two-site commutator cancels one matching axis and lowers the weight. Only the mean local field preserves weight, with norm at most $r h_*$. Now $\mathcal L^2 1$ consists of the scalar $M_2$ and a weight-two vector of norm $\sqrt{M_4-M_2^2}$. Applying $\mathcal L$ once more to these terms proves the bound by triangle inequality and orthogonality of distinct output weights.

Expanding the rational function exactly to first order in $\nu^2$ and using Jensen with weights $\nu^4$ gives
$$
 G_\alpha\ge 1-M_2/\alpha^2+ M_4/[\alpha^2(\alpha^2+R^2)] .
$$
For the frozen case the corresponding upper bound is $1-M_2/\alpha^2+M_4^{(0)}/\alpha^4$. Thus with $D_{\min}$ taken from even the $k=4$ box,
$$
 G_\alpha-G_\alpha^{(0)}
 \ge \frac{\alpha^2 D_{\min}-3M^4R^2}{\alpha^4(\alpha^2+R^2)} .
$$
[verify.py](verify.py) bounds $M$ using the $k=8$ tail and $d_*$ with the same tail applied to regular and half-shifted grids. A regular site can see at most two interstitials at distance at least $\sqrt{3}/2$, an interstitial sees one other at $\sqrt2$. We take $h_*=c_T(|\mu_e|+|\mu_g|)/(3/4)^{3/2}$. The sufficient thresholds on $\alpha$ are below 38.2 kHz for [111] and 20.5 kHz for [001]. For example at 60 kHz the center-equivalent width decreases by at least 0.078 and 0.026 Hz respectively, using $G_\alpha\le1$ for both laws. These are conservative sign certificates for short-time weighted measurements. They do not certify the size of the effect for the 500 Hz Gaussian in §4.

## 6. Interpretation

The benchmark distinguishes loss of ensemble phase from coherent exchange-induced changes in line shape. It predicts both an angular contrast and a change in the time ordering of the two envelopes. One can test them by varying the interrogation time at fixed site orientation and repeating after rotating the field. Inference of a separate exponential homogeneous rate from subtracting two ensemble widths would be unjustified. The calculation omits other defects, intersite Th interactions, contact and shielding corrections, phonons, strain distributions, technical noise and spontaneous decay. The reported signed change at finite resolution is a spin-bath effect for the stated model. The spin-only moment comparison is independent of any assumed experimental line shape. The finite-cluster time traces are not error bounds on millisecond dynamics in an infinite crystal.
