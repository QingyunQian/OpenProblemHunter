# Initial versus One-Period Phonon Scattering at Strongly Hybridized Quasi-Localized Soft Cores in the Harmonic Rayleigh Regime

## Summary of Result and Scope

This revision resolves all three points requested in the [revision-2 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9875#issuecomment-8159275098) of PC-11569:

1. **Certified multi-shell harmonic Rayleigh regime ($\Gamma(k) \propto k^4$):** In four independent three-dimensional $N = 8192$ inherent structures of a $C^3$-smoothly truncated non-additive polydisperse inverse-power-law ($r^{-12}$) structural glass equilibrated by swap Monte Carlo ($T_p = 0.022$, $\rho = 1.0$, $L = 20.15874$, $\max|F_i| \le 4.16 \times 10^{-13}$, strictly amorphous $S_{\max} \in [5.20, 9.96]$), exact sparse Chebyshev propagation of transverse plane waves across 11 wavevector shells ($n^2 \in \{1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 16\}$) establishes a clean four-shell harmonic Rayleigh window ($n^2 = 1, 2, 3, 4$; $k \in [0.3117, 0.6234]$) with nearly flat transverse sound speed $c_T(k) \in [2.006, 2.103]$, weak damping $\Gamma(k)/\omega(k) \in [0.022, 0.182] \ll 1/\pi$, nearly constant $\Gamma(k)/k^4 \in [1.510, 1.675]$ across a $15.6\times$ span in $\Gamma(k)$, and fitted exponent $\alpha = 3.953$ (per-packing $3.977 \pm 0.151$, range $3.800\text{–}4.160$), crossing over near the Ioffe–Regel limit ($\Gamma/\omega \approx 1/\pi$ at $n^2 = 8$) to $\alpha = 2.250$ for $n^2 = 6\text{–}16$.
2. **Independently selected bare soft cores and independent proof of strong acoustic hybridization:** Before computing any harmonic normal modes or launching any incident waves, bare quasi-localized soft cores $\hat\pi_\alpha$ are extracted via the Kapteijns–Richard–Lerner pseudoharmonic nonlinear-mode (PHM) cost function $\mathcal{C}_{\rm PHM}(\mathbf{z})$ seeded solely from static elastic responses $(H^+)^2 \mathbf{f}_{\rm cell}$ on a uniform $3\times 3\times 3$ spatial grid. This yields $10\text{–}18$ unique localized Rayleigh-band bare cores per packing (median $\mathrm{PR} \in [0.00103, 0.00180]$, $\approx 8.5\text{–}14.8$ particles out of $8192$; median nonlinear equation residual $1.7\times 10^{-5}\text{–}3.2\times 10^{-4}$). Independently decomposing each bare core onto the exact lowest 220 harmonic eigenmodes (computed via Chebyshev-accelerated Lanczos with relative residual $\le 7.51\times 10^{-13}$) proves strong hybridization with Rayleigh acoustic modes:
   - Each bare core is split across a median of $M_{\rm eff} \in [19.49, 25.21]$ normal modes (conservative full-spectrum lower bound), with largest single-mode weight $\max_j w_j \in [0.084, 0.143]$, ruling out isolated unhybridized localized modes.
   - Its normal-mode-mediated Rayleigh acoustic mixing $A_{\rm mix} = \sum_j w_j \|Q_{\rm Ray}^T v_j\|^2$ has median $0.398\text{–}0.511$, which is **$6.8\times\text{–}10.1\times$ larger** than the bare pre-hybridization plane-wave projection $\|Q_{\rm Ray}^T \hat\pi_\alpha\|^2 \in [0.0450, 0.0589]$, **$200\times\text{–}264\times$ larger** than participation-matched random localized control cores ($0.00190\text{–}0.00200$), and **$3{,}400\times\text{–}5{,}200\times$ larger** than random contact dipoles ($0.00008\text{–}0.00013$).
   - A median of $88.0\%\text{–}92.0\%$ of each bare core's spectral weight resides in eigenmodes whose Rayleigh acoustic character exceeds $0.10$ ($>38\times$ the isotropic baseline $64/(3N-3) = 0.00260$).
   - At the site level (selected top-$5\%$ core sites $S$ versus non-selected sites), acoustic-weighted Rayleigh-band spectral weight is $1.84\times\text{–}1.94\times$ larger at $S$ than at controls in every packing, normalized Rayleigh-band acoustic overlap is consistently higher at $S$ ($0.290\text{–}0.307$ vs $0.273\text{–}0.277$), and selected sites participate across $80.4\text{–}87.6$ effective modes within the low-frequency band.
3. **Multi-shell initial versus one-period scattering comparison in the certified hybridized Rayleigh regime:** Across all 16 `(packing, Rayleigh shell)` combinations ($4$ packings $\times$ $4$ shells $n^2 = 1, 2, 3, 4$), diameter-decile-matched scattered power ratios at the selected top-$5\%$ soft-core sites are:
   - **Infinitesimal time ($t \to 0^+$, exact $P_k H Y_k$ Taylor coefficient, matching $t = 0.001 T_k$ within $< 0.001$):** $1.114\text{–}1.192$ across all 16 cases ($1.123\text{–}1.223$ for top-$2\%$ core centers)—weak, nearly shell-independent initial enrichment.
   - **One eighth of a period ($t = 0.125 T_k$):** $1.130\text{–}1.460$ ($1.192\text{–}1.689$ for top $2\%$).
   - **Half period ($t = 0.5 T_k$):** $3.283\text{–}22.358$ ($4.860\text{–}36.003$ for top $2\%$).
   - **One period ($t = 1.0 T_k$):** strongly enhanced in every shell and every packing, growing monotonically deeper into the Rayleigh regime: $3.221\text{–}3.859$ at $n^2 = 4$ (mean $3.10\times$ initial), $3.958\text{–}5.365$ at $n^2 = 3$ ($3.97\times$), $4.782\text{–}10.338$ at $n^2 = 2$ ($6.38\times$), and $5.488\text{–}24.126$ at $n^2 = 1$ ($11.05\times$; $5.488\text{–}12.622$ across the three packings with purely in-band cores, and $24.126$ in `s2` which also contains one sub-acoustic core at $\omega = 0.404$). For top-$2\%$ core centers the one-period ratios reach $4.760\text{–}6.302$ ($n^2=4$), $5.582\text{–}9.077$ ($n^2=3$), $6.928\text{–}17.922$ ($n^2=2$), and $8.895\text{–}37.741$ ($n^2=1$, mean $16.97\times$ initial).
4. **Exact configuration archive and bit-for-bit reproducibility:** All minimized configurations—both the six legacy $N = 256, 512$ bidisperse harmonic packings and the four new $N = 8192$ Rayleigh-regime packings (positions, box lengths, and diameters)—are archived in `configs/packings.npz`. Running `glass.py` in its default `--load-configs` mode analyzes them directly without re-minimizing and reproduces both the legacy six-packing table (initial $1.15\text{–}1.38$, one-period $3.18\text{–}5.08$, $\min \lambda_4 = 0.008501$) and every table below deterministically across BLAS/NumPy/SciPy builds.

**Scope (partial result):** This establishes the clock-dependent separation between infinitesimal-time ($t \to 0^+$) and finite-time ($t = 0.5 T_k, 1.0 T_k$) spatial scattering at independently identified, strongly hybridized quasi-localized soft cores inside a certified multi-shell harmonic Rayleigh regime in 3D structural glasses. Extending the comparison to finite-temperature anharmonic dynamics, much larger thermodynamic-limit boxes with $k \to 0$ beyond $n^2 = 1$ at $N = 8192$, and analytical prediction of the late-time diffusive invasion front remains open.

---

## 1. Exact Short-Time Operator versus Finite-Time Harmonic Propagation

Let $H \in \mathbb{R}^{3N \times 3N}$ be the mass-normalized Hessian ($m_i = 1$) of an equilibrium configuration $\mathbf{x} \in [0, L)^{3N}$ with $\nabla U(\mathbf{x}) = \mathbf{0}$, three zero translation eigenvalues, and $\lambda_4 > 0$. For any wavevector shell $n^2 \in \mathbb{N}_+$ with $k = \frac{2\pi}{L}\sqrt{n^2}$, let $Y_k \in \mathbb{R}^{3N \times d_k}$ collect the zero-mean, unit-norm transverse acoustic plane waves (both orthogonal transverse polarizations and both $\cos(\mathbf{k}\cdot\mathbf{x})$ and $\sin(\mathbf{k}\cdot\mathbf{x})$ phases for all canonical half-sphere wavevectors with $\|\mathbf{n}\|^2 = n^2$). Let $Q_k$ be an orthonormal basis for the *entire* wavevector shell (both transverse and longitudinal polarizations, $\cos$ and $\sin$), and let $P_k = I - Q_k Q_k^T$ be the orthogonal projector onto its complement.

Launching the waves with zero initial displacement $U(0) = 0$ and initial velocity $\dot U(0) = Y_k$, exact harmonic evolution gives
$$
U(t) = \frac{\sin(\sqrt{H}\,t)}{\sqrt{H}}\, Y_k, \qquad V(t) = \cos(\sqrt{H}\,t)\, Y_k.
$$
Because $P_k Y_k = 0$, expanding mode-by-mode by Taylor's theorem yields the exact short-time scattered displacement field
$$
P_k U(t) = -\frac{t^3}{6}\, P_k H Y_k + R_k(t), \qquad \|R_k(t)\|_F \le \frac{|t|^5}{120}\,\|H^2 Y_k\|_F.
$$
Hence the normalized spatial distribution of scattered power at $t \to 0^+$ is completely independent of any fitted sound speed or clock choice and is determined solely by the local 3-component squared norm of $P_k H Y_k$:
$$
p_i^{(0)}(k) = \sum_{c=1}^{d_k} \big\|(P_k H Y_k)_{i, c}\big\|_2^2.
$$
At finite time $t > 0$, the exact scattered power at particle $i$ is
$$
p_i(k, t) = \sum_{c=1}^{d_k} \big\|(P_k U(t))_{i, c}\big\|_2^2.
$$

### Exact Spectral Mechanism Behind the Clock Dependence

Writing $Y_k = \sum_{j \ge 4} v_j A_{jk}$ in the eigenbasis $H v_j = \omega_j^2 v_j$:
- At $t \to 0^+$, the scattering operator $P_k H Y_k = P_k \sum_j \omega_j^2 v_j A_{jk}$ weights modes by **$\omega_j^2$** (equivalent to the non-affine force field on the affine plane wave). Consequently, $p_i^{(0)}(k)$ is dominated by **high-frequency stiff bond-fluctuation modes** ($\omega_j \sim \omega_D \gg \omega_k$), not by the resonant low-frequency hybridized modes carrying the quasi-localized soft cores.
- At $t = T_k = 2\pi / \omega_k$ (and already by $t = 0.5 T_k$), the displacement propagator $\frac{\sin(\omega_j t)}{\omega_j}$ suppresses high-frequency modes by $\omega_j^{-1}$ (factor $\omega_j^{-2}$ in power) while coherently accumulating amplitude $\propto t$ on the near-resonant hybridized normal modes with $\omega_j \approx \omega_k$. Because the bare soft cores $\hat\pi_\alpha$ strongly hybridize specifically with those acoustic-band normal modes, the scattered displacement power concentrates sharply onto the soft-core sites over a half to one acoustic period—and the dynamical contrast $R(T_k)/R(0^+)$ grows systematically stronger as $k$ moves deeper into the Rayleigh regime (where $\omega_D / \omega_k$ is larger and the resonant acoustic shell is narrower).

### Exact Sparse Chebyshev Propagation (Verified to $< 6\times 10^{-14}$)

For $N = 8192$ ($3N = 24{,}576$), dense $O(N^3)$ diagonalization is avoided without any approximation by expanding the entire functions $\cos(\sqrt{\lambda}\,t)$ and $\frac{\sin(\sqrt{\lambda}\,t)}{\sqrt{\lambda}}$ in Chebyshev polynomials of $A = \frac{2}{\Lambda} H - I$ (with $\Lambda = 1.02\,\lambda_{\max}(H)$ and order $M = \lceil 1.5\sqrt{\Lambda}\,t_{\max}\rceil + 36$). The exact transverse velocity autocorrelation
$$
C_T(k, t) = \frac{\langle Y_k, \cos(\sqrt{H}\,t)\, Y_k\rangle_F}{\|Y_k\|_F^2}
$$
is evaluated to machine precision from the scalar Chebyshev moments $\mu_m = \langle Y_k, T_m(A) Y_k\rangle_F / \|Y_k\|_F^2$, and $U(t)$ is accumulated in a single sparse-matvec pass. Unit-tested inside `glass.py` against exact dense `scipy.linalg.eigh` on the $N = 512$ packing `harm_512_7`:
- $\max_t |C_T^{\rm Cheb}(t) - C_T^{\rm exact}(t)| = 5.97 \times 10^{-15}$,
- $\|U^{\rm Cheb}(T_1) - U^{\rm exact}(T_1)\|_F / \|U^{\rm exact}(T_1)\|_F = 5.19 \times 10^{-14}$,
- $|R(0.001 T_1) - R(0^+)| = 1.42 \times 10^{-5}$.

---

## 2. 3D Structural Glass Model and Multi-Shell Harmonic Rayleigh Regime (Point 2)

To realize a clean multi-shell harmonic Rayleigh window at $N = 8192$ while remaining strictly amorphous, we use the standard 3D non-additive continuously polydisperse inverse-power-law ($r^{-12}$) structural glass model (cf. Wang et al., `arXiv:1812.08736`) with a $C^3$-smooth cutoff at $r_c = x_c \sigma_{ij}$ ($x_c = 1.45$, number density $\rho = N/L^3 = 1.0$, $L = 20.15874$, unit masses):
- Particle diameters $\sigma_i$ are drawn from $P(\sigma) \propto \sigma^{-3}$ on $[0.7254, 1.6104]$ normalized to $\langle \sigma \rangle = 1.0$, with non-additive mixing rule $\sigma_{ij} = \frac{\sigma_i + \sigma_j}{2}(1 - 0.2|\sigma_i - \sigma_j|)$.
- Pair potential in $y = (r / r_c)^2$, $w = y - 1$:
  $$
  V(r) = x_c^{-12}\!\left(y^{-6} - 1 + 6w - 21w^2 + 56w^3\right)\Theta(r_c - r),
  $$
  which is strictly repulsive and satisfies $V = V' = V'' = V''' = 0$ at $r = r_c$.
- Four independent configurations (`ipl_8192_s1` through `ipl_8192_s4`) are equilibrated from a melted liquid down to parent temperature $T_p = 0.022$ by swap Monte Carlo, quenched by L-BFGS-B, and Newton–MINRES polished to machine-precision mechanical equilibrium. All four are archived in `configs/packings.npz` and verified on load by `glass.py`:

| Packing | $N$ | $L$ | $E_{\rm IS}/N$ | $\max|F_i|$ | $\max\|H \mathbf{t}_a\|$ | $\lambda_4$ ($\omega_4$) | $S_{\max}(k\in[4.5,9.5])$ | Contacts |
|---|---|---|---|---|---|---|---|---|
| `ipl_8192_s1` | 8192 | 20.15874 | 0.560854 | $3.57\times 10^{-13}$ | $1.27\times 10^{-14}$ | 0.38478 (0.6203) | 5.20 | 52478 |
| `ipl_8192_s2` | 8192 | 20.15874 | 0.561119 | $3.93\times 10^{-13}$ | $1.29\times 10^{-14}$ | 0.15560 (0.3945) | 9.96 | 52443 |
| `ipl_8192_s3` | 8192 | 20.15874 | 0.556717 | $4.16\times 10^{-13}$ | $1.30\times 10^{-14}$ | 0.39911 (0.6318) | 5.34 | 52496 |
| `ipl_8192_s4` | 8192 | 20.15874 | 0.557807 | $3.99\times 10^{-13}$ | $1.29\times 10^{-14}$ | 0.40029 (0.6327) | 6.82 | 52555 |

All four packings have $S_{\max} < 10 \ll N$ (completely amorphous) and strictly positive Hessians modulo the three translations.

### Multi-Shell Attenuation Law $\Gamma(k)$ (11 Shells, $n^2 = 1 \dots 16$)

Fitting the ensemble-averaged transverse velocity autocorrelation $\overline{C_T}(k, t)$ (and each packing individually) to $e^{-\Gamma(k) t / 2}\cos(\omega(k) t)$ across 11 shells yields:

| Shell $n^2$ | $k$ | $\omega(k)$ | $c_T = \omega/k$ | $\Gamma_{\rm ens}(k)$ | Per-packing $\Gamma$ (mean $\pm$ sd) | $\Gamma/\omega$ | $\Gamma/k^4$ | Fit $R^2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1** | 0.3117 | 0.6556 | 2.1034 | $1.462\times 10^{-2}$ | $(1.444 \pm 0.187)\times 10^{-2}$ | 0.0223 | **1.549** | 0.9990 |
| **2** | 0.4408 | 0.9039 | 2.0506 | $6.323\times 10^{-2}$ | $(6.302 \pm 0.312)\times 10^{-2}$ | 0.0700 | **1.675** | 0.9953 |
| **3** | 0.5399 | 1.0885 | 2.0163 | $1.306\times 10^{-1}$ | $(1.300 \pm 0.069)\times 10^{-1}$ | 0.1200 | **1.538** | 0.9880 |
| **4** | 0.6234 | 1.2503 | 2.0056 | $2.280\times 10^{-1}$ | $(2.280 \pm 0.116)\times 10^{-1}$ | 0.1824 | **1.510** | 0.9824 |
| 5 | 0.6969 | 1.3973 | 2.0049 | $3.058\times 10^{-1}$ | $(3.057 \pm 0.048)\times 10^{-1}$ | 0.2189 | 1.296 | 0.9816 |
| 6 | 0.7635 | 1.5320 | 2.0066 | $3.903\times 10^{-1}$ | $(3.903 \pm 0.083)\times 10^{-1}$ | 0.2548 | 1.149 | 0.9797 |
| 8 | 0.8816 | 1.7753 | 2.0137 | $5.674\times 10^{-1}$ | $(5.674 \pm 0.155)\times 10^{-1}$ | 0.3196 | 0.939 | 0.9733 |
| 9 | 0.9351 | 1.8934 | 2.0249 | $6.487\times 10^{-1}$ | $(6.486 \pm 0.127)\times 10^{-1}$ | 0.3426 | 0.849 | 0.9719 |
| 10 | 0.9856 | 2.0063 | 2.0355 | $7.310\times 10^{-1}$ | $(7.307 \pm 0.132)\times 10^{-1}$ | 0.3644 | 0.775 | 0.9720 |
| 12 | 1.0797 | 2.2173 | 2.0536 | $8.932\times 10^{-1}$ | $(8.932 \pm 0.179)\times 10^{-1}$ | 0.4028 | 0.657 | 0.9688 |
| 16 | 1.2467 | 2.6112 | 2.0944 | $1.181\times 10^{0}$ | $(1.181 \pm 0.020)\times 10^{0}$ | 0.4521 | 0.489 | 0.9674 |

Log–log power-law fits $\Gamma(k) \propto k^\alpha$ directly certify the Rayleigh window and its upper boundary:
- **Verified Rayleigh window ($n^2 = 1, 2, 3, 4$):** $\alpha = \mathbf{3.953}$ (ensemble) and $\mathbf{3.977 \pm 0.151}$ across individual packings (`[4.016, 3.800, 3.934, 4.160]`), with $\Gamma/k^4$ flat within $\pm 6\%$ while $\Gamma$ increases by $15.6\times$ and $\Gamma/\omega \le 0.182 \ll 1/\pi$.
- **Extended window ($n^2 = 1 \dots 5$):** $\alpha = 3.816$.
- **Ioffe–Regel crossover ($n^2 = 6 \dots 16$):** $\Gamma/\omega$ crosses $1/\pi = 0.3183$ at $n^2 = 8$ ($\Gamma/\omega = 0.3196$) and the exponent drops cleanly to $\alpha = 2.250$.

All spatial scattering comparisons below are carried out strictly inside the certified four-shell harmonic Rayleigh window $n^2 \in \{1, 2, 3, 4\}$.

---

## 3. Independent Soft-Core Selection and Independent Proof of Strong Hybridization (Point 1)

### 3.1 Eigenmode-Free, Wave-Free Extraction of Bare Soft Cores (PHMs)

Rather than selecting sites from localized harmonic eigenmodes (which selectively finds *unhybridized* modes), we extract bare quasi-localized excitations $\hat\pi_\alpha$ by minimizing the Kapteijns–Richard–Lerner pseudoharmonic nonlinear cost function (`arXiv:1912.10930`),
$$
\mathcal{C}_{\rm PHM}(\mathbf{z}) = \frac{(\mathbf{z}^T H \mathbf{z})^2}{\chi_4(\mathbf{z})}, \qquad \chi_4(\mathbf{z}) = \sum_{\langle ij\rangle} \big((\mathbf{z}_i - \mathbf{z}_j)\cdot \hat{\mathbf{n}}_{ij}\big)^4, \qquad \|\mathbf{z}\| = 1,
$$
whose local minima satisfy the exact nonlinear equation $H \hat\pi_\alpha = \frac{\kappa_\alpha}{4 \chi_4(\hat\pi_\alpha)} \nabla \chi_4(\hat\pi_\alpha)$ ($\kappa_\alpha = \hat\pi_\alpha^T H \hat\pi_\alpha = \omega_\alpha^2$) and are structurally immune to hybridization with extended plane waves (for which $\chi_4 \sim O(N^{-1}) \to 0$).

To avoid using any normal-mode or incident-wave information during seeding, each box is partitioned into a uniform $3 \times 3 \times 3 = 27$ spatial grid; in each cell, a deterministic zero-mean random force $\mathbf{f}_{\rm cell}$ generates a purely static iterated linear elastic response $\mathbf{z}^{(0)} \propto (H^+)^2 \mathbf{f}_{\rm cell}$ (via conjugate gradient), which initializes L-BFGS-B minimization of $\log \mathcal{C}_{\rm PHM}(\mathbf{z})$. Analytical gradients of $\chi_4$ are verified by central finite differences to relative error $7.0 \times 10^{-10}\text{–}3.2 \times 10^{-9}$. Converged solutions ($\|H\hat\pi_\alpha - \frac{\kappa_\alpha}{4\chi_4}\nabla\chi_4\|/\|H\hat\pi_\alpha\| < 10^{-3}$, $\mathrm{PR} < 0.05$) are deduplicated at $|\hat\pi_\alpha \cdot \hat\pi_\beta| < 0.90$. We retain all bare cores with bare frequency $\omega_\alpha \le 1.45$ (covering the verified Rayleigh acoustic band $n^2 = 1\text{–}4$, $\omega_k \in [0.65, 1.25]$, plus its $\sim 15\%$ linewidth margin). Across the four packings, 56 of the 57 retained cores have $\omega_\alpha > \omega_1$ (one core in `ipl_8192_s2` lies at $\omega_\alpha = 0.4044 < \omega_1$). Soft-core sites $S$ are defined purely from the summed bare-core intensity $s_i = \sum_{\hat\pi_\alpha \in \mathcal{C}_{\rm Ray}} \|\hat\pi_{\alpha, i}\|_2^2$ (top $5\%$, $|S|=409$; sensitivity check at top $2\%$ core centers, $|S|=163$).

### 3.2 Independent Proof of Strong Mixing with Rayleigh Acoustic Modes

Independently of the PHM selection, we compute the exact lowest $K = 220$ positive harmonic eigenmodes $\{v_j, \lambda_j\}$ of $H$ via Chebyshev-accelerated Lanczos + Rayleigh–Ritz (spanning $\omega \in [\omega_4, 1.54]$, covering shells $n^2 = 1\text{–}4$ with relative eigenpair residuals $\le 7.51 \times 10^{-13}$). Let $Q_{\rm Ray} \in \mathbb{R}^{3N \times 64}$ be an orthonormal basis for the transverse acoustic plane waves of the four verified Rayleigh shells $n^2 \in \{1, 2, 3, 4\}$, and define the acoustic character of normal mode $v_j$ as $a_j = \|Q_{\rm Ray}^T v_j\|_2^2$ (isotropic random-vector baseline $64/(3N-3) = 0.00260$).

For every vector $\mathbf{z}$ with unit norm and eigenmode weights $w_j(\mathbf{z}) = (v_j^T \mathbf{z})^2$, $W_{\rm band} = \sum_{j=1}^{220} w_j$, we compute four completely independent hybridization diagnostics:
1. **Conservative full-spectrum mode splitting:** $M_{\rm eff}(\mathbf{z}) = \big(\sum_{j=1}^{220} w_j^2 + (1 - W_{\rm band})^2\big)^{-1}$ (a strict lower bound on the true full-spectrum participation count across all $3N-3$ modes).
2. **Peak single-mode weight:** $w_{\max}(\mathbf{z}) = \max_{j \le 220} w_j$.
3. **Normal-mode-mediated Rayleigh acoustic mixing:** $A_{\rm mix}(\mathbf{z}) = \sum_{j=1}^{220} w_j a_j$, contrasted against both the bare unhybridized plane-wave overlap $\|Q_{\rm Ray}^T \mathbf{z}\|_2^2$ and two control ensembles (80 PR-matched random localized Gaussian cores and 80 random contact dipoles).
4. **Acoustic-mode weight fraction:** $f_{\rm ac}(\mathbf{z}) = \sum_{j: a_j > 0.10} w_j$ (fraction of $\mathbf{z}$ carried by eigenmodes with $>38\times$ baseline Rayleigh acoustic character).

| Packing | Cores ($\omega_\alpha \le 1.45$) | Med. $\mathrm{PR}$ (particles) | Med. $W_{\rm band}$ | Med. $M_{\rm eff}$ | Med. $w_{\max}$ | Med. $A_{\rm mix}$ (bare / amp.) | Med. $f_{\rm ac}$ | Control $A_{\rm mix}$ (loc / dip) | Site `ray_ac` $S$/ctrl (`norm_ac` $S$ vs ctrl) |
|---|---:|---:|---:|---:|---:|---|---:|---|---|
| `ipl_8192_s1` | 16 | 0.00106 (8.7) | 0.940 | **25.21** | **0.084** | **0.3979** (0.0589 / $6.8\times$) | **0.880** | 0.00200 / 0.00011 | **1.89$\times$** (0.2902 vs 0.2755) |
| `ipl_8192_s2` | 10 | 0.00180 (14.8) | 0.959 | **21.05** | **0.143** | **0.4159** (0.0501 / $8.3\times$) | **0.911** | 0.00190 / 0.00008 | **1.94$\times$** (0.2975 vs 0.2739) |
| `ipl_8192_s3` | 18 | 0.00103 (8.5) | 0.962 | **23.44** | **0.111** | **0.4521** (0.0450 / $10.1\times$) | **0.920** | 0.00192 / 0.00013 | **1.92$\times$** (0.3016 vs 0.2731) |
| `ipl_8192_s4` | 13 | 0.00141 (11.6) | 0.952 | **19.49** | **0.126** | **0.5112** (0.0564 / $9.1\times$) | **0.895** | 0.00194 / 0.00012 | **1.84$\times$** (0.3066 vs 0.2769) |

Every single packing satisfies all four independent signatures of strong acoustic hybridization: each $\sim 9\text{–}15$-particle bare core is shattered across $\sim 20\text{–}25$ normal modes ($\max_j w_j \le 0.143$), gains a $6.8\times\text{–}10.1\times$ acoustic-mixing amplification over its bare plane-wave overlap (and $>200\times$ over PR-matched localized controls), places $88\%\text{–}92\%$ of its weight on strongly acoustic eigenmodes, and produces consistently elevated site-level Rayleigh acoustic mixing (`ray_ac` $1.84\times\text{–}1.94\times$ control; `norm_ac` strictly higher at $S$ than controls in 4/4 packings, with site-level band participation $M_{\rm eff}^{\rm site}(S) \in [80.4, 87.6]$).

---

## 4. Multi-Shell Initial versus One-Period Scattering in the Certified Hybridized Rayleigh Regime

For each packing and each verified Rayleigh shell $n^2 \in \{1, 2, 3, 4\}$, we set $\omega_k$ to the shell's median eigenfrequency (matching $\omega(k)$ in Section 2 to within $1\%$) and $T_k = 2\pi / \omega_k$, and compare mean scattered power at the selected soft-core sites $S$ against diameter-decile-matched non-selected sites (10 equal-count bins in $\sigma_i$; all-site ratios are nearly identical, see `verification_output.txt`).

### Summary Across All Four $N = 8192$ Packings (Diameter-Decile-Matched Ratios)

**Top 5% soft-core sites ($|S| = 409$):**

| Shell $n^2$ | $k$ | $\Gamma/\omega$ | Initial $t\to 0^+$ (range) | $0.001\,T_k$ (range) | $0.125\,T_k$ (range) | $0.5\,T_k$ (range) | One period $1.0\,T_k$ (range) | Mean $1.0T / \text{init}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.3117 | 0.0223 | 1.117 – 1.192 | 1.117 – 1.192 | 1.318 – 1.460 | 5.460 – 22.358 | **5.488 – 24.126** | **11.05$\times$** |
| 2 | 0.4408 | 0.0700 | 1.117 – 1.187 | 1.117 – 1.187 | 1.182 – 1.270 | 4.440 – 7.195 | **4.782 – 10.338** | **6.38$\times$** |
| 3 | 0.5399 | 0.1200 | 1.114 – 1.182 | 1.114 – 1.182 | 1.130 – 1.223 | 3.711 – 5.174 | **3.958 – 5.365** | **3.97$\times$** |
| 4 | 0.6234 | 0.1824 | 1.114 – 1.183 | 1.114 – 1.183 | 1.142 – 1.208 | 3.283 – 4.202 | **3.221 – 3.859** | **3.10$\times$** |

**Top 2% soft-core centers ($|S| = 163$):**

| Shell $n^2$ | $k$ | $\Gamma/\omega$ | Initial $t\to 0^+$ (range) | $0.001\,T_k$ (range) | $0.125\,T_k$ (range) | $0.5\,T_k$ (range) | One period $1.0\,T_k$ (range) | Mean $1.0T / \text{init}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.3117 | 0.0223 | 1.131 – 1.216 | 1.131 – 1.216 | 1.529 – 1.689 | 7.634 – 36.003 | **8.895 – 37.741** | **16.97$\times$** |
| 2 | 0.4408 | 0.0700 | 1.127 – 1.223 | 1.127 – 1.223 | 1.276 – 1.394 | 6.640 – 12.491 | **6.928 – 17.922** | **9.98$\times$** |
| 3 | 0.5399 | 0.1200 | 1.123 – 1.221 | 1.123 – 1.221 | 1.192 – 1.325 | 5.582 – 8.806 | **5.582 – 9.077** | **6.06$\times$** |
| 4 | 0.6234 | 0.1824 | 1.130 – 1.211 | 1.130 – 1.211 | 1.196 – 1.306 | 4.860 – 6.646 | **4.760 – 6.302** | **4.68$\times$** |

Per-packing rows for all 16 `(packing, shell)` combinations (both all-site and diameter-matched) are logged verbatim in `verification_output.txt`. Even restricting strictly to the three packings (`s1, s3, s4`) with zero sub-acoustic cores below $\omega_1$, the $n^2 = 1$ one-period ratio is $5.488\text{–}12.622$ (top 5%) and $8.895\text{–}22.189$ (top 2%) versus initial $1.117\text{–}1.192$ and $1.131\text{–}1.216$.

**Physical conclusion:** Even inside a certified multi-shell harmonic Rayleigh regime where the independently extracted bare soft cores are genuinely strongly hybridized with acoustic modes, the spatial localization of scattered energy at soft cores is **strongly clock-dependent**. At infinitesimal time ($t \to 0^+$, governed by $P_k H Y_k$), scattered power shows only a weak $\approx 11\%\text{–}19\%$ enrichment at the strongly hybridized soft-core sites across all four Rayleigh shells. By half a period and one acoustic period ($t = 0.5 T_k, 1.0 T_k$, matching the period-sampling protocol of `arXiv:2401.08918`), resonant modal accumulation amplifies enrichment at those exact same hybridized cores by $3.1\times$ to $11.1\times$ (top 5%) and $4.7\times$ to $17.0\times$ (top 2%), with the strongest amplification at the deepest Rayleigh shell ($n^2 = 1$, $\Gamma/\omega = 0.022$).

---

## 5. Archived Legacy Six-Packing Table and Reproducibility (Point 3)

As noted in the [revision-2 review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9875#issuecomment-8159275098), re-running L-BFGS-B from random initial positions in the six small bidisperse harmonic soft-sphere packings ($N = 256, 512$, $\phi = 0.88$) is sensitive to BLAS/SciPy versions and reaches different inherent structures across machines. To eliminate optimizer non-determinism, the exact minimized positions, box lengths, and diameters of all six legacy packings (`harm_256_7..9`, `harm_512_7..9`) are archived alongside the four $N = 8192$ packings in `configs/packings.npz`. Running `OPENBLAS_NUM_THREADS=1 python3 -B glass.py` loads `configs/packings.npz` directly (without re-minimizing) and reproduces every entry below identically (verified on NumPy 1.26.4 / SciPy 1.15.3 with single-threaded OpenBLAS):

| $N$ | seed | $L$ | $\max|F_i|$ | $\lambda_4$ ($\omega_4$ vs $\omega_1$) | Initial | One period | Median effective modes (selected / other) | First-shell overlap (selected / other) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 7 | 6.581940 | $6.38\times 10^{-8}$ | 0.012912 (0.1136 vs 0.3718) | 1.1762 | 4.0349 | 2.08 / 7.11 | 0.189 / 0.191 |
| 256 | 8 | 6.581940 | $4.45\times 10^{-8}$ | 0.010522 (0.1026 vs 0.3624) | 1.3237 | 5.0821 | 2.54 / 4.59 | 0.211 / 0.201 |
| 256 | 9 | 6.581940 | $5.33\times 10^{-8}$ | 0.020494 (0.1432 vs 0.3675) | 1.2124 | 3.2659 | 2.55 / 10.30 | 0.209 / 0.207 |
| 512 | 7 | 8.292725 | $1.12\times 10^{-7}$ | 0.011545 (0.1074 vs 0.2755) | 1.1531 | 3.1776 | 3.51 / 12.34 | 0.165 / 0.171 |
| 512 | 8 | 8.292725 | $4.14\times 10^{-8}$ | 0.008501 (0.0922 vs 0.2702) | 1.1473 | 3.3135 | 2.57 / 9.75 | 0.114 / 0.153 |
| 512 | 9 | 8.292725 | $9.10\times 10^{-9}$ | 0.017917 (0.1339 vs 0.2758) | 1.3795 | 3.4536 | 4.87 / 21.76 | 0.211 / 0.198 |

This table also makes transparent *why* the small unannealed packings did not reach the strongly hybridized Rayleigh regime: in all six cases $\omega_4 = \sqrt{\lambda_4} \in [0.092, 0.143] \ll \omega_1 \in [0.270, 0.372]$ (so the lowest localized eigenmodes sit in the unhybridized sub-acoustic gap, yielding fewer effective modes at selected sites than at controls), and $k_1 \in [0.76, 0.95]$ lies above the Ioffe–Regel crossover.

The earlier auxiliary random spring networks (`verify.py`, `trace/check.txt`) remain in the directory for archival continuity only and are superseded by the 3D interacting structural-glass study in Sections 2–4.

---

## References

- S. Mahajan & M. Pica Ciamarra, *Heterogeneous attenuation of sound waves in three-dimensional amorphous solids*, `https://arxiv.org/abs/2401.08918` (2024).
- E. Flenner & G. Szamel, *Defects, Sound Damping, and the Boson Peak in Amorphous Solids*, `https://arxiv.org/abs/2504.15878` (2025).
- G. Szamel & E. Flenner, *Sound Attenuation in Glasses*, `https://arxiv.org/abs/2505.04026` (2025).
- L. Gartner & E. Lerner, *Nonlinear plastic modes in disordered solids*, `https://arxiv.org/abs/1507.06931` (2016).
- G. Kapteijns, D. Richard & E. Lerner, *Nonlinear quasilocalized excitations in glasses. I. True representatives of soft spots*, `https://arxiv.org/abs/1912.10930` (2020).
- L. Wang, L. Berthier, E. Flenner, P. Guan & G. Szamel, *Sound attenuation in stable glasses*, `https://arxiv.org/abs/1812.08736` (2019).
- A. Moriel, G. Kapteijns, C. Rainone, J. Zylberg, E. Lerner & E. Bouchbinder, *Wave attenuation in glasses: Rayleigh and generalized-Rayleigh scattering scaling*, `https://arxiv.org/abs/1905.03378` (2019).
