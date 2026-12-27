# Work Log for PC-002369

## Chronological Derivation & Verification Record

1. **Literature & Convention Lock-in:**
   - Unpacked and read Z. Dong (`arXiv:2610.19149`) and S. Caron-Huot, Y.-Z. Li, J. Parra-Martinez, and D. Simmons-Duffin (`arXiv:2201.06602`).
   - Locked down mostly-minus signature $\eta_{\mu\nu} = \mathrm{diag}(+1,-1,-1,-1)$, DD strip $y \in [0, Y_0]$, $M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$, and bulk four-graviton EFT parameters $g_4, \hat{g}_3, g_5$.

2. **Meromorphic Spin-2 Polarizations & Pure-MHV Helicity:**
   - Constructed $H_{i,\pm}^{ab} = e_{i,\pm}^a e_{i,\pm}^b$ directly from the meromorphic tangential vector $e_{i,\pm} = (\xi_i \pm i\zeta_i)/\sqrt{2}$, eliminating all square-root branch cuts in the dispersion plane and confining all kinematic poles to $|s_{\mathrm{pole}} - \Sigma/2| \le 0.01950\,\Lambda_{\mathrm{EFT}}^2 \ll \omega = 0.60\,\Lambda_{\mathrm{EFT}}^2 < R_{\min} = 0.66227\,\Lambda_{\mathrm{EFT}}^2$.
   - Proved and certified to $< 10^{-42}$ in 160-bit `IV` that every momentum-conserving traveling-wave channel is 100% pure-MHV (zero $++++$/$\hat{g}_4$, zero $+++-$) and diagonalizes to a rank-1 $SO(2)$ phase factor $\Phi_{ij}(\theta) = (c_1 c_2 c_3 c_4)^2$ with $\Phi_{ij}(-\theta) = \Phi_{ij}(\theta)^*$.

3. **4D Einstein-Hilbert Vertex, Neumann Decoupling, & Wall-Layer Analysis (Bugs Caught):**
   - *Bug caught during vertex check:* Initial off-shell contraction of the naive tangential $e_{i,+}$ against the full 18-term $\Gamma\Gamma$ vertex had gauge-variant $O(k^2)$ artifacts; switching to the exact gauge-regularized representative $e_{i,\mathrm{reg}}^\mu = e_{i,+}^\mu - p_{i,\sigma_i}^\mu/(k_i\sqrt{2}\rho_i)$ and lowering indices covariantly with $\eta_{\mu\nu}$ in `riemann_sw` and `eh_vertex_momentum` restored exact $1/16$ Dirichlet normalization and exact $O(s_\parallel^{-2})$ vanishing of $N/s_\parallel^2$ (confirming raw Neumann radion exchange is purely $O(s_\parallel^0)$ and contributes identically zero to the 2SDR).
   - *Physics insight:* Linearized Riemann tensor contractions ($|\mathrm{Ric}| \le 1.37 \times 10^{-13}$) showed $O_1(y) + O_2(y) = \mathrm{const}$ for single-mode $n = 1$ ($\epsilon_{\mathrm{wall}} = 2/(Y_0\Lambda)$). Identifying the Hilbert-transformed traveling-wave boundary cancellation $\psi_+(0) = \psi_+(Y_0) = 0$ led to the two-mode $\{1, 3\}$ dipole packet $\psi_{\mathrm{dip}} = (u_1 - u_3)/\sqrt{2}$ with $\rho_{\mathrm{eff}}(y) = \frac{2}{Y_0}\sin^2(\pi y/Y_0)$ and $\epsilon_{\mathrm{wall}}(45) = 5.618 \times 10^{-7} < 10^{-6}$.

4. **Exact Bernstein & Wigner $SO(3) \to SO(2)$ Certification:**
   - Replaced floating-point Wigner $d^J_{m,h}(\pi/2)$ sums (which suffered catastrophic cancellation for $J \ge 20$) with exact `fractions.Fraction` evaluation, verifying $\sum_{m=-J}^J [d^J_{m,h}(\pi/2)]^2 = 1$ identically and the Fourier decomposition of $d^J_{00} = P_J$ and $d^J_{44}$ to `5.27e-15`.
   - Certified exact rational Bernstein minima $Q_2 = 8651/196608$ ($\mathbb{R}^2$) and $Q_3 = 233537/4718592$ ($\mathbb{R}^4$).

5. **All-$\ell$, All-Energy Positivity Certification for Theorems 1 & 2 (Algorithmic Breakthroughs & Bugs Caught):**
   - *Bug caught:* An early implementation of `_mono_sin_ratio_dual3` assumed $\sin(cu)/\sin(c)$ was decreasing rather than strictly increasing in $c \in [0, \pi/2)$; outward-rounded interval assertion `lo <= hi` caught this immediately and locked in the exact increasing monotonicity ($u\cot(cu) > \cot c$).
   - *Bug caught:* Evaluating interval rotation recurrences on interval arguments $x_{\mathrm{iv}}$ caused exponential interval wrapping; all trigonometric evaluations were restricted to exact scalar points $X_{\mathrm{pt}}$, paired with rigorous analytic derivative/curvature remainders.
   - *Key mathematical breakthroughs enabling `< 25s` complete certification of the $4 \times 4$ matrix in Stage 5:*
     1. Positive energy-factor rescaling by $D_0(z) = 1 + \omega^2 z^4$ (monotone $q_{\mathrm{den}}(z), r_{\mathrm{den}}(z)$).
     2. Common-frequency integration variable $\phi = \theta / z \in [0, 1.79]$, unifying the Fourier frequency $X_t = \ell z$ across all 7 matrix entries, eliminating relative phase jitter, and yielding $C^2$-smooth zero extension past $\phi_{\max,ij}(z)$ (zero upper boundary terms in 2-step & 3-step IBP).
     3. Orthogonal dipole congruence $B_o = U_3^T B U_3$ applied directly to panel Taylor jets prior to quadrature error and curvature bounding, eliminating $O(500\times)$ determinant cancellation.
     4. Rigorous IEEE-754 outward-rounded `FIV` (`math.nextafter`, zero libm transcendental trust) with Higham midpoint-radius summation, simultaneous $\pm X_t$ evaluation, and exact $O(h^2/8)$ linear interpolation + weighted diagonal congruence shift $S = \mathrm{diag}(E_{pp} + \sum_{q\neq p}\frac{w_q}{w_p}E_{pq})$ + Sylvester principal minors.

6. **Final End-to-End Verification:**
   - Tightened Stage 6 160-bit quadrature with a two-zone $q$-split at $8\pi/Y_0$ and verified exact $R$-independence across $R = 8$ vs $R = 16$ ($N_c = 32$) as well as strict enclosure of the single-mode contour value inside the 160-bit analytic interval.
   - Updated Negative Control 2 to demonstrate the exact $\omega = 0$ bulk sign flip ($I_{g_4} Y_0 = +2.18 \times 10^{-3}$ at $Y_0\Lambda = 100$ and $+2.72 \times 10^{-3}$ in the bulk limit).
   - Ran `python3 -IS verify_all.py`: all 6 stages passed with zero errors in `46.65s`.
