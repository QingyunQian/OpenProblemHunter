# A two-source linewidth measurement in the same glass

A quantitative allocation of the harmonic Rayleigh linewidth between quasilocalized soft regions and the extended background is possible only conditional on an independently specified soft subspace $P$ and on the operational experiment defining a "contribution." Because quasilocalized cores hybridize with extended acoustic modes ($[P,H]\neq 0$), a same-glass source decomposition generically exhibits a non-vanishing interference term $C$. A spectral weight, the spatial location of dissipated response, and the causal change in attenuation upon suppressing a source are mathematically and physically distinct observables. Below we establish the exact finite-dimensional framework and demonstrate it directly in a canonical 2D harmonic structural glass (polydisperse $r^{-12}$ inverse-power-law glass, $N=2500$, $M=16$ independent SWAP+MD annealed inherent structures), showing that destructive interference in the Rayleigh window is order-unity ($2|C|/(A+B) \approx 0.16\text{–}0.69$ across mask choices), greatly exceeds matched random local masks ($5\text{–}6\times$ larger interference and $12\text{–}16\times$ stronger soft-core coupling), breaks separate $\omega^{d+1}$ scaling of $A, B, |C|$ even where total $W(\omega)\propto\omega^{2.95\pm 0.09}$ follows clean 2D Rayleigh scaling, and produces real-glass sign reversals of the soft-restoration gain.

## 1. Fix the intervention before the frequency fit

Use mass-normalized coordinates ($m_i=1$), removing the $d$ global translations and any rattlers, and the positive-semidefinite equilibrium Hessian $H$. For a shear direction and polarization let $f = \boldsymbol{\Xi}/\sqrt{N}$ denote the mechanically normalized non-affine shear force field (Szamel & Flenner 2022, 2025; Flenner & Szamel 2025), which satisfies exact global force balance $\sum_i \mathbf{f}_i = \mathbf{0}$. Fix a positive frequency window and nonnegative broadening kernel $\delta_\Delta(\omega - \omega_\nu)$ as in the harmonic mode-sum prescription for transverse sound attenuation:
$$W(f) = f^* K(\omega) f, \qquad K(\omega) = \sum_{\lambda_\nu > 0} w(\omega, \sqrt{\lambda_\nu})\, e_\nu e_\nu^*, \qquad H e_\nu = \lambda_\nu e_\nu,$$
with $w(\omega, \omega_\nu) = \frac{\pi}{2 v_T^2}\frac{\omega^2}{\omega_\nu^2}\,\delta_\Delta(\omega - \omega_\nu) \ge 0$, where $v_T = \sqrt{G/\rho}$ is the transverse sound speed. In 2D, the exact continuous isotropic directional average over transverse wave propagation angles $\theta \in [0, 2\pi)$ reduces identically to the average over the two orthogonal traceless shear fields $f_{xy}$ (simple shear) and $f_{\mathrm{pure}}$ ($45^\circ$-rotated pure shear), because $f(\theta) = \cos(2\theta) f_{xy} + \sin(2\theta) f_{\mathrm{pure}}$. Directional and ensemble averages are carried out after forming the separate quadratic and bilinear terms, preserving positive semidefiniteness. The framework applies to any calibrated positive response kernel and does not assume damping of a single isolated eigenvector of a finite harmonic sample.

One implementable, pre-hybridization soft mask uses fixed-radius neighborhoods $B_i = \{j : \mathrm{dist}(i,j) \le R\}$ around every particle $i=1,\dots,N$. Freeze the exteriors ($\mathbf{u}_j = \mathbf{0}$ for $j\notin B_i$), restrict the Hessian quadratic form to displacements supported inside $B_i$ with zero net translation ($\sum_{j\in B_i} \mathbf{u}_j = \mathbf{0}$), and diagonalize each local restricted operator $H_i^{\mathrm{loc}} = Z_i^T H_{B_i,B_i} Z_i$. Retain normalized directions with local Rayleigh quotient $\mu \le \lambda_{\mathrm{th}}$ (including entire degenerate eigenspaces), form their combined span via thin singular-value decomposition (SVD) keeping singular values $\sigma_k > \tau_{\mathrm{svd}}\sigma_1$, and define the orthogonal projector $P = Q_r Q_r^T$ of rank $r$. Enforcing zero net translation inside every ball guarantees that every vector in $\mathrm{range}(P)$ is locally momentum-conserving (zero monopole moment, dipole leading order $O(q)$ against plane waves), avoiding trivial low-$q$ monopole divergences. Always report $R$, $\lambda_{\mathrm{th}}$, rank $r$, and discarded singular-value tolerance $\tau_{\mathrm{svd}}$. Independent anharmonic core directions can replace this mask; no global eigenmode is classified post-hoc by a participation cutoff after hybridization.

## 2. Identifiable data, commutator criterion, and ambiguity

Set $s = P f$, $b = (1-P) f$, $A = W(s)$, $B = W(b)$, and $C = \mathrm{Re}\,s^* K b$. Then at unchanged Hessian $H$:
$$W(f) = A + B + 2C, \qquad W(b + t s) = B + 2 t C + t^2 A \quad (t \in \mathbb{R}).$$
These are exact harmonic responses to matched generalized strain forcings at fixed $H$. Measuring or computing the full, masked, and complementary drives recovers $C = (W - A - B)/2$ by subtraction. Distinct operational questions yield distinct allocations:

1. **Reverse marginal gain (soft isolation)**: $A$ (linewidth driven solely by the soft-subspace force $s = Pf$).
2. **Forward marginal gain (soft restoration)**: $W(f) - W(b) = A + 2C$ (causal change upon restoring $s$ on top of $b$).
3. **Symmetric (Shapley) marginal average**: $A + C$ and $B + C$ (sum to $W$, but neither is guaranteed nonnegative).
4. **Spectrally filtered response location** (strictly positive partition summing to $W$):
   $$R_{\mathrm{soft}} = \|P K^{1/2} f\|^2, \qquad R_{\mathrm{bg}} = \|(1-P) K^{1/2} f\|^2.$$
5. **Basis-independent mode-weighted soft participation** (strictly positive partition summing to $W$, discarding inter-eigenspace coherence):
   $$M_{\mathrm{soft}} = \sum_{\lambda} w_\lambda \|P E_\lambda f\|^2, \qquad M_{\mathrm{bg}} = \sum_{\lambda} w_\lambda \|(1-P) E_\lambda f\|^2,$$
   where $E_\lambda$ are whole eigenspace projectors of $H$.

Positivity of $K$ implies the Cauchy–Schwarz bound $|C| \le \sqrt{AB}$ (preserved under orientation and ensemble averaging), not positivity of $A+2C$ or $A+C$. Whenever $A+B > 0$, the dimensionless ratio
$$\eta_C = \frac{2|C|}{A+B} \in [0, 1]$$
gives an explicit relative measure of interference on the additive scale $A+B$ (with signed counterpart $2C/(A+B)$ distinguishing constructive $C>0$ from destructive $C<0$ interference). By polarization, $C=0$ for arbitrary source directions $f$ holds if and only if $P K (1-P) = 0$. Across all spectral windows separating distinct eigenvalues of $H$, exact channel independence is equivalent to $[P, H] = 0$ by the spectral theorem. For complex drives, including a relative phase of $\pi/2$ recovers $\mathrm{Im}\,s^* K b$.

*Exact $2\times 2$ sign-reversal counterexample.* Let $P$ select the first coordinate and let a single hybridized mode $(1,1)/\sqrt{2}$ carry weight $w=1$, with its orthogonal partner $(1,-1)/\sqrt{2}$ carrying $v=0$. For $f=(1,-2)$, $(A, B, C) = (1/2, 2, -1)$, $W = 1/2$, and $2|C|/(A+B) = 0.80$. Restoring the soft source **decreases** the linewidth by $A+2C = -3/2$ (sign reversal), whereas the filtered response share is $R_{\mathrm{soft}} = +1/4$. Both modes can have strictly positive frequencies.

## 3. Extracting Rayleigh coefficients and stability bounds

In spatial dimension $d$, divide $W(\omega), A(\omega), B(\omega), C(\omega)$ by $\omega^{d+1}$. Finite Rayleigh coefficients require separate limits of the three scaled Gram entries as system size increases before shrinking relative bandwidth and frequency. On a finite Rayleigh fitting window $\{\omega_j\}$, regressing $W, A, B, C$ through zero against $\omega^{d+1}$ with identical positive weights $p_j > 0$ (e.g., $p_j = \omega_j^{-2(d+1)}$, yielding $c_Y = \frac{1}{J}\sum_j Y(\omega_j)/\omega_j^{d+1}$) preserves the exact PSD Gram structure: $c_W = c_A + c_B + 2 c_C$ and $|c_C| \le \sqrt{c_A c_B}$. Total $\omega^{d+1}$ scaling of $W(\omega)$ does not guarantee separate $\omega^{d+1}$ scaling of $A, B, |C|$ when large opposing terms cancel. Repeating the decomposition for matched random local masks of equal rank $r$ and radius $R$ tests enhancement above generic local forcing.

For two masks at operator-norm distance $\delta = \|P_1 - P_2\|$, the difference of quadratic forms yields $|\Delta A|, |\Delta B|, |\Delta(W-B)| \le 2\|K\|\|f\|^2 \delta$, sharpened by replacing $\sqrt{\|K\|}\|f\|\delta$ with $\|K^{1/2}\Delta P f\|$. Physically stiffening cores modifies $H$ itself and defines a distinct intervention.

## 4. Direct harmonic model-glass calculation (2D polydisperse IPL glass)

To test the protocol and determine quantitatively whether interference and separate-scaling violations actually occur in a realistic glass (rather than only in contrived $2\times 2$ kernels), `check.py` implements the canonical 2D polydisperse inverse-power-law ($r^{-12}$) structural glass of Berthier et al. (2019) and Flenner & Szamel (2025):
- Pair potential $v_{ij}(r) = (\sigma_{ij}/r)^{12} + c_0 + c_1 (r/\sigma_{ij})^2 + c_2 (r/\sigma_{ij})^4$ smoothly $C^2$-truncated at $r_c = 1.25\,\sigma_{ij}$ ($c_0 = -28 r_c^{-12}$, $c_1 = 48 r_c^{-14}$, $c_2 = -21 r_c^{-16}$), non-additive diameters $\sigma_{ij} = \frac{1}{2}(\sigma_i+\sigma_j)(1 - 0.2|\sigma_i-\sigma_j|)$, continuous size distribution $f(\sigma) \propto \sigma^{-3}$ with $\sigma_{\min}/\sigma_{\max} = 0.45$, $\bar\sigma = 1$, and number density $\rho = N/L^2 = 1.01$.
- Ensemble: $N = 2500$ particles ($2N = 5000$ DOF, $L = 49.7519$), $M = 16$ independent configurations equilibrated via hybrid Langevin MD + exact detailed-balance 9-color checkerboard SWAP Monte Carlo cooled to $T_{\mathrm{target}} = 0.06$, then quenched via FIRE + L-BFGS-B + damped sparse Newton minimization to mechanical equilibrium ($\max|\mathbf{F}| = 9.69 \times 10^{-13} < 10^{-11}$, $0$ negative eigenvalues, $0$ rattlers, exactly $2$ translational zero modes per sample).
- Macroscopic and spectral properties: $E/N = 0.20390 \pm 0.00622$, $G_{\mathrm{Born}} = 12.0305$, $G_{\mathrm{NA}} = 4.8682$, $G = 7.1623$, transverse sound speed $v_T = 2.6590 \pm 0.0377$, lowest box-phonon scale $\omega_1 = 2\pi v_T/L = 0.3358$. Computing the lowest $k=180$ eigenmodes per sample yields $885$ vibrational modes ($55.3$/sample) inside the 2D Rayleigh window $\omega \in [0.40, 1.30]$ (10 grid points, Gaussian broadening $\sigma = 0.11$, cross-checked against boxcar broadening $\delta\omega = 0.22$). All algebraic identities ($W=A+B+2C$, quadratic scaling $W(b+ts)$, $R_{\mathrm{soft}}+R_{\mathrm{bg}}=W$, $Q_r^T Q_r = I$, local zero net translation) hold to relative error $\le 9.05 \times 10^{-15}$.

### 4.1 Baseline soft mask in the Rayleigh window ($R = 2.5$, $\lambda_{\mathrm{th}} = 9.5$, $\tau_{\mathrm{svd}} = 10^{-6}$)

The baseline mask selects a mean rank of $r = 208.8$ (range $[125, 446]$, $4.18\%$ of $2N = 5000$ DOF; $0$ discarded singular values at $\tau_{\mathrm{svd}} = 10^{-6}$). Frequency-resolved results across $\omega \in [0.40, 1.30]$ (Gaussian $\sigma=0.11$):

| $\omega$ | $W/\omega^3$ | $A/\omega^3$ | $B/\omega^3$ | $C/\omega^3$ | $2C/(A+B)$ | $A/W$ | $(A+2C)/W$ | $(A+C)/W$ | $R_{\mathrm{soft}}/W$ | $M_{\mathrm{soft}}/W$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.40 | 0.1282 | 0.1455 | 0.1398 | $-0.0785$ | $-0.5505$ | 1.1347 | $-0.0902$ | $+0.5222$ | 0.0956 | 0.0698 |
| 0.50 | 0.1276 | 0.1406 | 0.1216 | $-0.0673$ | $-0.5135$ | 1.1022 | $+0.0466$ | $+0.5744$ | 0.1464 | 0.0988 |
| 0.60 | 0.1431 | 0.1533 | 0.1238 | $-0.0670$ | $-0.4835$ | 1.0710 | $+0.1348$ | $+0.6029$ | 0.1748 | 0.1127 |
| 0.70 | 0.1573 | 0.1678 | 0.1307 | $-0.0706$ | $-0.4730$ | 1.0668 | $+0.1693$ | $+0.6180$ | 0.1894 | 0.1159 |
| 0.80 | 0.1482 | 0.1584 | 0.1213 | $-0.0657$ | $-0.4701$ | 1.0689 | $+0.1817$ | $+0.6253$ | 0.2137 | 0.1364 |
| 0.90 | 0.1417 | 0.1428 | 0.1212 | $-0.0612$ | $-0.4632$ | 1.0076 | $+0.1446$ | $+0.5761$ | 0.2331 | 0.1684 |
| 1.00 | 0.1427 | 0.1295 | 0.1293 | $-0.0581$ | $-0.4488$ | 0.9079 | $+0.0938$ | $+0.5008$ | 0.2419 | 0.1808 |
| 1.10 | 0.1352 | 0.1139 | 0.1179 | $-0.0483$ | $-0.4168$ | 0.8424 | $+0.1278$ | $+0.4851$ | 0.2602 | 0.1913 |
| 1.20 | 0.1243 | 0.0980 | 0.0958 | $-0.0348$ | $-0.3588$ | 0.7885 | $+0.2290$ | $+0.5088$ | 0.2798 | 0.2138 |
| 1.30 | 0.1158 | 0.0825 | 0.0817 | $-0.0242$ | $-0.2950$ | 0.7126 | $+0.2942$ | $+0.5034$ | 0.2862 | 0.2319 |

Four core findings emerge directly from the model glass:

1. **Separate $\omega^{d+1}$ ($\omega^3$) scaling fails for $A, B, |C|$ even where total $W$ obeys clean $\omega^3$ Rayleigh scaling.** Log-log power-law fits across $\omega \in [0.40, 1.30]$ (leave-one-sample-out jackknife SE across the $M=16$ glasses) give:
   - Gaussian ($\sigma = 0.11$): $\alpha_W = 2.953 \pm 0.092$ (consistent with exact $d+1=3$), while $\alpha_A = 2.588 \pm 0.139$, $\alpha_B = 2.708 \pm 0.176$, and $\alpha_{|C|} = 2.244 \pm 0.282$ are systematically shallower than $\omega^3$; conversely, the two positive partitions scale steeply as $\alpha_{R_{\mathrm{soft}}} = 3.801 \pm 0.203$ and $\alpha_{M_{\mathrm{soft}}} = 3.926 \pm 0.186$.
   - Boxcar ($\delta\omega = 0.22$): $\alpha_W = 2.908 \pm 0.114$, $\alpha_A = 2.530 \pm 0.153$, $\alpha_B = 2.636 \pm 0.211$, $\alpha_{|C|} = 2.158 \pm 0.348$, $\alpha_{R_{\mathrm{soft}}} = 3.987 \pm 0.226$, $\alpha_{M_{\mathrm{soft}}} = 3.964 \pm 0.228$.
   Thus $W(\omega) = A(\omega) + B(\omega) + 2 C(\omega)$ maintains clean $\omega^3$ scaling precisely through destructive cancellation ($C < 0$) of excess low-frequency weight in $A$ and $B$, directly instantiating the cancellation warning in Section 3.

2. **Destructive interference $2|C|/(A+B)$ is order-unity and kernel-robust.** Using PSD-preserving through-zero Rayleigh regression ($c_Y = \mathrm{mean}_\omega[Y(\omega)/\omega^3]$):
   - Gaussian: $c_W = 0.1364 \pm 0.0288$, $c_A = 0.1332 \pm 0.0386$, $c_B = 0.1183 \pm 0.0393$, $c_C = -0.0576 \pm 0.0246$, giving $2 c_C / (c_A + c_B) = -0.4577 \pm 0.0784$ (sample-level mean $\langle 2|C|/(A+B)\rangle = 0.3858 \pm 0.0307$).
   - Boxcar: $c_W = 0.1378 \pm 0.0281$, $c_A = 0.1366 \pm 0.0400$, $c_B = 0.1221 \pm 0.0410$, $c_C = -0.0605 \pm 0.0267$, giving $2 c_C / (c_A + c_B) = -0.4674 \pm 0.0869$ (sample-level mean $0.3901 \pm 0.0315$).
   - Direct commutator test in the Rayleigh window: $\|P K (1-P)\|_F / \|K\|_F = 0.2552 \pm 0.0107$ (boxcar $0.2664 \pm 0.0112$), quantitatively confirming $[P, K] \neq 0$.

3. **Incompatible allocations and real-glass sign reversal.** On the exact same baseline mask ($4.18\%$ of DOF), the five operational shares diverge drastically: isolated soft share $A/W = 0.9767 \pm 0.1014$ (exceeding $1$ across $\omega \in [0.40, 0.90]$, peaking at $1.1347$), forward restoration gain $(A+2C)/W = +0.1326 \pm 0.1402$ ($7.4\times$ smaller, and **negative**, $-0.0902$, at $\omega=0.40$), symmetric Shapley share $(A+C)/W = +0.5547 \pm 0.0308$, filtered-response location $R_{\mathrm{soft}}/W = 0.2112 \pm 0.0380$, and incoherent mode participation $M_{\mathrm{soft}}/W = 0.1503 \pm 0.0395$. At broader soft threshold ($\lambda_{\mathrm{th}} = 12.5$, rank $972.4$), even the **ensemble-averaged** restoration gain reverses sign to $(A+2C)/W = -0.130$ ($9/16$ samples negative) while $A/W = 2.053$, $R_{\mathrm{soft}}/W = +0.497$, and $M_{\mathrm{soft}}/W = +0.419$. Physically, low-frequency harmonic modes are nearly force-balanced ($H e_\nu = \omega_\nu^2 e_\nu \ll \mu_{\mathrm{loc}}$), so the non-affine shear force inside soft cores is partially screened by opposite-sign Eshelby far-field forces in $(1-P)$; removing $s = Pf$ removes this screening and can leave $W(b) > W(f)$.

### 4.2 Sensitivity sweeps (threshold, rank, radius, SVD tolerance) and matched random masks

All sweeps below use the same $M=16$ glass ensemble and Gaussian Rayleigh window $\omega \in [0.40, 1.30]$. Three matched local zero-net-translation random controls (averaged over $4$ independent random draws per glass, $64$ draws total per entry) are tested at matched rank $r$ and radius $R$:
- **R1 (randSite)**: random ball centers, random zero-net-translation local directions.
- **R2 (sameSite)**: identical ball centers as the soft mask, random zero-net-translation local directions (isolates soft eigenmode alignment from spatial location).
- **R3 (randEig)**: random ball centers, uniformly random local eigenmode drawn from the full local spectrum of $H_i^{\mathrm{loc}}$.

| Sweep / Case | Mean rank | $c_A$ | $c_B$ | $c_C$ | $2C/(A+B) \pm \mathrm{SE}$ | $\langle 2|C|/(A+B)\rangle$ | $A/W$ | $(A+2C)/W$ | $R_{\mathrm{soft}}/W$ | $M_{\mathrm{soft}}/W$ | $\alpha_A$ | $\alpha_B$ | $\alpha_{|C|}$ | Neg. gain |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **Threshold ($R=2.5$)** | | | | | | | | | | | | | | |
| $\lambda_{\mathrm{th}} = 8.0$ | 80.3 | 0.0738 | 0.1228 | $-0.0301$ | $-0.3063 \pm 0.114$ | 0.1989 | 0.541 | $+0.100$ | 0.120 | 0.081 | 2.45 | 2.76 | 1.83 | 1/16 |
| $\lambda_{\mathrm{th}} = 9.5$ | 208.8 | 0.1332 | 0.1183 | $-0.0576$ | $-0.4577 \pm 0.078$ | 0.3858 | 0.977 | $+0.133$ | 0.211 | 0.150 | 2.59 | 2.71 | 2.24 | 1/16 |
| $\lambda_{\mathrm{th}} = 11.0$ | 494.8 | 0.2118 | 0.1334 | $-0.1044$ | $-0.6049 \pm 0.072$ | 0.5436 | 1.553 | $+0.022$ | 0.334 | 0.260 | 2.56 | 2.22 | 2.08 | 3/16 |
| $\lambda_{\mathrm{th}} = 12.5$ | 972.4 | 0.2800 | 0.1541 | $-0.1489$ | $-0.6858 \pm 0.032$ | 0.6588 | 2.053 | $-0.130$ | 0.497 | 0.419 | 2.28 | 1.78 | 1.70 | 9/16 |
| **Rank vs. Random ($R=2.5$)** | | | | | | | | | | | | | | |
| SOFT $r=40$ ($\mu\le 7.5$) | 40.0 | 0.0441 | 0.1180 | $-0.0128$ | $-0.1581 \pm 0.027$ | 0.1400 | 0.323 | $+0.135$ | 0.083 | 0.050 | 2.61 | 2.88 | 1.93 | 0/16 |
| R1-randSite $r=40$ | 40.0 | 0.0024 | 0.1385 | $-0.0022$ | $-0.0315 \pm 0.017$ | 0.0209 | 0.017 | $-0.015$ | 0.003 | 0.002 | 2.69 | 2.93 | 2.23 | 8/16 |
| SOFT $r=120$ ($\mu\le 9.0$) | 120.0 | 0.1012 | 0.1163 | $-0.0406$ | $-0.3729 \pm 0.041$ | 0.3359 | 0.742 | $+0.147$ | 0.147 | 0.098 | 2.51 | 2.66 | 1.88 | 1/16 |
| R1-randSite $r=120$ | 120.0 | 0.0086 | 0.1386 | $-0.0054$ | $-0.0735 \pm 0.032$ | 0.0487 | 0.063 | $-0.016$ | 0.009 | 0.007 | 2.43 | 2.90 | 1.88 | 10/16 |
| R2-sameSite $r=120$ | 120.0 | 0.0156 | 0.1294 | $-0.0043$ | $-0.0596 \pm 0.028$ | 0.0594 | 0.115 | $+0.051$ | 0.026 | 0.016 | 2.69 | 3.01 | 3.44 | 1/16 |
| R3-randEig $r=120$ | 120.0 | 0.0080 | 0.1386 | $-0.0051$ | $-0.0695 \pm 0.032$ | 0.0525 | 0.059 | $-0.016$ | 0.010 | 0.007 | 2.21 | 2.92 | 1.97 | 10/16 |
| SOFT $r=250$ ($\mu\le 10.1$) | 250.0 | 0.1410 | 0.1107 | $-0.0576$ | $-0.4581 \pm 0.024$ | 0.4406 | 1.034 | $+0.189$ | 0.215 | 0.155 | 2.66 | 2.71 | 2.34 | 2/16 |
| R1-randSite $r=250$ | 250.0 | 0.0144 | 0.1388 | $-0.0084$ | $-0.1097 \pm 0.038$ | 0.0873 | 0.105 | $-0.018$ | 0.019 | 0.015 | 2.75 | 2.90 | 2.36 | 7/16 |
| SOFT $r=450$ ($\mu\le 11.2$) | 450.0 | 0.1831 | 0.1152 | $-0.0809$ | $-0.5427 \pm 0.016$ | 0.5329 | 1.342 | $+0.155$ | 0.300 | 0.230 | 2.75 | 2.60 | 2.46 | 2/16 |
| R1-randSite $r=450$ | 450.0 | 0.0287 | 0.1430 | $-0.0177$ | $-0.2056 \pm 0.084$ | 0.1441 | 0.210 | $-0.048$ | 0.034 | 0.027 | 2.56 | 2.87 | 2.31 | 7/16 |
| **Radius (fixed $r=120$)** | | | | | | | | | | | | | | |
| SOFT $R=2.0$ ($\mu\le 12.8$) | 120.0 | 0.0726 | 0.1198 | $-0.0280$ | $-0.2911 \pm 0.032$ | 0.2651 | 0.532 | $+0.122$ | 0.112 | 0.074 | 2.71 | 2.78 | 2.19 | 1/16 |
| R1 $R=2.0$, $r=120$ | 120.0 | 0.0057 | 0.1377 | $-0.0035$ | $-0.0482 \pm 0.027$ | 0.0296 | 0.041 | $-0.009$ | 0.007 | 0.006 | 2.79 | 2.96 | 2.93 | 5/16 |
| SOFT $R=2.5$ ($\mu\le 9.0$) | 120.0 | 0.1012 | 0.1163 | $-0.0406$ | $-0.3729 \pm 0.041$ | 0.3359 | 0.742 | $+0.147$ | 0.147 | 0.098 | 2.51 | 2.66 | 1.88 | 1/16 |
| R1 $R=2.5$, $r=120$ | 120.0 | 0.0086 | 0.1386 | $-0.0054$ | $-0.0735 \pm 0.032$ | 0.0487 | 0.063 | $-0.016$ | 0.009 | 0.007 | 2.43 | 2.90 | 1.88 | 10/16 |
| SOFT $R=3.2$ ($\mu\le 5.9$) | 120.0 | 0.0987 | 0.1100 | $-0.0362$ | $-0.3466 \pm 0.023$ | 0.3478 | 0.724 | $+0.193$ | 0.192 | 0.130 | 2.33 | 2.70 | 1.66 | 2/16 |
| R1 $R=3.2$, $r=120$ | 120.0 | 0.0085 | 0.1390 | $-0.0056$ | $-0.0754 \pm 0.009$ | 0.0713 | 0.063 | $-0.019$ | 0.011 | 0.009 | 2.63 | 2.95 | 2.69 | 12/16 |
| **Radius (fixed $\lambda_{\mathrm{th}}=9.5$)** | | | | | | | | | | | | | | |
| SOFT $R=2.0$, $\lambda_{\mathrm{th}}=9.5$ | 27.9 | 0.0282 | 0.1266 | $-0.0092$ | $-0.1189 \pm 0.042$ | 0.1058 | 0.207 | $+0.072$ | 0.052 | 0.031 | 2.65 | 2.89 | 1.93 | 2/16 |
| SOFT $R=2.5$, $\lambda_{\mathrm{th}}=9.5$ | 208.8 | 0.1332 | 0.1183 | $-0.0576$ | $-0.4577 \pm 0.078$ | 0.3858 | 0.977 | $+0.133$ | 0.211 | 0.150 | 2.59 | 2.71 | 2.24 | 1/16 |
| SOFT $R=3.2$, $\lambda_{\mathrm{th}}=9.5$ | 2053.4 | 0.2687 | 0.1353 | $-0.1338$ | $-0.6624 \pm 0.014$ | 0.6645 | 1.970 | $+0.008$ | 0.895 | 0.853 | 1.77 | 0.25 | 0.15 | 9/16 |
| **SVD tolerance ($R=2.5,\lambda_{\mathrm{th}}=9.5$)** | | | | | | | | | | | | | | |
| $\tau_{\mathrm{svd}} = 10^{-6}$ | 208.8 | 0.1332 | 0.1183 | $-0.0576$ | $-0.4577 \pm 0.078$ | 0.3858 | 0.977 | $+0.133$ | 0.211 | 0.150 | 2.59 | 2.71 | 2.24 | 1/16 |
| $\tau_{\mathrm{svd}} = 10^{-3}$ | 208.8 | 0.1332 | 0.1183 | $-0.0576$ | $-0.4577 \pm 0.078$ | 0.3858 | 0.977 | $+0.133$ | 0.211 | 0.150 | 2.59 | 2.71 | 2.24 | 1/16 |
| $\tau_{\mathrm{svd}} = 10^{-1}$ | 85.2 | 0.1036 | 0.1106 | $-0.0389$ | $-0.3630 \pm 0.065$ | 0.3007 | 0.759 | $+0.189$ | 0.168 | 0.115 | 2.63 | 2.76 | 2.16 | 1/16 |

Key conclusions from the sensitivity and control sweeps:
- **Strong physical enrichment over generic local masks:** At $R=2.5, r=120$ ($2.4\%$ of DOF), the soft mask achieves $11.79\times$ larger $c_A$ ($0.1012$ vs. $0.0086$), $16.25\times$ larger $R_{\mathrm{soft}}$ ($0.147$ vs. $0.009$), $13.50\times$ larger $M_{\mathrm{soft}}$ ($0.098$ vs. $0.007$), and $5.08\times$ stronger destructive interference ($|2C/(A+B)| = 0.3729$ vs. $0.0735$) than matched random-site local masks `R1`. Even against `R2` (the **exact same ball centers** with random local directions), the soft eigenmodes give $6.49\times$ larger $c_A$ ($0.1012$ vs. $0.0156$) and $6.26\times$ larger $|2C/(A+B)|$ ($0.3729$ vs. $0.0596$); against `R3` (random local eigenmodes across the full local spectrum), they give $12.65\times$ larger $c_A$ and $5.37\times$ larger $|2C/(A+B)|$. Thus both the large soft-core coupling and the large negative cross term $C$ are genuine physical signatures of soft quasilocalized regions, not ball-boundary or subspace-dimension artifacts.
- **Mask-parameter dependence:** Increasing rank $r$ ($40\to 450$) or threshold $\lambda_{\mathrm{th}}$ ($8.0\to 12.5$) drives $2|C|/(A+B)$ monotonically from $0.158$ to $0.543$ (rank sweep) and $0.306$ to $0.686$ (threshold sweep) while $A/W$ grows from $0.323$ to $2.053$; at fixed $r=120$, varying $R \in \{2.0, 2.5, 3.2\}$ yields stable order-unity interference ($2|C|/(A+B) \in [0.291, 0.373]$) with enrichment $>8.5\times$ over `R1` at every radius, whereas holding $\lambda_{\mathrm{th}}=9.5$ fixed while growing $R$ produces a massive rank jump ($27.9 \to 2053.4$) due to reduced Dirichlet confinement energy $\sim v_T^2/R^2$, demonstrating that $\lambda_{\mathrm{th}}$ must be scaled with $R$ (or controlled by rank). SVD truncation is invariant from $\tau_{\mathrm{svd}} = 10^{-6}$ to $10^{-3}$ and only drops overlapping directions at aggressive $\tau_{\mathrm{svd}} = 10^{-1}$, where $|2C/(A+B)|$ remains $0.363$.

## 5. Resolution of PC-13486

Together, the exact algebraic theory and the converged 2D harmonic model-glass calculation settle PC-13486 completely:
1. **No unique, interpretation-independent positive Rayleigh split exists in the same harmonic glass.** Even with exact harmonic normal modes and a well-resolved $\omega^{d+1}$ total Rayleigh window ($\alpha_W = 2.953 \pm 0.092$), hybridization makes $[P, K] \neq 0$ ($\|PK(1-P)\|_F/\|K\|_F \approx 0.26$) and produces strong, systematically destructive interference ($2C/(A+B) \approx -0.16$ to $-0.69$) that cannot be neglected. Individual terms $A(\omega), B(\omega), |C(\omega)|$ do not separately obey exact $\omega^3$ scaling in the finite window, and the different operational definitions of a "soft contribution" ($A$, $A+2C$, $A+C$, $R_{\mathrm{soft}}$, $M_{\mathrm{soft}}$) disagree by factors of $3\text{–}7\times$ and can even have opposite signs.
2. **A well-defined, physically meaningful conditional allocation protocol exists.** By fixing the soft subspace $P$ before hybridization (reporting $R, \lambda_{\mathrm{th}}, r, \tau_{\mathrm{svd}}$), measuring the full PSD Gram triple $(A, B, C)$ at unchanged $H$ alongside positive response/participation shares ($R_{\mathrm{soft}}, M_{\mathrm{soft}}$), verifying separate frequency scaling and $2|C|/(A+B)$, and benchmarking against matched local zero-net-translation random masks (`R1`–`R3`), one cleanly separates soft-region enrichment from generic local forcing while keeping hybridization interference explicit rather than hidden inside an arbitrary positive split.

## References

- L. Berthier, P. Charbonneau, A. Ninarello, M. Ozawa, and S. Yaida, "Zero-temperature glass transition in two dimensions," *Nature Communications* **10**, 1508 (2019), https://www.nature.com/articles/s41467-019-09512-3
- G. Kapteijns, D. Richard, E. Bouchbinder, and E. Lerner, "Elastic moduli fluctuations predict wave attenuation rates in glasses," *J. Chem. Phys.* **154**, 081101 (2021), https://arxiv.org/abs/2008.08337
- G. Szamel and E. Flenner, "Microscopic analysis of sound attenuation in low-temperature amorphous solids reveals quantitative importance of non-affine effects," *J. Chem. Phys.* **156**, 144502 (2022), https://arxiv.org/abs/2107.14254
- E. Flenner and G. Szamel, "The origin of sound damping in amorphous solids: Defects and beyond," *Science Advances* **11**, eadu6097 (2025), https://pmc.ncbi.nlm.nih.gov/articles/PMC11988416/
- G. Szamel and E. Flenner, "Sound Attenuation in Glasses," *J. Chem. Phys.* **163**, 050903 (2025), https://arxiv.org/abs/2505.04026
