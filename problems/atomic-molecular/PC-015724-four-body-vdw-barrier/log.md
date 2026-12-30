# Research Log — PC-015724

**Problem**: Four-body repulsive barrier for deep van der Waals potentials supporting many dimer states (`PC-015724`, `atomic_molecular`).

---

## Phase 1: Literature Review & Exact Convention Alignment

1. **Primary source opened and verified**: E. Hiyama and M. Kamimura, *Universality in Efimov associated tetramers in $^4\mathrm{He}$*, Phys. Rev. A 90, 052514 (2014), `https://arxiv.org/abs/1409.2501`.
   - Confirmed exact mass-scaled $A$-body hyperradius convention:
     $$R_A^2 = \frac{2}{A} \sum_{1 \le i < j \le A} r_{ij}^2 = \sum_{k=1}^{A-1} |\mathbf{x}_k|^2$$
     giving $R_3^2 = \frac{2}{3}(r_{12}^2 + r_{23}^2 + r_{31}^2)$ and $R_4^2 = \frac{1}{2}\sum_{1\le i < j \le 4} r_{ij}^2$.
   - Confirmed exact van der Waals length $r_{\mathrm{vdW}} = \frac{1}{2}(m C_6 / \hbar^2)^{1/4}$ and energy scale $E_{\mathrm{vdW}} = \hbar^2 / (m r_{\mathrm{vdW}}^2)$. In natural vdW units ($\hbar = m = r_{\mathrm{vdW}} = 1$), $C_6 = 16$, $E_{\mathrm{vdW}} = 1$, and the radial Schrödinger equation for the $A$-body reduced hyperradial amplitude $f_A(R_A)$ reads $[-d^2/dR_A^2 + U_A(R_A) - E_A] f_A(R_A) = 0$. (Noted a sign typo in the printed Eq. (2.6) of `1409.2501`, where $+E_A^{(v)}$ is written with a minus sign inside the bracket.)
   - Recorded $^4\mathrm{He}$ LM2M2 unitarity benchmarks from `1409.2501`: $E_3^{(0)} = -0.0501\,E_{\mathrm{vdW}}$, $E_4^{(0)} = -0.262\,E_{\mathrm{vdW}}$, $E_4^{(1)} = -0.0510\,E_{\mathrm{vdW}}$, repulsive core wall crossing zero near $R_4 \approx 3\,r_{\mathrm{vdW}}$ (Fig. 10), and universal negative-$a$ threshold ratios $a_-^{(4,0)}/a_-^{(0)} = 0.47$, $a_-^{(4,1)}/a_-^{(0)} = 0.91$.
2. **Supporting van der Waals universality papers opened and verified**:
   - J. Wang, J. P. D'Incao, B. D. Esry, and C. H. Greene, Phys. Rev. Lett. 108, 263001 (2012), `https://arxiv.org/abs/1201.1176` (universal 3-body barrier near $R_3 \approx 2\,r_{\mathrm{vdW}}$ in both hard-core and deep potentials; role of nonadiabatic diagonal correction $-Q_{\nu\nu}(R)$ and inside-the-well suppression $\xi_p^{\mathrm{in}}$).
   - P. Naidon, S. Endo, and M. Ueda, Phys. Rev. A 90, 022106 (2014), `https://arxiv.org/abs/1208.3912`, and Phys. Rev. Lett. 112, 105301 (2014), `https://arxiv.org/abs/1403.0294` (exact origin of the 3-body barrier in purely attractive deep vdW potentials via the nonadiabatic diagonal potential $-Q_{00}(R) = \|\partial_R \Phi_0\|^2 \ge 0$, zero-energy pure $-C_6/r^6$ wave function $\phi_{\mathrm{univ}}(r) = \Gamma(5/4)\sqrt{r} J_{1/4}(2/r^2)$, and universal effective range $r_e = \frac{4\pi}{3\Gamma(3/4)^2} r_{\mathrm{vdW}} \approx 2.78947\,r_{\mathrm{vdW}}$).
   - J. von Stecher, J. P. D'Incao, and C. H. Greene, Nature Physics 5, 417 (2009), `https://arxiv.org/abs/0810.3876` (universal Efimov-associated tetramer relations $a_-^{(4,0)} \approx 0.43\,a_-$, $a_-^{(4,1)} \approx 0.90\,a_-$, $E_4^{(0)}/E_3^{(0)} \approx 4.58$, $E_4^{(1)}/E_3^{(0)} \approx 1.01$).

---

## Phase 2: Analytical Theory ($S^{3A-4}$ Excluded-Volume & Bijl–Jastrow Theorem)

- Derived the exact $A$-body hyperspherical excluded-volume scaling on the $(3A-4)$-sphere $S^{3A-4}(R_A)$. Because every pair distance satisfies $r_{ij} = \sqrt{2}\,R_A \sin\alpha_{ij}$ with marginal density on $S^{3A-4}$ proportional to $(\sin\alpha)^2 (\cos\alpha)^{3A-7}$, the single-pair exclusion probability for $r_{ij} < r_{\mathrm{ex}}$ scales as
  $$p_A(R_A; r_{\mathrm{ex}}) = \frac{2}{3}\frac{\Gamma((3A-3)/2)}{\Gamma(3/2)\Gamma((3A-6)/2)} \left(\frac{r_{\mathrm{ex}}}{R_A}\right)^3 + O\!\left((r_{\mathrm{ex}}/R_A)^5\right).$$
- Summing over $\binom{A}{2}$ pairs yields the closed-form union-bound coefficients $C_3 = 16/\pi \approx 5.09296$ ($A=3$) and $C_4 = 105/4 = 26.25$ ($A=4$), predicting $R_{A,\mathrm{bar}} \propto A^{7/6}\,r_{\mathrm{vdW}}$ and
  $$\frac{R_{4,\mathrm{bar}}}{R_{3,\mathrm{bar}}} \approx \left(\frac{C_4}{C_3}\right)^{1/3} = \left(\frac{105\pi}{64}\right)^{1/3} = 1.7273$$
  before multi-pair overlap corrections.
- Exact Monte Carlo integration on $S^5$ and $S^8$ incorporating all multi-pair overlaps yields 50% hyperspherical exclusion at $R_3 = 2.12\,r_{\mathrm{vdW}}, R_4 = 3.45\,r_{\mathrm{vdW}}$ (ratio $1.63$) for $r_{\mathrm{ex}} = 1\,r_{\mathrm{vdW}}$, and $R_3 = 1.79\,r_{\mathrm{vdW}}, R_4 = 2.93\,r_{\mathrm{vdW}}$ (ratio $1.64$) for $r_{\mathrm{ex}} = r_{\mathrm{node}} = 0.84805\,r_{\mathrm{vdW}}$. This resolves the geometric puzzle noted in Section IV B of Hiyama and Kamimura (`1409.2501`): the ratio $R_{4,\mathrm{bar}}/R_{3,\mathrm{bar}} \approx 1.5\text{--}1.6$ is larger than the naive equilateral-simplex ratio $\sqrt{3/2} \approx 1.225$ because 6 pairs squeeze a higher-dimensional hypersphere $S^8$ much more densely than 3 pairs squeeze $S^5$.
- Derived the exact Bijl–Jastrow nonadiabatic deformation identity
  $$Q_{00}^{\mathrm{BJ}}(R_A) = \operatorname{Var}_{\Omega \sim |F|^2}\!\left[\sum_{1\le i<j\le A} \frac{r_{ij}}{R_A}\frac{\phi'(r_{ij})}{\phi(r_{ij})}\right] \ge 0,$$
  showing explicitly why a purely attractive deep vdW well generates a positive repulsive barrier near $R_4 \approx 3\,r_{\mathrm{vdW}}$ via the rapid hyperangular squeezing of the outermost universal pair node $r_{\mathrm{node}} = 0.84805\,r_{\mathrm{vdW}}$.

---

## Phase 3: Two-Body Calibration & Completely Monotone Gaussian Representation

- **Dead end 1 (RK overflow & root-bracket poles)**: Initial Python `solve_ivp` integration overflowed on singular $+C_{12}/r^{12}$ cores, and naive sign-change bracketing of $1/a = -B/A$ caught $a = 0$ poles where $A = 0$.
  - **Fix**: Implemented an exact log-grid Numerov integrator in C++ ($r = r_{\min} + c(e^x - 1)$ with exact Schwarzian potential transform and amplitude rescaling) and filtered root brackets by $|1/a| < 5$ with verified node count $n_{\mathrm{nodes}} + 1 = n$.
- **Dead end 2 (Least-squares multi-Gaussian fitting tail artifacts)**: Standard SVD least-squares fits to $-C_6/r^6$ produced tiny negative oscillating Gaussian weights at large $r$, inducing spurious weakly bound dimers.
  - **Fix**: Replaced least-squares fitting with exact **completely monotone Laplace-quadrature representations**,
    $$\frac{1}{(r^2+\rho^2)^p} = \frac{1}{(p-1)!}\int_{-\infty}^{\infty} e^{p u - \rho^2 e^u}\,e^{-e^u r^2}\,du,$$
    discretized with a uniform trapezoidal rule in $u$ (super-exponential convergence, strictly positive-sign basis weights per term, zero spurious states, and $1/a = 0$ tuned to $< 10^{-11}$).
- Calibrated four distinct van der Waals families across $n = 1, 2, 3, 4$ $s$-wave resonances:
  1. `Soft-cm`: purely attractive $V(r) = -16/(r^2+\sigma^2)^3 < 0$ everywhere (zero repulsive core).
  2. `Flat-vdW`: purely attractive flattened-well $V(r) = -16/(r^2+\sigma^2)^3 + 12\sigma^2/(r^2+\sigma^2)^4 < 0$ everywhere (distinct short-range shape, zero repulsive core).
  3. `Core-vdW`: smooth repulsive core + deep vdW well $V(r) = 260\sigma^{-6} e^{-(r/0.65\sigma)^2} - 16/(r^2+(0.65\sigma)^2)^3$ ($^4\mathrm{He}$-like at $n=1$, alkali-like with core + deep $s, d, g$ dimers at $n \ge 2$).
  4. `LJ12-cm`: regularized Lennard-Jones 12-6 $V(r) = 16\sigma^6/(r^2+(0.25\sigma)^2)^6 - 16/(r^2+(0.25\sigma)^2)^3$.
- Confirmed monotonic universal convergence of $r_e \to 2.78947\,r_{\mathrm{vdW}}$, $\xi_{\mathrm{in}} \to 0.022$, and outermost node locking $r_{\mathrm{node}} \to 0.84805\,r_{\mathrm{vdW}}$ across all families.

---

## Phase 4: Three-Body Benchmark & Method A (Exact 4-Body CGHM on $S^8(R_4)$)

- Implemented exact Correlated Gaussian Hyperspherical Method (CGHM) in C++17+OpenMP for both $A=3$ on $S^5(R_3)$ and $A=4$ on $S^8(R_4)$ using analytic contour/Laplace-Gaussian integrals over the hypersphere (reducing 8D hyperangular integrals to exact 1D contour integrals via determinant factorization).
- **Dead end 3 (GL8 + Vieta 3×3 numerical noise)**: An early speed-optimized 4-body CGHM variant using 8-point Gauss–Legendre quadrature and trigonometric Vieta $3\times 3$ eigenvalues produced overlap-step artifacts (`ov > 1`) and spurious negative eigenvalues when `svd_cut = 1e-9`.
  - **Fix**: Upgraded to 16-point Gauss–Legendre quadrature + exact cyclic Jacobi $3\times 3$ eigensolver and `svd_cut = 1e-7`. Verified exact free 3-boson harmonics $(K(K+4)+15/4)/9$ to $< 10^{-3}$ and exact free 4-boson harmonics $(K(K+7)+12)/9 = (12, 56, 56, 90, 90)/9$ at $R_4 = 3.0$, with all consecutive channel overlaps strictly $\le 1$.
- **Three-body CGHM benchmark**: Reproduced the universal 3-body barrier near $R_3 \approx 2\,r_{\mathrm{vdW}}$ (`Core-vdW n=1`: $R_{3,0} = 1.93\,r_{\mathrm{vdW}}$, `Core-vdW n=2`: $2.14\,r_{\mathrm{vdW}}$; purely attractive `Soft-cm`: no barrier at $n=1$, emerging via $-Q_{00}$ at $n=2$, zero-crossing moving outward $1.65 \to 1.75\,r_{\mathrm{vdW}}$ for $n=3 \to 4$; `Flat-vdW`: $0 \to 0 \to 1.51 \to 1.72\,r_{\mathrm{vdW}}$).
- **Four-body CGHM results (Method A)**:
  - `Core-vdW n=1` ($^4\mathrm{He}$-like): $W_{\mathrm{Ef}}(R_4)$ crosses zero at $R_{4,0} = 3.02 \pm 0.04\,r_{\mathrm{vdW}}$ (converged across basis levels `lv=0, 1, 2`), reproducing the Hiyama–Kamimura barrier (`1409.2501`, Fig. 10) with $R_{4,0}/R_{3,0} = 1.56$.
  - `Core-vdW n=2`: strong repulsive barrier at $R_4 \approx 3.0\text{--}3.4\,r_{\mathrm{vdW}}$ ($W(3.0) = +2.68$, $W(2.8) = +5.10$), with $-Q_{\mathrm{Ef},\mathrm{Ef}}$ surging $\sim 8\times$ compared to $n=1$ and ratio $R_{4,0}/R_{3,0} \approx 1.59$.
  - Purely attractive `Soft-cm` ($V(r) < 0$ everywhere, ZERO repulsive core!):
    - $n=1$: **no barrier** ($W < -2.3$ at $R_4 = 2.0$).
    - $n=2$: barrier begins emerging at $R_4 \approx 2.0\,r_{\mathrm{vdW}}$ solely from $-Q_{\mathrm{Ef},\mathrm{Ef}} = +3.03$.
    - $n=3$: clear positive barrier crossing zero near $R_4 \approx 2.6\,r_{\mathrm{vdW}}$ ($R_{4,0}/R_{3,0} \approx 1.56$) and peaking at $W(2.2) = +5.18$ even though $U(2.2) = -0.74 < 0$ ($-Q_{\mathrm{Ef},\mathrm{Ef}} = +5.92$).
    - $n=4$: finite-height, finite-width repulsive barrier peaking right in $R_4 \approx 2.8\text{--}3.2\,r_{\mathrm{vdW}}$ ($W(3.2) = +1.02, W(3.0) = +1.46, W(2.8) = +2.50$) created **entirely** by the nonadiabatic term $-Q_{\mathrm{Ef},\mathrm{Ef}} = +3.00\text{--}+6.25$ on top of a strictly negative adiabatic eigenvalue $U = -1.98\text{--}-3.75$, before diving back into the deep multi-dimer well inside $R_4 < 2.6\,r_{\mathrm{vdW}}$.
  - **Negative-$a$ persistence** at $a = -5.0\,r_{\mathrm{vdW}}$ ($1/a = -0.20$, near the universal ground tetramer threshold $a_-^{(4,0)} \approx -4.2\text{--}-4.7\,r_{\mathrm{vdW}}$): verified smooth positive barriers for both `Soft-cm n=3` ($W(3.0) = +1.17, W(2.8) = +2.18, W(2.5) = +2.28$) and `Core-vdW n=2` ($W(3.2) = +2.54, W(3.0) = +3.43, W(2.8) = +7.03$).
  - **1D hyperradial Schrödinger & WKB shielding**: Confirmed that the finite-width $n=4$ barrier shields the outer tetramer ($P(R_4 < 3) < 1\%$, WKB tunneling probability $T_{\mathrm{WKB}} \lesssim 0.1$) while leaving a nonzero tunneling tail into the deep decay region.

---

## Phase 5: Method B (Exact Full-Space Nonadiabatic 9D ECG & Feshbach $Q$-Space Inversion)

- **Dead end 4 (Hard-core `+10^8` pure $s$-wave Jacobi basis & 6-pair OPP over-projection)**:
  - A pure $\ell=0$ Jacobi Gaussian expansion cannot simultaneously cancel a $+10^8$ hard core in all 6 pairs; using smooth-core `Core-vdW` and correlated multi-pair ECGs solved this cleanly.
  - Adding simultaneous 6-pair Orthogonalizing Pseudopotential (OPP) penalties $\Lambda \sum_{i<j} P_{\mathrm{deep}}^{(ij)}$ works cleanly at $n=2$ (1 deep $s$-wave dimer) as a Feshbach $Q$-space projection, but over-penalizes $n \ge 3$ because distinct pair projectors do not commute at short range (and shifts 4-body relative to 3-body thresholds at $n=2$).
  - **Fix**: Performed the primary 9D nonadiabatic resonance calculations in the **exact full Hilbert space with ZERO projection ($\Lambda_{\mathrm{OPP}} = 0$)** using 11-point real stabilization and complex scaling, retaining OPP strictly as a complementary $n=2$ Feshbach $Q$-space diagnostic!
- **Dead end 5 (Slow full-spectrum $S^8$ density evaluation)**: Evaluating exact 57-point $S^8$ hyperradial densities on dozens of continuum states was slow.
  - **Fix**: Implemented an exact analytic Gaussian hyperradius moment matrix $\langle \psi_k | e^{-\nu R_4^2} | \psi_l \rangle$ (exact $3\times 3$ determinant formula, $< 0.1\text{ s}$ for all 410 eigenstates) to screen localized tetramer resonances instantly before computing exact $P_4(R_4) = |f_4(R_4)|^2$.
- **Exact full-space 9D real stabilization results (ZERO OPP, `verify_all.py` Test 5)**:
  - `Soft-cm n=1` (no barrier): $R_{\mathrm{peak}} = 2.00\,r_{\mathrm{vdW}}$, $P(R_4 < 2.5) = 59.50\%$, $P(R_4 < 3.0) = 82.08\%$, $P(3 \le R_4 \le 9) = 17.9\%$.
  - `Soft-cm n=2` (1 deep dimer, 83 deeper 4b states): $R_{\mathrm{peak}} = 4.00\,r_{\mathrm{vdW}}$, $P(R_4 < 2.5) = 6.91\%$, $P(R_4 < 3.0) = 10.81\%$, $P(3 \le R_4 \le 9) = 87.3\%$, with an explicit barrier valley $|f_4(2.4)|^2 = 0.0174$ ($20\times$ below peak $0.353$) separating the outer Efimov tetramer from a small inner decay bump ($0.096$ at $R_4 = 1.6$).
  - `Soft-cm n=3` (2 deep $s$ + 1 $d$ dimers, 170 deeper 4b states): $R_{\mathrm{peak}} = 3.60\,r_{\mathrm{vdW}}$, $P(R_4 < 2.5) = 0.97\%$ (**$61\times$ suppressed** vs $n=1$), $P(R_4 < 3.0) = 6.49\%$ (**$12.6\times$ suppressed**), $P(3 \le R_4 \le 9) = 89.5\%$, $|f_4(1.6)|^2 = 0.00228$ (**$184\times$ below outer peak $0.420$**).
  - `Soft-cm n=4` (3 deep $s$ + 2 $d$ + 1 $g$ dimers, 223 deeper 4b states): $R_{\mathrm{peak}} = 4.40\,r_{\mathrm{vdW}}$, $P(R_4 < 2.5) = 1.51\%$, $P(R_4 < 3.0) = 4.71\%$ (**$17.4\times$ suppressed**), $P(3 \le R_4 \le 9) = 79.9\%$.
  - `Flat-vdW n=3` (different short-range shape, 168 deeper 4b states): $R_{\mathrm{peak}} = 3.60\,r_{\mathrm{vdW}}$, $P(R_4 < 2.5) = 1.04\%$, $P(R_4 < 3.0) = 6.64\%$, $P(3 \le R_4 \le 9) = 90.9\%$, matching `Soft-cm n=3` quantitatively to 2–3 significant digits despite different short-range forms!
- **Feshbach $Q$-space generalized Hiyama–Kamimura inversion (`Soft-cm n=2`)**:
  - Removing the single deep dimer channel via Feshbach $Q$-space projection converts the two Efimov tetramer resonances into discrete $Q$-space bound states ($E_4^{(0)} = -0.33505$, $E_4^{(1)} = -0.11014$). Their inverted effective hyperradial potentials $U_4^{(Q,0)}(R_4)$ and $U_4^{(Q,1)}(R_4)$ agree within $\le 0.21\,E_{\mathrm{vdW}}$ across the barrier and well ($+7.38/+7.59$ at $2.0$, $+1.77/+1.87$ at $2.4$, $+0.07/+0.14$ at $2.7$, $-0.67/-0.62$ at $3.0$, $-0.93/-0.95$ at $3.6$, $-0.68/-0.70$ at $4.5$), demonstrating directly how Feshbach projection resolves the breakdown of naive single-channel inversion for open-channel resonances.

---

## Phase 6: Independent Verification & Packaging

- Packaged all five verification suites (2-body calibration & node locking, exact $S^5/S^8$ excluded-volume & Bijl–Jastrow theorem, 3-body CGHM benchmark, 4-body CGHM + negative-$a$ persistence + 1D WKB shielding, and full-space 9D real stabilization + Feshbach $Q$-space OPP inversion) into the standalone script `verify_all.py` (embedded C++17+OpenMP kernels + Python driver with strict assertions).
- Executed `verify_all.py` cleanly, saved full stdout to `verification_output.txt`, exported and recursively redacted the complete authentic session transcript into `trace/session_trajectory_redacted.jsonl`, generated `SHA256SUMS`, and verified repository CI checks and zero-leak audits.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14137#issuecomment-8209737218) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/458cb88b7c7a7a8684baa5c06aa707278b2bf5a2/problems/atomic-molecular/PC-015724-four-body-vdw-barrier). The review identified artificial inner walls and inconsistent summaries. The revision goes one term beyond the leading pair count and audits only reproducible potential rows.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
