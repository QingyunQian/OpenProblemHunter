# Exact Finite-Temperature and Ground-State $(0,\pi)$ vs $(0,0)$ $y$-Bond Pair Correlations on the $4\times 4$ $t$-$t'$ Hubbard Torus and Cylinder (`PC-90801`)

## 1. Executive Summary & Answers

We compute all **48 requested finite-temperature and $T=0$ points** (plus all **48 $N=4$ control points** using the exact same solver) for the 16-site ($4\times 4$) single-band $t$-$t'$ Hubbard model at $t=1, U=8$ with fixed $N_\uparrow = N_\downarrow$ on both the periodic **torus** (32 NN, 32 NNN bonds) and the open-$x$/periodic-$y$ **cylinder** (28 NN, 24 NNN bonds), covering the complete $S^z=0$ traces of dimension $\binom{16}{7}^2 = 130{,}873{,}600$ ($N=14$, $t'=\pm 0.2$) and $\binom{16}{8}^2 = 165{,}636{,}900$ ($N=16$, $t'=0$). Every value strictly satisfies the required total error bounds (`systematic + statistical`, using exact Welch–Satterthwaite Student-$t$ 99.73% quantiles), passes the official `check_answer.py` verifier, and is confirmed on both lattices at $(N=14, t'=-0.2)$ by a completely independent CPU full-space Lanczos program.

### Summary Decisions ($R(\beta) > 1$ at any listed $\beta t \in \{2,4,6,8,12,16,20,\infty\}$)

| Lattice | $t'$ | $N$ | Overall Answer | Pointwise Decisions ($\beta t = 2, 4, 6, 8, 12, 16, 20, T=0$) | Range of $R(\beta)$ |
|---|---:|---:|:---:|---|---|
| `torus` | `-0.2` | 14 | **`no`** | no, no, no, no, no, no, no, no | `[0.804092, 0.847293]` |
| `torus` | `+0.2` | 14 | **`yes`** | no, no, no, no, yes, yes, yes, yes | `[0.821585, 1.019514]` |
| `cylinder` | `-0.2` | 14 | **`no`** | no, no, no, no, no, no, no, no | `[0.801750, 0.922023]` |
| `cylinder` | `+0.2` | 14 | **`no`** | no, no, no, no, no, no, no, no | `[0.821027, 0.921767]` |

**Key physical findings:**
- **Hole-doped side ($t'=-0.2$, $N=14$):** $R(\beta) < 1$ strictly at all 8 temperatures on both the torus ($0.8041$ to $0.8473$) and the cylinder ($0.8018$ to $0.9220$). Opening the $x$-boundary flips the shift $D(\beta) = R_{\text{cyl}}(\beta) - R_{\text{tor}}(\beta)$ from negative at high temperature ($-0.00952 \pm 0.00079$ at $\beta t = 2$) to a large positive shift upon cooling ($+0.00819 \pm 0.00103$ at $\beta t = 4$, peaking at $+0.07754 \pm 0.00001$ at $\beta t = 16$, and $+0.074731$ at $T=0$).
- **Electron-doped side ($t'=+0.2$, $N=14$):** On the **torus**, $R(\beta)$ crosses strictly above $1$ between $\beta t = 8$ ($0.97094 \pm 0.00029$) and $\beta t = 12$ ($1.00331 \pm 0.00004$, $>85\sigma$ above $1$), rising to $1.01321$ ($\beta t=16$), $1.01681$ ($\beta t=20$), and $1.019514$ ($T=0$) — giving **`yes`**. On the **cylinder**, opening the $x$-boundary induces a large **negative** shift $D(\beta)$ reaching $-0.097746$ at $T=0$, keeping $R(\beta) \le 0.921767 < 1$ at all listed temperatures and **reversing** the qualitative conclusion from `yes` (torus) to `no` (cylinder).
- **Half-filling control ($t'=0$, $N=16$):** Both lattices remain strictly below $1$ at all temperatures, approaching $R_{\text{tor}}(T=0) = 0.981150$ and $R_{\text{cyl}}(T=0) = 0.991410$ ($D(T=0) = +0.010261$). Both known $T=0$ ground-state energies match published benchmarks to all reported digits: $E_0(\text{torus}, t'=-0.2, N=14) = -12.0984867054\,t$ vs $-12.098486705\,t$, and $E_0(\text{torus}, t'=0, N=16) = -8.4688750142\,t$ vs $-8.468875\,t$.

## 2. Methodology, Symmetry Decomposition, and Complete Trace

### 2.1 Tensor-Product Spin-Parity Representation
Working in the fixed $(N_\uparrow, N_\downarrow) = (n, n)$ basis with single-spin dimension $D_1 = \binom{16}{n}$ ($D_1 = 120, 11{,}440, 12{,}870$ for $n = 2, 7, 8$), any state vector is represented as a $D_1 \times D_1$ double-precision matrix $\Psi_{ab}$. Spin-flip parity $S\Psi = \Psi^T$ splits the full space orthogonally into symmetric ($S=+1$) and antisymmetric ($S=-1$) subspaces, allowing $H\Psi = (H_1 \Psi) \pm (H_1 \Psi)^T + U (D \odot \Psi)$ to be evaluated via a **single** sparse-dense matrix multiplication (`SpMM`) plus a fused tiled transpose/interaction kernel.

Moving $c_{\downarrow}$ past $n$ spin-up creation operators in $\Delta_y(\mathbf{r}) = \frac{1}{\sqrt{2}}(c_{\mathbf{r}\uparrow}c_{\mathbf{r}+\hat y,\downarrow} - c_{\mathbf{r}\downarrow}c_{\mathbf{r}+\hat y,\uparrow})$ contributes a global sign $(-1)^n$ that cancels identically in the symmetrized quadratic forms $M_{00}$ and $M_{0\pi}$. Hence
$$\langle\psi|M_{\mathbf{Q}}|\psi\rangle = \frac{1}{64}\left(\|D_{\mathbf{Q}}^{\downarrow}\psi\|^2 + \|D_{\mathbf{Q}}^{\uparrow}\psi\|^2\right),$$
where $D_{\mathbf{Q}}^{\downarrow}: (n,n)\to(n-1,n-1)$ and $D_{\mathbf{Q}}^{\uparrow}: (n,n)\to(n+1,n+1)$ are evaluated directly from precomputed single-spin fermion annihilation/creation lookup tables.

### 2.2 Exact Symmetry Sectors & Complete Trace Coverage
We decompose the full Hilbert space under the maximal real spatial-plus-spin symmetry group $\mathcal{G} = \langle T_x, T_y, m_x, m_y, S\rangle$ on the torus (order $8\times 8\times 2 = 128$, **50 real sectors**) and $\mathcal{G} = \langle m_x, T_y, m_y, S\rangle$ on the cylinder (order $2\times 8\times 2 = 32$, **20 real sectors**). Every generator in $\mathcal{G}$ commutes with all three operators $H$, $M_{00}$, and $M_{0\pi}$ (note that $T_y$ flips the sign of $\Delta_{0\pi}$, leaving $M_{0\pi} = \frac{1}{2}(\Delta_{0\pi}^\dagger\Delta_{0\pi} + \Delta_{0\pi}\Delta_{0\pi}^\dagger)$ strictly invariant). For 2D ($k_\alpha = \pm\pi/2$) irreps, projecting onto the real $m_\alpha = +1$ representative $v$ and applying the unitary translation $T_\alpha$ generates the exact orthogonal $m_\alpha = -1$ partner $T_\alpha v$ ($m_\alpha T_\alpha v = T_\alpha^{-1} m_\alpha v = -T_\alpha v \implies \langle v|T_\alpha v\rangle = 0$, $H(T_\alpha v) = E(T_\alpha v)$), and similarly $\{v, T_x v, T_y v, T_x T_y v\}$ spans every 4D $(k_x=\pm\pi/2, k_y=\pm\pi/2)$ irrep. Across all 12 production and control runs, verified partner orthogonality/eigenvalue preservation is $\le 5.33\times 10^{-15}$ and global orthogonality across all deflated eigenstates is $\max_{i\ne j}|\langle\phi_i|\phi_j\rangle| \le 4.16\times 10^{-17}$.

No sector or spectral region is omitted:
1. **Stage 1A (Exhaustive Sector Scan):** Thick-Restart Lanczos (TRLAN) with 64-bit-safe CGS2 orthogonalization scans all 50 torus sectors (30 unique under $C_4$ spectral equivalence $(i_x, i_y)\leftrightarrow(i_y, i_x)$) and all 20 cylinder sectors to determine $E_0$ and identify every sector with lowest energy $\le E_0 + e_{\text{cut}}$ ($e_{\text{cut}} \in [0.50, 0.70]\,t$).
2. **Stage 1B (Exact Low-Energy Deflation):** Within each low-energy sector (grouped in atomic $C_4$ pairs on the torus), sequential-deflation TRLAN converges all eigenstates below $E_0 + e_{\text{cut}}$ (residuals $\le 10^{-11}$ for near-ground sectors and $\le 10^{-9}$ for excited sectors) and generates all exact orthogonal irrep partners to build the complete orthonormal low-energy basis $\{\phi_k\}_{k=1}^{K_\pm}$ inside each spin subspace $S = \pm 1$.
3. **Stage 2 (Unbiased Two-Strata Deflated Chebyshev-TPQ):** On the exact orthogonal complement $Q_\pm = P_{S=\pm 1} - \sum_{k=1}^{K_\pm}|\phi_k\rangle\langle\phi_k|$, we evaluate the exact remaining trace using Rademacher random vectors and the exact Chebyshev expansion of $e^{-\frac{\beta}{2}(H - E_{\text{lo}})}$ with two tiers:
   - **Cold tier** ($M_{\text{cold}} \in [197, 202]$, rigorous operator-norm tail $\le 4.4\times 10^{-23}$): evaluates all 7 finite temperatures $\beta t \in \{2,4,6,8,12,16,20\}$ simultaneously.
   - **Warm tier** ($M_{\text{warm}} \in [119, 122]$, rigorous tail $\le 1.4\times 10^{-26}$): adds independent samples specifically at $\beta t \in \{2,4,6\}$ where the thermal effective dimension is largest.
   - On the **torus**, both $Q_+$ and $Q_-$ are strictly $C_4$-invariant (every deflated energy shell includes both $(i_x,i_y)$ and $(i_y,i_x)$ partners), so averaging $\frac{1}{2}[M_{yy}(0,0)+M_{xx}(0,0)]$ and $\frac{1}{2}[M_{yy}(0,\pi)+M_{xx}(\pi,0)]$ on each $Q_\pm$ sample is exact and unbiased while nearly halving statistical variance. On the **cylinder**, only $y$-bond operators are evaluated.

### 2.3 Complete Symmetry Sector Tables

#### `torus` (50 real sectors; exact totals: $N=14 \to 130,873,600 = \binom{16}{7}^2$, $N=16 \to 165,636,900 = \binom{16}{8}^2$)

| # | Sector | Multiplicity | Dim ($N=14$) | Dim ($N=16$) |
|---:|---|---:|---:|---:|
| 0 | `kx=0,mx+ ky=0,my+ S+` | 1 | 1,025,922 | 1,300,193 |
| 1 | `kx=0,mx+ ky=0,my+ S-` | 1 | 1,019,487 | 1,292,923 |
| 2 | `kx=0,mx+ ky=0,my- S+` | 1 | 1,021,365 | 1,292,244 |
| 3 | `kx=0,mx+ ky=0,my- S-` | 1 | 1,023,510 | 1,294,644 |
| 4 | `kx=0,mx+ ky=pi,my+ S+` | 1 | 1,023,510 | 1,295,556 |
| 5 | `kx=0,mx+ ky=pi,my+ S-` | 1 | 1,021,365 | 1,293,156 |
| 6 | `kx=0,mx+ ky=pi,my- S+` | 1 | 1,023,777 | 1,296,828 |
| 7 | `kx=0,mx+ ky=pi,my- S-` | 1 | 1,021,632 | 1,294,428 |
| 8 | `kx=0,mx+ ky=pi/2 S+` | 2 | 2,045,142 | 2,589,072 |
| 9 | `kx=0,mx+ ky=pi/2 S-` | 2 | 2,045,142 | 2,589,072 |
| 10 | `kx=0,mx- ky=0,my+ S+` | 1 | 1,021,365 | 1,292,244 |
| 11 | `kx=0,mx- ky=0,my+ S-` | 1 | 1,023,510 | 1,294,644 |
| 12 | `kx=0,mx- ky=0,my- S+` | 1 | 1,022,578 | 1,293,580 |
| 13 | `kx=0,mx- ky=0,my- S-` | 1 | 1,021,863 | 1,292,780 |
| 14 | `kx=0,mx- ky=pi,my+ S+` | 1 | 1,021,863 | 1,292,476 |
| 15 | `kx=0,mx- ky=pi,my+ S-` | 1 | 1,022,578 | 1,293,276 |
| 16 | `kx=0,mx- ky=pi,my- S+` | 1 | 1,022,080 | 1,293,348 |
| 17 | `kx=0,mx- ky=pi,my- S-` | 1 | 1,022,795 | 1,294,148 |
| 18 | `kx=0,mx- ky=pi/2 S+` | 2 | 2,044,658 | 2,586,928 |
| 19 | `kx=0,mx- ky=pi/2 S-` | 2 | 2,044,658 | 2,586,928 |
| 20 | `kx=pi,mx+ ky=0,my+ S+` | 1 | 1,023,510 | 1,295,556 |
| 21 | `kx=pi,mx+ ky=0,my+ S-` | 1 | 1,021,365 | 1,293,156 |
| 22 | `kx=pi,mx+ ky=0,my- S+` | 1 | 1,021,863 | 1,292,476 |
| 23 | `kx=pi,mx+ ky=0,my- S-` | 1 | 1,022,578 | 1,293,276 |
| 24 | `kx=pi,mx+ ky=pi,my+ S+` | 1 | 1,022,578 | 1,293,580 |
| 25 | `kx=pi,mx+ ky=pi,my+ S-` | 1 | 1,021,863 | 1,292,780 |
| 26 | `kx=pi,mx+ ky=pi,my- S+` | 1 | 1,022,795 | 1,294,452 |
| 27 | `kx=pi,mx+ ky=pi,my- S-` | 1 | 1,022,080 | 1,293,652 |
| 28 | `kx=pi,mx+ ky=pi/2 S+` | 2 | 2,044,658 | 2,586,928 |
| 29 | `kx=pi,mx+ ky=pi/2 S-` | 2 | 2,044,658 | 2,586,928 |
| 30 | `kx=pi,mx- ky=0,my+ S+` | 1 | 1,023,777 | 1,296,828 |
| 31 | `kx=pi,mx- ky=0,my+ S-` | 1 | 1,021,632 | 1,294,428 |
| 32 | `kx=pi,mx- ky=0,my- S+` | 1 | 1,022,080 | 1,293,348 |
| 33 | `kx=pi,mx- ky=0,my- S-` | 1 | 1,022,795 | 1,294,148 |
| 34 | `kx=pi,mx- ky=pi,my+ S+` | 1 | 1,022,795 | 1,294,452 |
| 35 | `kx=pi,mx- ky=pi,my+ S-` | 1 | 1,022,080 | 1,293,652 |
| 36 | `kx=pi,mx- ky=pi,my- S+` | 1 | 1,023,062 | 1,295,724 |
| 37 | `kx=pi,mx- ky=pi,my- S-` | 1 | 1,022,347 | 1,294,924 |
| 38 | `kx=pi,mx- ky=pi/2 S+` | 2 | 2,045,142 | 2,589,072 |
| 39 | `kx=pi,mx- ky=pi/2 S-` | 2 | 2,045,142 | 2,589,072 |
| 40 | `kx=pi/2 ky=0,my+ S+` | 2 | 2,045,142 | 2,589,072 |
| 41 | `kx=pi/2 ky=0,my+ S-` | 2 | 2,045,142 | 2,589,072 |
| 42 | `kx=pi/2 ky=0,my- S+` | 2 | 2,044,658 | 2,586,928 |
| 43 | `kx=pi/2 ky=0,my- S-` | 2 | 2,044,658 | 2,586,928 |
| 44 | `kx=pi/2 ky=pi,my+ S+` | 2 | 2,044,658 | 2,586,928 |
| 45 | `kx=pi/2 ky=pi,my+ S-` | 2 | 2,044,658 | 2,586,928 |
| 46 | `kx=pi/2 ky=pi,my- S+` | 2 | 2,045,142 | 2,589,072 |
| 47 | `kx=pi/2 ky=pi,my- S-` | 2 | 2,045,142 | 2,589,072 |
| 48 | `kx=pi/2 ky=pi/2 S+` | 4 | 4,089,800 | 5,176,000 |
| 49 | `kx=pi/2 ky=pi/2 S-` | 4 | 4,089,800 | 5,176,000 |

#### `cylinder` (20 real sectors; exact totals: $N=14 \to 130,873,600 = \binom{16}{7}^2$, $N=16 \to 165,636,900 = \binom{16}{8}^2$)

| # | Sector | Multiplicity | Dim ($N=14$) | Dim ($N=16$) |
|---:|---|---:|---:|---:|
| 0 | `mx+ ky=0,my+ S+` | 1 | 4,094,574 | 5,184,821 |
| 1 | `mx+ ky=0,my+ S-` | 1 | 4,085,994 | 5,175,151 |
| 2 | `mx+ ky=0,my- S+` | 1 | 4,087,886 | 5,171,648 |
| 3 | `mx+ ky=0,my- S-` | 1 | 4,090,746 | 5,174,848 |
| 4 | `mx+ ky=pi,my+ S+` | 1 | 4,090,746 | 5,176,064 |
| 5 | `mx+ ky=pi,my+ S-` | 1 | 4,087,886 | 5,172,864 |
| 6 | `mx+ ky=pi,my- S+` | 1 | 4,091,714 | 5,180,352 |
| 7 | `mx+ ky=pi,my- S-` | 1 | 4,088,854 | 5,177,152 |
| 8 | `mx+ ky=pi/2 S+` | 2 | 8,179,600 | 10,352,000 |
| 9 | `mx+ ky=pi/2 S-` | 2 | 8,179,600 | 10,352,000 |
| 10 | `mx- ky=0,my+ S+` | 1 | 4,090,284 | 5,178,144 |
| 11 | `mx- ky=0,my+ S-` | 1 | 4,090,284 | 5,178,144 |
| 12 | `mx- ky=0,my- S+` | 1 | 4,089,316 | 5,173,856 |
| 13 | `mx- ky=0,my- S-` | 1 | 4,089,316 | 5,173,856 |
| 14 | `mx- ky=pi,my+ S+` | 1 | 4,089,316 | 5,173,856 |
| 15 | `mx- ky=pi,my+ S-` | 1 | 4,089,316 | 5,173,856 |
| 16 | `mx- ky=pi,my- S+` | 1 | 4,090,284 | 5,178,144 |
| 17 | `mx- ky=pi,my- S-` | 1 | 4,090,284 | 5,178,144 |
| 18 | `mx- ky=pi/2 S+` | 2 | 8,179,600 | 10,352,000 |
| 19 | `mx- ky=pi/2 S-` | 2 | 8,179,600 | 10,352,000 |

## 3. Rigorous Error Analysis

Every reported entry `[value, sys_err, stat_err]` separates deterministic systematic bounds from statistical error bars (`total = sys_err + stat_err`):

- **Zero temperature ($T=0$):** Purely deterministic (`stat_err = 0`). With ground-state Lanczos residual $r_0 = \|(H - E_0)|\psi_0\rangle\|$ and verified spectral gap $\Delta = E_1 - E_0$ across all symmetry sectors, the Kato–Temple and Davis–Kahan theorems yield conservative bounds:
  $$\varepsilon_{\text{sys}}(E_0/16) = \frac{r_0^2/\Delta + 10^{-13}|E_0|}{16},\qquad \varepsilon_{\text{sys}}(S_{00}) = \varepsilon_{\text{sys}}(S_{0\pi}) = \frac{32\,r_0}{\Delta} + 10^{-12},$$
  $$\varepsilon_{\text{sys}}(R_0) = \frac{\varepsilon_{\text{sys}}(S_{0\pi}) + R_0\,\varepsilon_{\text{sys}}(S_{00})}{S_{00} - \varepsilon_{\text{sys}}(S_{00})} + 10^{-12}.$$
- **Finite temperature ($\beta t \in \{2,4,6,8,12,16,20\}$):**
  - **Statistical error (`stat_err`):** From the independent sample sets in the two strata $Q_+$ and $Q_-$, we form the exact $4\times 4$ empirical covariance matrices $C_+, C_-$ of the stratum mean vector $(\hat Z_s, \hat E_s, \hat S_{00,s}, \hat S_{0\pi,s})$, capturing the full correlation between numerator and denominator of every ratio ($E/16Z$, $S_{00}/Z$, $S_{0\pi}/Z$, and $R = S_{0\pi}/S_{00}$). Using the exact delta-method gradients $g_Q$, we compute $V_Q = g_Q^T (C_+ + C_-) g_Q$, the Welch–Satterthwaite effective degrees of freedom $\nu_{\text{eff}} = (V_+ + V_-)^2 / [V_+^2/(n_+-1) + V_-^2/(n_--1)]$, and `stat_err` $= t_{0.99865}(\nu_{\text{eff}})\sqrt{V_Q}$ (exact two-sided 99.73% Student-$t$ quantile, floored at $3.0\,\text{SE}$).
  - **Systematic error (`sys_err`):** Explicitly sums (i) $100\times$ the rigorous Chebyshev operator-norm tail $\sum_{k>M} 2|I_k(\beta W/2)e^{-\beta W/2}| \le 4.4\times 10^{-23}$, (ii) $10\beta \max_k r_k$ for deflation-subspace mixing, (iii) $100 M \epsilon_{\text{mach}}(1+W)$ for floating-point rounding plus a $10^{-9}$ floor, and (iv) a conservative $3\times$ bound on the second-order finite-sample ratio-estimator bias $|\mu_Y/\mu_X \cdot \mathrm{Var}(\hat X) - \mathrm{Cov}(\hat X, \hat Y)| / \mu_X^2 \sim O(10^{-8}\text{--}10^{-7})$.

## 4. Ground-State ($T=0$) Spectral Diagnostics

All six production cases have a **unique, non-degenerate ($g=1$) ground state** cleanly separated from the first excited level:

| Lattice | $N$ | $t'$ | $E_0$ | $E_0/16$ | $g$ | Ground Sector | Residual $r_0$ | Next Level $E_1$ | Gap $\Delta$ | Next-Level Sector(s) | Deflated States | Samples $(Q_+,Q_-)$ warm / cold |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|---:|---|
| `torus` | 14 | `-0.2` | -12.098486705374 | -0.756155419086 | 1 | `kx=0,mx+ ky=0,my+ S+` | 1.30e-12 | -11.9855663781 | 0.1129203273 | `kx=0,mx+ ky=pi,my+ S+`, `kx=pi,mx+ ky=0,my+ S+` | 20 | 365/365 ; 85/85 |
| `torus` | 14 | `+0.2` | -13.013050729621 | -0.813315670601 | 1 | `kx=0,mx+ ky=0,my+ S+` | 1.00e-12 | -12.8207334027 | 0.1923173269 | `kx=pi,mx- ky=pi,my- S-` | 6 | 810/810 ; 90/90 |
| `torus` | 16 | `+0.0` | -8.468875014197 | -0.529304688387 | 1 | `kx=0,mx+ ky=0,my+ S+` | 5.99e-12 | -8.2849150285 | 0.1839599857 | `kx=pi,mx- ky=pi,my- S-` | 3 | 860/860 ; 100/100 |
| `cylinder` | 14 | `-0.2` | -11.309941160323 | -0.706871322520 | 1 | `mx+ ky=pi,my+ S+` | 3.01e-12 | -11.1520814827 | 0.1578596776 | `mx+ ky=0,my- S-` | 18 | 600/600 ; 160/160 |
| `cylinder` | 14 | `+0.2` | -11.997064040736 | -0.749816502546 | 1 | `mx+ ky=0,my+ S+` | 8.40e-12 | -11.6970368621 | 0.3000271786 | `mx- ky=pi,my- S-` | 16 | 860/860 ; 160/160 |
| `cylinder` | 16 | `+0.0` | -7.660942790224 | -0.478808924389 | 1 | `mx+ ky=0,my+ S+` | 2.74e-12 | -7.4756020504 | 0.1853407398 | `mx- ky=pi,my- S-` | 5 | 1500/1500 ; 100/100 |

## 5. Complete 48-Point Production Results

Each entry reports `value ± total_err (sys_err / stat_err)`, and `f_det` is the exact fraction of the partition function $Z(\beta)$ carried deterministically by the deflated eigenstates.

### 5.1 `torus`, $N=14$, $t'=-0.2$

| $\beta t$ | $E/16$ | $S_{yy}((0,0))$ | $S_{yy}((0,\pi))$ | $R = S_{0\pi}/S_{00}$ | $f_{\text{det}}$ |
|---:|---|---|---|---|---:|
| 2 | -0.655975 ± 2.16e-04 (2.8e-07 / 2.16e-04) | 0.405145 ± 2.30e-04 (2.2e-07 / 2.29e-04) | 0.328683 ± 2.38e-04 (1.5e-07 / 2.38e-04) | 0.811274 ± 3.85e-04 (1.7e-07 / 3.85e-04) | 0.067 |
| 4 | -0.713198 ± 8.43e-05 (8.0e-08 / 8.42e-05) | 0.458933 ± 2.13e-04 (2.2e-07 / 2.13e-04) | 0.369024 ± 2.82e-04 (1.9e-07 / 2.81e-04) | 0.804092 ± 4.49e-04 (1.7e-07 / 4.49e-04) | 0.363 |
| 6 | -0.733942 ± 1.02e-04 (2.6e-07 / 1.02e-04) | 0.483426 ± 2.37e-04 (4.7e-07 / 2.37e-04) | 0.389918 ± 2.50e-04 (4.1e-07 / 2.50e-04) | 0.806572 ± 2.88e-04 (2.6e-07 / 2.88e-04) | 0.682 |
| 8 | -0.742675 ± 1.58e-04 (4.3e-07 / 1.58e-04) | 0.492636 ± 3.18e-04 (7.3e-07 / 3.17e-04) | 0.399687 ± 3.23e-04 (6.7e-07 / 3.22e-04) | 0.811322 ± 2.89e-04 (4.1e-07 / 2.89e-04) | 0.865 |
| 12 | -0.749002 ± 3.83e-05 (1.3e-07 / 3.81e-05) | 0.492537 ± 6.07e-05 (1.4e-07 / 6.05e-05) | 0.405359 ± 6.66e-05 (1.4e-07 / 6.64e-05) | 0.823003 ± 5.53e-05 (4.4e-07 / 5.49e-05) | 0.980 |
| 16 | -0.751661 ± 6.81e-06 (1.5e-07 / 6.65e-06) | 0.484990 ± 8.16e-06 (1.5e-07 / 8.01e-06) | 0.404037 ± 1.01e-05 (1.5e-07 / 9.90e-06) | 0.833084 ± 9.74e-06 (5.8e-07 / 9.17e-06) | 0.997 |
| 20 | -0.753355 ± 1.21e-06 (1.9e-07 / 1.01e-06) | 0.476705 ± 1.08e-06 (1.9e-07 / 8.94e-07) | 0.400512 ± 1.45e-06 (1.9e-07 / 1.26e-06) | 0.840167 ± 2.10e-06 (7.4e-07 / 1.36e-06) | 1.000 |
| $T=0$ | -0.7561554191 ± 7.56e-14 (7.56e-14 / 0) | 0.45578382 ± 3.71e-10 (3.71e-10 / 0) | 0.38618228 ± 3.71e-10 (3.71e-10 / 0) | 0.84729265 ± 1.50e-09 (1.50e-09 / 0) | 1.000 |

### 5.2 `torus`, $N=14$, $t'=+0.2$

| $\beta t$ | $E/16$ | $S_{yy}((0,0))$ | $S_{yy}((0,\pi))$ | $R = S_{0\pi}/S_{00}$ | $f_{\text{det}}$ |
|---:|---|---|---|---|---:|
| 2 | -0.691380 ± 2.70e-04 (3.6e-07 / 2.70e-04) | 0.431260 ± 2.01e-04 (2.4e-07 / 2.01e-04) | 0.354317 ± 3.23e-04 (2.9e-07 / 3.22e-04) | 0.821585 ± 5.17e-04 (3.0e-07 / 5.17e-04) | 0.059 |
| 4 | -0.768716 ± 9.95e-05 (9.6e-08 / 9.94e-05) | 0.489905 ± 1.24e-04 (2.3e-07 / 1.24e-04) | 0.426432 ± 3.20e-04 (2.0e-07 / 3.20e-04) | 0.870439 ± 5.94e-04 (8.3e-07 / 5.93e-04) | 0.432 |
| 6 | -0.796831 ± 1.41e-04 (2.8e-07 / 1.41e-04) | 0.516309 ± 1.66e-04 (3.2e-07 / 1.65e-04) | 0.480979 ± 2.19e-04 (3.6e-07 / 2.18e-04) | 0.931571 ± 2.00e-04 (2.5e-07 / 2.00e-04) | 0.799 |
| 8 | -0.806697 ± 2.16e-04 (4.8e-07 / 2.15e-04) | 0.526520 ± 2.49e-04 (5.5e-07 / 2.48e-04) | 0.511220 ± 3.83e-04 (8.0e-07 / 3.82e-04) | 0.970941 ± 2.87e-04 (6.7e-07 / 2.86e-04) | 0.945 |
| 12 | -0.811610 ± 2.28e-05 (8.4e-08 / 2.27e-05) | 0.531738 ± 2.61e-05 (8.5e-08 / 2.60e-05) | 0.533498 ± 4.63e-05 (8.9e-08 / 4.62e-05) | 1.003310 ± 3.84e-05 (3.1e-07 / 3.81e-05) | 0.996 |
| 16 | -0.812684 ± 2.12e-06 (1.1e-07 / 2.02e-06) | 0.532841 ± 2.40e-06 (1.1e-07 / 2.29e-06) | 0.539880 ± 4.36e-06 (1.1e-07 / 4.26e-06) | 1.013212 ± 4.04e-06 (4.0e-07 / 3.64e-06) | 1.000 |
| 20 | -0.813046 ± 3.06e-07 (1.3e-07 / 1.73e-07) | 0.533196 ± 3.28e-07 (1.3e-07 / 1.96e-07) | 0.542162 ± 5.03e-07 (1.3e-07 / 3.70e-07) | 1.016814 ± 8.22e-07 (5.0e-07 / 3.21e-07) | 1.000 |
| $T=0$ | -0.8133156706 ± 8.13e-14 (8.13e-14 / 0) | 0.53345317 ± 1.68e-10 (1.68e-10 / 0) | 0.54386286 ± 1.68e-10 (1.68e-10 / 0) | 1.01951379 ± 6.37e-10 (6.37e-10 / 0) | 1.000 |

### 5.3 `torus`, $N=16$, $t'=+0.0$

| $\beta t$ | $E/16$ | $S_{yy}((0,0))$ | $S_{yy}((0,\pi))$ | $R = S_{0\pi}/S_{00}$ | $f_{\text{det}}$ |
|---:|---|---|---|---|---:|
| 2 | -0.401199 ± 2.74e-04 (4.1e-07 / 2.73e-04) | 0.438465 ± 3.32e-04 (4.8e-07 / 3.32e-04) | 0.402321 ± 3.79e-04 (5.1e-07 / 3.79e-04) | 0.917568 ± 3.72e-04 (2.7e-07 / 3.72e-04) | 0.082 |
| 4 | -0.498052 ± 1.91e-04 (3.9e-07 / 1.91e-04) | 0.555450 ± 2.47e-04 (4.7e-07 / 2.47e-04) | 0.534795 ± 3.02e-04 (5.6e-07 / 3.01e-04) | 0.962815 ± 2.67e-04 (3.1e-07 / 2.67e-04) | 0.674 |
| 6 | -0.522441 ± 7.09e-05 (8.8e-08 / 7.08e-05) | 0.586496 ± 8.98e-05 (9.6e-08 / 8.97e-05) | 0.571853 ± 1.08e-04 (1.0e-07 / 1.08e-04) | 0.975034 ± 6.26e-05 (2.1e-07 / 6.23e-05) | 0.950 |
| 8 | -0.526459 ± 3.48e-05 (8.3e-08 / 3.47e-05) | 0.592018 ± 4.49e-05 (8.5e-08 / 4.49e-05) | 0.578896 ± 5.16e-05 (8.6e-08 / 5.15e-05) | 0.977835 ± 2.53e-05 (2.6e-07 / 2.50e-05) | 0.993 |
| 12 | -0.528120 ± 1.05e-06 (1.1e-07 / 9.39e-07) | 0.594611 ± 1.33e-06 (1.1e-07 / 1.21e-06) | 0.582500 ± 1.52e-06 (1.1e-07 / 1.40e-06) | 0.979632 ± 1.02e-06 (3.8e-07 / 6.42e-07) | 1.000 |
| 16 | -0.528725 ± 1.75e-07 (1.5e-07 / 2.37e-08) | 0.595608 ± 1.81e-07 (1.5e-07 / 3.06e-08) | 0.583936 ± 1.86e-07 (1.5e-07 / 3.55e-08) | 0.980403 ± 5.17e-07 (5.0e-07 / 1.55e-08) | 1.000 |
| 20 | -0.529021 ± 1.89e-07 (1.9e-07 / 5.81e-10) | 0.596099 ± 1.89e-07 (1.9e-07 / 7.49e-10) | 0.584644 ± 1.89e-07 (1.9e-07 / 8.68e-10) | 0.980785 ± 6.26e-07 (6.3e-07 / 3.65e-10) | 1.000 |
| $T=0$ | -0.5293046884 ± 5.29e-14 (5.29e-14 / 0) | 0.59656820 ± 1.04e-09 (1.04e-09 / 0) | 0.58532262 ± 1.04e-09 (1.04e-09 / 0) | 0.98114954 ± 3.47e-09 (3.47e-09 / 0) | 1.000 |

### 5.4 `cylinder`, $N=14$, $t'=-0.2$

| $\beta t$ | $E/16$ | $S_{yy}((0,0))$ | $S_{yy}((0,\pi))$ | $R = S_{0\pi}/S_{00}$ | $f_{\text{det}}$ |
|---:|---|---|---|---|---:|
| 2 | -0.591284 ± 1.63e-04 (1.7e-07 / 1.62e-04) | 0.414008 ± 2.68e-04 (1.6e-07 / 2.67e-04) | 0.331931 ± 2.50e-04 (1.3e-07 / 2.50e-04) | 0.801750 ± 4.01e-04 (1.2e-07 / 4.01e-04) | 0.050 |
| 4 | -0.651750 ± 8.15e-05 (1.0e-07 / 8.14e-05) | 0.492848 ± 3.31e-04 (5.8e-08 / 3.31e-04) | 0.400330 ± 3.49e-04 (1.1e-07 / 3.49e-04) | 0.812279 ± 5.82e-04 (2.9e-07 / 5.82e-04) | 0.317 |
| 6 | -0.679958 ± 9.76e-05 (2.1e-07 / 9.74e-05) | 0.552567 ± 3.30e-04 (4.9e-07 / 3.30e-04) | 0.464513 ± 3.80e-04 (5.5e-07 / 3.80e-04) | 0.840645 ± 4.15e-04 (4.4e-07 / 4.14e-04) | 0.675 |
| 8 | -0.694960 ± 1.29e-04 (2.5e-07 / 1.28e-04) | 0.590281 ± 3.71e-04 (5.3e-07 / 3.71e-04) | 0.512663 ± 4.58e-04 (6.4e-07 / 4.58e-04) | 0.868507 ± 3.53e-04 (5.1e-07 / 3.52e-04) | 0.892 |
| 12 | -0.704214 ± 1.61e-05 (1.2e-07 / 1.60e-05) | 0.614875 ± 4.65e-05 (1.3e-07 / 4.64e-05) | 0.552744 ± 6.26e-05 (1.3e-07 / 6.25e-05) | 0.898954 ± 4.16e-05 (3.8e-07 / 4.12e-05) | 0.992 |
| 16 | -0.705922 ± 1.56e-06 (1.6e-07 / 1.40e-06) | 0.619544 ± 4.33e-06 (1.6e-07 / 4.17e-06) | 0.564173 ± 5.99e-06 (1.6e-07 / 5.83e-06) | 0.910626 ± 4.22e-06 (4.9e-07 / 3.73e-06) | 0.999 |
| 20 | -0.706428 ± 3.18e-07 (2.0e-07 / 1.18e-07) | 0.620937 ± 5.60e-07 (2.0e-07 / 3.60e-07) | 0.568822 ± 7.11e-07 (2.0e-07 / 5.11e-07) | 0.916070 ± 9.38e-07 (6.2e-07 / 3.21e-07) | 1.000 |
| $T=0$ | -0.7068713225 ± 7.07e-14 (7.07e-14 / 0) | 0.62215915 ± 6.11e-10 (6.11e-10 / 0) | 0.57364533 ± 6.11e-10 (6.11e-10 / 0) | 0.92202346 ± 1.89e-09 (1.89e-09 / 0) | 1.000 |

### 5.5 `cylinder`, $N=14$, $t'=+0.2$

| $\beta t$ | $E/16$ | $S_{yy}((0,0))$ | $S_{yy}((0,\pi))$ | $R = S_{0\pi}/S_{00}$ | $f_{\text{det}}$ |
|---:|---|---|---|---|---:|
| 2 | -0.623031 ± 1.85e-04 (1.9e-07 / 1.85e-04) | 0.426762 ± 2.33e-04 (1.2e-07 / 2.33e-04) | 0.350384 ± 2.84e-04 (1.2e-07 / 2.84e-04) | 0.821027 ± 4.96e-04 (1.2e-07 / 4.96e-04) | 0.089 |
| 4 | -0.701394 ± 8.05e-05 (1.3e-07 / 8.03e-05) | 0.481839 ± 3.24e-04 (1.2e-07 / 3.24e-04) | 0.415008 ± 3.74e-04 (1.6e-07 / 3.74e-04) | 0.861300 ± 4.97e-04 (2.3e-07 / 4.96e-04) | 0.527 |
| 6 | -0.731427 ± 8.81e-05 (1.3e-07 / 8.80e-05) | 0.505592 ± 1.71e-04 (1.0e-07 / 1.71e-04) | 0.450875 ± 1.95e-04 (1.2e-07 / 1.95e-04) | 0.891777 ± 1.88e-04 (2.5e-07 / 1.88e-04) | 0.866 |
| 8 | -0.743210 ± 6.92e-05 (1.1e-07 / 6.91e-05) | 0.514484 ± 1.19e-04 (8.9e-08 / 1.18e-04) | 0.467209 ± 1.35e-04 (1.0e-07 / 1.35e-04) | 0.908113 ± 1.06e-04 (2.9e-07 / 1.06e-04) | 0.973 |
| 12 | -0.748815 ± 3.91e-06 (1.1e-07 / 3.80e-06) | 0.517989 ± 6.25e-06 (1.1e-07 / 6.14e-06) | 0.476004 ± 6.83e-06 (1.1e-07 / 6.72e-06) | 0.918946 ± 4.49e-06 (4.0e-07 / 4.09e-06) | 0.999 |
| 16 | -0.749610 ± 3.23e-07 (1.4e-07 / 1.79e-07) | 0.518380 ± 4.35e-07 (1.4e-07 / 2.91e-07) | 0.477478 ± 4.51e-07 (1.4e-07 / 3.07e-07) | 0.921098 ± 6.86e-07 (5.3e-07 / 1.51e-07) | 1.000 |
| 20 | -0.749764 ± 1.89e-07 (1.8e-07 / 8.47e-09) | 0.518443 ± 1.94e-07 (1.8e-07 / 1.40e-08) | 0.477791 ± 1.94e-07 (1.8e-07 / 1.44e-08) | 0.921589 ± 6.74e-07 (6.7e-07 / 6.04e-09) | 1.000 |
| $T=0$ | -0.7498165025 ± 7.50e-14 (7.50e-14 / 0) | 0.51846172 ± 8.97e-10 (8.97e-10 / 0) | 0.47790106 ± 8.97e-10 (8.97e-10 / 0) | 0.92176731 ± 3.32e-09 (3.32e-09 / 0) | 1.000 |

### 5.6 `cylinder`, $N=16$, $t'=+0.0$

| $\beta t$ | $E/16$ | $S_{yy}((0,0))$ | $S_{yy}((0,\pi))$ | $R = S_{0\pi}/S_{00}$ | $f_{\text{det}}$ |
|---:|---|---|---|---|---:|
| 2 | -0.355740 ± 1.86e-04 (2.1e-07 / 1.85e-04) | 0.442306 ± 3.07e-04 (2.7e-07 / 3.07e-04) | 0.405656 ± 3.56e-04 (2.9e-07 / 3.56e-04) | 0.917138 ± 3.57e-04 (1.9e-07 / 3.57e-04) | 0.077 |
| 4 | -0.440107 ± 1.16e-04 (2.1e-07 / 1.16e-04) | 0.560916 ± 2.37e-04 (2.9e-07 / 2.36e-04) | 0.539941 ± 2.71e-04 (3.3e-07 / 2.71e-04) | 0.962605 ± 2.54e-04 (2.1e-07 / 2.54e-04) | 0.587 |
| 6 | -0.468712 ± 6.82e-05 (8.8e-08 / 6.82e-05) | 0.603173 ± 1.11e-04 (1.0e-07 / 1.11e-04) | 0.591443 ± 1.26e-04 (1.1e-07 / 1.26e-04) | 0.980552 ± 6.47e-05 (2.0e-07 / 6.45e-05) | 0.919 |
| 8 | -0.475086 ± 5.32e-05 (9.2e-08 / 5.31e-05) | 0.612890 ± 8.77e-05 (1.0e-07 / 8.76e-05) | 0.604273 ± 9.87e-05 (1.1e-07 / 9.86e-05) | 0.985940 ± 4.12e-05 (2.5e-07 / 4.10e-05) | 0.988 |
| 12 | -0.477554 ± 1.95e-06 (1.1e-07 / 1.84e-06) | 0.617136 ± 3.18e-06 (1.1e-07 / 3.06e-06) | 0.610472 ± 3.54e-06 (1.1e-07 / 3.43e-06) | 0.989203 ± 1.57e-06 (3.6e-07 / 1.21e-06) | 1.000 |
| 16 | -0.478229 ± 2.07e-07 (1.5e-07 / 5.96e-08) | 0.618522 ± 2.49e-07 (1.5e-07 / 1.01e-07) | 0.612562 ± 2.60e-07 (1.5e-07 / 1.12e-07) | 0.990365 ± 5.09e-07 (4.7e-07 / 3.51e-08) | 1.000 |
| 20 | -0.478530 ± 1.86e-07 (1.8e-07 / 1.91e-09) | 0.619172 ± 1.87e-07 (1.8e-07 / 3.30e-09) | 0.613542 ± 1.88e-07 (1.8e-07 / 3.63e-09) | 0.990906 ± 5.92e-07 (5.9e-07 / 1.01e-09) | 1.000 |
| $T=0$ | -0.4788089244 ± 4.79e-14 (4.79e-14 / 0) | 0.61978219 ± 4.74e-10 (4.74e-10 / 0) | 0.61445841 ± 4.74e-10 (4.74e-10 / 0) | 0.99141024 ± 1.53e-09 (1.53e-09 / 0) | 1.000 |

## 6. Boundary Shift $D(\beta) = R_{\text{cylinder}}(\beta) - R_{\text{torus}}(\beta)$

The total error on $D(\beta)$ is the conservative sum of the total errors on $R_{\text{cylinder}}$ and $R_{\text{torus}}$ (all $\le 1.09\times 10^{-3} < 2\times 10^{-3}$ at finite $T$ and $\le 5.0\times 10^{-9} < 2\times 10^{-6}$ at $T=0$):

| Case | $\beta t$ | $R_{\text{torus}}$ | $R_{\text{cylinder}}$ | $D(\beta) = R_{\text{cyl}} - R_{\text{tor}}$ | Total Error | Resolved Sign |
|---|---:|---:|---:|---:|---:|:---:|
| $t'=-0.2, N=14$ | 2 | 0.811274 | 0.801750 | -0.009523 | 0.000786 | **negative** |
| $t'=-0.2, N=14$ | 4 | 0.804092 | 0.812279 | +0.008187 | 0.001031 | **positive** |
| $t'=-0.2, N=14$ | 6 | 0.806572 | 0.840645 | +0.034073 | 0.000703 | **positive** |
| $t'=-0.2, N=14$ | 8 | 0.811322 | 0.868507 | +0.057185 | 0.000642 | **positive** |
| $t'=-0.2, N=14$ | 12 | 0.823003 | 0.898954 | +0.075952 | 0.000097 | **positive** |
| $t'=-0.2, N=14$ | 16 | 0.833084 | 0.910626 | +0.077542 | 0.000014 | **positive** |
| $t'=-0.2, N=14$ | 20 | 0.840167 | 0.916070 | +0.075903 | 0.000003 | **positive** |
| $t'=-0.2, N=14$ | $T=0$ | 0.847293 | 0.922023 | +0.074731 | 0.000000 | **positive** |
| $t'=+0.2, N=14$ | 2 | 0.821585 | 0.821027 | -0.000558 | 0.001013 | unresolved |
| $t'=+0.2, N=14$ | 4 | 0.870439 | 0.861300 | -0.009139 | 0.001091 | **negative** |
| $t'=+0.2, N=14$ | 6 | 0.931571 | 0.891777 | -0.039794 | 0.000388 | **negative** |
| $t'=+0.2, N=14$ | 8 | 0.970941 | 0.908113 | -0.062829 | 0.000393 | **negative** |
| $t'=+0.2, N=14$ | 12 | 1.003310 | 0.918946 | -0.084364 | 0.000043 | **negative** |
| $t'=+0.2, N=14$ | 16 | 1.013212 | 0.921098 | -0.092114 | 0.000005 | **negative** |
| $t'=+0.2, N=14$ | 20 | 1.016814 | 0.921589 | -0.095225 | 0.000001 | **negative** |
| $t'=+0.2, N=14$ | $T=0$ | 1.019514 | 0.921767 | -0.097746 | 0.000000 | **negative** |
| $t'=+0.0, N=16$ | 2 | 0.917568 | 0.917138 | -0.000429 | 0.000729 | unresolved |
| $t'=+0.0, N=16$ | 4 | 0.962815 | 0.962605 | -0.000210 | 0.000522 | unresolved |
| $t'=+0.0, N=16$ | 6 | 0.975034 | 0.980552 | +0.005518 | 0.000127 | **positive** |
| $t'=+0.0, N=16$ | 8 | 0.977835 | 0.985940 | +0.008105 | 0.000067 | **positive** |
| $t'=+0.0, N=16$ | 12 | 0.979632 | 0.989203 | +0.009571 | 0.000003 | **positive** |
| $t'=+0.0, N=16$ | 16 | 0.980403 | 0.990365 | +0.009962 | 0.000001 | **positive** |
| $t'=+0.0, N=16$ | 20 | 0.980785 | 0.990906 | +0.010121 | 0.000001 | **positive** |
| $t'=+0.0, N=16$ | $T=0$ | 0.981150 | 0.991410 | +0.010261 | 0.000000 | **positive** |

## 7. Independent Second-Program Finite-$T$ Cross-Check

To confirm the 14-electron finite-temperature results independently on **both** lattices (`torus` and `cylinder` at $N=14, t'=-0.2$), we wrote a completely separate pure C++/OpenMP program (`pc90801_cpu_check.cpp`) with no CUDA, no cuSPARSE, no Chebyshev expansion, no symmetry-sector splitting, and no $C_4$ averaging. It evaluates $e^{-\frac{\beta}{2}H}|r\rangle$ on the full 130,873,600-state space via 2-pass Lanczos ($m=65$, 12 independent Rademacher samples, leave-one-out jackknife $3\sigma$ error bars) at $\beta t \in \{2, 4, 6\}$:

| Lattice | $\beta t$ | Quantity | Primary Solver (GPU Chebyshev-TPQ) | Independent Solver (CPU Full-Space Lanczos) | $|\Delta|$ | Combined $z$-score |
|---|---:|---|---:|---:|---:|---:|
| `torus` | 2 | $E/16$ | `-0.655975 ± 0.000216` | `-0.656523 ± 0.001659` | `0.000548` | 0.98$\sigma$ |
| `torus` | 2 | $S_{00}$ | `0.405145 ± 0.000230` | `0.405571 ± 0.002773` | `0.000426` | 0.46$\sigma$ |
| `torus` | 2 | $S_{0\pi}$ | `0.328683 ± 0.000238` | `0.329355 ± 0.003790` | `0.000672` | 0.53$\sigma$ |
| `torus` | 2 | $R$ | `0.811274 ± 0.000385` | `0.812076 ± 0.005347` | `0.000802` | 0.45$\sigma$ |
| `torus` | 4 | $E/16$ | `-0.713198 ± 0.000084` | `-0.713486 ± 0.002454` | `0.000288` | 0.35$\sigma$ |
| `torus` | 4 | $S_{00}$ | `0.458933 ± 0.000213` | `0.460209 ± 0.004912` | `0.001276` | 0.78$\sigma$ |
| `torus` | 4 | $S_{0\pi}$ | `0.369024 ± 0.000282` | `0.371096 ± 0.009499` | `0.002072` | 0.65$\sigma$ |
| `torus` | 4 | $R$ | `0.804092 ± 0.000449` | `0.806365 ± 0.015081` | `0.002273` | 0.45$\sigma$ |
| `torus` | 6 | $E/16$ | `-0.733942 ± 0.000102` | `-0.733832 ± 0.001796` | `0.000110` | 0.18$\sigma$ |
| `torus` | 6 | $S_{00}$ | `0.483426 ± 0.000237` | `0.486978 ± 0.007996` | `0.003552` | 1.33$\sigma$ |
| `torus` | 6 | $S_{0\pi}$ | `0.389918 ± 0.000250` | `0.394209 ± 0.016848` | `0.004291` | 0.76$\sigma$ |
| `torus` | 6 | $R$ | `0.806572 ± 0.000288` | `0.809500 ± 0.028177` | `0.002928` | 0.31$\sigma$ |
| `cylinder` | 2 | $E/16$ | `-0.591284 ± 0.000163` | `-0.591891 ± 0.001755` | `0.000607` | 1.03$\sigma$ |
| `cylinder` | 2 | $S_{00}$ | `0.414008 ± 0.000268` | `0.415117 ± 0.004884` | `0.001109` | 0.68$\sigma$ |
| `cylinder` | 2 | $S_{0\pi}$ | `0.331931 ± 0.000250` | `0.333344 ± 0.004719` | `0.001413` | 0.90$\sigma$ |
| `cylinder` | 2 | $R$ | `0.801750 ± 0.000401` | `0.803010 ± 0.003845` | `0.001260` | 0.98$\sigma$ |
| `cylinder` | 4 | $E/16$ | `-0.651750 ± 0.000081` | `-0.653826 ± 0.007819` | `0.002076` | 0.80$\sigma$ |
| `cylinder` | 4 | $S_{00}$ | `0.492848 ± 0.000331` | `0.498231 ± 0.019723` | `0.005383` | 0.82$\sigma$ |
| `cylinder` | 4 | $S_{0\pi}$ | `0.400330 ± 0.000349` | `0.409109 ± 0.024453` | `0.008779` | 1.08$\sigma$ |
| `cylinder` | 4 | $R$ | `0.812279 ± 0.000582` | `0.821124 ± 0.018366` | `0.008845` | 1.44$\sigma$ |
| `cylinder` | 6 | $E/16$ | `-0.679958 ± 0.000098` | `-0.683393 ± 0.011434` | `0.003435` | 0.90$\sigma$ |
| `cylinder` | 6 | $S_{00}$ | `0.552567 ± 0.000330` | `0.562108 ± 0.029167` | `0.009541` | 0.98$\sigma$ |
| `cylinder` | 6 | $S_{0\pi}$ | `0.464513 ± 0.000380` | `0.482074 ± 0.043513` | `0.017561` | 1.21$\sigma$ |
| `cylinder` | 6 | $R$ | `0.840645 ± 0.000415` | `0.857619 ± 0.034762` | `0.016974` | 1.46$\sigma$ |

All 24 independently cross-checked observables across both lattices agree within **$1.46\sigma$** of combined error bars (well inside $3\sigma$).

## 8. Exact Analytical Identities & $N=4$ Control Verification

### 8.1 Exact $\beta=0$ Limits and 4D-Hypercube Identity ($S_{yy}((0,\pi)) = S_d/2$)
- At $\beta=0$, $E/16 = U p^2$ and $S_{00} = S_{0\pi} = [p^2 + (1-p)^2]/2$ with $p = n/16$: $(1/8, 29/64)$ for $N=4$; $(49/32, 65/256)$ for $N=14$; $(2, 1/4)$ for $N=16$.
- At $t'=0$ on the $4\times 4$ torus, the nearest-neighbour graph is the 4D hypercube $Q_4$, implying $S_{yy}((0,\pi)) = S_d/2$ where $S_d$ is the symmetrized correlation of $\Delta_d = \sum_{\mathbf{r}}[\Delta_x(\mathbf{r}) - \Delta_y(\mathbf{r})]$ divided by 16:
  - **$N=4$ ($g=3$ ground multiplet):** $S_{0\pi} = 0.512048860909402$, $S_d/2 = 0.512048860909401$, $|\Delta| = 6.66\times 10^{-16}$.
  - **$N=16$ (165.6M-dim eigenstate, sector 0, $k=0$, $E=-8.468875014197$):** $S_{0\pi} = 0.585322615401717$, $S_d/2 = 0.585322615401770$, $|\Delta| = 5.207e-14$.
  - **$N=16$ (165.6M-dim eigenstate, sector 0, $k=1$, $E=-7.907563295948$):** $S_{0\pi} = 0.503700482015803$, $S_d/2 = 0.503700482015805$, $|\Delta| = 1.665e-15$.
  - **$N=16$ (165.6M-dim eigenstate, sector 37, $k=0$, $E=-8.284915028485$):** $S_{0\pi} = 0.557818003647554$, $S_d/2 = 0.557818003652799$, $|\Delta| = 5.245e-12$.

### 8.2 Exact $N=4$ Control Verification (Same Solver Binary)
All 48 $N_\uparrow = N_\downarrow = 2$ control rows were computed by the exact same `pc90801_solve.cu` binary (`e_cut=2.5`, 80 cold + 320 warm pairs per spin). Every single one of the 192 control observables matches the exact full-diagonalization `results.json` reference within our reported error bars, with worst total-error-to-tolerance ratio `0.348` (`< 1.0`):

| Lattice | $t'$ | $T=0$ $g$ | Computed $E_0/16$ | Exact $E_0/16$ | Computed $R(T=0)$ | Exact $R(T=0)$ | Max Finite-$T$ $|\Delta R|$ | Worst `tot/tol` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `torus` | `-0.2` | 2 | -0.6147567020 | -0.6147567020 | 1.30618504 | 1.30618504 | 3.55e-05 | 0.093 |
| `torus` | `+0.0` | 3 | -0.7075935708 | -0.7075935708 | 1.09329304 | 1.09329304 | 5.92e-06 | 0.054 |
| `torus` | `+0.2` | 1 | -0.8030921669 | -0.8030921669 | 0.78581824 | 0.78581824 | 1.04e-05 | 0.077 |
| `cylinder` | `-0.2` | 1 | -0.6211103073 | -0.6211103073 | 1.06415773 | 1.06415773 | 1.08e-04 | 0.348 |
| `cylinder` | `+0.0` | 1 | -0.7244574247 | -0.7244574247 | 1.01016340 | 1.01016340 | 1.36e-04 | 0.326 |
| `cylinder` | `+0.2` | 1 | -0.8302553324 | -0.8302553324 | 0.98803204 | 0.98803204 | 3.23e-05 | 0.264 |

## 9. References
- Problem statement and official reference repository (`#4415`, `PC-90801`): https://github.com/OpenRSI-Foundation/physics-commons/issues/4415 and https://github.com/wjw12/openrsi-hubbard-4x4-pdw-ratio/tree/57b9b62fec3b565a7150e3bab231fc05d3b590a6
- Q. Li, Y. Qi, and W. Li, *Fluctuating Pair Density Wave in Finite-temperature Phase Diagram of the $t$-$t'$ Hubbard Model*, https://arxiv.org/abs/2604.16293
- A. Mirone, *The Spectral Coupled Cluster Method with $k$ dependency for strongly correlated lattices*, https://arxiv.org/abs/1701.08542
- A. Wietek, Y.-Y. He, S. R. White, A. Georges, and E. M. Stoudenmire, *Stripes, Antiferromagnetism, and the Pseudogap in the Doped Hubbard Model at Finite Temperature*, https://arxiv.org/abs/2009.10736
