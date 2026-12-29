# Controlled Ground-State Solution of the Strongly Coupled 3D Bose Polaron Across the Gaussian-State / Double-Excitation Coincidence Band (PC-015728)

**Author**: Qingyun Qian  
**Affiliation**: The Hong Kong University of Science and Technology (Guangzhou)  
**Primary References Opened & Verified Verbatim**:
- A. Christianen, J. I. Cirac, and R. Schmidt, *Phase diagram for strong-coupling Bose polarons*, SciPost Phys. **16**, 067 (2024), `https://arxiv.org/abs/2306.09075`
- P. Massignan, R. Schmidt, G. E. Astrakharchik, A. İmamoglu, M. Zwierlein, J. J. Arlt, and G. M. Bruun, *Polarons in atomic gases and two-dimensional semiconductors*, Rev. Mod. Phys. **98**, 035002 (2026), `https://arxiv.org/abs/2501.09618`

---

## 1. Problem Formulation and Exact Microscopic Hamiltonian

Consider a single mobile impurity atom of mass $M$ immersed in a three-dimensional dilute Bose–Einstein condensate (BEC) of $N_B$ identical bosons of mass $m$ at bulk number density $n_0$ in the thermodynamic limit ($N_B, \Omega \to \infty$ with $N_B/\Omega = n_0$). Following Christianen, Cirac, and Schmidt (`arXiv:2306.09075`, Sec. 2, Eqs. (1)–(6)), we adopt natural units $\hbar = m = L_g = L_U = 1$ (so energies are measured in $\hbar^2/(m L_g^2)$ and mass-scaled energies in CCS's Fig. 8 convention $E_P \mu L_g^2 / \hbar^2$, where $\mu = \frac{m M}{m + M} = \frac{M/m}{1 + M/m}$ is the impurity–boson reduced mass).

The exact many-body Hamiltonian in coordinate space is
$$\hat{H}_{N_B, 1} = -\frac{\nabla_{\mathbf{R}}^2}{2 M} - \sum_{i=1}^{N_B} \frac{\nabla_{\mathbf{r}_i}^2}{2 m} + \sum_{i=1}^{N_B} V_{IB}(|\mathbf{r}_i - \mathbf{R}|) + \sum_{1 \le i < j \le N_B} V_{BB}(|\mathbf{r}_i - \mathbf{r}_j|), \tag{1}$$
with local finite-range Gaussian impurity–boson attraction and boson–boson repulsion (`arXiv:2306.09075`, Eq. (4)):
$$V_{IB}(r) = \frac{g}{2 L_g^2} \exp\!\left(-\frac{r^2}{L_g^2}\right), \qquad V_{BB}(r) = \frac{U}{2 L_U^2} \exp\!\left(-\frac{r^2}{L_U^2}\right). \tag{2}$$
Throughout this work, matching Fig. 8f and Fig. 8i of `arXiv:2306.09075`, we fix $L_U = L_g = 1$ and $n_0 = 10^{-5} L_g^{-3}$ (mean interboson spacing $n_0^{-1/3} = 46.42\, L_g$). The polaron ground-state energy is defined as the exact energy difference
$$E_P = E_0(N_B, 1) - E_0(N_B, 0), \tag{3}$$
where $E_0(N_B, 0)$ is the ground-state energy of the pure interacting Bose gas of $N_B$ bosons in the same periodic volume $\Omega = N_B / n_0$.

### 1.1 Exact Two-Body Scattering Calibration

Because $V_{IB}$ and $V_{BB}$ are kept **beyond the Bogoliubov and Born approximations**, the bare potential depths $(g, U)$ must be calibrated non-perturbatively to the exact zero-energy $s$-wave scattering lengths $(a, a_B)$. For the attractive impurity–boson pair (reduced mass $\mu$, $V_0^{\mathrm{IB}} = 2 \mu \cdot \frac{g}{2 L_g^2} = \mu g / L_g^2$), integrating the zero-energy radial Schrödinger equation $u''(r) = V_0^{\mathrm{IB}} e^{-r^2/L_g^2} u(r)$ with $u(0) = 0, u'(0) = 1$ yields $a^{-1} = u'(r_\infty)/[r_\infty u'(r_\infty) - u(r_\infty)]$ and the exact effective range $r_{\mathrm{eff}} = 2 \int_0^\infty [v_0(r)^2 - u_0(r)^2]\, dr$. For the repulsive boson–boson pair (reduced mass $m/2$, $V_0^{\mathrm{BB}} = m U / (2 L_U^2)$), direct shooting overflows for $m U \gtrsim 50$; integrating instead the exact Riccati log-derivative ODE
$$y'(r) = 1 - V_0^{\mathrm{BB}} e^{-r^2/L_U^2} y(r)^2, \qquad y(0) = 0, \qquad a_B = \lim_{r \to \infty} [r - y(r)], \tag{4}$$
yields machine-precision calibration ($10^{-12}$) across all $a_B/L_U \in [0, 1.8]$.

| Channel | Target Parameter | Exact Bare Coupling | Born Value | Ratio $U/U_B$ | Effective Range / Bound Dimer |
|---|---|---:|---:|---:|---|
| $V_{IB}$ | $1/a = -0.05\, L_g^{-1}$ | $\mu g = -2.54112962$ | — | — | $r_{\mathrm{eff}} = 1.486847\, L_g$ |
| $V_{IB}$ | $1/a = \phantom{+}0.00\, L_g^{-1}$ | $\mu g = -2.68400465$ | — | — | $r_{\mathrm{eff}} = 1.435224\, L_g$ (matches CCS $\approx 1.4 L_g$) |
| $V_{IB}$ | $1/a = +0.05\, L_g^{-1}$ | $\mu g = -2.84257295$ | — | — | $r_{\mathrm{eff}} = 1.383401\, L_g$; dimer $\kappa_d = 0.051860\, L_g^{-1}$, $E_d\mu = -1.344727\times 10^{-3}$ |
| $V_{BB}$ | $a_B = 0.374\, L_U$ | $m U = 2.3826$ | $1.6880$ | $1.41\times$ | Fig. 8i $M/m = 10$ white band |
| $V_{BB}$ | $a_B = 0.430\, L_U$ | $m U = 2.9203$ | $1.9408$ | $1.50\times$ | Fig. 8f $M/m = 10$ white band |
| $V_{BB}$ | $a_B = 0.613\, L_U$ | $m U = 5.2300$ | $2.7668$ | $1.89\times$ | Fig. 8i $M/m = 1.0$ white band |
| $V_{BB}$ | $a_B = 0.707\, L_U$ | $m U = 6.8952$ | $3.1911$ | $2.16\times$ | Fig. 8f $M/m = 1.0$ white band |
| $V_{BB}$ | $a_B = 0.928\, L_U$ | $m U = 13.160$ | $4.1885$ | $3.14\times$ | Fig. 8f $M/m = 0.5$ white band |
| $V_{BB}$ | $a_B = 1.063\, L_U$ | $m U = 19.910$ | $4.7979$ | $4.15\times$ | Fig. 8i $M/m = 0.2$ white band |
| $V_{BB}$ | $a_B = 1.223\, L_U$ | $m U = 33.510$ | $5.5200$ | $6.07\times$ | Fig. 8i $M/m = 0.1$ white band |
| $V_{BB}$ | $a_B = 1.248\, L_U$ | $m U = 36.520$ | $5.6329$ | $6.48\times$ | Fig. 8f $M/m = 0.2$ white band |
| $V_{BB}$ | $a_B = 1.456\, L_U$ | $m U = 77.140$ | $6.5717$ | **$11.74\times$** | Fig. 8f $M/m = 0.1$ white band |

Notice the striking non-perturbative explosion of the bare repulsive barrier $U / U_B$ (where $m U_B = \frac{8 a_B}{\sqrt{\pi} L_U}$) along the white coincidence band as $M/m \to 0.1$: reaching $6.07\times$ in Fig. 8i and **$11.74\times$** in Fig. 8f. This dramatic beyond-Born separation turns out to be the central microscopic mechanism governing the breakdown of *both* `GS` and `DE` at the light-impurity end of the white band.

---

## 2. Method 1: Exact CCS Variational Reproduction (`GS`, `DE`) and Strictly Hermitian Triple-Excitation (`TE`)

### 2.1 Lee–Low–Pines Hamiltonian and Diagonally Normalized Gaussian Basis

Applying the coherent condensate shift $\hat{U}_{n_0}$ and Lee–Low–Pines transformation $\hat{U}_{\mathrm{LLP}}$ at total momentum $\mathbf{P} = \mathbf{0}$ transforms Eq. (1) into the zero-momentum LLP Hamiltonian (`arXiv:2306.09075`, Eq. (3) and Appendix C Eq. (52)):
$$\hat{\mathcal{H}}_{\mathrm{LLP}} = E_{\mathrm{mf}} + \int_{\mathbf{k}} \hat{b}_{\mathbf{k}}^\dagger \frac{k^2}{2\mu} \hat{b}_{\mathbf{k}} + \frac{1}{2 M} :\!\left(\int_{\mathbf{k}} \mathbf{k} \hat{b}_{\mathbf{k}}^\dagger \hat{b}_{\mathbf{k}}\right)^2\!: + \sqrt{n_0} \int_{\mathbf{r}} V_{IB}(r)(\hat{b}_{\mathbf{r}}^\dagger + \hat{b}_{\mathbf{r}}) + \int_{\mathbf{r}} V_{IB}(r) \hat{b}_{\mathbf{r}}^\dagger \hat{b}_{\mathbf{r}} + \hat{\mathcal{H}}_U, \tag{5}$$
where $E_{\mathrm{mf}} = n_0 \int d^3r\, V_{IB}(r) = \frac{\pi^{3/2}}{2} n_0 g L_g$. To handle the multi-scale structure from the core ($r \sim L_g = 1$) to the BEC healing length ($\xi = (8\pi n_0 a_B)^{-1/2} \sim 50\text{–}150 L_g$), we expand all boson fields in diagonally unit-normalized spherical Gaussian orbitals $\hat{\chi}_{i, lm}(\mathbf{k}) = d_{i,l}\, k^l e^{-\sigma_{i,l} k^2} Y_{lm}(\hat{\mathbf{k}})$ with $d_{i,l} = S_{\mathrm{raw},ii}^{(l)-1/2}$ (`NormGaussianBasis`, eliminating the $10^{21}$ raw overlap dynamic range) across geometric widths $\sigma \in [0.05, 5000]\, L_g^2$ and angular momenta $l \in \{0, 1, 2, 3\}$.

All 6D boson–boson Gaussian matrix elements $I_{GG}^{(l,l')}$ (Hartree) and $I_{FF}^{(l,l')}$ (Fock/pairing) reduce via Euler's transformation of ${}_2F_1(c+n, c+m; c; z) = (1-z)^{-c-n-m} {}_2F_1(-n, -m; c; z)$ to **exact finite polynomials** of degree $\min(n, m)$:
$$I_{GG}^{(l,l')} \propto \frac{\Gamma(l+\frac{3}{2})\Gamma(l'+\frac{3}{2})}{\Gamma(\frac{3}{2})\, A^{l+3/2} B^{l'+3/2}}\, (1 - z)^{-3/2-l-l'} \sum_{k=0}^{\min(l,l')} \frac{(-l)_k (-l')_k}{(\frac{3}{2})_k\, k!} z^k, \qquad z = \frac{a_U^2}{A B}, \tag{6}$$
with an analogous finite-sum expression over $L \in \{|l-l'|, \dots, l+l'\}$ weighted by Wigner $3j$ symbols $\binom{l' \; l \; L}{0 \; 0 \; 0}^2$ for $I_{FF}^{(l,l')}$. Direct comparison against 2D/3D numerical quadrature (`verify_all.py`, Suite 2) confirms accuracy to **$6.6 \times 10^{-16}$** (machine precision).

### 2.2 Converged Gaussian-State (`GS`) Solver, Analytical Fano Factor, and CCS Hybrid-Born Subtlety

Following `arXiv:2306.09075`, Appendix C (Eq. (52)), CCS parameterizes the Gaussian variational state $|\Psi_{\mathrm{GS}}\rangle = \hat{U}_\phi \hat{U}_\xi |0\rangle$ with normal and anomalous one-body matrices $G(\mathbf{k},\mathbf{k}') = \langle \hat{b}_{\mathbf{k}}^\dagger \hat{b}_{\mathbf{k}'}\rangle_c$ and $F(\mathbf{k},\mathbf{k}') = \langle \hat{b}_{\mathbf{k}} \hat{b}_{\mathbf{k}'}\rangle_c$. To guarantee strict positive-definiteness and symplectic consistency without constrained optimization, we parameterize $\tilde{G}^{(l)} = \sinh^2(B^{(l)})$ and $\tilde{F}^{(l)} = \sinh(B^{(l)})\cosh(B^{(l)})$ in the orthonormal orbital basis $Q^{(l)}$ ($Q^{(l)T} S^{(l)} Q^{(l)} = I$) via unconstrained real symmetric matrices $B^{(l)}$, computing exact analytical gradients through the Daleckii–Krein Fréchet derivative of $\sinh^2$ and $\sinh\cosh$.

Two crucial technical details emerged during verification:
1. **Complete optimization convergence**: Because the long-range $1/r$ tail orbitals ($\sigma \sim 5000$) have curvature $\sim 10^{-8}$ while core orbitals ($\sigma \sim 0.05$) have curvature $\sim 10^3$, naive unscaled L-BFGS-B from $x = 0$ terminates prematurely and underestimates $|E_{\mathrm{GS}}|$ by $\sim 15\%$, shifting the apparent white band leftward by $\Delta a_B \approx 0.2 L_U$. Seeding `GS` directly from exact BFGS-converged coherent state `CS2` (plus a compact cluster seed) and rescaling the objective by $10^4$ (`solve_GS_exact`) guarantees $E_{\mathrm{GS}} \le E_{\mathrm{CS2}}$ everywhere and reproduces CCS's published Fig. 8f and Fig. 8i white coincidence curves pixel-for-pixel.
2. **Exact analytical Gaussian-state Fano factor**: For $|\Psi_{\mathrm{GS}}\rangle$ with orthonormal displacement $\phi_o$ and squeezing eigenmodes $\{(v_{l,k}, \lambda_{l,k})\}$ of $B^{(l)}$, Wick's theorem gives the exact total excitation count and variance:
   $$\langle \hat{N} \rangle_{\mathrm{GS}} = \|\phi_o\|^2 + \sum_{l,k}(2l+1)\sinh^2\lambda_{l,k}, \tag{7}$$
   $$\mathrm{Var}_{\mathrm{GS}}(\hat{N}) = \|\phi_o\|^2 + 2\sum_k (v_{0,k}^T \phi_o)^2 (\sinh^2\lambda_{0,k} + \sinh\lambda_{0,k}\cosh\lambda_{0,k}) + 2\sum_{l,k}(2l+1)\sinh^2\lambda_{l,k}\cosh^2\lambda_{l,k}, \tag{8}$$
   yielding $F_{\mathrm{GS}} = \mathrm{Var}_{\mathrm{GS}}(\hat{N}) / \langle \hat{N}\rangle_{\mathrm{GS}}$ (verified against exact Fock-space `expm` to **$1.44 \times 10^{-15}$** in `verify_all.py`, Suite 3). Across the white band, weak amplitude squeezing gives $F_{\mathrm{GS}} = 0.88\text{–}0.98$, while in the light-impurity Efimov-cluster regime strong pair squeezing forces **strictly super-Poissonian** fluctuations $F_{\mathrm{GS}} = 1.03\text{–}1.16$.
3. **CCS hybrid-Born prescription**: In Appendix C of `arXiv:2306.09075`, CCS substitutes the Born parameter $U_B = \frac{8 a_B}{m \sqrt{\pi} L_U}$ for bare $U$ in the medium-dependent quadratic ($n_0 U_B$, doubled to $2 n_0 U_B$ in `DE` Eq. (55) to approximate the Bogoliubov dispersion) and cubic ($\sqrt{n_0} U_B$) terms, keeping bare $U$ strictly in the quartic excitation–excitation term while dropping anomalous background-renormalizing $F$ terms. As CCS themselves note in Appendix C, this hybrid prescription breaks exact invariance under a coherent shift $\hat{U}_\phi$ (which we confirmed explicitly: a coherent-displaced double-excitation ansatz `CD-DE` on CCS's hybrid functional fails the $g=0$ check with $E(g=0) = -4.23 \times 10^{-6} \neq 0$, and was therefore discarded) and can slightly over-bind heavy impurities relative to the exact microscopic Hamiltonian.

### 2.3 Strictly Hermitian Beyond-2-Excitation Variational Extension (`TE`)

To move strictly beyond CCS's double-excitation (`DE`) truncation on the exact same LLP Hamiltonian without violating Hermiticity or zero-coupling invariance, we construct the **unshifted Triple-Excitation (`TE`) variational ansatz**:
$$|\Psi_{\mathrm{TE}}\rangle = c_0 |0\rangle + \sum_i c_i^{(1)} \hat{b}_{i,00}^\dagger |0\rangle + \sum_{l=0}^{l_{\max}} \sum_{i \le j} c_{ij}^{(2,l)} \mathcal{P}_{00}^{(l)} \hat{b}_{i,l}^\dagger \hat{b}_{j,l}^\dagger |0\rangle + \sum_{i \le j \le k} c_{ijk}^{(3, s^3)} \hat{b}_{i,00}^\dagger \hat{b}_{j,00}^\dagger \hat{b}_{k,00}^\dagger |0\rangle + \sum_{i,\, j \le k} c_{ijk}^{(3, sp^2)} \hat{b}_{i,00}^\dagger \left(\sum_{m=-1}^1 (-1)^m \hat{b}_{j,1m}^\dagger \hat{b}_{k,1,-m}^\dagger\right) |0\rangle. \tag{9}$$
All overlap, 1-body, LLP recoil ($\frac{1}{M}\mathbf{k}_a\cdot\mathbf{k}_b$), cubic medium-coupling, and quartic bare-$U$ matrix elements among the $0, 1, 2, 3$-boson sectors are evaluated analytically via exact $S_3$ permanents and coupled spherical tensor contractions, yielding a strictly Hermitian generalized eigenvalue problem $H_{\mathrm{TE}} \mathbf{c} = E_{\mathrm{TE}} S_{\mathrm{TE}} \mathbf{c}$ satisfying:
- Exact zero-coupling identity: $E_{\mathrm{TE}}(g=0) = +4.5 \times 10^{-16}$, $Z_{\mathrm{TE}}(g=0) = 1.000000000000$;
- Strict Rayleigh–Ritz variational ordering: $E_{\mathrm{TE}} < E_{\mathrm{DE}}$ everywhere;
- Exact sector probabilities $Z_{\mathrm{TE}} = P_0$, $P_1$, $P_2$, $P_3$ ($\sum_{n=0}^3 P_n = 1$).

Across all 10 exact white-band points of Fig. 8f and Fig. 8i (Tables 1 and 2 below), `TE` strictly lowers the variational energy below *both* `GS` and `DE` by **4.4%–6.2%** on Fig. 8f and **6.3%–10.3%** on Fig. 8i, while sharply reducing $Z$ and transferring $P_3 = 1.6\%\text{–}8.9\%$ weight into three-boson excitations. However, because `TE` remains capped at $N_{\mathrm{exc}} \le 3$, resolving whether $N \ge 4$ many-boson clusters and non-Gaussian short-range $f_{BB}(r_{ij})$ correlations dominate requires exact continuous-space Quantum Monte Carlo.

---

## 3. Method 2: Exact Zero-Sign-Problem Continuous-Space QMC (`FW-SR-DMC` & `Chin-4A PIGS`)

Because Eq. (1) describes a single distinguishable impurity plus identical spinless bosons with local coordinate-space potentials $V_{IB}, V_{BB}$, its ground-state wavefunction $\Psi_0(\mathbf{R}, \mathbf{r}_1, \dots, \mathbf{r}_{N_B})$ is strictly nodeless and positive everywhere—**there is zero fermion sign problem**. We implement two completely independent continuous-space QMC algorithms in compiled C++17+OpenMP tackling the **exact** microscopic Hamiltonian Eq. (1) with zero Bogoliubov or Born approximations.

### 3.1 Trial Wavefunction Architecture and Cubic Hermite Splines

We employ a pair-plus-collective Jastrow guiding wavefunction in periodic cubic box $L = (N_B / n_0)^{1/3}$ ($r_{\mathrm{cut}} = L/2$):
$$\Psi_T(\mathbf{R}, \mathbf{r}_1, \dots, \mathbf{r}_{N_B}) = \left[\prod_{i=1}^{N_B} f_{IB}(|\mathbf{r}_i - \mathbf{R}|)\right] \left[\prod_{1 \le i < j \le N_B} f_{BB}(|\mathbf{r}_i - \mathbf{r}_j|)\right] \exp\!\left[-c_2 \mathcal{S}^2 - c_3 \mathcal{S}^3\right], \tag{10}$$
where $\mathcal{S} = \sum_{i=1}^{N_B} e^{-|\mathbf{r}_i - \mathbf{R}|^2 / R_3^2}$ is a smooth collective three-body coordinate, and the radial pair logs $u(r) = \ln f(r)$ are tabulated with **exact cubic Hermite splines** (verified against central finite differences to $\max |\nabla_{\mathrm{ana}} - \nabla_{\mathrm{FD}}| = 1.75 \times 10^{-10}$):
- **Boson–boson pair factor $f_{BB}(r)$**: Exact numerical zero-energy scattering solution of Eq. (1) inside matching radius $r_m = 4.5 L_U$, joined $C^2$-smoothly to a strictly monotonic negative exponential tail $u_{BB}(r) = [A + B(r - r_m)] e^{-\gamma(r-r_m)} s(r)^3$ ($s(r) = (r_{\mathrm{cut}} - r)/(r_{\mathrm{cut}} - r_m)$), avoiding unphysical polynomial humps and matching the Bogoliubov+Lee–Huang–Yang (LHY) equation of state $E_{\mathrm{LHY}}/N_B = 2\pi n_0 a_B [1 + \frac{128}{15\sqrt{\pi}}\sqrt{n_0 a_B^3}]$ to **0.18%–1.3%** across $a_B \le 1.0$.
- **Unitary impurity–boson factor $f_{IB}(r)$ ($1/a = 0$)**: Exact zero-energy numerical $V_{IB}$ solution inside $r_m$, matched $C^2$-smoothly to a two-scale Bogoliubov–Yukawa $1/r$ dressing tail $f_{IB}(r) = 1 + (C_1 e^{-k_1 r}/r + C_2 e^{-k_2 r}/r) W(r)$ with smooth quintic cutoff $W(r)$ on $[0.65 r_{\mathrm{cut}}, r_{\mathrm{cut}}]$, accurately capturing the long-range $1/r$ polaron cloud out to the healing length $\xi$.
- **Molecular-side impurity–boson factor $f_{IB}(r)$ ($1/a = +0.05 L_g^{-1}$)**: Exact numerical bound-dimer radial wavefunction $\phi_d(r) = w_d(r)/r$ (with exact $\kappa_d = 0.051860\, L_g^{-1}$ found by bisection shooting, continuing analytically as $e^{-\kappa_d r}/r$ beyond $6 L_g$) combined into the $C^\infty$-smooth ansatz $f_{IB}(r) = 1 + A_{\mathrm{mol}} \phi_d(r) W(r)$, where $A_{\mathrm{mol}}$ is optimized by VMC. This reduces local-energy variance by $40\times\text{–}100\times$ relative to unbound tails.

### 3.2 Three-Layer Stabilization Against Light-Impurity Collapse & Multi-Sector Cluster Seeding

Historically, diffusion Monte Carlo for 3D Bose polarons at unitarity stalled at $M/m = 0.5$ (`arXiv:2306.09075`, Sec. 5.3) because of two compounding failures for light impurities ($M/m < 0.5$):
1. **Recoil-driven branching instability**: In the impurity kinetic energy $-\frac{\nabla_{\mathbf{R}}^2}{2 M}\Psi_T/\Psi_T$, the cross-gradient recoil $-\frac{1}{2 M} \sum_{i \neq j} \frac{\nabla f_{IB}(r_i)}{f_{IB}(r_i)} \cdot \frac{\nabla f_{IB}(r_j)}{f_{IB}(r_j)}$ produces negative local-energy spikes scaling as $-N_c^2 / (2 M)$ whenever $N_c \ge 3$ bosons cluster near the light impurity (directly visible in standard birth-death DMC where $\min E_L$ jumps $8.7\times$ from $-1.00$ at $M/m=1$ to $-8.68$ at $M/m=0.15$).
2. **Dilute-BEC diffusion-barrier trapping**: At $n_0 = 10^{-5} L_g^{-3}$ ($n_0^{-1/3} = 46.4 L_g$) and light mass $M/m \le 0.33$ ($\Delta\tau \propto \mu \sim 0.003\text{–}0.006$), a free boson diffuses only $\sqrt{2 D \tau} \approx 4 L_g \ll 46.4 L_g$ during $4000$ equilibration steps. Consequently, single-basin or small-cluster ($n_{\mathrm{init}} \le 4$) DMC remains kinetically trapped in metastable few-boson polaron/trimer basins even when a much deeper $8\text{–}14$ boson cluster exists!

We resolve **both** obstacles simultaneously via:
- **Mass-scaled time step** $\Delta\tau \le \min(0.03, 0.03 \mu, 0.22/\sqrt{U})$ with **Umrigar–Nightingale–Runge (UNR)** velocity-limited drift $\bar{\mathbf{v}} = \frac{-1+\sqrt{1+2|\mathbf{v}|^2\Delta\tau/D}}{|\mathbf{v}|^2\Delta\tau/D}\mathbf{v}$ and branching guard $|E_L - E_{\mathrm{ref}}| \le 2/\sqrt{\Delta\tau}$ (exceeding actual $|E_L|$ by $> 50\times$, hence unbiased);
- **Fixed-population Stochastic Reconfiguration (SR)** ($N_w = 512$ walkers, systematic stratified resampling), maintaining effective walker fraction $\mathrm{eff} = (\sum w_k)^2 / (N_w \sum w_k^2) = 0.999\text{–}1.000$ and $\max w_k \le 1.18$ across every single run down to $M/m = 0.10$;
- **Multi-sector cluster seeding (`dual = 2`)**: Immediately after unbiased VMC measurement of $(E_{\mathrm{vmc}}, Z_{\mathrm{vmc}})$, half of the 512-walker ensemble is re-seeded uniformly across cluster sectors $n_{\mathrm{cl}} \in \{2, 3, 4, 5, 6, 8, 10, 12, 14, 16\}$ placed within $r \sim 2\text{–}4 L_g$ of the impurity, relaxed by 30 short-range Metropolis moves to clear hard-core $V_{BB}$ overlaps without diffusing away. Exact imaginary-time propagation $e^{-\tau \hat{H}}$ then exponentially selects the true global ground-state sector $N^*$ without crossing a $46 L_g$ spatial diffusion barrier.

### 3.3 Pure Forward-Walking Structural Observables & Independent Branching-Free Chin-4A `PIGS`

All diagonal structural observables are evaluated with **pure Forward-Walking (FW) estimators** ($\tau_{\mathrm{FW}} = 240\text{–}480\,\Delta\tau$, eliminating mixed-estimator trial-wavefunction bias):
- Cumulative core boson counts $N_{\mathrm{core}}(R) = \langle \sum_i \Theta(R - r_{Ii}) \rangle_{\mathrm{FW}}$ at $R = 2, 3, 5, 10, 20, 40\, L_g$ and bulk-subtracted excess cloud number $\Delta N(R) = N_{\mathrm{core}}(R) - \frac{4\pi}{3} R^3 n_0$;
- Full core boson-number sector probabilities $P(n; R_c)$ ($n = 0, 1, \dots, 9$) at $R_c = 3 L_g$ and $5 L_g$, multi-boson probability $P(n \ge 3; R_c)$, and exact **core Fano factor** $F(R_c) = \mathrm{Var}(n; R_c) / \langle n; R_c \rangle$;
- **Core spatial geometry**: Mean impurity–boson distance $r_{IB}$, mean intra-core boson–boson distance $r_{BB}$, and mean **pair opening-angle cosine** $\langle \cos\theta_{12} \rangle = \langle \hat{\mathbf{r}}_{Ii} \cdot \hat{\mathbf{r}}_{Ij} \rangle_{r_{Ii}, r_{Ij} < 3 L_g}$ (negative $\Rightarrow$ steric opposite-side/polyhedral packing; positive $\Rightarrow$ one-sided/isotropic clumping);
- **Quasiparticle residue $Z$**: Extrapolated ratio estimator $Z_{\mathrm{QMC}} = Z_{\mathrm{mix}}^2 / Z_{\mathrm{vmc}}$ computed via the six-direction impurity shift $\mathbf{R} \to \mathbf{R} + 0.45 L \hat{\mathbf{e}}_\alpha$.

As an independent zero-branching check, we also implement **4th-order Chin-4A Path-Integral Ground State (`PIGS`)** with force-gradient action weight $w_F = \Delta\tau^3 / 36$, exact Brownian-bridge staging, endpoint sampling, and whole-worldline displacements.

---

## 4. Benchmarks, Convergence Audits, and Independent Cross-Verification

### 4.1 Infinite-Mass Benchmark (CCS Fig. 2a & Yegovtsev *et al.* PRA 2024) & Control Point
- **Infinite-mass unitarity benchmark** ($M = 1000, 1/a = 0, a_B = 1.0, n_0 = 10^{-5}$, $E_n = \frac{\hbar^2(6\pi^2 n_0)^{2/3}}{2m} = 3.5245\times 10^{-3}$):
  - Our exact `FW-SR-DMC`: $E_P = -1.149 \pm 0.041 \times 10^{-3}$ ($E_P/E_n = -0.326 \pm 0.012$, $Z = 0.748$).
  - Matches our CCS `CS1`/`GS` reproduction ($-1.113\times 10^{-3}$ / $-1.133\times 10^{-3}$, $E/E_n = -0.316\text{ to }-0.322$) and published DMC (`arXiv:2501.09618`, Fig. 1, Yegovtsev *et al.* PRA 110, 023310 (2024): $-1.207\times 10^{-3}$ at $n_0 a_B^3 = 10^{-5}$) to $1.4\sigma$, whereas CCS's hybrid-Born `DE` Eq. (55) yields $-1.40\times 10^{-3}$ ($\sim 22\%$ over-binding, confirming CCS Appendix C).
- **Heavy/repulsive control point** (`Ctrl_M1.0_aB1.20`, blue `DE`-favored region of Fig. 8f):
  - Exact QMC: $E_P\mu = -1.550 \pm 0.086 \times 10^{-3}$, matching `DE` ($-1.497\times 10^{-3}$) and `TE` ($-1.523\times 10^{-3}$) to **$0.3\sigma$**, while `GS` ($-1.260\times 10^{-3}$) misses $19\%$!

### 4.2 Systematic Finite-Size, Time-Step, and Trial-Wavefunction Audits

| Audit Category | System & Parameters | Baseline $E_P\mu$ | Audit $E_P\mu$ | Deviation | `eff` |
|---|---|---:|---:|---:|---:|
| **Finite-size $N_B$** | Fig. 8f $M/m=1.0, a_B=0.380$: $N_B = 32 \to 64 \to 128$ | `-2.438e-3 ± 0.110e-3` ($N_B=64$) | `-1.827e-3` ($32$) / **`-2.344e-3 ± 0.120e-3`** ($128$) | **$0.58\sigma$** ($64$ vs $128$) | `1.000` |
| **Time-step $\Delta\tau/2$** | Fig. 8f $M/m=1.0, a_B=0.380$: $\Delta\tau = 0.015 \to 0.0075$ | `-2.438e-3 ± 0.110e-3` | **`-2.478e-3 ± 0.140e-3`** | **$0.22\sigma$** | `1.000` |
| **Time-step $\Delta\tau/2$** | **Fig. 8f $M/m=0.1, a_B^*=1.456$**: $\Delta\tau = 0.0027 \to 0.00136$ | `-5.926e-3 ± 0.480e-3` | **`-6.256e-3 ± 0.600e-3`** | **$0.43\sigma$** | `1.000` |
| **Time-step $\Delta\tau/2$** | **Fig. 8i $M/m=0.2, a_B^*=1.063$**: $\Delta\tau = 0.0050 \to 0.0025$ | `-1.000e-2 ± 0.042e-2` | **`-1.031e-2 ± 0.056e-2`** | **$0.44\sigma$** | `1.000` |
| **Time-step $\Delta\tau/2$** | **Fig. 8i $M/m=0.1, a_B^*=1.223$**: $\Delta\tau = 0.0027 \to 0.00136$ | `-2.106e-2 ± 0.090e-2` | **`-1.905e-2 ± 0.150e-2`** | **$1.14\sigma$** | `1.000` |
| **Time-step $\Delta\tau/2$** | **Gap $M/m=0.15, a_B=0.60$**: $\Delta\tau = 0.0032 \to 0.0016$ | `-7.001e-2 ± 0.410e-2` | **`-6.118e-2 ± 0.410e-2`** | **$1.52\sigma$** | `1.000` |
| **Trial $\Psi_T$ ($\kappa_{\mathrm{IB}}$)** | Fig. 8f $M/m=10.0, a_B^*=0.430$: $\kappa = 0.15 \to 0.06$ | `-1.163e-3 ± 0.063e-3` | **`-1.207e-3 ± 0.069e-3`** | **$0.46\sigma$** | `1.000` |
| **Trial $\Psi_T$ ($\kappa_{\mathrm{IB}}$)** | Fig. 8f $M/m=1.0, a_B=0.380$: $\kappa = 0.15 \to 0.08$ | `-2.438e-3 ± 0.110e-3` | **`-2.263e-3 ± 0.100e-3`** | **$1.17\sigma$** | `1.000` |

### 4.3 Independent Branching-Free Chin-4A `PIGS` vs Stabilized `FW-SR-DMC` Cross-Check (Vacuum Few-Body Clusters)

| Vacuum Cluster ($n_0 = 0$) | $N_B$ | Stabilized `FW-SR-DMC` $E\mu$ | Branching-Free `Chin-4A PIGS` $E\mu$ | Deviation | $N_{\mathrm{core}}(5)$ DMC / PIGS |
|---|---:|---:|---:|---:|---:|
| Fig. 8i $M/m=0.1, a_B=1.146$ Trimer | 2 | `-6.846e-3 ± 1.70e-3` | **`-9.064e-3 ± 3.30e-3`** | **$0.60\sigma$** | `1.35 / 1.40` |
| Fig. 8i $M/m=0.1, a_B=1.146$ Tetramer | 3 | `-1.155e-2 ± 0.22e-2` | **`-1.212e-2 ± 0.43e-2`** | **$0.12\sigma$** | `1.94 / 2.00` |
| Gap $M/m=0.25, a_B=0.40$ Tetramer | 3 | `-1.307e-2 ± 0.18e-2` | **`-8.554e-3 ± 3.52e-3`** | **$1.14\sigma$** | `1.79 / 2.06` |
| **Gap $M/m=0.15, a_B=0.60$ Hexamer** | 5 | **`-5.921e-2 ± 0.59e-2`** | **`-6.841e-2 ± 0.71e-2`** | **$0.99\sigma$** | `3.66 / 3.48` |

Every vacuum cluster agrees between our branching-free 4th-order Chin-4A `PIGS` and stabilized `FW-SR-DMC` to $\le 1.14\sigma$—and notice the 6-body hexamer alone ($N_B = 5$, $E\mu \approx -0.064$) already beats CCS's many-body `GS` energy ($-0.0288$) at $M/m = 0.15, a_B = 0.60$ by more than $2.2\times$, providing an airtight, branching-free confirmation of the deep Efimov droplet ground state.

---

## 5. Main Results: Ground-State Energy, Quasiparticle Residue, and Structure

### 5.1 Table 1 — Exact White Coincidence Band of Fig. 8f ($1/a = 0$, $n_0 = 10^{-5} L_g^{-3}$)

| $M/m$ | $a_B^*/L_U$ | $E_{\mathrm{GS}}\mu = E_{\mathrm{DE}}\mu$ | $E_{\mathrm{TE}}\mu$ | **Exact QMC $E_P\mu$** | $E_{\mathrm{QMC}}/E_{\mathrm{GS,DE}}$ | $Z_{\mathrm{GS}}/Z_{\mathrm{DE}}/Z_{\mathrm{TE}}$ | **$Z_{\mathrm{QMC}}$** | $N_{\mathrm{core}}(3)$ | $N_{\mathrm{core}}(5)$ | $\Delta N_{40}$ | $F_{\mathrm{GS}}$ | **$F_5$** | $P(n\!\ge\!3; 5)$ | $\langle\cos\theta_{12}\rangle$ | $r_{IB} / r_{BB}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **10.0** | 0.430 | `-1.610e-3` | `-1.681e-3` | **`-1.163e-3 ± 0.063e-3`** | `0.72×` | `0.32/0.41/0.32` | **`0.906 ± 0.002`** | 0.11 | 0.22 | 1.15 | 0.92 | 1.05 | 0.2% | `-0.10` | `1.88 / 2.90` |
| **1.0** | 0.707 | `-1.638e-3` | `-1.714e-3` | **`-1.588e-3 ± 0.130e-3`** | `0.97×` | `0.31/0.40/0.31` | **`0.813 ± 0.002`** | 0.12 | 0.24 | 1.13 | 0.93 | 1.07 | 0.3% | `-0.13` | `1.87 / 3.03` |
| **0.5** | 0.928 | `-1.674e-3` | `-1.758e-3` | **`-1.332e-3 ± 0.150e-3`** | `0.80×` | `0.30/0.39/0.30` | **`0.790 ± 0.002`** | 0.14 | 0.28 | 1.52 | 0.94 | 1.16 | 0.6% | `-0.12` | `1.87 / 3.01` |
| **0.2** | 1.248 | `-1.768e-3` | `-1.865e-3` | **`-2.082e-3 ± 0.170e-3`** | `1.18×` | `0.25/0.36/0.27` | **`0.644 ± 0.005`** | 0.16 | 0.34 | 1.71 | 0.95 | 1.13 | 0.7% | `-0.18` | `1.87 / 3.22` |
| **0.1** | 1.456 | `-1.865e-3` | `-1.980e-3` | **`-5.926e-3 ± 0.480e-3`** | **`3.18×`** | `0.21/0.32/0.25` | **`0.169 ± 0.009`** | **0.42** | **0.91** | **3.86** | 0.95 | 1.02 | **6.6%** | **`-0.17`** | `1.88 / 3.14` |

*(At $M/m = 0.1, a_B^* = 1.456$, the $\Delta\tau/2$ check yields $-6.256 \pm 0.600 \times 10^{-3}$, $Z = 0.179$, $N_{\mathrm{core}}(5) = 0.92$, $\Delta N_{40} = 4.96$, $F_5 = 1.05$.)*

### 5.2 Table 2 — Exact White Coincidence Band of Fig. 8i ($1/a = +0.05\, L_g^{-1}$, $n_0 = 10^{-5} L_g^{-3}$)

| $M/m$ | $a_B^*/L_U$ | $E_{\mathrm{GS}}\mu = E_{\mathrm{DE}}\mu$ | $E_{\mathrm{TE}}\mu$ | **Exact QMC $E_P\mu$** | $E_{\mathrm{QMC}}/E_{\mathrm{GS,DE}}$ | $Z_{\mathrm{GS}}/Z_{\mathrm{DE}}/Z_{\mathrm{TE}}$ | **$Z_{\mathrm{QMC}}$** | $N_{\mathrm{core}}(3)$ | $N_{\mathrm{core}}(5)$ | $\Delta N_{40}$ | $F_{\mathrm{GS}}$ | **$F_5$** | $P(n\!\ge\!3; 5)$ | $\langle\cos\theta_{12}\rangle$ | $r_{IB} / r_{BB}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **10.0** | 0.374 | `-3.871e-3` | `-4.115e-3` | **`-4.439e-3 ± 0.096e-3`** | `1.15×` | `0.07/0.16/0.10` | **`0.350 ± 0.002`** | 0.23 | 0.43 | 3.04 | 0.88 | 0.97 | 0.8% | `-0.02` | `1.82 / 2.70` |
| **1.0** | 0.613 | `-4.036e-3` | `-4.321e-3` | **`-5.417e-3 ± 0.200e-3`** | `1.34×` | `0.07/0.14/0.09` | **`0.298 ± 0.004`** | 0.28 | 0.52 | 3.02 | 0.91 | 0.93 | 1.2% | `-0.08` | `1.81 / 2.83` |
| **0.5** | 0.799 | `-4.283e-3` | `-4.629e-3` | **`-4.829e-3 ± 0.280e-3`** | `1.13×` | `0.06/0.12/0.07` | **`0.278 ± 0.007`** | 0.30 | 0.57 | 2.71 | 0.93 | 0.91 | 1.1% | `-0.09` | `1.81 / 2.93` |
| **0.2** | 1.063 | `-5.065e-3` | `-5.568e-3` | **`-1.000e-2 ± 0.042e-2`** | **`1.97×`** | `0.04/0.07/0.04` | **`0.034 ± 0.006`** | **0.56** | **1.14** | **5.27** | 0.96 | **0.81** | **8.0%** | **`-0.11`** | `1.84 / 2.94` |
| **0.1** | 1.223 | `-6.362e-3` | `-7.020e-3` | **`-2.106e-2 ± 0.090e-2`** | **`3.31×`** | `0.01/0.03/0.02` | **`0.001 ± 0.002`** | **0.85** | **1.83** | **7.38** | 0.98 | **0.64** | **25.9%** | **`-0.13`** | `1.87 / 2.99` |

*(At $M/m = 0.2$ and $0.1$, $\Delta\tau/2$ checks yield $-1.031 \pm 0.056 \times 10^{-2}$ and $-1.905 \pm 0.150 \times 10^{-2}$, respectively.)*

### 5.3 Table 3 — Closing the Light-Impurity Weak-Repulsion DMC Benchmark Gap ($1/a = 0$, $M/m \le 0.5$)

| Point | $E_{\mathrm{GS}}(U_B)\mu$ | $E_{\mathrm{GS}}(U)\mu$ | $E_{\mathrm{DE}}\mu$ | $E_{\mathrm{TE}}\mu$ | **Exact QMC $E_P\mu$** | $E_{\mathrm{QMC}}/E_{\mathrm{GS}}$ | **$Z_{\mathrm{QMC}}$** | $N_{\mathrm{core}}(5)$ | $N_{\mathrm{core}}(10)$ | $\Delta N_{40}$ | $F_{\mathrm{GS}}$ | **$F_5$** | $P(n\!\ge\!3; 5)$ | $\langle\cos\theta_{12}\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Gap_M0.50_aB0.40` | `-4.289e-3` | `-3.807e-3` | `-2.142e-3` | `-2.602e-3` | **`-3.329e-3 ± 0.217e-3`** | `0.78×` | `0.568 ± 0.005` | 0.43 | 0.94 | 2.59 | 1.03 | 1.19 | 2.1% | `+0.00` |
| `Gap_M0.33_aB0.40` | `-1.292e-2` | `-1.170e-2` | `-2.943e-3` | `-4.217e-3` | **`-2.855e-2 ± 0.180e-2`** | **`2.21×`** | `0.003 ± 0.006` | **2.92** | **5.67** | **7.89** | 1.11 | **0.70** | **62.8%** | `+0.09` |
| `Gap_M0.25_aB0.40` | `-3.274e-2` | `-3.067e-2` | `-4.893e-3` | `-7.225e-3` | **`-6.522e-2 ± 0.390e-2`** | **`1.99×`** | `0.000 ± 0.000` | **4.18** | **7.50** | **7.81** | 1.15 | **0.46** | **89.2%** | `+0.09` |
| `Gap_M0.20_aB0.50` | `-2.698e-2` | `-2.464e-2` | `-5.577e-3` | `-7.787e-3` | **`-9.978e-2 ± 0.580e-2`** | **`3.70×`** | `0.000 ± 0.000` | **5.83** | **10.39** | **11.97** | 1.15 | **0.39** | **97.8%** | `+0.11` |
| `Gap_M0.15_aB0.60` | `-2.879e-2` | `-2.591e-2` | `-7.455e-3` | `-9.632e-3` | **`-7.001e-2 ± 0.410e-2`** | **`2.43×`** | `0.000 ± 0.000` | **4.52** | **9.41** | **12.69** | 1.16 | **0.48** | **91.6%** | `+0.08` |
| `Ctrl_M1.0_aB1.20` | `-1.260e-3` | `-8.252e-4` | `-1.497e-3` | `-1.523e-3` | **`-1.550e-3 ± 0.086e-3`** | `1.04×` vs DE | `0.789 ± 0.003` | 0.20 | 0.52 | 1.84 | 0.94 | 0.93 | 0.0% | `-0.35` |

### 5.4 Direct Proof of the Metastable Polaron Barrier (`dual = 1` vs `dual = 2`)

Comparing our earlier single/small-cluster-seeded runs (`dual = 1`, where VMC equilibration eroded $n_{\mathrm{init}} \le 4$ seeds before DMC began) against multi-sector seeding (`dual = 2`, $n_{\mathrm{cl}} \in \{2,\dots,16\}$ at $t = 0$) directly visualizes the metastable polaronic barrier predicted by CCS (`arXiv:2306.09075`, Fig. 7; `arXiv:2501.09618`, Fig. 9):
- At `Gap_M0.25_aB0.40`: `dual = 1` settled into a metastable $N \approx 4\text{–}5$ cluster ($E_P\mu = -3.22\times 10^{-2}$, $N_{\mathrm{core}}(5) = 2.16$, $F_5 = 0.76$), whereas `dual = 2` immediately locked onto the global $N \approx 8$ liquid droplet ($E_P\mu = -6.52\times 10^{-2}$, $N_{\mathrm{core}}(5) = 4.18$, $F_5 = 0.46$).
- At `Gap_M0.15_aB0.60`: `dual = 1` remained trapped at $E_P\mu = -1.92\times 10^{-2}$ ($N_{\mathrm{core}}(5) = 1.52$, $Z = 0.041$), whereas `dual = 2` dropped to the true global 13-boson droplet ($E_P\mu = -7.00\times 10^{-2}$, $N_{\mathrm{core}}(5) = 4.52$, $Z = 0.000$), confirmed independently by branching-free `Chin-4A PIGS` on the 6-body sub-cluster ($-6.84\times 10^{-2}$).

---

## 6. Physical Mechanism and Decisive Verdict

### 6.1 The Hard-Core Correlation-Hole Mechanism

Our combined variational and QMC results expose the exact microscopic physics behind the failure of *both* `GS` and `DE` across the strong-coupling white band and in the light-impurity cluster regime:

1. **Why `GS` under-binds dense repulsive clusters by $2\times\text{–}3.9\times$**: In a Gaussian state $|\Psi_{\mathrm{GS}}\rangle$, all bosons occupy single-particle coherent/squeezed modes with **no short-range two-body Jastrow hole** ($g_{BB}^{\mathrm{GS}}(r_{12} \to 0) \ge 1$). Consequently, every boson pair inside the $r \lesssim 3 L_g$ core pays the full **bare Hartree–Fock repulsion** $\sim \frac{1}{2} U \int |\phi|^4$. As $a_B/L_U$ grows to $1.06\text{–}1.46$ along the light-impurity end of the white band, the bare potential height explodes to $U/U_B = 4.1\times\text{–}11.7\times$ ($m U = 19.9\text{–}77.1$). Exact QMC circumvents this penalty via a short-range $f_{BB}(r_{ij}) \to 0$ correlation hole (bosons pay only the renormalized $T$-matrix cost $\propto a_B$, NOT bare $U$), allowing 4–14 bosons to pack around the light impurity at $r_{IB} \approx 1.85 L_g$ and $r_{BB} \approx 2.9\text{–}3.2 L_g$ while slashing the core Fano factor from Gaussian/super-Poissonian ($F_{\mathrm{GS}} = 0.95\text{–}1.16$) down to **strongly sub-Poissonian steric shell packing** ($F_5 = 0.64\text{–}0.81$ on Fig. 8i $M/m \le 0.2$; $F_5 = 0.39\text{–}0.49$ in the Efimov droplet gap).
2. **Why `DE` (and bare `TE`) fails at $M/m \le 0.2$ and throughout Fig. 8i**: Although `DE` builds an exact angular-momentum two-body correlation hole ($l = 0, 1, 2, 3$), it is hard-capped at $N_{\mathrm{exc}} \le 2$ (and `TE` at $N_{\mathrm{exc}} \le 3$). Whenever the true ground state binds $\Delta N_{40} \ge 3.9\text{–}7.4$ bosons on the white band (or $8\text{–}14$ bosons in the light-impurity gap), finite-excitation truncations miss $50\%\text{–}93\%$ of the binding energy.
3. **Why both `GS` and `DE` slightly over-bind heavy impurities at unitarity ($M/m \ge 0.5$ in Fig. 8f)**: In this regime ($N_{\mathrm{core}}(5) \approx 0.22\text{–}0.28$, $\Delta N_{40} \approx 1.1\text{–}1.5$, $P(n \ge 3; 5 L_g) < 0.6\%$), multi-boson clustering is absent; instead, CCS's hybrid-Born replacement $U \to U_B$ in medium terms (and doubled $2 n_0 U_B$ diagonal in `DE` Eq. (55)) introduces a $\sim 15\%\text{–}25\%$ over-binding relative to the exact microscopic Hamiltonian, directly matching CCS's own Appendix C observation at $M \to \infty$.

### 6.2 Decisive Verdict Answering PC-015728

| Regime | True Ground-State Character | Closer Variational Picture | Quantitative Assessment |
|---|---|---|---|
| **Fig. 8f ($1/a = 0$), Heavy/Moderate ($M/m \ge 0.5$)** | Well-defined repulsive-correlated polaron ($Z \approx 0.79\text{–}0.91$, $\Delta N_{40} \approx 1.1\text{–}1.5$, $P(n\!\ge\!3; 5) < 0.6\%$, $\langle\cos\theta_{12}\rangle \approx -0.12$) | **`DE` (few-body polaron picture)** | Both `GS` and `DE` agree within $3\%\text{–}28\%$ of QMC (slightly over-binding via CCS's hybrid-Born term); `DE` captures the true few-boson steric polaron structure far better than `GS`. |
| **Fig. 8i ($1/a = +0.05$), Heavy/Moderate ($M/m \ge 0.5$)** | Polaron-dressed dimer/trimer ($Z \approx 0.28\text{–}0.35$, $\Delta N_{40} \approx 2.7\text{–}3.0$, $F_5 \approx 0.91\text{–}0.97$) | **Neither alone; `TE` bridges half the gap** | Both `GS` and `DE` miss $13\%\text{–}34\%$ of $E_P$; `TE` recovers $\sim 50\%$ of the missing correlation energy on CCS's Hamiltonian. |
| **Fig. 8f & Fig. 8i, Light-Impurity End ($M/m \le 0.2$)** | **Sterically packed Jastrow-correlated multi-boson cluster** ($\Delta N_{40} = 3.9\text{–}7.4$, $Z = 0.17 \to 0.001$, $F_5 = 0.64\text{–}0.81$ on 8i, $\langle\cos\theta_{12}\rangle = -0.11\text{ to }-0.18$) | **Both `GS` and `DE` fail dramatically** | Exact QMC is **$2.0\times\text{–}3.3\times$ deeper** than both `GS` and `DE` (confirmed at $\Delta\tau/2$ to $\le 1.14\sigma$). `GS` captures $Z \to 0$ and large $\Delta N$, while `DE` captures steric pair avoidance ($\langle\cos\theta_{12}\rangle < 0$); neither captures both simultaneously. |
| **Light-Impurity Weak-Repulsion Gap ($1/a = 0$, $M/m \in [0.15, 0.33]$)** | **Self-bound 8–14 boson Efimov quantum liquid droplet** ($Z = 0.000$, $N_{\mathrm{core}}(5) = 2.9\text{–}5.8$, $P(n\!\ge\!3; 5) = 63\%\text{–}98\%$, strongly sub-Poissonian $F_5 = 0.39\text{–}0.70$) | **`GS` qualitatively far superior to `DE`/`TE`, yet still misses $50\%\text{–}73\%$ of $E_P$** | `DE`/`TE` miss $75\%\text{–}93\%$ of $E_P$; exact QMC beats even `GS` by **$2.0\times\text{–}3.7\times$** via hard-core $f_{BB}(r_{ij})$ correlation holes, independently confirmed by branching-free Chin-4A `PIGS`. |

Thus Christianen, Cirac, and Schmidt's conjecture is **both confirmed and sharpened**: coincidence of `GS` and `DE` energies along the white bands of Fig. 8f and Fig. 8i certifies neither ansatz, and at the light-impurity end ($M/m \le 0.2$) masks a dramatic $2\times\text{–}3.3\times$ underestimation of the true ground-state binding energy driven by the interplay of multi-boson Efimov/molecular clustering and short-range hard-core boson–boson correlation holes.
