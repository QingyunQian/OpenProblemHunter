# Joint Experimental Bounds on Colored and Dissipative Diósi–Penrose Gravitational Collapse Dynamics (PC-5054 / PC-005054)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), https://github.com/QingyunQian)

---

## Executive Summary and Verdicts

We determine the jointly allowed parameter regions of the two physically motivated extensions of the Diósi–Penrose (DP) gravity-related collapse model—**(i) colored DP** with an exponential noise correlation (Lorentzian power spectrum, correlation time $t_c$, cutoff energy $E_c = \hbar/t_c$) and **(ii) dissipative DP** at effective temperature $T$, treating **both** the **(ii-a) collisional Bahrami–Smirne–Bassi (BSB)** form and the **(ii-b) linear-friction (LF)** form—using a single consistent parameter set throughout and the mandatory normalization convention of Figurato et al. (`arXiv:2406.18494`):
$$\Delta E = 4\pi G \iint \frac{\delta\mu(\mathbf{r})\,\delta\mu(\mathbf{r}')}{|\mathbf{r}-\mathbf{r}'|}\,d^3r\,d^3r' = 8\pi\,\Delta E_{\text{Diósi}}, \qquad \tau_{\text{DP}} = \frac{\hbar}{\Delta E}.$$

In this normalization, every observable scaling as $R_0^{-3}$ maps from Diósi's convention via $R_{0,\text{here}} = (8\pi)^{1/3} R_{0,\text{Diósi}} \approx 2.929184\,R_{0,\text{Diósi}}$. In particular, the XENONnT 95% C.L. white-noise spontaneous-radiation limit $R_{0,\text{Diósi}} > 4.5\times 10^{-10}\text{ m}$ (`arXiv:2506.05507`) equals $R_0 > 1.318\times 10^{-9}\text{ m}$, which excludes Penrose's nuclear-spread scale $R_0 \approx 5\times 10^{-12}\text{ m}$ while leaving a 5.0-decade white-noise window $R_0 \in [1.318\times 10^{-9}\text{ m},\; 1.292\times 10^{-4}\text{ m}]$ compatible with the 246 μm single-layer square graphene plate 10 ms localization benchmark (`arXiv:2406.18494`).

Evaluating all four experimental channels—(1) keV–MeV spontaneous X-ray and gamma emission (XENONnT, Majorana Demonstrator, Gran Sasso Ge, with atomic charge correlations), (2) ultralow-temperature bulk heating of copper ($P/M < 10\text{ pW/kg}$, $T < 1\text{ mK}$), (3) force noise and mechanical damping of seven resonators (LISA Pathfinder, Advanced LIGO, AURIGA, ultracold multilayer cantilever, and three levitated optomechanical traps), and (4) macromolecular and atomic matter-wave interferometry (Fein et al. 25 kDa, Kovachy et al. $^{87}\text{Rb}$)—jointly with the 246 μm graphene 10 ms localization requirement yields the following exact verdicts:

| Model Extension | Jointly Allowed Region Non-Empty? | Extends Below White-Noise Radiation Limit ($R_0 < 1.318\times 10^{-9}\text{ m}$)? | Reaches Penrose Nuclear Spread ($R_0 \approx 5\times 10^{-12}\text{ m}$)? | Exact Jointly Allowed Region Summary (in `2406.18494` normalization) |
| :--- | :---: | :---: | :---: | :--- |
| **White-noise DP** ($t_c=0,\, T=\infty$) | **YES** | NO (by definition) | **NO** | $R_0 \in [1.318\times 10^{-9},\; 1.292\times 10^{-4}]\text{ m}$ (5.0 decades) |
| **(i) Colored DP** ($f(t)=\frac{1}{2t_c}e^{-|t|/t_c}$) | **YES** | **YES** (down to $1.55\times 10^{-13}\text{ m}$) | **YES** (11.0 decades in $t_c$) | $R_0 \in [1.55\times 10^{-13},\; 1.292\times 10^{-4}]\text{ m}$ (or $2.46\times 10^{-13}\text{ m}$ with Helou $4 m_a$); $t_c \le 1.517\times 10^{-2}\text{ s}$ on plateau; at $R_0 = 5\text{ pm}$, $t_c \in [1.54\times 10^{-13},\; 1.52\times 10^{-2}]\text{ s}$ ($E_c \in [4.34\times 10^{-14},\; 4.29\times 10^{-3}]\text{ eV}$) |
| **(ii-b) Linear-friction dissipative DP** (`2301.07661`, `2401.04665`) | **YES** | **NO** (strictly forbidden $\forall T_\beta > 0$) | **NO** (excluded by $> 7$ decades in rate) | $R_0 \in (1.318\times 10^{-9},\; 1.292\times 10^{-4}]\text{ m}$, $T_\beta > T_{\beta,\min}(R_0)$ set by XENONnT radiation (canonical: $233\text{ K}$ at $1.35\text{ nm}$ down to $2.07\times 10^{-6}\text{ K}$ at $129\,\mu\text{m}$; dipole-only: $0.64\text{ K}$ to $6.1\times 10^{-14}\text{ K}$; minimal QED: $1.1\times 10^8\text{ K}$ to $6.08\text{ K}$) |
| **(ii-a) Collisional BSB — Radial** (`1408.6460` Eq. 30) | **YES** | **NO** (excluded by Xe thermal / $p_F$ rad + nuclear flips) | **NO** (excluded by $\ge 69\times$ in `rad_ma`, $\ge 164\times$ + $1.9\times 10^5$ flips/t/yr in `rad_m0`) | Weak-dissipation branch only: $R_0 \in (1.318\times 10^{-9},\; 1.292\times 10^{-4}]\text{ m}$ at high $T$ |
| **(ii-a) Collisional BSB — Isotropic** (`1408.6460` Eq. 36, `1808.01143`, `2401.04665` Table I), **bath rest frame ($v_{\text{CM}}=0$)** | **YES** | **YES** (strong-dissipation $\chi\gg 1$ hyperbolic strip) | **YES** (via dressed re-smearing $R_0' = R_0(1+\chi) \in [26\text{ nm},\; 129\,\mu\text{m}]$) | Weak branch ($R_0 > 1.318\text{ nm}$, high $T$) **plus** $\chi\gg 1$ strip $R_0' = R_0(1+\chi) \in [2.60\times 10^{-8},\; 1.292\times 10^{-4}]\text{ m}$ (`iso_m0` canon: at $5\text{ pm}$, $T \in [9.38\times 10^{-5},\; 0.467]\text{ K}$; min-QED: $T \in [9.38\times 10^{-5},\; 3.50\times 10^{-3}]\text{ K}$; `iso_ma`: $T \in [7.81\times 10^{-6},\; 1.85\times 10^{-3}]\text{ K}$) |
| **(ii-a) Collisional BSB — Isotropic**, **CMB rest frame ($v_{\text{CMB}}=370\text{ km/s}$)** | **YES** | **NO** ($\chi\gg 1$ graphene rate suppressed by $e^{-U_{\text{CM}}^2} = 0$) | **NO** ($U_{\text{CM}} \ge 3.0\times 10^5$) | Weak-dissipation branch only: $R_0 \in (1.318\times 10^{-9},\; 1.292\times 10^{-4}]\text{ m}$, high $T$ |

All calculations, quadrature cross-checks, and assertions are reproduced deterministically by [verify_all.py](verify_all.py) (captured in [verification_output.txt](verification_output.txt)).

---

## 1. Master Equation and Exact Normalization Dictionary

### 1.1 The `arXiv:2406.18494` Convention vs. Diósi's Convention

In the Markovian white-noise Diósi–Penrose model under the normalization of Figurato et al. (`arXiv:2406.18494` Eqs. 1–4), Donadi et al. (`arXiv:2111.13490`), and the Majorana Demonstrator (`arXiv:2202.01343`), the density operator $\hat{\rho}(t)$ of an $N$-particle nonrelativistic system evolves according to
$$\frac{d\hat{\rho}}{dt} = -\frac{i}{\hbar}[\hat{H}, \hat{\rho}] + \mathcal{D}_{\text{DP}}[\hat{\rho}],$$
with
$$\mathcal{D}_{\text{DP}}[\hat{\rho}] = -\frac{4\pi G}{\hbar}\iint \frac{d^3r\,d^3r'}{|\mathbf{r}-\mathbf{r}'|}\,\big[\hat{\mu}_{R_0}(\mathbf{r}),\,[\hat{\mu}_{R_0}(\mathbf{r}'),\,\hat{\rho}]\big] = \frac{1}{\hbar^2}\int\frac{d^3k}{(2\pi)^3}\, D_{\mathbf{k}}^{\text{DP}}\!\left(\hat{\mu}_{\mathbf{k}}\hat{\rho}\hat{\mu}_{\mathbf{k}}^\dagger - \frac{1}{2}\{\hat{\mu}_{\mathbf{k}}^\dagger\hat{\mu}_{\mathbf{k}},\,\hat{\rho}\}\right), \tag{1.1}$$
where the Gaussian-smeared mass density is
$$\hat{\mu}_{R_0}(\mathbf{r}) = \frac{1}{(2\pi R_0^2)^{3/2}}\int d^3y\,\exp\!\left(-\frac{|\mathbf{r}-\mathbf{y}|^2}{2 R_0^2}\right)\hat{\mu}(\mathbf{y}), \qquad \hat{\mu}_{\mathbf{k}} = \sum_{j=1}^N m_j e^{i\mathbf{k}\cdot\hat{\mathbf{x}}_j}, \tag{1.2}$$
and the Fourier kernel in `2406.18494` normalization is
$$D_{\mathbf{k}}^{\text{DP}} = \frac{32\pi^2 \hbar G}{k^2}\,e^{-k^2 R_0^2} = 8\pi\,D_{\mathbf{k}}^{\text{Diósi}}, \qquad D_{\mathbf{k}}^{\text{Diósi}} = \frac{4\pi\hbar G}{k^2}\,e^{-k^2 R_0^2}. \tag{1.3}$$
Using $\int \frac{d^3k}{(2\pi)^3}\frac{4\pi}{k^2}e^{i\mathbf{k}\cdot(\mathbf{r}-\mathbf{r}')} = |\mathbf{r}-\mathbf{r}'|^{-1}$, Eq. (1.3) directly reproduces $-\frac{1}{2\hbar^2}\cdot 8\pi\hbar G = -\frac{4\pi G}{\hbar}$ in Eq. (1.1). For a spatial superposition of two narrow, rigidly displaced branches with smeared mass densities $\mu_1(\mathbf{r}), \mu_2(\mathbf{r})$ and $\delta\mu = \mu_1 - \mu_2$, Eq. (1.1) gives exact off-diagonal decay $\rho_{12}(t) = \rho_{12}(0) e^{-\Delta E\,t/\hbar}$ with
$$\Delta E = 4\pi G\iint \frac{\delta\mu(\mathbf{r})\,\delta\mu(\mathbf{r}')}{|\mathbf{r}-\mathbf{r}'|}\,d^3r\,d^3r' = 8\pi G\iint \frac{\mu(\mathbf{r})\big[\mu(\mathbf{r}') - \mu(\mathbf{r}'+\mathbf{d})\big]}{|\mathbf{r}-\mathbf{r}'|}\,d^3r\,d^3r', \tag{1.4}$$
which is exactly $8\pi = 25.132741\dots$ times Diósi's convention $\Delta E_{\text{Diósi}} = \frac{G}{2}\iint \delta\mu(\mathbf{r})\delta\mu(\mathbf{r}')/|\mathbf{r}-\mathbf{r}'|\,d^3r\,d^3r'$ (used in `1408.6460`, `1606.03637`, `1907.06046`, `2008.06245`, `2109.14980`, `2301.07661`, `2301.09920`, `2401.04665`, `2506.05507`, and `2608.07205`).

### 1.2 Exact Conversion Table Across Every Observable

Because multiplying the dissipator $\mathcal{D}_{\text{DP}}$ by $8\pi$ multiplies all linear-in-$G$ rates by $8\pi$ while leaving the Gaussian form factor $e^{-k^2 R_0^2}$ and dissipative parameters $\chi, x_\beta^2$ dependent on the same physical length $R_0$, every white-noise observable converts explicitly as follows:

| Observable | Diósi convention ($G/2$) | `arXiv:2406.18494` convention ($4\pi G$, used throughout) | Scaling of $R_0$ bound |
| :--- | :--- | :--- | :--- |
| Superposition energy $\Delta E$ | $\frac{G}{2}\iint \frac{\delta\mu\,\delta\mu'}{|\mathbf{r}-\mathbf{r}'|}$ | $4\pi G\iint \frac{\delta\mu\,\delta\mu'}{|\mathbf{r}-\mathbf{r}'|}$ | $8\pi\times$ faster collapse |
| Single-particle diffusion $\eta_{\text{1p}}$ | $\frac{G m^2}{6\sqrt{\pi}\hbar R_0^3}$ | $\frac{4\sqrt{\pi} G m^2}{3\hbar R_0^3}$ | $R_{0,\text{here}} = (8\pi)^{1/3} R_{0,\text{D}}$ |
| Homogeneous sphere $\eta_{\text{hom}}(M,R)$ | $\frac{G M^2}{\sqrt{\pi}\hbar R^3} I_{\text{sph}}(R/R_0)$ | $\frac{8\sqrt{\pi} G M^2}{\hbar R^3} I_{\text{sph}}(R/R_0)$ | $8\pi\times$ larger $\eta_{\text{hom}}$ |
| Single-particle heating $P/m$ | $\frac{G\hbar}{4\sqrt{\pi} R_0^3}$ | $\frac{2\sqrt{\pi} G\hbar}{R_0^3}$ | $R_{0,\text{here}} = (8\pi)^{1/3} R_{0,\text{D}}$ |
| Radiation rate $d\Gamma/dE$ (per atom) | $\frac{G e^2 S_{\text{atom}}(E,R_0)}{12\pi^{5/2}\varepsilon_0 c^3 R_0^3 E}$ | $\frac{2 G e^2 S_{\text{atom}}(E,R_0)}{3\pi^{3/2}\varepsilon_0 c^3 R_0^3 E}$ | $R_{0,\text{here}} = (8\pi)^{1/3} R_{0,\text{D}}$ |
| Damping rate $\Gamma_{\text{LF}}$ / $\tilde{\Gamma}_{\text{BSB}}$ | $\frac{\hbar^2 \eta_{\text{D}}}{2 M k_B T}\,[1\text{ or }(1+\chi)]$ | $\frac{\hbar^2 \eta_{\text{2406}}}{2 M k_B T}\,[1\text{ or }(1+\chi)]$ | $T_{\min,\text{here}} = 8\pi\,T_{\min,\text{D}}$ |

Here $(8\pi)^{1/3} = 2.929183775\dots$, so the XENONnT 95% C.L. limit $4.5\times 10^{-10}\text{ m}$ (`2506.05507`) converts to $R_0 > 1.3181\times 10^{-9}\text{ m}$ (quoted as $1.3\times 10^{-9}\text{ m}$ in PC-5054), and the Cu bulk-heating limit $4.63\times 10^{-12}\text{ m}$ (`2109.14980`) converts to $R_0 > 1.356\times 10^{-11}\text{ m}$—which already exceeds Penrose's $5\times 10^{-12}\text{ m}$ in the white-noise limit!

---

## 2. Exact Computation of the 246 μm Graphene Plate 10 ms Benchmark

Following Figurato et al. (`arXiv:2406.18494`), consider a single-layer square graphene plate of side length $L = 10^6 a_g = 245.951\,\mu\text{m} \approx 246\,\mu\text{m}$ (where $a_{\text{CC}} = 1.42\,\text{\AA}$ is the C–C bond length and $a_g = \sqrt{3}a_{\text{CC}} = 2.4595\,\text{\AA}$ is the honeycomb lattice constant), areal atom density $n_{2\text{D}} = 4/(3\sqrt{3}a_{\text{CC}}^2) = 3.8177\times 10^{19}\text{ m}^{-2}$, carbon mass $m_C = 12.011\,\text{Da}$, surface mass density $\sigma_{2\text{D}} = n_{2\text{D}} m_C = 7.6143\times 10^{-7}\text{ kg m}^{-2}$, total atom count $N_C = n_{2\text{D}} L^2 = 2.3094\times 10^{12}$, and total mass $M_{\text{gr}} = \sigma_{2\text{D}} L^2 = 4.6061\times 10^{-14}\text{ kg}$. Two narrow branches separated by $d = 4L$ must lose coherence ($-\ln|\rho_{12}(\tau_{\text{obs}})/\rho_{12}(0)| \ge 1$) within $\tau_{\text{obs}} = 10\text{ ms}$.

Decomposing the discrete 2D honeycomb lattice sum into its continuum ($\mathbf{G} = 0$) plate integral plus exact reciprocal-lattice ($\mathbf{G} \neq 0$) discreteness correction via 2D Poisson summation yields
$$\Delta E_{\text{gr}}(R_0) = 8\pi G \sigma_{2\text{D}}^2 L^3 \big[I_{\text{self}}(\alpha) - I_{\text{cross}}(\alpha; 4)\big] + \Delta E_{\text{disc}}(R_0), \qquad \alpha \equiv \frac{L}{2 R_0}, \tag{2.1}$$
where the self-energy and cross-energy dimensionless integrals are
$$I_{\text{self}}(\alpha) = \iint_{[0,1]^2\times [0,1]^2}\frac{\mathrm{erf}(\alpha|\mathbf{u}-\mathbf{v}|)}{|\mathbf{u}-\mathbf{v}|}\,d^2u\,d^2v = 8\int_0^{\pi/4} d\theta \int_0^{\sec\theta} dr\,(1-r\cos\theta)(1-r\sin\theta)\,\mathrm{erf}(\alpha r), \tag{2.2}$$
$$I_{\text{cross}}(\alpha; 4) = \int_{-1}^1 dx\,(1-|x|)\int_{-1}^1 dy\,(1-|y|)\,\frac{\mathrm{erf}(\alpha r_{12})}{r_{12}}, \qquad r_{12} = \begin{cases}\sqrt{(x+4)^2+y^2} & \text{(in-plane)},\\ \sqrt{x^2+y^2+16} & \text{(out-of-plane)},\end{cases} \tag{2.3}$$
and the exact honeycomb reciprocal-lattice discreteness term (using $\int\frac{dk_z}{2\pi}\frac{4\pi}{q^2+k_z^2}e^{-(q^2+k_z^2)R_0^2} = \frac{2\pi}{q}\mathrm{erfc}(q R_0)$) is
$$\Delta E_{\text{disc}}(R_0) = 8\pi G \sigma_{2\text{D}}^2 L^2 \sum_{\mathbf{G}\neq 0}\cos^2\!\left(\frac{\pi(h+k)}{3}\right)\frac{2\pi}{|\mathbf{G}|}\mathrm{erfc}(|\mathbf{G}| R_0) \xrightarrow{R_0 \ll a_g} \frac{8\sqrt{\pi} G N_C m_C^2}{R_0}. \tag{2.4}$$

Evaluating the radial antiderivatives in Eq. (2.2) analytically and integrating over $\theta$ gives machine-precision agreement with the closed-form unit-square self-energy limit ($\alpha \to \infty$):
$$I_{\text{unit}} = \frac{4}{3}\big(1 - \sqrt{2} + 3\operatorname{arcsinh}(1)\big) = 2.973209598247\dots \quad (\text{quadrature rel. err. } 1.19\times 10^{-15}),$$
and exact leading finite-$\alpha$ asymptote $I_{\text{self}}(\alpha) = I_{\text{unit}} - 2\sqrt{\pi}/\alpha + O(\alpha^{-2})$ (verified to $< 10^{-5}$ at $\alpha = 10^6$). Across the entire continuum plateau $10^{-13}\text{ m} \ll R_0 \ll L$:
- $I_{\text{cross}}(\infty; 4) = 0.25131$ (in-plane) or $0.24742$ (out-of-plane), giving $\Delta E_{\text{plat}} = 3.938\times 10^{-32}\text{ J}$ and **$\tau_{\text{plat}} = \hbar/\Delta E_{\text{plat}} = 2.6777\text{ ms} < 10\text{ ms}$** (out-of-plane: $2.6739\text{ ms}$).
- Solving $\hbar / \Delta E_{\text{gr}}(R_0) = 10\text{ ms}$ yields the exact white-noise upper bound:
  $$R_0^{\max} = 1.2922 \times 10^{-4}\text{ m} \quad (\text{in-plane};\; 1.2983\times 10^{-4}\text{ m}\text{ out-of-plane}), \tag{2.5}$$
  reproducing Figurato et al.'s $\sim 10^{-4}\text{ m}$ (`arXiv:2406.18494` Fig. 1).

---

## 3. Unified Experimental Observables in White-Noise DP

Before turning on noise color ($t_c$) or dissipation ($T$), we summarize the four white-noise experimental baselines (all verified in [verify_all.py](verify_all.py)):

1. **keV–MeV Spontaneous X-Ray and Gamma Radiation**:
   In `2406.18494` normalization, the atomic emission rate per unit photon energy $E = \hbar\omega$ is (`2111.13490`, `2301.09920`, `2506.05507`, `2608.07205`):
   $$\left.\frac{d\Gamma}{dE}\right|_{\text{white}} = \frac{2 G e^2}{3\pi^{3/2}\varepsilon_0 c^3 R_0^3 E}\,S_{\text{atom}}(E, R_0), \qquad S_{\text{atom}}(E, R_0) = \sum_{i,j} \frac{q_i q_j}{e^2}\,\frac{\sin(k r_{ij})}{k r_{ij}}\,e^{-r_{ij}^2/(4 R_0^2)}, \tag{3.1}$$
   where $k = E/(\hbar c)$. Using the GPAW DFT orbital radii of xenon from XENONnT (`2506.05507` Supplemental Table S1, $\alpha=1.25, \beta=1.04$), the 95% C.L. limit $R_0 > 1.3181\times 10^{-9}\text{ m}$ corresponds to an integrated signal ceiling of $367.93\text{ events/(t}\cdot\text{yr)}$ in 1–140 keV ($138.53\text{ events/(t}\cdot\text{yr)}$ in 1–30 keV; spherical-shell pair averaging gives $287.01$ and $82.46\text{ events/(t}\cdot\text{yr)}$). As cross-checks, the Majorana Demonstrator (`2202.01343`, PRL 130, 239902 Erratum, Ge, 19–100 keV) sets $R_0 > 2.54\times 10^{-10}\text{ m}$ and Gran Sasso (`2111.13490`, Ge, 1.0–3.8 MeV) sets $R_0 > 5.44\times 10^{-11}\text{ m}$. Notice that atomic cancellation ($S_{\text{atom}} \ll Z^2$ at 1–10 keV for $R_0 \sim 1\text{ nm}$) turns **off** as $R_0$ drops below the inner-shell orbital radii ($\sim 10^{-11}\text{ m}$), where $e^{-r_{ij}^2/(4 R_0^2)} \to 0$ and $S_{\text{atom}} \to Z^2 + Z$.

2. **Bulk Heating of Cold Solids**:
   In white-noise DP, the specific heating power of any nonrelativistic solid or gas is universal (`1404.6644`, `2109.14980`):
   $$\left.\frac{P}{M}\right|_{\text{white}} = \frac{2\sqrt{\pi}\,G\hbar}{R_0^3}. \tag{3.2}$$
   The ultralow-temperature copper nuclear demagnetization cryostat bound $P/M < 10\text{ pW/kg}$ at $T_{\text{Cu}} < 1\text{ mK}$ (`2109.14980`) gives $R_0 > 1.3563\times 10^{-11}\text{ m}$ ($4.63\times 10^{-12}\text{ m}$ in Diósi convention).

3. **Force Noise and Damping of Mechanical Oscillators**:
   For a spherical/compact rigid test mass of mass $M$, radius $R$, atomic mass $m_a$, and number density $n_a = \rho/m_a$ (Debye wavevector $q_D = (6\pi^2 n_a)^{1/3}$), partitioning momentum space at the Brillouin-zone boundary smoothly interpolates between the homogeneous-body (`1907.06046`, `2008.06245`, `2401.04665`) and atomic-granular limits:
   $$\eta_{\text{DP}}(R_{\text{eff}}) = \frac{8\sqrt{\pi} G M^2}{\hbar R^3}\,I_{\text{sph}}\!\left(\frac{R}{R_{\text{eff}}}\right) + \frac{4\sqrt{\pi} G M m_a}{3\hbar R_{\text{eff}}^3}\left[\mathrm{erfc}(q_D R_{\text{eff}}) + \frac{2}{\sqrt{\pi}}q_D R_{\text{eff}}\,e^{-q_D^2 R_{\text{eff}}^2}\right], \tag{3.3}$$
   where $I_{\text{sph}}(y) = \sqrt{\pi}\,\mathrm{erf}(y) + (e^{-y^2}-3)/y + 2(1-e^{-y^2})/y^3$ (evaluated via its exact power series $\sum_{k=1}^{13}\frac{(-1)^{k+1}\cdot 3}{(k-1)!(2k+1)(k+1)(k+2)}y^{2k+1}$ for $y < 0.2$ to eliminate floating-point cancellation). The one-sided white-noise force PSD per test mass is $S_{FF}^{\text{white}} = 2\hbar^2 \eta_{\text{DP}}(R_0)$. From Armano et al. (PRL 120, 061101, 2018), LISA Pathfinder's relative acceleration noise $\sqrt{S_a} = 1.74\text{ fm s}^{-2}/\sqrt{\text{Hz}}$ above $2\text{ mHz}$ ($M = 1.928\text{ kg}$, AuPt $m_a = 196.46\,\text{Da}$) sets the strongest mechanical white-noise limit:
   $$R_0 > 1.5493\times 10^{-13}\text{ m} \quad (\text{exact atomic mass } m_a), \qquad R_0 > 2.4593\times 10^{-13}\text{ m} \quad (\text{Helou et al. } 4 m_a\text{ fcc cell}). \tag{3.4}$$
   All other mechanical force-noise sensors—Advanced LIGO ($1.70\times 10^{-14}\text{ m}$ at $32\text{ Hz}$), Vinante 2020 multilayer cantilever ($1.04\times 10^{-14}\text{ m}$ at $3.53\text{ kHz}$), AURIGA ($2.88\times 10^{-15}\text{ m}$ at $931\text{ Hz}$), and Dania 2024 levitated nanosphere ($2.28\times 10^{-15}\text{ m}$ at $1.28\text{ kHz}$)—lie deeper below $1.55\times 10^{-13}\text{ m}$.

4. **Matter-Wave Interferometry**:
   In Fein et al. (Nature Physics 15, 1242, 2019; $M = 25\text{ kDa}$, $R_{\text{mol}} \approx 2.5\text{ nm}$, grating period $d = 266\text{ nm}$, flight time $t \approx 8\text{ ms}$, velocity $v \approx 250\text{ m/s}$), the white-noise DP decoherence exponent at $R_0 = 5\text{ pm}$ is $\Gamma t = 4.95\times 10^{-14}$ (visibility loss $< 10^{-13} \ll 0.1$). Kovachy et al. (Nature 528, 530, 2015; $^{87}\text{Rb}$, $t = 2\text{ s}$) gives $\Gamma t = 7.5\times 10^{-14}$ at $R_0 = 5\text{ pm}$.

---

## 4. Extension (i): Colored DP Model

### 4.1 Model Definition and Time-Correlation Normalization

Replace the temporal $\delta(t-t')$ of white-noise DP by an exponential correlation function normalized so that $\int_{-\infty}^{\infty} f(t)\,dt = 1$ (recovering white-noise DP identically as $t_c \to 0$):
$$f(t) = \frac{1}{2 t_c} e^{-|t|/t_c}, \qquad \tilde{f}(\omega) = \int_{-\infty}^\infty dt\,e^{i\omega t} f(t) = \frac{1}{1 + \omega^2 t_c^2} = \frac{E_c^2}{E_c^2 + E^2}, \qquad E_c \equiv \frac{\hbar}{t_c}. \tag{4.1}$$

### 4.2 All Four Experimental Observables + Graphene Benchmark in Colored DP

1. **Spontaneous keV–MeV Radiation (`2301.09920`, `2608.07205`)**:
   By Eq. (27)–(29) of `arXiv:2608.07205`, the colored spontaneous emission rate is
   $$\left.\frac{d\Gamma}{dE}\right|_{\text{colored}} = \left.\frac{d\Gamma}{dE}\right|_{\text{white}} \cdot \frac{1}{1 + (E t_c / \hbar)^2}. \tag{4.2}$$
   Because $S_{\text{atom}}(E, R_0)$ increases from $\sim 0.01 Z^2$ (at $R_0 = 1.3\text{ nm}, E = 1\text{ keV}$) to $\sim 0.83 Z^2$ (at $R_0 = 5\text{ pm}, E = 1\text{ keV}$) as atomic screening turns off, the XENONnT 1–140 keV (and 1–30 keV) bound must be solved numerically by requiring $\int_{E_1}^{E_2} (d\Gamma/dE)_{\text{colored}}\,dE \le \Gamma_{\text{ref}}^{\text{95\% CL}}$. For $R_0 = 5\text{ pm}$, XENONnT requires $t_c \ge 1.203\times 10^{-15}\text{ s}$ ($E_c \le 0.547\text{ eV}$; 1–30 keV sub-band: $t_c \ge 1.960\times 10^{-15}\text{ s}$; spherical-shell averaging: $1.254\times 10^{-15}\text{ s}$), strictly tighter than Majorana Ge ($t_c \ge 6.76\times 10^{-18}\text{ s}$) and Gran Sasso Ge everywhere.

2. **Bulk Heating of Cold Copper (`1801.06857`, `1801.03636`, `2109.14980`)**:
   A naive continuum acoustic dispersion $\omega_L(k) = v_L k$ fails for $R_0 \lesssim a_{\text{Cu}}$ because crystal phonons are bounded by the Brillouin-zone Debye frequency $\omega_D = k_B\Theta_D/\hbar = 4.491\times 10^{13}\text{ rad/s}$ ($\Theta_D = 343\text{ K}$, $q_D = 1.713\times 10^{10}\text{ m}^{-1}$, $v_D = \omega_D/q_D = 2622\text{ m/s}$). Partitioning wavevectors at the Debye sphere $q_D$ separates long-wavelength 1st-BZ acoustic modes ($|\mathbf{k}| < q_D$, $\omega = v_D k$) from Umklapp modes ($|\mathbf{k}| > q_D$, folded across the 1st BZ with Debye density of states $g(\omega) = 3\omega^2/\omega_D^3$):
   $$\left.\frac{P}{M}\right|_{\text{colored}}^{\text{Cu}} = \frac{2\sqrt{\pi}\,G\hbar}{R_0^3}\left[\frac{4}{\sqrt{\pi}}\int_0^{q_D R_0} \frac{u^2 e^{-u^2}\,du}{1 + (v_D t_c u / R_0)^2} + \left(\mathrm{erfc}(q_D R_0) + \frac{2}{\sqrt{\pi}}q_D R_0\,e^{-q_D^2 R_0^2}\right)\Psi_{\text{Debye}}(\omega_D t_c)\right], \tag{4.3}$$
   where the exact Debye-averaged Lorentzian factor is
   $$\Psi_{\text{Debye}}(x) = 3\int_0^1 \frac{s^2\,ds}{1 + x^2 s^2} = \frac{3}{x^2}\!\left(1 - \frac{\arctan x}{x}\right) \xrightarrow{x \gg 1} \frac{3}{x^2}. \tag{4.4}$$
   For $R_0 < 1.356\times 10^{-11}\text{ m}$, copper heating dominates XENONnT by two orders of magnitude in $t_c$: at $R_0 = 5\text{ pm}$, $P_{\text{white}}/M = 199.6\text{ pW/kg}$, requiring **$t_c \ge 1.535\times 10^{-13}\text{ s}$** ($E_c \le 4.29\text{ meV}$). As a phonon-model sensitivity check, an Einstein solid at $\omega_E = \frac{3}{4}\omega_D$ gives $t_c \ge 1.293\times 10^{-13}\text{ s}$ (only a 16% shift).

3. **Mechanical Oscillators (`1606.03637`, `1606.04581`, `1805.10100`)**:
   In colored DP with Lorentzian spectrum, the force-noise PSD at oscillator frequency $\omega_0$ is $S_{FF}^{\text{colored}}(\omega_0) = S_{FF}^{\text{white}} / (1 + \omega_0^2 t_c^2)$. Crucially, as shown below, the 10 ms graphene benchmark enforces $t_c \le 1.517\times 10^{-2}\text{ s}$ ($\Omega_c = 1/t_c \ge 65.9\text{ rad/s}$). Because LISA Pathfinder operates at $f_{\text{LPF}} \approx 2\text{ mHz}$ ($\omega_{\text{LPF}} = 1.26\times 10^{-2}\text{ rad/s}$), we have $\omega_{\text{LPF}} t_c \le 1.9\times 10^{-4}$ everywhere inside the localizing region, so $(1 + \omega_{\text{LPF}}^2 t_c^2)^{-1} \ge 0.99999996$! **LISA Pathfinder is completely unsuppressed across the entire localizing colored-DP parameter space**, imposing a rigid vertical wall at $R_0 > 1.549\times 10^{-13}\text{ m}$ (exact $m_a$; or $2.459\times 10^{-13}\text{ m}$ with Helou's $4 m_a$). Higher-frequency resonators (LIGO, AURIGA, cantilever, Dania) are both intrinsically weaker and further suppressed when $t_c \gtrsim \omega_0^{-1}$.

4. **Matter-Wave Interferometry**:
   In colored DP, the decoherence exponent $\frac{\Delta E}{\hbar} g(t; t_c) \le \frac{\Delta E}{\hbar} t$ is strictly smaller than in white noise ($< 5\times 10^{-14}$ for Fein 2019 at $R_0 = 5\text{ pm}$), placing no constraint.

5. **246 μm Graphene 10 ms Benchmark (`2406.18494` Eqs. 14–15)**:
   Integrating the non-Markovian second-order cumulant with $f(t-s) = \frac{1}{2t_c}e^{-|t-s|/t_c}$ gives exact coherence decay $-\ln|\rho_{12}(\tau_{\text{obs}})/\rho_{12}(0)| = \frac{\Delta E_{\text{gr}}(R_0)}{\hbar}\,g(\tau_{\text{obs}}; t_c)$ with
   $$g(t; t_c) = 2\int_0^t ds_1\int_0^{s_1} ds_2\,f(s_1-s_2) = t\left[1 - \frac{t_c}{t}\!\left(1 - e^{-t/t_c}\right)\right] = \begin{cases} t & (t_c \ll t), \\ \frac{t^2}{2 t_c} & (t_c \gg t). \end{cases} \tag{4.5}$$
   Requiring $\frac{\Delta E_{\text{gr}}(R_0)}{\hbar} g(10\text{ ms}; t_c) \ge 1$ yields the sharp plateau ceiling
   $$t_c^{\max}(R_0) = 1.517\times 10^{-2}\text{ s} \quad (\Omega_c^{\min} = 65.9\text{ rad/s},\; E_c^{\min} = 4.34\times 10^{-14}\text{ eV}) \qquad (R_0 \lesssim 10^{-6}\text{ m}), \tag{4.6}$$
   decreasing smoothly to $t_c^{\max} \to 0$ at $R_0 = 1.2922\times 10^{-4}\text{ m}$.

### 4.3 Jointly Allowed Region and Verdict for Colored DP

| $R_0$ [m] | $t_{c,\min}$ (XENONnT 1–140 keV) [s] | $t_{c,\min}$ (Majorana Ge) [s] | $t_{c,\min}$ (Cu Debye) [s] | $t_{c,\max}$ (Graphene 10 ms) [s] | LPF Allowed? | Jointly Allowed $t_c$ Window |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1.50\times 10^{-13}$ | $2.54\times 10^{-13}$ | $1.30\times 10^{-15}$ | $3.32\times 10^{-11}$ | $1.52\times 10^{-2}$ | NO | Empty (LPF wall) |
| $1.55\times 10^{-13}$ | $2.42\times 10^{-13}$ | $1.24\times 10^{-15}$ | $3.16\times 10^{-11}$ | $1.52\times 10^{-2}$ | YES | $[3.16\times 10^{-11},\; 1.52\times 10^{-2}]\text{ s}$ |
| $1.00\times 10^{-12}$ | $1.48\times 10^{-14}$ | $7.56\times 10^{-17}$ | $1.91\times 10^{-12}$ | $1.52\times 10^{-2}$ | YES | $[1.91\times 10^{-12},\; 1.52\times 10^{-2}]\text{ s}$ |
| **$5.00\times 10^{-12}$ (Penrose)** | **$1.20\times 10^{-15}$** | **$6.76\times 10^{-18}$** | **$1.54\times 10^{-13}$** | **$1.52\times 10^{-2}$** | **YES** | **$[1.54\times 10^{-13},\; 1.52\times 10^{-2}]\text{ s}$** |
| $1.35\times 10^{-11}$ | $2.10\times 10^{-16}$ | $1.52\times 10^{-18}$ | $3.42\times 10^{-15}$ | $1.52\times 10^{-2}$ | YES | $[3.42\times 10^{-15},\; 1.52\times 10^{-2}]\text{ s}$ |
| $1.00\times 10^{-10}$ | $4.16\times 10^{-18}$ | $7.15\times 10^{-20}$ | $0$ | $1.52\times 10^{-2}$ | YES | $[4.16\times 10^{-18},\; 1.52\times 10^{-2}]\text{ s}$ |
| $1.318\times 10^{-9}$ | $0$ | $0$ | $0$ | $1.52\times 10^{-2}$ | YES | $[0,\; 1.52\times 10^{-2}]\text{ s}$ |
| $1.00\times 10^{-4}$ | $0$ | $0$ | $0$ | $2.37\times 10^{-3}$ | YES | $[0,\; 2.37\times 10^{-3}]\text{ s}$ |
| $1.292\times 10^{-4}$ | $0$ | $0$ | $0$ | $0$ | YES | Single point $t_c = 0$ |

**Verdict (i — Colored DP):** Jointly allowed region is **NON-EMPTY (YES)**, **EXTENDS BELOW $1.318\times 10^{-9}\text{ m}$ (YES, down to $1.55\times 10^{-13}\text{ m}$)**, and **REACHES PENROSE'S $5\times 10^{-12}\text{ m}$ (YES, spanning 11.0 orders of magnitude in $t_c$)**.

---

## 5. General Master Formula for Spontaneous Radiation in Markovian Dissipative DP

Both dissipative DP models are Markovian Lindblad semigroups with translation-covariant jump operators $\hat{M}_{\mathbf{Q}} = e^{\frac{i}{\hbar}\mathbf{Q}\cdot\hat{\mathbf{r}}} g(\mathbf{Q}, \hat{\mathbf{p}})$ acting on each constituent of charge $q$ and mass $m$. To compute keV–MeV spontaneous radiation without uncontrolled classical-friction heuristics, we apply the exact Heisenberg perturbation derivation of Donadi et al. (`2111.13490` SI) to the total QED Hamiltonian $\hat{H} = \frac{(\hat{\mathbf{p}}-q\hat{\mathbf{A}}(\hat{\mathbf{r}}))^2}{2m} + V(\hat{\mathbf{r}}) + \sum_{\mathbf{k}\nu}\hbar\omega_k a_{\mathbf{k}\nu}^\dagger a_{\mathbf{k}\nu}$.

Let $|\Psi_0\rangle = |g, 0_\gamma\rangle - \frac{q}{\hbar\omega_k}\hat{H}_1|g, 0_\gamma\rangle + O(q^2)$ be the dressed stationary initial state ($\hat{H}_1 = -\frac{1}{m}\hat{\mathbf{p}}\cdot\hat{\mathbf{A}}(\hat{\mathbf{r}})$) and define the dressed photon annihilation operator
$$\tilde{a}_{\mathbf{k}\nu} = a_{\mathbf{k}\nu} + \frac{q}{\hbar\omega_k}[a_{\mathbf{k}\nu}, \hat{H}_1] = a_{\mathbf{k}\nu} - \frac{q\alpha_k}{m\hbar\omega_k} e^{-i\mathbf{k}\cdot\hat{\mathbf{r}}}(\boldsymbol{\epsilon}_{\mathbf{k}\nu}\cdot\hat{\mathbf{p}}), \qquad \alpha_k = \sqrt{\frac{\hbar}{2\varepsilon_0\omega_k(2\pi)^3}}, \tag{5.1}$$
so that $\tilde{a}_{\mathbf{k}\nu}|\Psi_0\rangle = O(q^2)$. Because $\langle\Psi_0|[\hat{H}, \tilde{a}^\dagger\tilde{a}]|\Psi_0\rangle = 0$ identically (including the diamagnetic $\frac{q^2}{2m}\hat{\mathbf{A}}^2$ term!) and the anticommutator $-\frac{1}{2}\langle\Psi_0|\{\hat{M}^\dagger\hat{M}, \tilde{a}^\dagger\tilde{a}\}|\Psi_0\rangle = O(q^4)$, the exact $O(q^2)$ photon emission rate into $(\mathbf{k},\nu)$ for ANY Markovian dissipator $\hat{M}_{\mathbf{Q}} = \hat{M}_{\mathbf{Q}}^{(0)} + q\hat{M}_{\mathbf{Q}}^{(1)} + O(q^2)$ is the manifestly positive-semidefinite Lindblad carré-du-champ identity:
$$\frac{d\Gamma}{dE} = \frac{k^2}{\hbar c}\sum_{\nu=1}^2 \int d\Omega_k \int d^3Q\,\left\langle \left|\, q[a_{\mathbf{k}\nu},\,\hat{M}_{\mathbf{Q}}^{(1)}] + \frac{q}{\hbar\omega_k}\big[[a_{\mathbf{k}\nu},\hat{H}_1],\,\hat{M}_{\mathbf{Q}}^{(0)}\big] \,\right|^2 \right\rangle \ge 0. \tag{5.2}$$

Evaluating the exact Weyl commutator $\big[e^{-i\mathbf{k}\cdot\hat{\mathbf{r}}}(\boldsymbol{\epsilon}\cdot\hat{\mathbf{p}}),\, e^{\frac{i}{\hbar}\mathbf{Q}\cdot\hat{\mathbf{r}}} g(\mathbf{Q},\hat{\mathbf{p}})\big]$ in Coulomb gauge ($\boldsymbol{\epsilon}\cdot\mathbf{k} = 0$) gives the canonical (non-minimally coupled, $\hat{M}_{\mathbf{Q}}^{(1)}=0$) radiation multiplier relative to white-noise DP:
$$M_{\text{rad}}^{\text{canon}}(\mathbf{p}; E) = \frac{R_0^3}{4\sqrt{\pi} G m^2\hbar}\cdot \frac{3}{8\pi}\sum_{\nu=1}^2\int d\Omega_k\int d^3Q\,\Big|(\boldsymbol{\epsilon}_{\mathbf{k}\nu}\cdot\mathbf{Q})\,g(\mathbf{Q},\mathbf{p}) + (\boldsymbol{\epsilon}_{\mathbf{k}\nu}\cdot\mathbf{p})\big[g(\mathbf{Q},\mathbf{p}) - g(\mathbf{Q},\mathbf{p}-\hbar\mathbf{k})\big]\Big|^2. \tag{5.3}$$
Restoring $U(1)$ electromagnetic gauge covariance via minimal coupling $\hat{\mathbf{p}} \to \hat{\boldsymbol{\pi}} = \hat{\mathbf{p}} - q\hat{\mathbf{A}}(\hat{\mathbf{r}})$ inside $g(\mathbf{Q},\hat{\boldsymbol{\pi}})$ adds the direct term $q[a_{\mathbf{k}\nu}, \hat{M}_{\mathbf{Q}}^{(1)}]$ inside the modulus squared of Eq. (5.2). We compute **both** prescriptions explicitly below.

---

## 6. Extension (ii-b): Linear-Friction Dissipative DP (LF-dDP)

### 6.1 Model Definition (`2301.07661`, `2401.04665`)

In `2406.18494` normalization, the linear-friction dissipative DP master equation replaces $\hat{\mu}_{\mathbf{k}}$ in Eq. (1.1) with $\hat{L}_{\mathbf{k}} = \hat{\mu}_{\mathbf{k}} + \frac{\hbar\beta}{4}\mathbf{k}\cdot\hat{\mathbf{J}}_{\mathbf{k}}$ ($\beta = (k_B T_\beta)^{-1}$), leaving $D_{\mathbf{k}}^{\text{DP}} = \frac{32\pi^2\hbar G}{k^2}e^{-k^2 R_0^2}$ **unchanged**. For a single particle (or rigid nucleus of mass $m_a$), the jump amplitude for momentum transfer $\mathbf{p}\to\mathbf{p}+\mathbf{Q}$ is (`2301.07661` Eqs. 20–25):
$$g_{\text{LF}}(\mathbf{Q},\mathbf{p}) = \frac{2 m_a \sqrt{G}}{\sqrt{\pi}\hbar Q}\,e^{-\frac{Q^2 R_0^2}{2\hbar^2}}\left(1 - \frac{\beta Q^2}{8 m_a} - \frac{\beta \mathbf{Q}\cdot\mathbf{p}}{4 m_a}\right). \tag{6.1}$$

### 6.2 Exact No-Go Theorem for Spontaneous Radiation in LF-dDP

Substituting Eq. (6.1) into Eq. (5.3), odd powers of $\mathbf{Q}$ vanish and the cross term proportional to $\boldsymbol{\epsilon}\cdot\mathbf{k}$ vanishes identically in Coulomb gauge. Defining $x_\beta^2 \equiv \frac{\hbar^2}{2 m_a R_0^2 k_B T_\beta}$ and $\langle p^2\rangle = 3 m_a k_B T_{\text{kin}}$, the exact nuclear radiation multiplier is (verified against direct 3D Gauss–Legendre quadrature of Eq. (5.3) to relative error $< 2.1\times 10^{-15}$):
$$M_{\text{rad}}^{\text{LF,canon}}(R_0, T_\beta, E) = \underbrace{1 - \frac{3}{4} x_\beta^2 + \frac{15}{64} x_\beta^4}_{\ge\, 2/5\ \forall\, x_\beta} + \underbrace{\frac{3}{16} x_\beta^2 \frac{T_{\text{kin}}}{T_\beta}}_{\ge\, 0} + \underbrace{\frac{E^2}{16 m_a c^2 k_B T_\beta}\frac{T_{\text{kin}}}{T_\beta}}_{\ge\, 0}. \tag{6.2}$$
Under $U(1)$ minimal coupling $\hat{\mathbf{p}} \to \hat{\mathbf{p}} - q\hat{\mathbf{A}}$, Term B of Eq. (5.2) replaces the leading $1$ by $a_0 \equiv 1 - \frac{E}{4 k_B T_\beta}$:
$$M_{\text{rad}}^{\text{LF,min}}(R_0, T_\beta, E) = a_0^2 - \frac{3}{4} a_0 x_\beta^2 + \frac{15}{64} x_\beta^4 + \frac{3}{16} x_\beta^2 \frac{T_{\text{kin}}}{T_\beta} + \frac{E^2}{16 m_a c^2 k_B T_\beta}\frac{T_{\text{kin}}}{T_\beta}. \tag{6.3}$$

**Theorem (LF-dDP Radiation No-Go):** *For every $T_\beta > 0$ and every electromagnetic coupling prescription (dipole-only without recoil, canonical with recoil, or minimally coupled), LF-dDP cannot reduce the spontaneous X-ray emission rate of liquid Xe ($T_{\text{kin}} = 165\text{ K}$) below its white-noise value:*
1. Even at unphysical $T_{\text{kin}} = 0$, $1 - \frac{3}{4}x_\beta^2 + \frac{15}{64}x_\beta^4 = \frac{2}{5} + \frac{15}{64}(x_\beta^2 - \frac{8}{5})^2 \ge \frac{2}{5}$ globally.
2. For real Xe nuclei ($T_{\text{Xe}} = 165\text{ K}$) at $R_0 = 1.318\text{ nm}$, writing $y = x_\beta^2$ gives $T_{\text{Xe}}/T_\beta = y/y_{\text{Xe}}$ with $y_{\text{Xe}} = \frac{\hbar^2}{2 m_{\text{Xe}} R_0^2 k_B T_{\text{Xe}}} = 6.46\times 10^{-6}$, so the positive $\frac{3}{16 y_{\text{Xe}}} y^2 \approx 2.9\times 10^4 y^2$ term overwhelms $-\frac{3}{4}y$ and yields
   $$\inf_{T_\beta > 0} M_{\text{rad}}^{\text{LF,dip}}(1.318\text{ nm}, T_\beta) = 0.99999517, \qquad \inf_{T_\beta > 0} M_{\text{rad}}^{\text{LF,canon}}(1.318\text{ nm}, T_\beta) = 1.00000000.$$
3. Consequently, **LF-dDP strictly requires $R_0 > 1.318\times 10^{-9}\text{ m}$ for all $T_\beta > 0$** and **never approaches Penrose's $R_0 = 5\times 10^{-12}\text{ m}$** (excluded by $> 1.8\times 10^7$ in rate).
4. Moreover, because $M_{\text{rad}}^{\text{LF}} \propto T_\beta^{-2}$ at small $T_\beta$, XENONnT spontaneous radiation imposes a **new lower bound on $T_\beta$ across the entire allowed $R_0$ range** that dramatically exceeds levitated optomechanics (`2401.04665`) in the canonical and minimally coupled prescriptions!

### 6.3 Cold Solid Heating, Negative-Damping Instability, Mechanical Oscillators, Interferometry, and Graphene in LF-dDP

- **Cold Cu Heating and Negative-Damping Instability**: In LF-dDP, the single-particle energy dissipation rate is (`2301.07661` Eq. 31, in `2406.18494` conv) $\Gamma_{\text{1p}}^{\text{LF}} = \frac{4\sqrt{\pi} G\hbar m_a}{3 k_B T_\beta R_0^3}(1 - \frac{9}{16}x_\beta^2)$, which turns **negative** (runaway heating!) for $x_\beta^2 > 16/9$, i.e. $T_\beta < T_{\text{inst}} = \frac{9\hbar^2}{32 m_a R_0^2 k_B}$ ($1.24\text{ mK}$ for Cu at $1.32\text{ nm}$). Even for $R_0 > 1.32\text{ nm}$ in the linearized ground-state phonon regime, each acoustic mode has $\langle 0|\mathcal{L}_{\text{LF}}^\dagger(\hat{H}_{\mathbf{q}})|0\rangle = \frac{\hbar^2\eta_{\mathbf{q}}}{2}(1 - \frac{\hbar\omega_{\mathbf{q}}}{4 k_B T_\beta})^2 \ge 0$, which excludes $T_\beta < 4.8\text{ mK}$ at $1.32\text{ nm}$ down to $3.1\times 10^{-15}\text{ K}$ at $10^{-4}\text{ m}$.
- **Mechanical Damping and Force Noise (`2401.04665` Eqs. 13, 20–21)**: With $\Gamma_{\text{LF}} = \frac{\hbar^2 \eta_{\text{DP}}(R_0)}{2 M k_B T_\beta}$ and $S_{FF}^{\text{LF}}(\omega) = 2\hbar^2\eta_{\text{DP}}(R_0)\big[1 + (\frac{\hbar}{4 k_B T_\beta})^2(\omega^2 + (\gamma_m + \Gamma_{\text{LF}}/2)^2)\big]$, Dania 2024 ($\gamma_{\text{exp}} = 2\pi\times 69\text{ nHz}$) excludes $T_\beta < 1.37\times 10^{-10}\text{ K}$ for $R_0 \lesssim 10^{-8}\text{ m}$ (reproducing `2401.04665`'s $4\times 10^{-12}\text{ K}$ in Diósi conv up to the exact $8\pi$ factor!), Vinante 2020 micromagnet excludes $T_\beta < 3.51\times 10^{-12}\text{ K}$ up to $R_0 \sim 10^{-5}\text{ m}$, and AURIGA force noise excludes $T_\beta < 2.82\times 10^{-15}\text{ K}$ up to $R_0 = 1.29\times 10^{-4}\text{ m}$.
- **Matter-Wave Interferometry (Fein 2019 Velocity-Enhanced Decoherence)**: For a rigid molecule moving longitudinally at $v = 250\text{ m/s}$ perpendicular to the grating separation $\mathbf{d}$, the current-divergence term $\frac{\hbar\beta}{4}\mathbf{k}\cdot\hat{\mathbf{J}}_{\mathbf{k}}$ adds $\Delta\Gamma_{\text{int}}^{\text{LF}}/\Gamma_{\text{int}}^{\text{white}} = \frac{1}{6}(\frac{\hbar v}{4 R_{\text{tot}} k_B T_\beta})^2$ ($R_{\text{tot}} = \sqrt{R_0^2 + R_{\text{mol}}^2}$), excluding $T_\beta < 4.5\times 10^{-8}\text{ K}$ at $R_0 = 1.35\text{ nm}$—over $300\times$ tighter than Dania 2024 at nanometer $R_0$!
- **246 μm Graphene Benchmark**: Because $D_{\mathbf{k}}^{\text{DP}}$ is unmodified by $\beta$ and the positive-semidefinite current-divergence term is negligible for a stationary macroscopic plate ($\langle\hat{\mathbf{P}}\rangle = 0$), the graphene upper limit remains $R_0 \le 1.2922\times 10^{-4}\text{ m}$.

### 6.4 Jointly Allowed Region Table and Verdict for LF-dDP

| $R_0$ [m] | $T_{\beta,\min}$ (Xe dipole) [K] | $T_{\beta,\min}$ (Xe canon+recoil) [K] | $T_{\beta,\min}$ (Xe minimal QED) [K] | $T_{\beta,\min}$ (Dania damp) [K] | $T_{\beta,\min}$ (Vinante mag) [K] | $T_{\beta,\min}$ (Fein 2019) [K] | $T_{\text{inst}}$ (Cu) [K] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1.35\times 10^{-9}$ | $6.45\times 10^{-1}$ | $2.33\times 10^{2}$ | $1.12\times 10^{8}$ | $1.37\times 10^{-10}$ | $3.51\times 10^{-12}$ | $4.48\times 10^{-8}$ | $1.18\times 10^{-3}$ |
| $1.00\times 10^{-8}$ | $1.15\times 10^{-3}$ | $3.04\times 10^{0}$ | $8.58\times 10^{6}$ | $1.25\times 10^{-10}$ | $3.51\times 10^{-12}$ | $6.32\times 10^{-9}$ | $2.15\times 10^{-5}$ |
| $1.00\times 10^{-7}$ | $3.62\times 10^{-6}$ | $9.60\times 10^{-2}$ | $2.81\times 10^{5}$ | $2.97\times 10^{-11}$ | $3.49\times 10^{-12}$ | $1.32\times 10^{-10}$ | $2.15\times 10^{-7}$ |
| $1.00\times 10^{-6}$ | $1.14\times 10^{-8}$ | $3.04\times 10^{-3}$ | $8.91\times 10^{3}$ | $5.93\times 10^{-14}$ | $3.29\times 10^{-12}$ | $5.25\times 10^{-13}$ | $2.15\times 10^{-9}$ |
| $1.00\times 10^{-4}$ | $1.14\times 10^{-13}$ | $3.04\times 10^{-6}$ | $8.91\times 10^{0}$ | $5.98\times 10^{-20}$ | $6.36\times 10^{-15}$ | $5.26\times 10^{-18}$ | $2.15\times 10^{-13}$ |
| $1.29\times 10^{-4}$ | $6.05\times 10^{-14}$ | $2.07\times 10^{-6}$ | $6.08\times 10^{0}$ | $2.78\times 10^{-20}$ | $2.99\times 10^{-15}$ | $2.79\times 10^{-18}$ | $1.29\times 10^{-13}$ |

**Verdict (ii-b — LF-dDP):** Jointly allowed region is **NON-EMPTY (YES)** for $R_0 \in (1.318\times 10^{-9}\text{ m},\; 1.292\times 10^{-4}\text{ m}]$ at high $T_\beta$, **DOES NOT EXTEND BELOW $1.318\times 10^{-9}\text{ m}$ (NO)**, and **DOES NOT REACH PENROSE'S $5\times 10^{-12}\text{ m}$ (NO)** under all three EM coupling prescriptions.

---

## 7. Extension (ii-a): Collisional Bahrami–Smirne–Bassi (BSB) Dissipative DP

### 7.1 Both Collisional BSB Forms and Reference-Mass Conventions

Bahrami, Smirne, and Bassi (`arXiv:1408.6460`) introduced two translation-covariant collisional jump operators (here scaled by $\sqrt{8\pi}$ to `2406.18494` normalization):
- **Radial BSB form** (`1408.6460` Eq. 30):
  $$g_{\text{BSB}}^{\text{rad}}(\mathbf{Q},\mathbf{p}) = \frac{2 m\sqrt{G}}{\sqrt{\pi}\hbar Q}\exp\!\left[-\frac{R_0^2}{2\hbar^2}\left((1+\chi_{\text{ref}})Q + 2\alpha_p(1+\chi_{\text{ref}})\,\mathbf{p}\cdot\hat{\mathbf{Q}}\right)^2\right], \tag{7.1}$$
- **Isotropic-vector BSB form** (`1408.6460` Eq. 36, developed into the standard many-body model of `1408.6446`, `1808.01143`, `2008.06245`, `2401.04665` Table I):
  $$g_{\text{BSB}}^{\text{iso}}(\mathbf{Q},\mathbf{p}) = \frac{2 m\sqrt{G}}{\sqrt{\pi}\hbar Q}\exp\!\left[-\frac{R_0'^2}{2\hbar^2}\left|\mathbf{Q} + 2\alpha_p \mathbf{p}\right|^2\right], \tag{7.2}$$
where the dimensionless dissipation parameter, dressed smearing length, and momentum-shift coefficient are
$$\chi_{\text{ref}} = \frac{\hbar^2}{8 m_{\text{ref}} R_0^2 k_B T}, \qquad R_0' = R_0(1+\chi_{\text{ref}}) = R_0 + \frac{\hbar^2}{8 m_{\text{ref}} R_0 k_B T}, \qquad \alpha_p = \frac{m_{\text{ref}}}{m}\frac{\chi_{\text{ref}}}{1+\chi_{\text{ref}}}. \tag{7.3}$$
We analyze both standard literature choices of $m_{\text{ref}}$: (a) universal **nucleon reference mass** $m_{\text{ref}} = m_0 = 1\,\text{Da}$ (`1408.6460`, `1808.01143`, `2401.04665` Table I, where $\frac{\hbar^2}{8 m_0 k_B} = 6.063\times 10^{-20}\text{ m}^2\text{ K}$), and (b) **nuclear/atomic species mass** $m_{\text{ref}} = m_a$ (`1907.06046`, `2008.06245`, where $\alpha_p = \chi_a/(1+\chi_a)$).

### 7.2 Exact Analytical Results for All Four Observables + Graphene in BSB dDP

1. **Exact Graphene 10 ms Benchmark (Bath Rest Frame vs. Moving Frame)**:
   For a rigid plate of $N$ constituents moving at CM velocity $\mathbf{v}_{\text{CM}}$, tracing out internal coordinates (`1808.01143` Eqs. 12–13) yields the kernel $\exp[-\frac{R_0'^2}{\hbar^2}|\mathbf{Q} + 2\frac{\chi_{\text{ref}}}{1+\chi_{\text{ref}}} m_{\text{ref}}\mathbf{v}_{\text{CM}}|^2]$.
   - In the **bath rest frame** ($\mathbf{v}_{\text{CM}} = 0$), the localization rate is identically the white-noise rate evaluated at the dressed smearing length $R_0'$, requiring
     $$R_0' = R_0(1 + \chi_{\text{ref}}) \le R_0^{\max} = 1.2922\times 10^{-4}\text{ m}. \tag{7.4}$$
   - For a **moving frame** ($\mathbf{v}_{\text{CM}} \neq 0$), since the plate form factor $|\tilde{\mu}(\mathbf{Q})|^2$ is supported at $|\mathbf{Q}| \lesssim \hbar/L_{\text{gr}}$, the decoherence rate acquires an exponential suppression $\exp(-U_{\text{CM}}^2)$ with $U_{\text{CM}} = 2\frac{\chi_{\text{ref}}}{1+\chi_{\text{ref}}} \frac{m_{\text{ref}} v_{\text{CM}} R_0'}{\hbar}$.

2. **Exact Spontaneous Radiation in Radial BSB (`1408.6460` Eq. 30)**:
   Evaluating the first term of Eq. (5.3) for Eq. (7.1) via the exact symmetrization $\mu \leftrightarrow -\mu$ of $\int_0^\infty dq\,q^2 e^{-(q + U\mu)^2}$ yields the closed-form all-orders lower bound ($U \equiv 2\alpha_p p R_0'/\hbar$):
   $$M_{\text{rad}}^{\text{BSB-rad}}(R_0, T) \ge M_{\text{rad}}^{\text{BSB-rad,T1}} = \frac{1}{(1+\chi_{\text{ref}})^3}\!\left(1 + \frac{2}{3} U^2\right) \implies \frac{M_{\text{rad}}^{\text{BSB-rad}}}{R_0^3} \ge \frac{1}{R_0'^3} + \frac{8 \alpha_p^2 p^2}{3 \hbar^2 R_0'}. \tag{7.5}$$
   Because the second term decays only as **$1/R_0'$** (not $1/R_0'^3$), it **rules out every sub-1.32 nm parameter point** inside the graphene-localizing domain $R_0' \le 1.292\times 10^{-4}\text{ m}$:
   - In **`rad_ma`** ($\alpha_p \to 1$, $p_{\text{Xe}}/\hbar = 1.15\times 10^{12}\text{ m}^{-1}$, $R_{0,\text{Xe}}' \le \frac{m_C}{m_{\text{Xe}}} R_0^{\max} = 1.18\times 10^{-5}\text{ m}$): XENONnT exceeds the 95% C.L. limit by $\ge 69.2\times$ at $R_0 = 5\text{ pm}$ (and excludes ALL $R_0 < 1.318\text{ nm}$!).
   - In **`rad_m0`** ($\alpha_p = 1$ for every individual proton inside a nucleus, with Fermi momentum $p_F \approx 250\text{ MeV}/c \implies p_F/\hbar = 1.27\times 10^{15}\text{ m}^{-1}$): even at the maximum graphene-allowed $R_0' = 1.292\times 10^{-4}\text{ m}$ ($T = 9.38\times 10^{-5}\text{ K}$ at $R_0 = 5\text{ pm}$), incoherent proton Fermi-motion gamma radiation in Gran Sasso (1–3.8 MeV) exceeds the experimental limit by $\ge 164.2\times$, AND the exact radial nucleon energy-relaxation rate $\xi_{\text{DP}} = \frac{32\sqrt{\pi} G m_0^2 \chi_0}{3(1+\chi_0)^3 \hbar R_0}$ produces $\ge 1.88\times 10^5$ MeV nuclear-dissociation flips/(t·yr) (quantifying Bahrami–Smirne–Bassi's own warning in `1408.6460` Sec. VII)!

3. **Exact Spontaneous Radiation in Isotropic-Vector BSB (`1808.01143`, `2401.04665` Table I)**:
   Substituting Eq. (7.2) into Eq. (5.3) and evaluating every 3D momentum integral analytically via Schwinger parameterization $s^{-2} = \int_0^\infty d\alpha\,e^{-\alpha s^2}$ yields the exact closed-form expression (verified against direct 3D numerical quadrature to $< 1.5\times 10^{-5}$):
   $$M_{\text{rad}}^{\text{BSB-iso}} = \frac{1}{(1+\chi_{\text{ref}})^3}\!\left\{1 + \frac{3}{4}\int_{-1}^1 d\mu\,(1-\mu^2)\Big[2\tilde{P}^2\big(J(U) + J(a_{UW}) - 2 e^{-W^2/4} J(a_{\frac{1}{2}})\big) - 4\tilde{P} U\big(K(U) - e^{-W^2/4} K(a_{\frac{1}{2}})\big)\Big]\right\}, \tag{7.6}$$
   where $\tilde{P} = p R_0'/\hbar$, $U = 2\alpha_p\tilde{P}$, $W = 2\alpha_p k R_0'$, $a_{UW} = \sqrt{U^2+W^2-2UW\mu}$, $a_{\frac{1}{2}} = \sqrt{U^2 + \frac{1}{4}W^2 - UW\mu}$, $J(a) = \mathrm{dawson}(a)/a$, and $K(a) = (1 - J(a))/(2a^2)$.
   - **Exact $U, W \gg 1$ asymptotics**: Since $J(a) \sim \frac{1}{2a^2}$ and $K(a) \sim \frac{1}{2a^2}$, $\tilde{P}^2 J(U) \to \frac{1}{8\alpha_p^2}$ is independent of $p$! Hence $M_{\text{rad}}^{\text{BSB-iso}}/R_0^3 \propto R_0'^{-3}$ (with $O(A^2)$ enhancement in `iso_m0` where $\alpha_p \to 1/A$, and $O(1)$ in `iso_ma` where $\alpha_p \to 1$). Crucially, for microscopic protons ($p_F = 250\text{ MeV}/c, \alpha_p \to 1$) in `iso_m0`, the 3D Gaussian collapses to a single point $\mathbf{Q} = -2\mathbf{p}_F$ (rather than a shell of area $4\pi p_F^2$ as in radial BSB), suppressing the proton flip rate by $(p_F R_0'/\hbar)^{-2}$ to $\le 2.1\times 10^{-5}\text{ events/(t}\cdot\text{yr)}$ at $R_0' = 1.2\,\mu\text{m}$ and proton Fermi radiation to $\le 10^{-15}\times$ Gran Sasso!
   - **Exact $U(1)$ Minimal Coupling (Duhamel Fréchet Derivative)**: Replacing $\hat{\mathbf{p}}\to\hat{\mathbf{p}}-q\hat{\mathbf{A}}$ inside the nonlinear Gaussian exponent gives $\langle\mathbf{p}-\hbar\mathbf{k}|(e^{H_0+V}-e^{H_0})|\mathbf{p}\rangle = \frac{e^{f_2}-e^{f_1}}{f_2-f_1}\langle\mathbf{p}-\hbar\mathbf{k}|V|\mathbf{p}\rangle$. In the disjoint-peak regime $U, W \gg 1$, $|f_2-f_1| \approx W^2/2$, contributing an extra positive rate
     $$\Delta M_{\text{rad}}^{\text{BSB-iso,min}} = \frac{3}{2(1+\chi_{\text{ref}})^3}\left(\frac{m c^2}{\alpha_p E}\right)^2\left(\frac{1}{U^2} + \frac{1}{2}\int_{-1}^1 \frac{d\mu}{a_{UW}^2}\right) \propto \frac{R_0^3}{R_0'^5}. \tag{7.7}$$

4. **Exact All-Orders Ground-State Cold Cu Heating**:
   Using the exact operator identity $g(\hat{\mathbf{p}})\hat{\mathbf{r}}^2 g(\hat{\mathbf{p}}) - \frac{1}{2}\{g(\hat{\mathbf{p}})^2, \hat{\mathbf{r}}^2\} = +\hbar^2|\nabla_{\mathbf{p}} g(\mathbf{Q},\hat{\mathbf{p}})|^2$ together with the 1st-BZ collective acoustic phonon expansion ($|\mathbf{k}| < q_D$, where $N_{\text{coh}} \gg 1$ validates linearization):
   $$\left.\frac{P}{M}\right|_{\text{BSB}}^{\text{Cu,1BZ}} = \frac{2\sqrt{\pi} G\hbar}{R_0'^3}\cdot\frac{4}{\sqrt{\pi}}\int_0^{q_D R_0'} u^2 e^{-u^2}\left(1 - \xi u\right)^2 du, \qquad \xi = \frac{\hbar v_D (1+\chi_{\text{ref}})}{4 R_0' k_B T} = \frac{\hbar v_D}{4 R_0 k_B T}. \tag{7.8}$$
   For $\chi_{\text{ref}} \gg 1$ and $\xi \gg 1$, Eq. (7.8) scales as $\frac{12\sqrt{\pi} G m_{\text{ref}}^2 v_D^2}{\hbar R_0'}$, setting $R_{0,\text{Cu}}' \ge 2.5\times 10^{-11}\text{ m}$ (`iso_m0`) and $R_{0,\text{Cu}}' \ge 1.02\times 10^{-7}\text{ m} \implies R_{0,\text{gr}}' \ge 5.45\times 10^{-7}\text{ m}$ (`iso_ma`, which dominates XENONnT in `iso_ma`!).

5. **Mechanical Damping and Force Noise (`1808.01143` Eqs. 24, 33; `2401.04665` Table I)**:
   With $\tilde{\eta} = \eta_{\text{DP}}(R_0')$, $\tilde{\Gamma} = \frac{\hbar^2 \tilde{\eta}}{2 M k_B T}(1+\chi_{\text{ref}})$, and $S_{FF}^{\text{BSB}}(\omega) = 2\hbar^2 \tilde{\eta}\big[1 + (\frac{\hbar(1+\chi_{\text{ref}})}{4 k_B T})^2(\omega^2 + \gamma_{\text{tot}}^2)\big]$, all 7 mechanical resonators are evaluated across both branches.

### 7.3 Exact Strong-Dissipation ($\chi \gg 1$) Scaling Invariance and Complete BSB Phase Diagram

**Theorem (Exact $\chi \gg 1$ Dressed-Smearing Invariance of Isotropic BSB):** *In the strong-dissipation regime $\chi_{\text{ref}} \gg 1$, $R_0' \approx \frac{\hbar^2}{8 m_{\text{ref}} R_0 k_B T}$ satisfies*
$$\frac{1+\chi_{\text{ref}}}{T} \approx \frac{8 m_{\text{ref}} k_B R_0'^2}{\hbar^2}, \qquad \alpha_p \approx \frac{m_{\text{ref}}}{m}, \qquad \xi \approx \frac{2 m_{\text{ref}} v_D R_0'}{\hbar}, \tag{7.9}$$
*all of which depend **solely on $R_0'$ and are independent of the bare $R_0$**! Consequently, every laboratory observable in the bath rest frame ($v_{\text{CM}} = 0$) is invariant along hyperbolas $R_0 T = \frac{\hbar^2}{8 m_{\text{ref}} k_B R_0'}$.*

This produces a striking two-branch phase diagram in $(R_0, T)$:
- **Branch 1 (Weak-dissipation branch, $\chi_{\text{ref}} \ll 1$)**: Exists for ALL four BSB variants (`rad_m0`, `rad_ma`, `iso_m0`, `iso_ma`) over $R_0 \in (1.318\times 10^{-9}\text{ m},\; 1.292\times 10^{-4}\text{ m}]$. Because expanding BSB to $O(\beta)$ coincides with LF-dDP, XENONnT photon-recoil radiation sets the exact same weak-branch floor ($T \ge 40.2\text{ K}$ at $R_0 = 2\text{ nm}$, $3.04\text{ K}$ at $10\text{ nm}$, $0.096\text{ K}$ at $100\text{ nm}$, merging with the strong branch above $R_0 \sim 26\text{ nm}$).
- **Branch 2 (Strong-dissipation hyperbolic strip, $\chi_{\text{ref}} \gg 1$, isotropic BSB ONLY, bath rest frame $v_{\text{CM}} = 0$)**:
  - **`iso_m0` (canonical EM)**: $R_0' \in [2.60\times 10^{-8}\text{ m},\; 1.292\times 10^{-4}\text{ m}]$ (3.70 decades), corresponding at Penrose's $R_0 = 5\text{ pm}$ to **$T \in [9.38\times 10^{-5}\text{ K},\; 4.67\times 10^{-1}\text{ K}]$** (every mechanical ratio $\le 3.3\times 10^{-3}$, Cu heating $\le 2\times 10^{-4}$, Gran Sasso $\le 10^{-7}$, proton flips $\le 0.02\text{ /(t}\cdot\text{yr)}$; unscreened electrons narrow $T_{\max}$ slightly to $0.31\text{ K}$).
  - **`iso_m0` ($U(1)$ minimal QED, exact Duhamel)**: $R_0' \in [3.46\times 10^{-6}\text{ m},\; 1.292\times 10^{-4}\text{ m}]$ (1.57 decades), i.e., **$T \in [9.38\times 10^{-5}\text{ K},\; 3.50\times 10^{-3}\text{ K}]$** at $R_0 = 5\text{ pm}$.
  - **`iso_ma` (canonical EM, Cu-limited)**: $R_{0,\text{gr}}' \in [5.45\times 10^{-7}\text{ m},\; 1.292\times 10^{-4}\text{ m}]$, i.e., **$T \in [7.81\times 10^{-6}\text{ K},\; 1.85\times 10^{-3}\text{ K}]$** at $R_0 = 5\text{ pm}$ (minimal QED: $T_{\max} = 1.32\times 10^{-3}\text{ K}$).
  - **Two crucial physical caveats on Branch 2**: (1) At $R_0 = 5\text{ pm}$, the allowed temperature lies strictly below the CMB temperature ($T < 0.47\text{ K} < 2.73\text{ K}$), and bare $R_0 = 5\text{ pm}$ survives **only because dissipation re-smears the physical localization scale to $R_0' \ge 26\text{ nm}$** ($\chi_0 \sim 5\times 10^3\text{--}2.6\times 10^7$), so Penrose's nuclear-scale mass density is never resolved. (2) If the BSB bath rests in a cosmological frame (e.g., CMB rest frame, $v_{\text{CMB}} \approx 370\text{ km/s}$, or even Earth's orbital speed $30\text{ km/s}$), then $U_{\text{CM}} = 2 m_0 v R_0'/\hbar \ge 3.0\times 10^5$, suppressing the graphene collapse rate by $e^{-U_{\text{CM}}^2} = 0$ and **completely closing Branch 2** (leaving only the high-$T$ branch $R_0 > 1.318\text{ nm}$).

---

## 8. Verified Primary Sources

Every formula, experimental bound, and material parameter used in this proof and in [verify_all.py](verify_all.py) was opened and verified directly from the following primary literature:

1. L. Figurato, M. Dirindin, J. L. Gaona-Reyes, M. Carlesso, A. Bassi, and S. Donadi, *On the effectiveness of the collapse in the Diósi-Penrose model*, `https://arxiv.org/abs/2406.18494`
2. E. Aprile et al. (XENON Collaboration), *Challenging Spontaneous Quantum Collapse with XENONnT*, `https://arxiv.org/abs/2506.05507`
3. A. Vinante and H. Ulbricht, *Gravity-related collapse of the wave function and spontaneous heating: revisiting the experimental bounds*, AVS Quantum Sci. 3, 045602 (2021), `https://arxiv.org/abs/2109.14980`
4. G. Di Bartolomeo and M. Carlesso, *Experimental bounds on linear-friction dissipative collapse models from levitated optomechanics*, New J. Phys. 26, 043006 (2024), `https://arxiv.org/abs/2401.04665`
5. S. Manti, N. Bortolotti, L. Diósi, K. Piscicchia, and C. Curceanu, *Atomic correlation effects in collapse-induced spontaneous radiation*, `https://arxiv.org/abs/2608.07205`
6. M. Bahrami, A. Smirne, and A. Bassi, *Role of gravity in the collapse of a wave function: A probe into the Diósi-Penrose model*, Phys. Rev. A 90, 062105 (2014), `https://arxiv.org/abs/1408.6460`
7. S. Donadi, K. Piscicchia, C. Curceanu, L. Diósi, M. Laubenstein, and A. Bassi, *Underground test of gravity-related wave function collapse*, Nature Physics 17, 74–78 (2021), `https://arxiv.org/abs/2111.13490`
8. I. J. Arnquist et al. (Majorana Collaboration), *Search for Spontaneous Radiation from Wave Function Collapse in the Majorana Demonstrator*, Phys. Rev. Lett. 129, 080401 (2022); Erratum Phys. Rev. Lett. 130, 239902 (2023), `https://arxiv.org/abs/2202.01343`
9. G. Di Bartolomeo, M. Carlesso, K. Piscicchia, C. Curceanu, M. Derakhshani, and L. Diósi, *Linear friction many-body equation for dissipative spontaneous wavefunction collapse*, Phys. Rev. A 108, 012202 (2023), `https://arxiv.org/abs/2301.07661`
10. K. Piscicchia, S. Donadi, S. Manti, A. Bassi, M. Derakhshani, L. Diósi, and C. Curceanu, *Cancellation effects as a fingerprint of quantum collapse models at atomic scale*, Phys. Rev. Lett. 132, 250203 (2024), `https://arxiv.org/abs/2301.09920`
11. J. Nobakht, M. Carlesso, S. Donadi, M. Paternostro, and A. Bassi, *Unitary unravelling for the Dissipative Continuous Spontaneous Localization model: application to optomechanical experiments*, Phys. Rev. A 98, 042109 (2018), `https://arxiv.org/abs/1808.01143`
12. A. Vinante, G. Gasbarri, C. Timberlake, M. Toro\v{s}, and H. Ulbricht, *Testing dissipative collapse models with a levitated micromagnet*, Phys. Rev. Research 2, 043229 (2020), `https://arxiv.org/abs/2008.06245`
13. A. Pontin, N. P. Bullier, M. Toro\v{s}, and P. F. Barker, *Ultranarrow-linewidth levitated nano-oscillator for testing dissipative wave-function collapse*, Phys. Rev. Research 2, 023349 (2020), `https://arxiv.org/abs/1907.06046`
14. L. Dania, D. S. Bykov, F. Goschin, M. Teller, A. Kassid, and T. E. Northup, *Ultra-high quality factor of a levitated nanomechanical oscillator*, Phys. Rev. Lett. 132, 133602 (2024), `https://arxiv.org/abs/2304.02408`
15. A. Vinante et al., *Narrowing the parameter space of collapse models with ultracold layered force sensors*, Phys. Rev. Lett. 125, 100404 (2020), `https://arxiv.org/abs/2002.09782`
16. M. Carlesso, A. Bassi, P. Falferi, and A. Vinante, *Experimental bounds on collapse models from gravitational wave detectors*, Phys. Rev. D 94, 124036 (2016), `https://arxiv.org/abs/1606.04581`
17. B. Helou, B. J. J. Slagmolen, D. E. McClelland, and Y. Chen, *LISA Pathfinder appreciably constrains collapse models*, Phys. Rev. D 95, 084054 (2017), `https://arxiv.org/abs/1606.03637`
18. S. L. Adler and A. Vinante, *Bulk heating effects as tests for collapse models*, Phys. Rev. A 97, 052119 (2018), `https://arxiv.org/abs/1801.06857`
19. M. Bahrami, *Testing collapse models by a thermometer*, Phys. Rev. A 97, 052118 (2018), `https://arxiv.org/abs/1801.03636`
20. L. Diósi, *Gravity-related spontaneous wave function collapse in bulk matter*, New J. Phys. 16, 105006 (2014), `https://arxiv.org/abs/1404.6644`
21. M. Armano et al. (LISA Pathfinder Collaboration), *Beyond the Required LISA Free-Fall Performance: New LISA Pathfinder Results down to 20 μHz*, Phys. Rev. Lett. 120, 061101 (2018)
22. Y. Y. Fein et al., *Quantum superposition of molecules beyond 25 kDa*, Nature Physics 15, 1242–1245 (2019)
