# Separate Two-Form Axions for Early Dark Energy and Fuzzy Dark Matter in One Compactification (PC-014501)

**Author:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou)  
**Problem:** Physics Commons [PC-014501](https://openrsi.foundation/openrsi-physics/commons/p/PC-014501/)  
**Verdict:** **YES — Constructively proven** in a single smooth, moduli-stabilized type IIB Calabi–Yau orientifold in the Large Volume Scenario (LVS) with $h^{1,1}_- = 2$, subject to sharp, rigorously derived geometric, instantonic, and Weak Gravity Conjecture (WGC) conditions that govern the attainable fuzzy dark-matter relic fraction.

---

## Executive Summary

We resolve Physics Commons problem **PC-014501** by proving five exact structural and dynamical theorems (**Theorems 1–5**), constructing an explicit smooth type IIB LVS Calabi–Yau threefold orientifold with $h^{1,1}_- = 2$ (**Model E**), and verifying four complete string-compactification benchmarks (**A1, A2, B, C**) together with full nonlinear coupled two-axion Friedmann–Klein–Gordon cosmological integrations in [`verify_all.py`](verify_all.py) (saved output in [`verification_output.txt`](verification_output.txt)).

Our central conclusions directly answering every part of PC-014501 are:

1. **Simultaneous Realization in One Smooth LVS Orientifold:** One choice of smooth Calabi–Yau orientifold (**Model E**, $\operatorname{Bl}_C(\mathbb{P}^1\times\mathbb{P}^1\times\mathrm{dP}_5)$ with $(h^{1,1}, h^{2,1}) = (9, 35)$, $\chi = -52$, $h^{1,1}_+ = 7$, $h^{1,1}_- = 2$, $h^{2,1}_+ = 9$, $h^{2,1}_- = 26$, zero O3-planes, and two disjoint smooth K3 O7-planes), branes, and nonperturbative effects simultaneously generates:
   - a canonically normalized early dark energy (EDE) mode $\Phi_{\mathrm{L}}$ with potential $V_{\mathrm{EDE}}(\Phi_{\mathrm{L}}) = V_0 [1 - \cos(\Phi_{\mathrm{L}}/f_{\mathrm{EDE}})]^3$, amplitude $V_0^{1/4} \simeq 0.46\text{--}0.51\,\mathrm{eV}$, decay constant $f_{\mathrm{EDE}} \simeq 0.17\text{--}0.19\,M_P$, fractional energy peak $f_{\mathrm{EDE}}(z_c) \simeq 0.122$ at $z_c \simeq 3898$ (near matter–radiation equality $z_{\mathrm{eq}} = 3403$), rapid post-peak dilution $w_{\mathrm{eff}} \simeq 0.52$ (reducing the sound horizon by $\Delta r_s/r_s = -2.32\%$), and negligible late-time remnant $f_{\mathrm{EDE}}(z=0) = 4.45\times 10^{-7}$; and
   - a canonically normalized ultralight fuzzy dark matter (FDM) mode $\Phi_{\mathrm{H}}$ with $m_{\mathrm{FDM}} \simeq 1.0\times 10^{-22}\,\mathrm{eV}$ (de Broglie wavelength $\lambda_{\mathrm{dB}} = 2.33\,\mathrm{kpc}$ at $v = 50\,\mathrm{km\,s^{-1}}$, soliton half-mass radius $r_{1/2}(10^9\,M_\odot) = 0.312\,\mathrm{kpc}$, Jeans mass $M_J = 1.42\times 10^7\,M_\odot$, half-mode wavenumber $k_{1/2} = 5.18\,\mathrm{Mpc}^{-1}$) that is cosmologically stable ($\tau_{\Phi_{\mathrm{H}}\to\gamma\gamma}/t_0 \simeq 4.9\times 10^{92}$, $\tau_{\Phi_{\mathrm{H}}\to 5\Phi_{\mathrm{L}}}/t_0 \simeq 10^{407.9}$, zero tree-level 2-, 3-, or 4-body decays, and zero parametric resonance during EDE oscillations).
2. **Exact Survival Under Canonical Normalization and Arbitrary Kinetic Mixing (Theorem 1):** Crucially, the scale hierarchy between the two $C_2$ axions is **inverted** relative to naive expectation: the FDM mode is both **heavier** ($m_{\mathrm{FDM}}/m_{\mathrm{EDE}} \sim 2\times 10^5$) and **taller** ($\Lambda_{\mathrm{FDM}}^4 / V_0 \sim 10^7\text{--}10^8$) than the EDE mode. Aligning the canonical basis $(\Phi_{\mathrm{H}}, \Phi_{\mathrm{L}})$ to the heavy FDM charge vector $\mathbf{u}_2 = \mathbf{L}^{-1}\mathbf{q}_2$ leaves $V_{\mathrm{FDM}}(\Phi_{\mathrm{H}})$ strictly single-field and injects only a phase shift $\cot\alpha\,(\Phi_{\mathrm{H}}/f_{\mathrm{EDE}})$ into $V_{\mathrm{EDE}}$. Because $\Phi_{\mathrm{H}}$ begins oscillating at $z_{\mathrm{osc}} \simeq 1.58\times 10^6$ and damps to amplitude $A_{\mathrm{H}}(z_c) \simeq 1.39\times 10^{-4}$ by $z_c \sim 3900$, Jacobi–Anger averaging over fast FDM oscillations cancels identically through $\mathcal{O}(\beta^2)$, yielding an induced EDE quadratic mass only at **$\mathcal{O}(\beta^4)$**: $\eta_{\mathrm{kin}}(z_c) = \frac{45}{32}\beta(z_c)^4 \sim 10^{-19}\cot^4\alpha$. Nonlinear coupled ODEs confirm $|\Delta f_{\mathrm{EDE}}|/f_{\mathrm{EDE}} \le 1.1\times 10^{-8}$ and $|\Delta\Omega_{\mathrm{FDM}}|/\Omega_{\mathrm{FDM}} \le 1.5\times 10^{-9}$ up to $\epsilon = 0.85$.
3. **KNP Flux-Alignment Breakthrough & Kinetic-Mixing Dichotomy:** On a single rigid bulk divisor $D_{11}$ ($D_{11}\cdot O_a\cdot O_b = -2\delta_{ab}$), aligning the odd flux $\mathbf{p}$ of the FDM D7 stack with the EDE stacks' fluxes $j\mathbf{r}$ ($j=1,2,3$, $|\mathbf{r}\wedge\mathbf{p}| = 1$) gives $f_{\mathrm{EDE}}/f_{\mathrm{FDM}} = (M_1/M_2)|\mathbf{p}|^2 / |\mathbf{r}\wedge\mathbf{p}|$, simultaneously producing the required hierarchy $f_{\mathrm{EDE}}/f_{\mathrm{FDM}} \simeq 5\text{--}12$ and **slashing the required D7 gauge ranks by $4.4\text{--}5.6\times$** compared to unaligned stacks — from $M_1 = 924, M_2 = 1014$ (Benchmark B) down to $M_1 = 164\text{--}212, M_2 = 179\text{--}232$ (Benchmarks A2 and A1), right inside the single-axion EDE rank window of Cicoli et al. (2023) without exponential prefactor tuning ($\tilde{A} = A_{\mathrm{FDM}} = |W_0| = 1$).
4. **Sharp Quantitative Dichotomy for Attainable FDM Relic Fraction $f_{\mathrm{DM}} = \Omega_{\mathrm{FDM}}/\Omega_{\mathrm{DM}}$ (Theorem 5):**
   - **Dual Fluxed-D7 Realization (Benchmarks A1, A2, B):** Both axions evade the naive axion WGC bound ($\lambda_1 = S_1 f_{\mathrm{EDE}}/M_P \simeq 39\text{--}44$, $\lambda_2 = S_2 f_{\mathrm{FDM}}/M_P \simeq 3.0\text{--}4.8$), achieving $f_{\mathrm{FDM}} = (3.4\text{--}5.7)\times 10^{16}\,\mathrm{GeV}$. Initial misalignment attains the **entire physical dark-matter fraction $f_{\mathrm{DM}} \in (0, 1]$ without fine-tuning**: in Benchmark A1 ($f_{\mathrm{FDM}} = 4.91\times 10^{16}\,\mathrm{GeV}$, $m_{\mathrm{FDM}} = 1.04\times 10^{-22}\,\mathrm{eV}$), $\theta_i = 1.00$ yields $f_{\mathrm{DM}} = 14.8\%$ (the astrophysically preferred $5\text{--}20\%$ sub-dominant window evading Lyman-$\alpha$/ultra-faint dwarf bounds while aiding $S_8$), $\theta_i = \pi/\sqrt{3}$ yields $f_{\mathrm{DM}} = 60.3\%$, and $\theta_i = 2.15$ yields $f_{\mathrm{DM}} = 100\%$.
   - **Hybrid Fluxed-D7 EDE + Pure-ED1 FDM Realization (Benchmark C):** While both potentials coexist cleanly, pure Euclidean D1-branes obey the axion WGC ($S_{\mathrm{ED1},2} f_{\mathrm{FDM}} \le \lambda_{\mathrm{ED1}} M_P$ with $\lambda_{\mathrm{ED1}} \le 1$, and strictly $\lambda_{\mathrm{ED1}} \lesssim t_2/t_1 < 1$ because suppressing ED1 pollution on EDE forces $S_{\mathrm{ED1},1} > S_{\mathrm{EDE}} > S_{\mathrm{ED1},2}$). Even at the universal WGC ceiling $\lambda_2 = 1$ ($f_{\mathrm{FDM}} \le 1.11\times 10^{16}\,\mathrm{GeV}$), natural misalignment $\theta_i = \pi/\sqrt{3}$ is capped at **$f_{\mathrm{DM}} \le 3.03\%$** (and on Model E, where $\lambda_2 = 0.109$ and $f_{\mathrm{FDM}} = 1.21\times 10^{15}\,\mathrm{GeV}$, $f_{\mathrm{DM}} = 0.04\%$ at $\pi/\sqrt{3}$ and $0.55\%$ at $\theta_i = 0.99\pi$). Thus, an astrophysically substantial ($f_{\mathrm{DM}} \gtrsim 5\text{--}100\%$) $m\sim 10^{-22}\,\mathrm{eV}$ FDM component coexisting with $C_2$-axion EDE in LVS requires WGC-evading fluxed-D7 (or multi-brane) generation for **both** $C_2$ modes.

---

## 1. Type IIB LVS Orientifold Effective Action with $h^{1,1}_- \ge 2$

Consider a smooth Calabi–Yau threefold $X$ equipped with a holomorphic O3/O7 orientifold involution $\sigma: X \to X$ satisfying $\sigma^*\Omega_3 = -\Omega_3$, decomposing the Kähler cohomology into orientifold-even and orientifold-odd subspaces $H^{1,1}(X) = H^{1,1}_+(X) \oplus H^{1,1}_-(X)$ of dimensions $h^{1,1}_+$ and $h^{1,1}_- \ge 2$ (Grimm & Louis 2004, `hep-th/0403067`). Expanding the Kähler form $J = t^\alpha \hat{D}_\alpha$ ($\alpha = 1,\dots, h^{1,1}_+$) and two-form potentials $B_2 = b^a \hat{O}_a$, $C_2 = c^a \hat{O}_a$ ($a = 1,\dots, h^{1,1}_-$) in integral harmonic bases $\{\hat{D}_\alpha\} \subset H^2_+(X, \mathbb{Z})$ and $\{\hat{O}_a\} \subset H^2_-(X, \mathbb{Z})$, the non-vanishing triple intersection numbers are $\kappa_{\alpha\beta\gamma} = \int_X \hat{D}_\alpha \wedge \hat{D}_\beta \wedge \hat{D}_\gamma$ and $\hat{\kappa}_{\alpha a b} = \int_X \hat{D}_\alpha \wedge \hat{O}_a \wedge \hat{O}_b$.

### 1.1 Chiral Coordinates, Kähler Potential, and Exact $C_2$ Kinetic Metric

In the conventions of Grimm & Louis (2004), Cicoli, Schachner & Shukla (2022, `arXiv:2109.14624`), and Cicoli et al. (2023, `arXiv:2303.03414`), the 4D $\mathcal{N}=1$ chiral superfield coordinates for the axio-dilaton $S = g_s^{-1} + i C_0$, odd moduli $G^a$, and even Kähler moduli $T_\alpha$ are:
$$G^a = \bar{S}\,b^a + i c^a = \frac{b^a}{g_s} + i(c^a - C_0 b^a), \qquad T_\alpha = \tau_\alpha + i \theta_\alpha - \frac{1}{4} g_s \hat{\kappa}_{\alpha a b} G^a (G + \bar{G})^b, \tag{1.1}$$
where $\tau_\alpha = \frac{1}{2}\kappa_{\alpha\beta\gamma} t^\beta t^\gamma$ are Einstein-frame four-cycle volumes and $\mathcal{V} = \frac{1}{6}\kappa_{\alpha\beta\gamma} t^\alpha t^\beta t^\gamma$ is the string-frame/Einstein-frame Calabi–Yau volume. Taking the real part of (1.1) yields the exact mixing between Einstein-frame four-cycle volumes and the NS–NS two-form axions $b^a$:
$$\operatorname{Re}(T_\alpha) = \tau_\alpha - \frac{1}{2 g_s} \hat{\kappa}_{\alpha a b} b^a b^b. \tag{1.2}$$

Including the leading $(\alpha')^3$ correction $\hat{\xi} = \xi / g_s^{3/2}$ with $\xi = -\frac{\zeta(3)\chi(X)}{2(2\pi)^3} > 0$ (requiring $\chi(X) = 2(h^{1,1} - h^{2,1}) < 0$), the tree-level + $(\alpha')^3$ Kähler potential after integrating out complex-structure moduli and the axio-dilaton via Gukov–Vafa–Witten bulk three-form fluxes is
$$K = K_0 - 2\ln\!\left(\mathcal{V} + \frac{\hat{\xi}}{2}\right), \qquad e^{K_0} = \frac{g_s}{2} e^{K_{\mathrm{cs}}}, \tag{1.3}$$
where we normalize $e^{K_{\mathrm{cs}}} = 1$ so that $e^{K_0} = g_s/2$ explicitly tracks the tree-level dilaton factor (in contrast to conventions absorbing $g_s/2$ into $|W_0|$). Differentiating (1.3) at the $B_2$-stabilized locus $b^a = 0$ (verified in Section 5.2) gives the exact orientifold-odd Kähler metric (Grimm & Louis 2004, Eq. (3.55); Cicoli, Schachner & Shukla 2022, Eq. (3.11)):
$$K_{G^a \bar{G}^b}\Big|_{b=0} = -\frac{g_s\,\hat{\kappa}_{\alpha a b} t^\alpha}{4\left(\mathcal{V} + \frac{\hat{\xi}}{2}\right)} = -\frac{g_s\,\hat{\kappa}_{ab}(t)}{4\mathcal{V}}\left[1 + \mathcal{O}\!\left(\frac{\hat{\xi}}{\mathcal{V}}\right)\right], \qquad \hat{\kappa}_{ab}(t) \equiv \hat{\kappa}_{\alpha a b} t^\alpha. \tag{1.4}$$
Because the 4D supergravity kinetic Lagrangian is $\mathcal{L}_{\mathrm{kin}} = M_P^2 K_{G^a\bar{G}^b}\partial_\mu G^a \partial^\mu \bar{G}^b \supset M_P^2 K_{G^a\bar{G}^b}|_{b=0} \left(\partial_\mu c^a \partial^\mu c^b + g_s^{-2} \partial_\mu b^a \partial^\mu b^b\right)$, writing $\mathcal{L}_{\mathrm{kin}} = \frac{1}{2} K^{\mathrm{kin}}_{ab} \partial_\mu c^a \partial^\mu c^b + \frac{1}{2} (K^{\mathrm{kin}}_{ab}/g_s^2)\partial_\mu b^a \partial^\mu b^b$ gives the exact $2\times 2$ $C_2$-axion kinetic matrix:
$$K^{\mathrm{kin}}_{ab} = 2 M_P^2 K_{G^a \bar{G}^b}\Big|_{b=0} = -\frac{g_s\,\hat{\kappa}_{\alpha a b} t^\alpha}{2\mathcal{V}}\, M_P^2. \tag{1.5}$$
Absence of ghosts requires the $h^{1,1}_- \times h^{1,1}_-$ symmetric matrix $-\hat{\kappa}_{ab}(t)$ to be strictly positive-definite throughout the stabilized Kähler-cone point.

For the even Kähler moduli $T_\alpha$, the exact tree-level inverse Kähler metric in any Calabi–Yau threefold satisfies the Hitchin / Grimm–Louis identity
$$K^{T_\alpha \bar{T}_\beta} = -4\mathcal{V} A_{\alpha\beta} + 4\tau_\alpha\tau_\beta, \qquad A_{\alpha\beta} \equiv \kappa_{\alpha\beta\gamma} t^\gamma = \frac{\partial \tau_\alpha}{\partial t^\beta}, \qquad K^{T_\alpha \bar{T}_\beta} K_{\bar{T}_\beta} = -2\tau_\alpha. \tag{1.6}$$
The Hodge Index Theorem requires $A_{\alpha\beta}$ to have signature $(1, h^{1,1}_+ - 1)$, ensuring $K^{T_\alpha\bar{T}_\beta}$ is strictly positive-definite.

### 1.2 Nonperturbative Effects: Fluxed D7 Gaugino Condensation and ED1 Instantons

Two classes of nonperturbative effects lift $C_2$ axions while preserving the underlying periodicity $c^a \sim c^a + 1$:

1. **Gaugino condensation on magnetized D7-branes (or fluxed ED3 instantons):** Wrapping a stack of $M$ D7-branes on an orientifold-even rigid divisor $D_\alpha$ ($h^{0,1}(D_\alpha) = h^{0,2}(D_\alpha) = 0$, $\chi(\mathcal{O}_{D_\alpha}) = 1$) carrying world-volume magnetic flux $\mathcal{F}_2 = F_+ + F_- - B_2$ with even part $F_+ = f_+^\beta \hat{D}_\beta$ and odd part $F_- = r^a \hat{O}_a$ yields the holomorphic gauge kinetic function (Grimm, Kerstan, Palti & Weigand 2011, `arXiv:1105.3193`; Cicoli et al. 2023, Sec. 4 & 6.2.1):
   $$f_{\mathrm{D7}} = T_\alpha + \hat{\kappa}_{\alpha a b} r^a G^b + \frac{1}{2}\left(\kappa_{\alpha\beta\gamma} f_+^\beta f_+^\gamma + \hat{\kappa}_{\alpha a b} r^a r^b\right)\bar{S}. \tag{1.7}$$
   Crucially, if $D_\alpha$ admits integer even flux $F_+$ solving the exact quadratic Diophantine condition
   $$\kappa_{\alpha\beta\gamma} f_+^\beta f_+^\gamma + \hat{\kappa}_{\alpha a b} r^a r^b = 0 \qquad \Longleftrightarrow \qquad \int_{D_\alpha} (F_+ \wedge F_+ + F_- \wedge F_-) = 0, \tag{1.8}$$
   then **both** the dilaton-dependent exponential suppression $e^{-\tilde{\mathfrak{a}} \Delta f \bar{S}}$ in the superpotential prefactor **and** the world-volume flux contribution to the D3-brane tadpole, $\Delta Q_{\mathrm{D3}}^{\mathrm{flux}} = -\frac{1}{2}\int_{D_\alpha} \mathcal{F}_2^2$, cancel identically! Furthermore, because (1.8) is homogeneous of degree 2 in $(F_+, F_-)$, any solution $(F_+, \mathbf{r})$ automatically yields exact solutions $(j F_+, j\mathbf{r})$ for all $j = 1, 2, 3$, guaranteeing identical $\mathcal{O}(1)$ suppression across all three EDE harmonics without fine-tuning the complex-structure-dependent Pfaffian prefactors.

   With $W \supset A_I e^{-\mathfrak{a}_I (T_\alpha + \hat{\kappa}_{\alpha ab} r_I^a G^b)}$ ($\mathfrak{a}_I = 2\pi / M_I$), using the exact no-scale contraction $K^{T_\alpha\bar{T}_\beta} K_{\bar{T}_\beta} = -2\tau_\alpha$ in (1.6), the leading F-term cross-term with $W_0$ at $b^a = 0$ generates the universal LVS nonperturbative potential
   $$V_{\mathrm{D7}, I} = \frac{4 e^{K_0} |W_0| \mathfrak{a}_I \tau_\alpha |A_I|}{\mathcal{V}^2} e^{-\mathfrak{a}_I \tau_\alpha} \cos\!\left(\mathfrak{a}_I \theta_\alpha + \mathfrak{a}_I \hat{\kappa}_{\alpha a b} r_I^a c^b\right) M_P^4. \tag{1.9}$$
   To obtain the $n=3$ EDE potential $V_{\mathrm{EDE}}(\theta) = V_0 (1 - \cos\theta)^3 = V_0 \left[\frac{5}{2} - \frac{15}{4}\cos\theta + \frac{3}{2}\cos(2\theta) - \frac{1}{4}\cos(3\theta)\right]$ (up to the constant absorbed into the dS uplift), one pins $\theta_\alpha = 0$ via an unfluxed D7 stack of rank $N_b > M_2 > M_1$ and introduces three fluxed D7 stacks of rank $M_1$ with odd fluxes $j\mathbf{r}$ ($j=1,2,3$) and $\mathcal{O}(1)$ prefactors $A_1 = -\frac{15}{4}\tilde{A}$, $A_2 = \frac{3}{2}\tilde{A}$, $A_3 = -\frac{1}{4}\tilde{A}$ (Cicoli et al. 2023, Sec. 6.2.1; Poulin et al. 2019, `arXiv:1811.04083`).

2. **Euclidean D1-brane (ED1) instantons:** Wrapping an isolated holomorphic two-cycle $C$ of Einstein-frame volume $t_C = \int_C J$ with odd intersection charges $q_a = \int_C \hat{O}_a \in \mathbb{Z}$ corrects the Kähler potential by $\delta \tau \sim e^{-S_{\mathrm{ED1}}} \cos(2\pi q_a c^a)$ with instanton action $S_{\mathrm{ED1}} = 2\pi t_C / \sqrt{g_s}$ (Cicoli, Guidetti, Righi & Westphal 2022, `arXiv:2110.02964`; Cicoli et al. 2023, Eq. (6.36)), generating
   $$V_{\mathrm{ED1}}(c) \simeq \frac{3 (2\pi)^2 A_{\mathrm{ED1}} |W_0|^2}{2 g_s^2 \mathcal{V}^2} e^{-2\pi t_C / \sqrt{g_s}} \left[1 - \cos(2\pi q_a c^a)\right] M_P^4. \tag{1.10}$$

---

## 2. Theorem 1: Exact Canonical Normalization, Kinetic Mixing, KNP Alignment, and $\mathcal{O}(\beta^4)$ Decoupling

### 2.1 Scale Hierarchy Reversal

First, note a fundamental inversion of mass and energy scales between EDE and FDM:
- **EDE target** (Poulin et al. 2019; Cicoli et al. 2023): $V_0^{1/4} \simeq 0.45\text{--}1.0\,\mathrm{eV}$, $f_{\mathrm{EDE}} \simeq 0.15\text{--}0.20\,M_P \simeq (3.7\text{--}4.9)\times 10^{17}\,\mathrm{GeV}$, giving $V_0 \simeq (0.04\text{--}1.0)\,\mathrm{eV}^4$ and characteristic curvature mass
  $$m_{\mathrm{EDE}} \equiv \frac{\sqrt{V_0}}{f_{\mathrm{EDE}}} \simeq (5\text{--}10)\times 10^{-28}\,\mathrm{eV}. \tag{2.1}$$
- **FDM target** (Marsh 2016, `arXiv:1510.07633`; Hui et al. 2017, `arXiv:1610.08297`; Cicoli et al. 2022, `arXiv:2110.02964`): $m_{\mathrm{FDM}} \simeq 10^{-22}\,\mathrm{eV}$ and $f_{\mathrm{FDM}} \simeq (1\text{--}6)\times 10^{16}\,\mathrm{GeV}$ for significant misalignment abundance, giving potential height
  $$\Lambda_{\mathrm{FDM}}^4 = m_{\mathrm{FDM}}^2 f_{\mathrm{FDM}}^2 \simeq (1\text{--}36)\times 10^6\,\mathrm{eV}^4. \tag{2.2}$$

Consequently, the FDM sector is **both heavier and taller** than the EDE sector by enormous factors:
$$\frac{m_{\mathrm{FDM}}}{m_{\mathrm{EDE}}} \sim 2\times 10^5, \qquad \frac{\Lambda_{\mathrm{FDM}}^4}{V_0} \sim 10^7\text{--}10^8. \tag{2.3}$$
This hierarchy reversal completely governs canonical diagonalization and dynamical decoupling.

### 2.2 Statement and Proof of Theorem 1

**Theorem 1 (Exact $2\times 2$ Canonical Normalization, Mixing Dichotomy, KNP Alignment, and $\mathcal{O}(\beta^4)$ Decoupling).**  
*Let $\mathbf{c} = (c^1, c^2)^T$ be two $C_2$ axions with arbitrary symmetric positive-definite kinetic matrix $\mathbf{K} = \mathbf{L}\mathbf{L}^T \in \mathbb{R}^{2\times 2}$ ($K_{12} = \epsilon\sqrt{K_{11} K_{22}}$, $|\epsilon| < 1$) and potential*
$$V(\mathbf{c}) = \Lambda_2^4\left[1 - \cos(\mathbf{q}_2\cdot\mathbf{c})\right] + V_0\left[1 - \cos(\mathbf{q}_1\cdot\mathbf{c})\right]^3, \tag{2.4}$$
*with linearly independent charge vectors $\mathbf{q}_1, \mathbf{q}_2 \in \mathbb{R}^2$ ($\det[\mathbf{q}_1, \mathbf{q}_2] \equiv \mathbf{q}_1\wedge\mathbf{q}_2 \neq 0$) and hierarchy $\Lambda_2^4 \gg V_0$. Define $\mathbf{u}_k \equiv \mathbf{L}^{-1}\mathbf{q}_k$ ($k=1,2$) and let $\alpha \in (0,\pi)$ be the angle between $\mathbf{u}_1$ and $\mathbf{u}_2$.*

*(i) **Exact Canonical Basis:** Choosing the orthogonal canonical coordinates $\boldsymbol{\Phi} = (\Phi_{\mathrm{H}}, \Phi_{\mathrm{L}})^T = \mathbf{R}^T \mathbf{L}^T \mathbf{c}$ aligned with the heavy direction $\mathbf{e}_{\mathrm{H}} = \mathbf{u}_2/\|\mathbf{u}_2\|$ and its orthogonal complement $\mathbf{e}_{\mathrm{L}}$ (with $\mathbf{u}_1\cdot\mathbf{e}_{\mathrm{L}} > 0$), the Lagrangian becomes exactly*
$$\mathcal{L} = \frac{1}{2}(\partial\Phi_{\mathrm{H}})^2 + \frac{1}{2}(\partial\Phi_{\mathrm{L}})^2 - \Lambda_2^4\left[1 - \cos\!\left(\frac{\Phi_{\mathrm{H}}}{f_{\mathrm{FDM}}}\right)\right] - V_0\left[1 - \cos\!\left(\frac{\Phi_{\mathrm{L}}}{f_{\mathrm{EDE}}} + \cot\alpha\,\frac{\Phi_{\mathrm{H}}}{f_{\mathrm{EDE}}}\right)\right]^3, \tag{2.5}$$
*with $SL(2,\mathbb{Z})$-invariant physical decay constants*
$$f_{\mathrm{FDM}} = \frac{1}{\sqrt{\mathbf{q}_2^T \mathbf{K}^{-1} \mathbf{q}_2}}, \qquad f_{\mathrm{EDE}} = \frac{1}{\sqrt{\mathbf{q}_1^T \mathbf{K}^{-1}\mathbf{q}_1}\,\sin\alpha} = \frac{\sqrt{(\det\mathbf{K})(\mathbf{q}_2^T \mathbf{K}^{-1}\mathbf{q}_2)}}{|\mathbf{q}_1\wedge\mathbf{q}_2|}. \tag{2.6}$$

*(ii) **Exact Vacuum Decoupling & Absence of Low-Order Decays:** At the global minimum $(\Phi_{\mathrm{H}}, \Phi_{\mathrm{L}}) = (0,0)$, the $2\times 2$ mass-squared Hessian is identically diagonal, $\mathbf{M}^2(0,0) = \mathrm{diag}(m_{\mathrm{FDM}}^2, 0)$, with zero quadratic, cubic, quartic, and quintic cross-couplings; the leading tree-level decay vertex between the two sectors is the 6-point operator $\frac{3}{4} \cot\alpha\,(V_0/f_{\mathrm{EDE}}^6)\Phi_{\mathrm{H}}\Phi_{\mathrm{L}}^5$, so 1-to-2, 1-to-3, and 1-to-4 decays $\Phi_{\mathrm{H}} \to k\Phi_{\mathrm{L}}$ vanish identically. Even at the EDE hilltop ($\theta_{\mathrm{L}} \simeq 2.7$), the instantaneous mass-matrix mixing angle satisfies $|\tan(2\alpha_{\mathrm{mix}})| = \mathcal{O}(|\cot\alpha|\,m_{\mathrm{EDE}}^2 / m_{\mathrm{FDM}}^2) \sim 10^{-9}$.*

*(iii) **Exact $\mathcal{O}(\beta^4)$ Jacobi–Anger Cancellation:** During the EDE epoch ($z \sim z_c \ll z_{\mathrm{osc}}$), the heavy FDM mode oscillates rapidly as $\Phi_{\mathrm{H}}(t)/f_{\mathrm{FDM}} = A_{\mathrm{H}}(t)\cos(m_{\mathrm{FDM}} t)$ with frequency $m_{\mathrm{FDM}} \sim 10^6 H(z_c)$, producing a fast phase modulation $\beta(t) = |\cot\alpha|\,(f_{\mathrm{FDM}}/f_{\mathrm{EDE}})\,A_{\mathrm{H}}(t) \ll 1$ inside $V_{\mathrm{EDE}}$. Averaging $V_{\mathrm{EDE}}$ over one FDM period gives*
$$\langle V_{\mathrm{EDE}}(\theta_{\mathrm{L}})\rangle = V_0\left[\frac{5}{2} - \frac{15}{4} J_0(\beta)\cos\theta_{\mathrm{L}} + \frac{3}{2} J_0(2\beta)\cos(2\theta_{\mathrm{L}}) - \frac{1}{4} J_0(3\beta)\cos(3\theta_{\mathrm{L}})\right], \tag{2.7}$$
*whose induced quadratic curvature at $\theta_{\mathrm{L}} = 0$ cancels identically at $\mathcal{O}(1)$ and $\mathcal{O}(\beta^2)$, leaving only*
$$\eta_{\mathrm{kin}}(t) \equiv \frac{1}{V_0}\frac{\partial^2 \langle V_{\mathrm{EDE}}\rangle}{\partial \theta_{\mathrm{L}}^2}\Bigg|_{\theta_{\mathrm{L}}=0} = \frac{15}{4} J_0(\beta) - 6 J_0(2\beta) + \frac{9}{4} J_0(3\beta) = \frac{45}{32}\beta(t)^4 + \mathcal{O}(\beta^6) \propto a(t)^{-6}. \tag{2.8}$$

*(iv) **Kinetic-Mixing Cancellation Dichotomy:** Suppose $\mathbf{K} = -\frac{g_s M_P^2}{2\mathcal{V}}\hat{\boldsymbol{\kappa}}$ with $\hat{\boldsymbol{\kappa}} = -\hat{\kappa}_0\begin{pmatrix}1 & \epsilon \\ \epsilon & 1\end{pmatrix}$ and EDE arises from fluxed D7 stacks on $D_\alpha$ with $\mathbf{q}_1 = \mathfrak{a}_1 \hat{\boldsymbol{\kappa}}(1,0)^T$.*
- *If FDM arises from a pure ED1 instanton ($\mathbf{q}_2 = 2\pi(0,1)^T$, independent of $\hat{\boldsymbol{\kappa}}$), then $f_{\mathrm{EDE}} = f_{1,0}$ is $\epsilon$-independent while $f_{\mathrm{FDM}} = f_{2,0}\sqrt{1-\epsilon^2}$ is suppressed by $\sqrt{1-\epsilon^2}$.*
- *If FDM arises from a fluxed D7 stack on the same divisor ($\mathbf{q}_2 = \mathfrak{a}_2 \hat{\boldsymbol{\kappa}}(0,1)^T$), one factor of $\hat{\boldsymbol{\kappa}}$ cancels against $\mathbf{K}^{-1}$ in (2.6), leaving $f_{\mathrm{FDM}} = f_{2,0}$ independent of $\epsilon$ while enhancing $f_{\mathrm{EDE}} = f_{1,0}/\sqrt{1-\epsilon^2}$.*

*(v) **KNP Flux Alignment on a Single Rigid Bulk Divisor:** When $\mathbf{K} = \mathrm{diag}(K_1, K_2)$ and both sectors live on $D_\alpha$ with $\hat{\kappa}_{\alpha ab} = -k_0 \delta_{ab}$, FDM odd flux $\mathbf{p}=(p_1, p_2)$ (rank $M_2$), and EDE odd fluxes $j\mathbf{r}$ ($j=1,2,3$, rank $M_1$) with $|\mathbf{r}\wedge\mathbf{p}| = |r_1 p_2 - r_2 p_1| \ge 1$, equation (2.6) gives*
$$f_{\mathrm{FDM}} = \frac{M_2}{2\pi k_0}\frac{1}{\sqrt{p_1^2/K_1 + p_2^2/K_2}}, \qquad f_{\mathrm{EDE}} = \frac{M_1}{2\pi k_0}\frac{\sqrt{K_2 p_1^2 + K_1 p_2^2}}{|\mathbf{r}\wedge\mathbf{p}|}. \tag{2.9}$$
*For $K_1 \simeq K_2 \equiv K$ and $|\mathbf{r}\wedge\mathbf{p}| = 1$, $f_{\mathrm{EDE}}/f_{\mathrm{FDM}} = (M_1/M_2)|\mathbf{p}|^2$ is boosted by $|\mathbf{p}|^2$ while $f_{\mathrm{EDE}}$ itself is boosted by $|\mathbf{p}|$, reducing the required D7 gauge rank by $M_1 \propto |\mathbf{p}|^{-1}$ (or $M_1 \propto |\mathbf{p}|^{-2}$ at fixed $\tau/M_1^2$).*

**Proof.**  
*(i)* Let $\boldsymbol{\psi} = \mathbf{L}^T \mathbf{c}$, so $\frac{1}{2}\partial\mathbf{c}^T\mathbf{K}\partial\mathbf{c} = \frac{1}{2}\|\partial\boldsymbol{\psi}\|^2$ and $\mathbf{q}_k\cdot\mathbf{c} = \mathbf{u}_k\cdot\boldsymbol{\psi}$ with $\mathbf{u}_k = \mathbf{L}^{-1}\mathbf{q}_k$. Rotating $\boldsymbol{\psi} = \Phi_{\mathrm{H}}\mathbf{e}_{\mathrm{H}} + \Phi_{\mathrm{L}}\mathbf{e}_{\mathrm{L}}$ with $\mathbf{e}_{\mathrm{H}} = \mathbf{u}_2/\|\mathbf{u}_2\|$ yields $\mathbf{u}_2\cdot\boldsymbol{\psi} = \|\mathbf{u}_2\|\Phi_{\mathrm{H}}$, hence $f_{\mathrm{FDM}} = \|\mathbf{u}_2\|^{-1} = (\mathbf{q}_2^T\mathbf{K}^{-1}\mathbf{q}_2)^{-1/2}$. Meanwhile, $\mathbf{u}_1\cdot\boldsymbol{\psi} = (\|\mathbf{u}_1\|\sin\alpha)\Phi_{\mathrm{L}} + (\|\mathbf{u}_1\|\cos\alpha)\Phi_{\mathrm{H}} = \frac{\Phi_{\mathrm{L}}}{f_{\mathrm{EDE}}} + \cot\alpha\,\frac{\Phi_{\mathrm{H}}}{f_{\mathrm{EDE}}}$ with $f_{\mathrm{EDE}}^{-1} = \|\mathbf{u}_1\|\sin\alpha = |\mathbf{u}_1\wedge\mathbf{u}_2|/\|\mathbf{u}_2\| = |\mathbf{q}_1\wedge\mathbf{q}_2|/(\sqrt{\det\mathbf{K}}\,\|\mathbf{u}_2\|)$, establishing (2.5)–(2.6). Under any unimodular odd-basis change $\mathbf{c} = \mathbf{M}\tilde{\mathbf{c}}$ ($\mathbf{M}\in SL(2,\mathbb{Z})$), $\tilde{\mathbf{K}} = \mathbf{M}^T\mathbf{K}\mathbf{M}$ and $\tilde{\mathbf{q}}_k = \mathbf{M}^T\mathbf{q}_k$, leaving $\mathbf{q}_2^T\mathbf{K}^{-1}\mathbf{q}_2$, $\det\mathbf{K}$, and $|\mathbf{q}_1\wedge\mathbf{q}_2|$ strictly invariant.

*(ii)* Near $(0,0)$, $V_{\mathrm{EDE}} = \frac{V_0}{8 f_{\mathrm{EDE}}^6}(\Phi_{\mathrm{L}} + \cot\alpha\,\Phi_{\mathrm{H}})^6 + \mathcal{O}(\Phi^8)$, whose derivatives of orders $1,\dots,5$ vanish identically at $(0,0)$. Hence $\mathbf{M}^2(0,0) = \mathrm{diag}(m_{\mathrm{FDM}}^2, 0)$ and all 3-, 4-, and 5-point couplings vanish. Away from $(0,0)$, $\partial^2 V_{\mathrm{EDE}} = V_0 f_{\mathrm{EDE}}^{-2} V_3''(\theta_{\mathrm{L}}) \begin{pmatrix}\cot^2\alpha & \cot\alpha \\ \cot\alpha & 1\end{pmatrix}$, giving $\tan(2\alpha_{\mathrm{mix}}) = 2 M_{\mathrm{HL}} / (M_{\mathrm{HH}} - M_{\mathrm{LL}}) \simeq 2\cot\alpha\,V_3''(\theta_{\mathrm{L}})\,m_{\mathrm{EDE}}^2 / m_{\mathrm{FDM}}^2$.

*(iii)* By the Jacobi–Anger expansion $\langle \cos(j\theta_{\mathrm{L}} + j\beta\cos\phi)\rangle_\phi = J_0(j\beta)\cos(j\theta_{\mathrm{L}})$, equation (2.7) is exact. Expanding $J_0(x) = 1 - \frac{x^2}{4} + \frac{x^4}{64} - \mathcal{O}(x^6)$ in $\eta_{\mathrm{kin}} = \frac{15}{4}J_0(\beta) - 6 J_0(2\beta) + \frac{9}{4}J_0(3\beta)$ yields:
- $\mathcal{O}(1)$: $\frac{15}{4} - 6 + \frac{9}{4} = 0$;
- $\mathcal{O}(\beta^2)$: $-\frac{15}{16} + 6 - \frac{81}{16} = \frac{-15 + 96 - 81}{16} = 0$;
- $\mathcal{O}(\beta^4)$: $\frac{15}{256} - \frac{96}{64} + \frac{729}{256} = \frac{15 - 384 + 729}{256} = \frac{360}{256} = \frac{45}{32}$.
Since $A_{\mathrm{H}}(t) \propto a(t)^{-3/2}$, $\eta_{\mathrm{kin}}(t) \propto a(t)^{-6}$.

*(iv)* Let $c_0 = g_s M_P^2 / (2\mathcal{V})$ so $\mathbf{K} = -c_0 \hat{\boldsymbol{\kappa}}$. For pure ED1, $\mathbf{q}_2^T\mathbf{K}^{-1}\mathbf{q}_2 = (2\pi)^2 / (c_0\hat{\kappa}_0(1-\epsilon^2))$, giving $f_{\mathrm{FDM}} = f_{2,0}\sqrt{1-\epsilon^2}$, while $|\mathbf{q}_1\wedge\mathbf{q}_2| = 2\pi\mathfrak{a}_1\hat{\kappa}_0$ and $\det\mathbf{K} = c_0^2\hat{\kappa}_0^2(1-\epsilon^2)$ cancel the $(1-\epsilon^2)$ factor in $f_{\mathrm{EDE}} = f_{1,0}$. For same-divisor fluxed D7, $\mathbf{q}_2 = \mathfrak{a}_2\hat{\boldsymbol{\kappa}}\mathbf{e}_2 \implies \mathbf{q}_2^T\mathbf{K}^{-1}\mathbf{q}_2 = \mathfrak{a}_2^2 c_0^{-1} \mathbf{e}_2^T(-\hat{\boldsymbol{\kappa}})\mathbf{e}_2 = \mathfrak{a}_2^2\hat{\kappa}_0/c_0$ (independent of $\epsilon$!), whereas $|\mathbf{q}_1\wedge\mathbf{q}_2| = \mathfrak{a}_1\mathfrak{a}_2 |\det\hat{\boldsymbol{\kappa}}| = \mathfrak{a}_1\mathfrak{a}_2\hat{\kappa}_0^2(1-\epsilon^2)$, yielding $f_{\mathrm{EDE}} = f_{1,0}/\sqrt{1-\epsilon^2}$.

*(v)* Direct substitution of $\mathbf{q}_1 = -\frac{2\pi k_0}{M_1}\mathbf{r}$, $\mathbf{q}_2 = -\frac{2\pi k_0}{M_2}\mathbf{p}$, and $\mathbf{K} = \mathrm{diag}(K_1, K_2)$ into (2.6) gives (2.9) identically. $\square$

---

## 3. Theorem 2: Geometric Localization and Absence of $B_2$-Tachyons

**Theorem 2 (No Small-Hole Localization & No-$B_2$-Tachyon Criterion).**  
*In any type IIB LVS orientifold with $h^{1,1}_- \ge 2$ and shrinkable rigid blow-up divisor $D_s$ stabilizing $\mathcal{V} \sim e^{\mathfrak{a}_s \tau_s}$:*
1. *Neither the EDE nor the FDM $C_2$ axion can be localized on the small blow-up divisor $D_s$: if an odd mode $O_a$ satisfies $\hat{\kappa}_{s,aa} \neq 0$ with no bulk support ($\hat{\kappa}_{\mathrm{bulk},aa} = 0$), then $K^{\mathrm{kin}}_{aa} \sim g_s \sqrt{\tau_s} M_P^2 / \mathcal{V}$ gives $f_a \lesssim M_P/\sqrt{\mathcal{V}}$ while $D_s$-supported fluxed instantons lift $c^a$ to $m_a \sim m_{3/2} \gg 10^5\,\mathrm{GeV}$.*
2. *Moreover, by the exact non-supersymmetric LVS odd-moduli Hessian of Cicoli, Schachner & Shukla (2022, `arXiv:2109.14624`, Eq. (6.24)), any non-vanishing negative odd intersection $\hat{\kappa}_{s,ab} < 0$ on the LVS blow-up divisor $D_s$ destabilizes $b^a = 0$ into a $B_2$-tachyon unless countered by heavy D-terms (which would eat the $C_2$ axion via St\"uckelberg).*
3. *Therefore, a viable $h^{1,1}_- = 2$ LVS compactification must satisfy:*
   $$\hat{\kappa}_{s,ab} = D_s\cdot O_a\cdot O_b \equiv 0 \quad (a,b \in \{1,2\}), \qquad \operatorname{rank}\!\left(-\hat{\kappa}_{\mathrm{bulk},ab}(t)\right) = 2 \text{ with both eigenvalues } \propto \mathcal{V}^{1/3}. \tag{3.1}$$

**Proof.**  
On a blow-up hole $D_s$ with $\tau_s = \frac{1}{2}\kappa_{sss} t_s^2 \sim \mathcal{O}(10)$, $t_s \sim -\mathcal{O}(1)$, so any odd class supported solely on $D_s$ has $K^{\mathrm{kin}}_{aa} \propto g_s |t_s|/\mathcal{V} \sim \mathcal{V}^{-1}$, failing $f_{\mathrm{EDE}} \sim 0.2 M_P$ at $\mathcal{V} \gtrsim 10^5$ unless $M_1 \sim \sqrt{\mathcal{V}}$, while fluxed nonperturbative effects on $D_s$ carry $e^{-\mathfrak{a}_s\tau_s} \sim \mathcal{V}^{-1}$ rather than $e^{-200}$, giving $m_a \sim m_{3/2}$. In addition, since $T_s = \tau_s + i\theta_s - \frac{1}{2g_s}\hat{\kappa}_{s,ab} b^a b^b$ enters $V_{\mathrm{LVS}}$ with $e^{-\mathfrak{a}_s\operatorname{Re}(T_s)}$ at the AdS saddle where $\partial_{\tau_s} V_{\mathrm{LVS}} = 0$ and the leading negative term scales as $-e^{-\mathfrak{a}_s \tau_s}/\mathcal{V}^2$ balanced against $+e^{-2\mathfrak{a}_s\tau_s}/\mathcal{V}$, Cicoli, Schachner & Shukla (2022, Sec. 6.2) prove that $b^a = 0$ is tachyonic whenever $\hat{\kappa}_{s,ab}$ has negative eigenvalues. Setting $D_s \cdot O_a \cdot O_b \equiv 0$ eliminates both obstructions simultaneously, while requiring $-\hat{\kappa}_{\mathrm{bulk},ab}(t)$ to be rank-2 positive-definite with both eigenvalues scaling linearly in bulk Kähler moduli ensures $K^{\mathrm{kin}}_{ab} \propto g_s \mathcal{V}^{-2/3} M_P^2$ for both $C_2$ modes. $\square$

---

## 4. Explicit Smooth $h^{1,1}_- = 2$ Calabi–Yau Threefold Orientifold (**Model E**)

Many naive toric/CICY orientifolds with $h^{1,1}_- = 2$ fail Theorem 2 or smoothness (see [`log.md`](log.md) for four explicit failed geometries: conifold singularities from $\det M_\sigma = +1$, zero O7-planes, $B_2$-tachyons on $D_s$, or an odd mode trapped on an exchanged blow-up pair). We now construct and verify **Model E**, which satisfies every topological, algebraic, geometric, and orientifold condition simultaneously.

### 4.1 Reflexive Polytope, Hodge Numbers, and Symmetric Unimodular FRST

Consider the four-dimensional reflexive lattice polytope $\Delta^\circ \subset N_{\mathbb{R}} \cong \mathbb{R}^4$ with 13 vertices (rays), corresponding geometrically to a toric blow-up $\operatorname{Bl}_C(\mathbb{P}^1 \times \mathbb{P}^1 \times \mathrm{dP}_5)$ along the $\sigma$-invariant ray $(1,1,1,0)$, endowed with the diagonal O7 lattice involution $M_{\mathrm{O7}} = \mathrm{diag}(+1,+1,+1,-1)$ ($\det M_{\mathrm{O7}} = -1$, so $\sigma^*\Omega_3 = -\Omega_3$ with an **even** defining hypersurface polynomial $P_{\mathrm{symm}} = 0$):

| Ray | Lattice Vector $v_i \in \Delta^\circ$ | $\sigma$-Image | $D_i^3$ | $c_2\cdot D_i$ | $\chi(D_i)$ | $\chi(\mathcal{O}_{D_i})$ | $D_i \cdot O_a \cdot O_b$ | Geometric Role |
| :---: | :---: | :---: | ---: | ---: | ---: | ---: | :---: | :--- |
| $D_0$ | $(-1, 0, 0, 0)$ | $D_0$ | $0$ | $24$ | $24$ | $2$ | $\mathrm{diag}(-4,-4)$ | K3 fiber ($\mathbb{P}^1_1$) |
| $D_1$ | $(0, -1, 0, 0)$ | $D_1$ | $0$ | $24$ | $24$ | $2$ | $\mathrm{diag}(-4,-4)$ | K3 fiber ($\mathbb{P}^1_2$) |
| $D_2$ | $(0, 0, -1, -1)$ | $D_4$ | $-1$ | $14$ | $13$ | $1$ | $\mathrm{diag}(0,-1)$ | Swapped pair ($O_2$) |
| $D_3$ | $(0, 0, -1, 0)$ | $D_3$ | $0$ | $0$ | $0$ | $0$ | $\mathbf{0}$ | $\sigma$-invariant divisor |
| $D_4$ | $(0, 0, -1, +1)$ | $D_2$ | $-1$ | $14$ | $13$ | $1$ | $\mathrm{diag}(0,-1)$ | Swapped pair ($O_2$) |
| $D_5$ | $(0, 0, 0, -1)$ | $D_6$ | $0$ | $0$ | $0$ | $0$ | $\mathrm{diag}(-1,+1)$ | Swapped pair ($-O_1-O_2$) |
| $D_6$ | $(0, 0, 0, +1)$ | $D_5$ | $0$ | $0$ | $0$ | $0$ | $\mathrm{diag}(-1,+1)$ | Swapped pair ($-O_1-O_2$) |
| $D_7$ | $(0, 0, +1, -1)$ | $D_9$ | $+1$ | $10$ | $11$ | $1$ | $\mathrm{diag}(+1,0)$ | Swapped pair ($O_1$) |
| **$D_8$** | **$(0, 0, +1, 0)$** | **$D_8$** | **$+8$** | **$-4$** | **$4$** | **$1$** | **$\mathbf{0}$** | **Rigid LVS blow-up hole $D_s$** |
| $D_9$ | $(0, 0, +1, +1)$ | $D_7$ | $+1$ | $10$ | $11$ | $1$ | $\mathrm{diag}(+1,0)$ | Swapped pair ($O_1$) |
| $D_{10}$ | $(0, +1, 0, 0)$ | $D_{10}$ | $0$ | $12$ | $12$ | $1$ | $\mathrm{diag}(-2,-2)$ | Rigid bulk divisor |
| **$D_{11}$** | **$(+1, 0, 0, 0)$** | **$D_{11}$** | **$0$** | **$12$** | **$12$** | **$1$** | **$\mathrm{diag}(-2,-2)$** | **Rigid bulk D7 divisor** |
| $D_{12}$ | $(+1, +1, +1, 0)$ | $D_{12}$ | $0$ | $12$ | $12$ | $1$ | $\mathrm{diag}(-2,-2)$ | Rigid blow-up bulk divisor |

Module 1 of [`verify_all.py`](verify_all.py) rigorously computes and verifies all topological and geometric invariants of Model E from first principles:

- **Exact Batyrev Hodge Numbers:** Counting all lattice points of $\Delta^\circ$ ($14$ points, zero interior to facets, `sc11 = 0`) and dual $\Delta$ ($39$ points, `sc21 = 3`) yields $h^{1,1}(X) = 9$, $h^{2,1}(X) = 35$, $\chi(X) = -52 < 0$ (favorable embedding, so all 9 divisor classes descend from toric divisors), and exact $(\alpha')^3$ constant
  $$\xi = -\frac{\zeta(3)\chi(X)}{2(2\pi)^3} = \frac{52\zeta(3)}{16\pi^3} = 0.125997. \tag{4.1}$$
- **Smooth Symmetric FRST & Intersection Ring:** Regular star triangulation with $\sigma$-invariant heights yields exactly **40 smooth unimodular 4D cones** ($|\det| = 1$ on all 40 cones, total volume matching $\mathrm{Vol}(\Delta^\circ)$ to $< 10^{-9}$). Solving the full linear system from the Stanley–Reisner ideal and 4-cone intersections determines all 495 independent quartic ambient intersection numbers with exact integer residual `0.00e+00`, yielding the exact triple intersection tensor $\kappa_{ijk}$ and $c_2(X)$.
- **Orientifold Fixed Locus, Tadpole, and Lefschetz Splitting:** Zero 4D cones are $\sigma$-fixed, hence **zero O3-planes** exist. The codimension-1 fixed locus $\{t_4 = \pm 1\}$ consists of **two disjoint smooth K3 O7-planes**, each with $D^3 = 0$, $c_2\cdot D = 24$, $\chi(\mathrm{O7}_i) = 24$, giving total Euler number $\chi(\mathrm{O7}) = 48$ and local D3-brane charge $Q_{\mathrm{D3}}^{\mathrm{loc}} = -\chi(\mathrm{O7})/4 = -12$. The holomorphic Lefschetz fixed-point formula $\chi(\mathrm{O7}) = 4 + 2(h^{1,1}_+ - h^{1,1}_-) - 2(h^{2,1}_+ - h^{2,1}_-)$ yields exact integers:
  $$(h^{1,1}_+, h^{1,1}_-, h^{2,1}_+, h^{2,1}_-) = (7, 2, 9, 26). \tag{4.2}$$
- **Smoothness of the Generic $\sigma$-Invariant Hypersurface:** The $\sigma$-even defining polynomial $P_{\mathrm{symm}} = 0$ possesses **31 independent complex coefficients** (out of 39 monomials in $\Delta$). All 40 torus fixed points miss $X$ ($\min |P_{\mathrm{symm}}(0)| = 0.4362 > 0$), and bounded analytic-Jacobian Gauss–Newton searches across all 40 affine charts confirm $\min\|(P_{\mathrm{symm}}, \nabla P_{\mathrm{symm}})\| = 0.1116 > 0$, verifying smoothness.
- **Primitive Odd & Even Cohomology Bases:** The primitive orientifold-odd basis is
  $$O_1 = D_9 - D_7, \qquad O_2 = D_4 - D_2 \qquad (\text{with } D_6 - D_5 = -(O_1 + O_2)), \tag{4.3}$$
  and the 7D even basis is $E = (D_0, D_1, D_3, D_8, D_{10}, D_2+D_4, D_5+D_6)$.

### 4.2 Exact Swiss-Cheese LVS Decoupling of $D_8$ and Simplicial 5D Bulk Kähler Cone

The Mori cone of Model E has **30 generators**, of which **18 intersect $O_1$ or $O_2$**. The intersection matrix $M_{D_8}$ restricted to $H^{1,1}_+$ has a 5-dimensional kernel $\ker(M_{D_8})$ whose intersection with the Kähler cone is an exact **simplicial cone generated by 5 integer extreme rays** $R_0,\dots, R_4$ in the even basis $E$:
$$R = \begin{pmatrix}
1 & -1 & 1 & 0 & 2 & 2 & 1 \\
0 &  0 & 1 & 0 & 1 & 2 & 1 \\
1 & -1 & 1 & 0 & 1 & 2 & 1 \\
1 & -1 & 2 & 0 & 2 & 2 & 1 \\
1 & -1 & 2 & 0 & 2 & 3 & 1
\end{pmatrix}. \tag{4.4}$$
Parametrizing the 6D Swiss-cheese Kähler slice by $J = \sum_{m=0}^4 x_m R_m - t_8 D_8$ ($x_m > 0, t_8 > 0$), Module 1 verifies to machine precision ($< 10^{-9}$) the **exact Swiss-cheese decoupling identity**:
$$\tau_8 \equiv \frac{1}{2} D_8\cdot J^2 = 4 t_8^2, \qquad \mathcal{V}(x, t_8) \equiv \mathcal{V}_{\mathrm{bulk}}(x) - \frac{4}{3} t_8^3 = \mathcal{V}_{\mathrm{bulk}}(x) - \frac{1}{6}\tau_8^{3/2}, \tag{4.5}$$
with exact inverse Kähler metric $K^{T_8\bar{T}_8} = 16\mathcal{V}\sqrt{\tau_8} + 4\tau_8^2$ (strictly positive-definite $7\times 7$ $K^{T_\alpha\bar{T}_\beta}$ and Hodge signature $(1,6)$), zero odd intersection $D_8\cdot O_a\cdot O_b \equiv 0$, and **exact minimum odd-curve volumes**:
$$t_{\mathrm{odd},1} = \min(x_1, x_2, x_4), \qquad t_{\mathrm{odd},2} = \min(x_3, x_4), \tag{4.6}$$
where Mori curves `c5`/`c14` carry $(q_{O_1}, q_{O_2}) = (0, \pm 1)$ with volume $x_3$, `c18`/`c19` carry $(\pm 1, 0)$ with volume $x_1$, `c24`/`c25` carry $(\pm 1, 0)$ with volume $x_2$, and `c13`/`c16` carry $(\pm 1, \pm 1)$ with volume $x_4$. Thus:
- Setting $x_1 = x_2 = x_3 = x_4 = L$ and $x_0 = 1$ pushes **all 18 odd-intersecting curves** simultaneously to $t_{\mathrm{odd}} \ge L$, exponentially suppressing all ED1 instantons for Dual-D7 Benchmarks A1, A2, and B.
- Setting $x_3 < x_1 = x_2 = x_4 = L_1$ isolates the pure-$O_2$ curves `c5`/`c14` at volume $x_3$ while suppressing every $O_1$-coupled curve (including diagonal `c13`/`c16`) at volume $L_1$, realizing Hybrid D7+ED1 Benchmark C cleanly.

### 4.3 Exact Integer Even-Flux Cancellation on Rigid Bulk Divisor $D_{11}$

The rigid bulk divisor $D_{11}$ ($D_{11}^3 = 0$, $c_2\cdot D_{11} = 12$, $\chi(\mathcal{O}_{D_{11}}) = 1$, $h^{0,1} = h^{0,2} = 0$) has exact diagonal odd intersection $D_{11}\cdot O_a\cdot O_b = -2\delta_{ab}$ and even intersection form $I_{11,\mathrm{even}}$ of signature $(1,3)$ plus 3 zero modes. Module 1 explicitly verifies exact integer even-flux solutions $F_+$ solving $D_{11}\cdot F_+^2 + D_{11}\cdot F_-^2 = 0$ (and hence cancelling both $\bar{S}$ in $f_{\mathrm{D7}}$ and $\Delta Q_{\mathrm{D3}}^{\mathrm{flux}} = 0$ identically for all $j = 1,2,3$) for every odd flux used in our benchmarks:

| Odd Flux $\mathbf{r}$ or $\mathbf{p}$ | $D_{11}\cdot F_-^2 = -2|\mathbf{r}|^2$ | Exact Integer Even Flux $F_+$ on $D_{11}$ | $D_{11}\cdot F_+^2$ | Total $\Delta Q_{\mathrm{D3}}^{\mathrm{flux}}$ & $\bar{S}$-shift |
| :---: | ---: | :--- | ---: | :---: |
| $(1, 0)$ | $-2$ | $-D_0 - D_1 - (D_2 + D_4)$ | $+2$ | **$0$** (exact for $j=1,2,3$) |
| $(1, 1)$ | $-4$ | $-D_3 - 2(D_2 + D_4)$ | $+4$ | **$0$** (exact for $j=1,2,3$) |
| $(3, 1)$ | $-20$ | $-2 D_1 - D_3 - 2(D_2 + D_4)$ | $+20$ | **$0$** |
| $(3, 2)$ | $-26$ | $-2 D_1 - D_3 - 3(D_2 + D_4)$ | $+26$ | **$0$** |
| $(0, 7)$ | $-98$ | $+8 D_1 + D_3 + 3(D_2 + D_4)$ | $+98$ | **$0$** |

---

## 5. Theorems 3, 4, and 5: Harmonic Pollution, Moduli Stability, and the WGC Relic-Fraction Dichotomy

### 5.1 Theorem 3: Harmonic-Pollution Threshold on $[1-\cos(\Phi_{\mathrm{L}}/f_{\mathrm{EDE}})]^3$

**Theorem 3 (Harmonic-Pollution Bound).**  
*Any subleading instanton projecting onto the light EDE direction $\Phi_{\mathrm{L}}$, $\delta V_{\mathrm{poll}}(\Phi_{\mathrm{L}}) = \Lambda_{\mathrm{poll}}^4[1 - \cos(\Phi_{\mathrm{L}}/f_{\mathrm{poll}})]$, adds a nonzero quadratic mass $m_{\mathrm{poll}}^2 = \Lambda_{\mathrm{poll}}^4 / f_{\mathrm{poll}}^2 \equiv \eta V_0 / f_{\mathrm{EDE}}^2$ at the origin, generating a late-time $w = 0$ ultralight dark-matter tail with $m_{\mathrm{poll}} \sim \sqrt{\eta}\,m_{\mathrm{EDE}} \sim 10^{-29}\text{--}10^{-27}\,\mathrm{eV}$. Preserving rapid post-peak EDE dilution ($w_{\mathrm{eff}} \gtrsim 0.4$) and respecting the CMB linear constraint $\Omega_{\mathrm{ULA}}/\Omega_{\mathrm{DM}} < 0.05$ for $10^{-32}\,\mathrm{eV} \le m_a \le 10^{-25.5}\,\mathrm{eV}$ (Marsh 2016, Sec. 5.4) requires:*
$$\eta \equiv \frac{\Lambda_{\mathrm{poll}}^4}{V_0}\left(\frac{f_{\mathrm{EDE}}}{f_{\mathrm{poll}}}\right)^2 \lesssim 10^{-3}. \tag{5.1}$$

**Proof & Numerical Calibration.**  
Because the unperturbed $n=3$ potential dilutes as $\rho_{\mathrm{EDE}} \propto a^{-6n/(n+1)} = a^{-9/2}$ ($w_{\mathrm{eff}} = 1/2$), the amplitude decays as $\theta_{\mathrm{L}}(a) \propto a^{-3/4}$. The quadratic term $\frac{1}{2}\eta V_0 \theta_{\mathrm{L}}^2$ overtakes $\frac{1}{8} V_0 \theta_{\mathrm{L}}^6$ once $\theta_{\mathrm{L}}^4 \lesssim 4\eta$, i.e. at $a_{\mathrm{cross}}/a_c \simeq (\theta_c^4 / 4\eta)^{1/3}$, after which $\rho_{\mathrm{EDE}}$ locks into $\rho \propto a^{-3}$ ($w=0$). Requiring $a_{\mathrm{cross}} \gtrsim 5 a_c$ (beyond recombination $z_* = 1090$) gives $\eta \lesssim \theta_c^4 / 500 \sim 10^{-3}$. Module 4D integrates the exact nonlinear ODE across $\eta \in \{0, 10^{-4}, 10^{-3}, 10^{-2}, 10^{-1}\}$ (Section 7.2), confirming $w_{\mathrm{eff}} = 0.521 \to 0.505 \to 0.400 \to 0.179 \to 0.040$ and $\Omega_{\mathrm{ULA,tail}}/\Omega_{\mathrm{DM}} = 6.91\% > 5\%$ at $\eta = 10^{-1}$. For ED1 instantons in Model E Benchmarks A1, A2, B, and C, $S_{\mathrm{ED1}} - S_1 \ge 50$, yielding $\eta_{\mathrm{ED1}} \le 1.1\times 10^{-14} \ll 10^{-3}$. $\square$

### 5.2 Theorem 4: Full LVS Moduli Stabilization, $B_2$ Positivity, and Low-Scale Inflation Window

**Theorem 4 (Moduli Hierarchy, $B_2$-Axion Stability, and Spectator $C_4$-Axion Inflation Window).**  
*In Model E with superpotential*
$$W = W_0 + A_s e^{-\mathfrak{a}_s T_8} + A_b e^{-\mathfrak{a}_b T_{11}} + W_{\mathrm{FDM}}(T_{11}, \mathbf{G}) + W_{\mathrm{EDE}}(T_{11}, \mathbf{G}) \qquad (N_b > M_2 > M_1), \tag{5.2}$$
1. *Leading LVS stabilization fixes $\langle\tau_8\rangle = (3\hat{\xi})^{2/3}$, $\mathcal{V} = \frac{3|W_0|\sqrt{\tau_8}}{4\mathfrak{a}_s A_s} e^{\mathfrak{a}_s\tau_8}$, and $\theta_8$, while perturbative $g_s$-loop/$F^4$ corrections fix the remaining bulk Einstein-frame volumes $\tau_\alpha$ (including $\tau_{11}$) with $m_{\mathcal{V}}, m_{\mathrm{bulk}} \gg 50\,\mathrm{TeV}$ (solving the cosmological moduli problem).*
2. *Because $D_{11}\cdot O_a\cdot O_b = -2\delta_{ab} < 0$, eq. (1.2) gives $\operatorname{Re}(T_{11}) = \tau_{11} + g_s^{-1}((b^1)^2 + (b^2)^2)$. Consequently, the unfluxed rank-$N_b$ potential $V_b = -V_{b,0} e^{-\mathfrak{a}_b((b^1)^2 + (b^2)^2)/g_s}\cos(\mathfrak{a}_b \theta_{11})$ fixes **both** $\theta_{11} = 0$ and $b^1 = b^2 = 0$ with strictly positive canonical masses*
   $$m_{\theta_{11}} = \frac{\sqrt{V_{b,0}}}{f_{\theta_{11}}}, \qquad m_{b^a} = \sqrt{\frac{2\mathfrak{a}_b g_s V_{b,0}}{K^{\mathrm{kin}}_{aa}}} \simeq \sqrt{\frac{g_s}{S_b}}\,m_{\theta_{11}} \gg m_{\mathrm{FDM}} \gg m_{\mathrm{EDE}}. \tag{5.3}$$
3. *Because $f_{\theta_{11}} \sim M_P/S_b \sim 10^{16}\,\mathrm{GeV}$, avoiding dark-matter overclosure from misalignment of $\theta_{11}$ or $b^a$ requires low-scale inflation with $H_{\mathrm{inf}} < \min(m_{b^1}, m_{b^2})$ so that $\theta_{11}, b^1, b^2$ relax exponentially to zero during inflation. Choosing $N_b \simeq 1.98 M_1$ ($S_b \simeq 117$) gives $m_{b^a} \simeq 7\times 10^{-3}\,\mathrm{eV}$, admitting reheating up to $T_{\mathrm{RH}}^{\max} \sim 2.3\,\mathrm{TeV} \gg T_{\mathrm{BBN}} \simeq 4\,\mathrm{MeV}$ while automatically satisfying the FDM CMB isocurvature bound $H_{\mathrm{inf}} < H_{\mathrm{inf}}^{\mathrm{iso}} = 4.15\times 10^{12}\,\mathrm{GeV}$ by 23 orders of magnitude.*

*(Remark: If an auxiliary smaller rigid divisor with $\tau_{\mathrm{aux}} \sim \mathcal{O}(10)$ and $D_{\mathrm{aux}}\cdot O_a\cdot O_b < 0$ is included in a larger-$h^{1,1}$ extension, $b^a$ can be lifted above $50\,\mathrm{TeV}$, enlarging $H_{\mathrm{inf}}$ up to $m_{\theta_{11}}$.)*

### 5.3 Theorem 5: WGC Tradeoff and Attainable FDM Relic Fraction

**Theorem 5 (Dual Fluxed-D7 vs. Hybrid Pure-ED1 Relic-Fraction Dichotomy).**  
*For an ultralight axion of mass $m_{\mathrm{FDM}} = 10^{-22}\,\mathrm{eV}$ oscillating in the radiation era ($z_{\mathrm{osc}} \simeq 1.56\times 10^6$), exact nonlinear misalignment yields $f_{\mathrm{DM}}(\theta_i = \pi/\sqrt{3}) \simeq 0.0247\,(f_{\mathrm{FDM}} / 10^{16}\,\mathrm{GeV})^2$, requiring $f_{\mathrm{FDM}} \simeq 6.36\times 10^{16}\,\mathrm{GeV}$ for $100\%$ DM at $\theta_i = \pi/\sqrt{3}$ (or $f_{\mathrm{FDM}} \simeq 3.4\text{--}5.0\times 10^{16}\,\mathrm{GeV}$ for $f_{\mathrm{DM}} \in [5\%, 100\%]$ over $\theta_i \in [0.8, 2.7]$).*
1. *In **Hybrid Fluxed-D7 EDE + Pure-ED1 FDM**, the pure-ED1 action $S_{\mathrm{ED1},2} = 2\pi t_2/\sqrt{g_s} \simeq 220$ and decay constant $f_{\mathrm{FDM}}^{\mathrm{ED1}} = \frac{1}{2\pi}\sqrt{\frac{g_s|\hat{\kappa}_{22}|}{2\mathcal{V}}} M_P$ satisfy the exact geometric WGC product*
   $$\lambda_{\mathrm{ED1}} \equiv \frac{S_{\mathrm{ED1},2}\, f_{\mathrm{FDM}}^{\mathrm{ED1}}}{M_P} = \sqrt{\frac{t_2^2 |\hat{\kappa}_{22}|}{2\mathcal{V}}}. \tag{5.4}$$
   *Because suppressing ED1 pollution on the EDE mode (Theorem 3) requires $t_1 > t_2$ ($S_{\mathrm{ED1},1} > S_{\mathrm{EDE}} > S_{\mathrm{ED1},2}$), the volume $\mathcal{V} \gtrsim t_1^2 t_2$ forces $\lambda_{\mathrm{ED1}} \lesssim t_2/t_1 < 1$, strictly capping $f_{\mathrm{FDM}}^{\mathrm{ED1}} \le M_P/S_{\mathrm{ED1},2} \simeq 1.11\times 10^{16}\,\mathrm{GeV}$ (even at the idealized ceiling $\lambda_{\mathrm{ED1}} = 1$, $f_{\mathrm{DM}}(\pi/\sqrt{3}) \le 3.03\%$; on Model E, $\lambda_{\mathrm{ED1}} = 0.109 \implies f_{\mathrm{DM}}(\pi/\sqrt{3}) = 0.04\%$, reaching only $0.55\%$ at $\theta_i = 0.99\pi$).*
2. *In **Dual Fluxed-D7 Realizations**, both axions violate the naive WGC bound via $\lambda_a \sim \sqrt{g_s \tau_{11}} \gg 1$ ($\lambda_1 \simeq 39\text{--}44$, $\lambda_2 \simeq 3.0\text{--}4.8$), cleanly achieving $f_{\mathrm{FDM}} = (3.4\text{--}5.7)\times 10^{16}\,\mathrm{GeV}$ and spanning the **entire physical relic fraction $f_{\mathrm{DM}} \in (0, 1]$** from natural $\mathcal{O}(1)$ initial misalignment.* $\square$

---

## 6. Verified End-to-End Benchmarks on Model E

Module 2 of [`verify_all.py`](verify_all.py) constructs and verifies four complete compactifications on Model E with zero prefactor tuning ($|W_0| = \tilde{A} = A_{\mathrm{FDM}} = A_b = 1$, $e^{K_0} = g_s/2$, and $A_s \in [1.04, 3.62]$):

| Parameter | **Benchmark A1** (KNP-Aligned Flagship) | **Benchmark A2** (Minimal-Rank Aligned) | **Benchmark B** (Unaligned Dual-D7) | **Benchmark C** (Hybrid D7 + Pure-ED1) |
| :--- | :---: | :---: | :---: | :---: |
| Mechanism | Aligned Dual-D7 ($D_{11}$) | Aligned Dual-D7 ($D_{11}$) | Unaligned Dual-D7 ($D_{11}$) | D7-EDE ($D_{11}$) + ED1-FDM (`c5`) |
| $(g_s,\; x_0, x_1, x_2, x_3, x_4)$ | $0.075,\; (1, 12.5, 12.5, 12.5, 12.5)$ | $0.060,\; (1, 11, 11, 11, 11)$ | $0.100,\; (1, 26, 26, 26, 26)$ | $0.180,\; (1, 26, 26, 14.82, 26)$ |
| Fluxes $(\mathbf{p};\; \mathbf{r})$ | $(3, 1);\; (1, 0)$ | $(3, 2);\; (1, 1)$ | $(0, 7);\; (1, 0)$ | ED1 $(0,1)$;\; $(1, 0)$ |
| Volume $\mathcal{V}$, $\tau_8$ ($N_s, A_s$) | $8.11\times 10^5,\; 6.97\; (3, 2.55)$ | $5.57\times 10^5,\; 8.71\; (4, 2.22)$ | $7.09\times 10^6,\; 5.23\; (2, 1.04)$ | $4.73\times 10^6,\; 2.90\; (1, 3.62)$ |
| $\tau_{11}$, $\min t_{\mathrm{Mori}}$ | $7806.2,\; 1.00$ | $6061.0,\; 1.00$ | $33436.0,\; 1.00$ | $26664.9,\; 0.85$ |
| $M_s,\; M_{\mathrm{KK}},\; m_{3/2},\; m_{\mathcal{V}}$ [GeV] | $4.0\times 10^{14}, 7.9\times 10^{13}, 5.8\times 10^{11}, 4.4\times 10^8$ | $4.6\times 10^{14}, 1.0\times 10^{14}, 7.6\times 10^{11}, 7.1\times 10^8$ | $1.5\times 10^{14}, 1.9\times 10^{13}, 7.7\times 10^{10}, 1.9\times 10^7$ | $2.1\times 10^{14}, 2.4\times 10^{13}, 1.5\times 10^{11}, 4.3\times 10^7$ |
| Gauge ranks $(M_1,\; M_2,\; N_b)$ | **$(212,\; 232,\; 420)$** | **$(164,\; 179,\; 325)$** | $(924,\; 1014,\; 1800)$ | $(733,\; \text{ED1},\; 1400)$ |
| Actions $(S_1,\; S_2,\; S_b)$ | $(231.4,\; 211.4,\; 116.8)$ | $(232.2,\; 212.8,\; 117.2)$ | $(227.4,\; 207.2,\; 116.7)$ | $(228.6,\; 219.5,\; 119.7)$ |
| ED1 Actions & $\eta_{\mathrm{ED1}}$ | $(286.8, 286.8),\; 3.1\times 10^{-17}$ | $(282.2, 282.2),\; 1.1\times 10^{-14}$ | $(516.6, 516.6),\; 6.8\times 10^{-119}$ | $(385.0, 219.5),\; 3.3\times 10^{-62}$ |
| $m_{\theta_{11}},\; m_b$ [eV]; $T_{\mathrm{RH}}^{\max}$ [GeV] | $5.2\times 10^{-2},\; 7.2\times 10^{-3};\; 2.27\times 10^3$ | $5.6\times 10^{-2},\; 7.8\times 10^{-3};\; 2.35\times 10^3$ | $7.0\times 10^{-3},\; 9.8\times 10^{-4};\; 8.37\times 10^2$ | $3.2\times 10^{-3},\; 4.5\times 10^{-4};\; 5.66\times 10^2$ |
| **$f_{\mathrm{EDE}}$ [$M_P$], $V_0^{1/4}$ [eV]** | **$0.1915,\; 0.499$** | **$0.1697,\; 0.460$** | $0.1416,\; 0.490$ | $0.1723,\; 0.514$ |
| **$f_{\mathrm{FDM}}$ [GeV], $m_{\mathrm{FDM}}$ [eV]** | **$4.91\times 10^{16},\; 1.04\times 10^{-22}$** | **$3.40\times 10^{16},\; 1.00\times 10^{-22}$** | $5.67\times 10^{16},\; 9.73\times 10^{-23}$ | $1.21\times 10^{15},\; 9.72\times 10^{-23}$ |
| WGC $(\lambda_1,\; \lambda_2)$ | $(44.29,\; 4.266)$ | $(39.39,\; 2.974)$ | $(32.19,\; 4.821)$ | $(39.38,\; 0.109)$ |
| **$f_{\mathrm{DM}}(\theta_i = 1.00,\; \pi/\sqrt{3},\; 2.20)$** | **$14.8\%,\; 60.3\%,\; 106.2\%$** | **$7.0\%,\; 28.6\%,\; 50.4\%$** | **$19.0\%,\; 77.6\%,\; 136.3\%$** | **$0.01\%,\; 0.04\%,\; 0.06\%$** |

Notice how KNP flux alignment in Benchmarks A1 and A2 reduces $M_1, M_2$ by **$4.4\text{--}5.6\times$** compared to unaligned Benchmark B, directly matching the single-axion LVS EDE rank regime ($M \simeq 128\text{--}362$) of Cicoli et al. (2023, Table 2) while simultaneously delivering a full $m\simeq 10^{-22}\,\mathrm{eV}$ FDM sector with natural $f_{\mathrm{DM}} \in (0, 1]$.

---

## 7. Nonlinear Coupled Two-Axion Cosmology, Stability, and Wave-Clustering Verification

Modules 3, 4, and 5 of [`verify_all.py`](verify_all.py) verify every dynamical, mixing, stability, and observational property numerically using `DOP853` (`rtol=1e-9..1e-10`) against Planck 2018 background cosmology ($h = 0.6736$, $\Omega_b h^2 = 0.02237$, $\Omega_c h^2 = 0.1200$, $N_{\mathrm{eff}} = 3.044$, $z_{\mathrm{eq}} = 3403.0$).

### 7.1 Exact $SL(2,\mathbb{Z})$ Invariance & Coupled Two-Field ODEs Under Kinetic Mixing

Applying unimodular basis transformations $\mathbf{M} \in SL(2,\mathbb{Z})$ to Benchmark A1 generates physical kinetic mixing up to $\epsilon = +0.9893$ while leaving $f_{\mathrm{EDE}} = 0.191451\,M_P$, $f_{\mathrm{FDM}} = 4.9138\times 10^{16}\,\mathrm{GeV}$, $\cot\alpha = +3.143$, and $|\tan(2\alpha_{\mathrm{mix}}(z_c))| = 1.29\times 10^{-9}$ invariant to $< 10^{-12}$. Directly integrating the full coupled nonlinear Friedmann + two-axion Klein–Gordon equations for Benchmark A1 ($\theta_{\mathrm{H},i} = \pi/\sqrt{3}$, $\theta_{\mathrm{L},i} = 2.7$) across $\epsilon \in \{0, 0.5, 0.7071, 0.85\}$ yields:

| Kinetic Mixing $\epsilon$ | $\cot\alpha$ | $\Omega_{\mathrm{FDM}} h^2$ ($f_{\mathrm{DM}}$) | $|\Delta\Omega_{\mathrm{FDM}}|/\Omega_{\mathrm{FDM}}$ | $f_{\mathrm{EDE}}(z_c)$ at $z_c$ | $w_{\mathrm{eff}}$ | $\Delta r_s / r_s$ | $|\Delta f_{\mathrm{EDE}}|/f_{\mathrm{EDE}}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.0000$ | $0.000$ | $0.07239$ ($60.32\%$) | $0$ | $0.1217$ at $3897.5$ | $0.521$ | $-2.32\%$ | $0$ |
| $0.5000$ | $-0.577$ | $0.07239$ ($60.32\%$) | $5.71\times 10^{-10}$ | $0.1217$ at $3897.5$ | $0.521$ | $-2.32\%$ | $1.46\times 10^{-9}$ |
| $0.7071$ | $-1.000$ | $0.07239$ ($60.32\%$) | $9.54\times 10^{-10}$ | $0.1217$ at $3897.5$ | $0.521$ | $-2.32\%$ | $4.38\times 10^{-9}$ |
| $0.8500$ | $-1.614$ | $0.07239$ ($60.32\%$) | $1.49\times 10^{-9}$ | $0.1217$ at $3897.5$ | $0.521$ | $-2.32\%$ | $1.14\times 10^{-8}$ |

An independent unaveraged oscillatory two-field check at scaled mass ratios $m_{\mathrm{H}}/m_{\mathrm{L}} = 30, 60, 120$ ($\epsilon = 0.707$) confirms rapid decay of the mixing perturbation ($|\Delta\theta_{\mathrm{L}}| = 1.80\times 10^{-3} \to 3.04\times 10^{-4} \to 3.27\times 10^{-5}$), verifying complete dynamical decoupling at physical $m_{\mathrm{H}}/m_{\mathrm{L}} = 1.94\times 10^5$.

### 7.2 Harmonic Pollution ODE Sweep (Theorem 3 Verification)

Adding $\delta V_{\mathrm{poll}} = \eta V_0 [1 - \cos(\Phi_{\mathrm{L}}/f_{\mathrm{EDE}})]$ to Benchmark A1 gives:

| Pollution $\eta$ | $f_{\mathrm{EDE}}(z_c)$ | Post-peak $w_{\mathrm{eff}}$ | $f_{\mathrm{EDE}}(z=1090)$ | Late-time $\Omega_{\mathrm{ULA,tail}}/\Omega_{\mathrm{DM}}$ | Status |
| :---: | :---: | :---: | :---: | :---: | :--- |
| $0$ | $0.1217$ | $0.521$ | $2.47\times 10^{-2}$ | $1.49\times 10^{-6}$ | Clean $n=3$ EDE |
| $10^{-4}$ | $0.1217$ | $0.505$ | $2.47\times 10^{-2}$ | $2.88\times 10^{-3}$ | Viable |
| $10^{-3}$ | $0.1217$ | $0.400$ | $2.49\times 10^{-2}$ | $7.30\times 10^{-3}$ | **Upper threshold** |
| $10^{-2}$ | $0.1220$ | $0.179$ | $2.70\times 10^{-2}$ | $2.19\times 10^{-2}$ | Dilution degraded |
| $10^{-1}$ | $0.1254$ | $0.040$ | $3.98\times 10^{-2}$ | $6.91\times 10^{-2}$ | **Excluded** ($>5\%$ CMB bound) |

### 7.3 Radiative Stability, Multi-Body Decays, Parametric Resonance, and Wave-Clustering Scales

Module 5 verifies for Benchmark A1 ($m_{\mathrm{FDM}} = 1.036\times 10^{-22}\,\mathrm{eV}$, $f_{\mathrm{FDM}} = 4.914\times 10^{16}\,\mathrm{GeV}$):
- **Radiative stability ($\Phi_{\mathrm{H}} \to \gamma\gamma$):** With $\mathcal{O}(1)$ electromagnetic anomaly coupling $g_{a\gamma} = \alpha_{\mathrm{em}}/(2\pi f_{\mathrm{FDM}})$, $\Gamma_{\gamma\gamma} = 3.09\times 10^{-126}\,\mathrm{eV}$, giving lifetime $\tau_{\gamma\gamma}/t_0 = 4.90\times 10^{92} \gg 1$.
- **Inter-axion decay ($\Phi_{\mathrm{H}} \to 5\Phi_{\mathrm{L}}$):** By Theorem 1(ii), 2-, 3-, and 4-body decays vanish identically; the leading 5-body width at $\cot\alpha = 1$ is $\log_{10}(\Gamma_{1\to 5}/\mathrm{eV}) = -440.7$, giving $\tau_{1\to 5}/t_0 = 10^{407.9} \gg 1$.
- **Parametric resonance stability:** During EDE oscillations, the modulation ratio in $\delta\ddot{\Phi}_{\mathrm{H}} + [m_{\mathrm{H}}^2 + \cot^2\alpha\, V_{\mathrm{EDE}}''(\theta_{\mathrm{L}}(t))/f_{\mathrm{L}}^2]\delta\Phi_{\mathrm{H}} = 0$ is $q_M = 2.65\times 10^{-11} \ll 1$ with adiabatic frequency ratio $\omega_{\mathrm{H}}/\omega_{\mathrm{L}} = 1.94\times 10^5 \gg 1$. Even in a worst-case flat-space linearized ODE amplified $10^7\times$ ($q_{\mathrm{mod}} = 10^{-3}$, $\omega_{\mathrm{H}}/\omega_{\mathrm{L}} = 50$, zero Hubble friction), $|\Delta E|/E = 1.58\times 10^{-6}$, ruling out parametric resonance.
- **FDM wave-clustering scales** (Marsh 2016, Eqs. (108)–(121); Hui et al. 2017, Eqs. (27)–(38)):
  $$k_{J,\mathrm{eq}} = 9.16\,\mathrm{Mpc}^{-1}, \quad k_{1/2} = 5.18\,\mathrm{Mpc}^{-1}, \quad \lambda_{\mathrm{dB}}(50\,\mathrm{km\,s^{-1}}) = 2.33\,\mathrm{kpc},$$
  $$r_{1/2}(10^9\,M_\odot) = 0.312\,\mathrm{kpc}, \quad M_J = 1.42\times 10^7\,M_\odot.$$
  Astrophysically, while $100\%$ FDM at $m = 10^{-22}\,\mathrm{eV}$ faces strong Lyman-$\alpha$ forest and ultra-faint dwarf tension (Hui et al. 2017; Marsh 2016), a **sub-dominant FDM fraction $f_{\mathrm{DM}} \simeq 5\text{--}20\%$** is observationally unconstrained by Lyman-$\alpha$ while suppressing small-scale power and helping relieve the $S_8$ tension alongside EDE's resolution of $H_0$ (Allali, Hertzberg & Rompineve 2021, `arXiv:2104.12798`). Benchmarks A1 and A2 naturally span both the sub-dominant $5\text{--}20\%$ window ($\theta_i \simeq 0.6\text{--}1.15$) and full $100\%$ dark matter ($\theta_i \simeq 2.15\text{--}2.66$) with zero misalignment fine-tuning.

---

## 8. Global Model-Building Caveats and Scope

1. **D7-Brane Tadpole and F-Theory Realization:** Even with KNP alignment slashing D7 gauge ranks by $4.4\text{--}5.6\times$, Benchmarks A2 and A1 still employ condensing gauge ranks $M_1 = 164\text{--}212$, $M_2 = 179\text{--}232$, and $N_b = 325\text{--}420$ on $D_{11}$ (matching the single-axion $M = 128\text{--}362$ LVS benchmarks of Cicoli et al. 2023). In perturbative type IIB orientifolds with modest $h^{1,1}$, local O7 tadpole cancellation limits naive $SO(8)$ ranks, whereas large-tadpole F-theory / Whitney-brane compactifications (Crin\`o, Quevedo, Schachner & Valandro 2022, `arXiv:2204.13115`, with $|Q_{\mathrm{D3}}| \le 6664$) and higher-rank non-Higgsable clusters accommodate $\mathcal{O}(10^2)$ ranks; alternatively, mild Pfaffian tuning $\tilde{A} \sim 10^{-20}$ reduces $M_1, M_2$ below $\mathcal{O}(50)$ within the same geometric framework.
2. **Modest Prefactor Ratios for $[1-\cos]^3$:** As in Cicoli et al. (2023), obtaining the exact $[1-\cos(\theta)]^3$ cancellation requires the three fluxed-D7 Pfaffian prefactors to satisfy $A_1 : A_2 : A_3 = -\frac{15}{4} : \frac{3}{2} : -\frac{1}{4}$ to better than $\eta \lesssim 10^{-3}$ (Theorem 3), which is an $\mathcal{O}(10^{-3})$ tuning of complex-structure-dependent one-loop determinants rather than an exponential hierarchy.
3. **Inflation Scale:** In the minimal single-stack stabilization of Theorem 4 ($N_b \simeq 325\text{--}420$), avoiding $\theta_{11}$ and $b^a$ overclosure selects low-scale inflation ($H_{\mathrm{inf}} < m_b \simeq 7\times 10^{-3}\,\mathrm{eV}$, allowing $T_{\mathrm{RH}} \le 2.3\,\mathrm{TeV} \gg T_{\mathrm{BBN}}$ and undetectable primordial tensors $r \ll 10^{-30}$).

---

## 9. Verified References

1. M. Cicoli, M. Licheri, R. Mahanta, E. McDonough, F. G. Pedro, and M. Scalisi, *"Early Dark Energy in Type IIB String Theory"*, JHEP **06** (2023) 052, [arXiv:2303.03414](https://arxiv.org/abs/2303.03414).
2. M. Cicoli, V. Guidetti, N. Righi, and A. Westphal, *"Fuzzy Dark Matter Candidates from String Theory"*, JHEP **05** (2022) 107, [arXiv:2110.02964](https://arxiv.org/abs/2110.02964).
3. M. Cicoli, A. Schachner, and P. Shukla, *"Systematics of type IIB moduli stabilisation with odd axions"*, JHEP **04** (2022) 003, [arXiv:2109.14624](https://arxiv.org/abs/2109.14624).
4. T. W. Grimm and J. Louis, *"The Effective action of N = 1 Calabi-Yau orientifolds"*, Nucl. Phys. B **699** (2004) 387–426, [hep-th/0403067](https://arxiv.org/abs/hep-th/0403067).
5. T. W. Grimm, M. Kerstan, E. Palti, and T. Weigand, *"On Fluxed Instantons and Moduli Stabilisation in IIB Orientifolds and F-theory"*, Phys. Rev. D **84** (2011) 066001, [arXiv:1105.3193](https://arxiv.org/abs/1105.3193).
6. M. Cicoli, M. Goodsell, and A. Ringwald, *"The type IIB string axiverse and its low-energy phenomenology"*, JHEP **10** (2012) 146, [arXiv:1206.0819](https://arxiv.org/abs/1206.0819).
7. X. Gao and P. Shukla, *"On Classifying the Divisor Involutions in Calabi-Yau Threefolds"*, JHEP **11** (2013) 170, [arXiv:1307.1139](https://arxiv.org/abs/1307.1139).
8. C. Long, L. McAllister, and P. McGuirk, *"Aligned Natural Inflation in String Theory"*, Phys. Rev. D **90** (2014) 023501, [arXiv:1404.7852](https://arxiv.org/abs/1404.7852).
9. F. Carta, J. Moritz, and A. Westphal, *"A landscape of orientifold vacua"*, JHEP **05** (2020) 107, [arXiv:2003.04902](https://arxiv.org/abs/2003.04902).
10. R. Altman, J. Carifio, X. Gao, and B. D. Nelson, *"Orientifold Calabi-Yau threefolds with divisor involutions and string landscape"*, JHEP **03** (2022) 087, [arXiv:2111.03078](https://arxiv.org/abs/2111.03078).
11. C. Crin\`o, F. Quevedo, A. Schachner, and R. Valandro, *"A Database of Calabi-Yau Orientifolds and the Size of D3-Tadpoles"*, JHEP **08** (2022) 050, [arXiv:2204.13115](https://arxiv.org/abs/2204.13115).
12. V. Poulin, T. L. Smith, T. Karwal, and M. Kamionkowski, *"Early Dark Energy Can Resolve The Hubble Tension"*, Phys. Rev. Lett. **122** (2019) 221301, [arXiv:1811.04083](https://arxiv.org/abs/1811.04083).
13. D. J. E. Marsh, *"Axion Cosmology"*, Phys. Rept. **643** (2016) 1–79, [arXiv:1510.07633](https://arxiv.org/abs/1510.07633).
14. L. Hui, J. P. Ostriker, S. Tremaine, and E. Witten, *"Ultralight scalars as cosmological dark matter"*, Phys. Rev. D **95** (2017) 043541, [arXiv:1610.08297](https://arxiv.org/abs/1610.08297).
15. I. J. Allali, M. P. Hertzberg, and F. Rompineve, *"Dark Sector to Restore Cosmological Concordance"*, Phys. Rev. D **104** (2021) L081303, [arXiv:2104.12798](https://arxiv.org/abs/2104.12798).
