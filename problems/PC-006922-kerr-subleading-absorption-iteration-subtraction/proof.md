# Iteration Subtraction for Subleading Kerr Absorption in Two-Body Scattering

**Problem:** Physics Commons `PC-006922` (`PC-6922`)  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## Executive Summary

We resolve both parts of `PC-006922` completely:

1. **Exact Two-Stage Iteration-Subtraction Prescription (Theorem 1):** Starting from the Mano–Suzuki–Takasugi (MST) / Nekrasov–Shatashvili (NS) partial-wave $S$-matrix ${}_s\mathsf{S}_{\ell m}^P(\omega) = {}_s\eta_{\ell m}(\omega)\exp[2i({}_s\delta_{\ell m}^{\mathrm{FZ},P}(\omega) + {}_s\delta_{\ell m}^{\mathrm{NZ}}(\omega))]$, we classify all subleading $\mathcal{O}(G)$ mixed terms multiplying leading horizon absorption into two distinct classes:
   - **Type I (Far-Zone Phase $\times$ Absorption Iteration):** $2i\,\varepsilon^{n_0+1}\,{}_s\delta_{\ell m}^{\mathrm{FZ},P,(1)}\,{}_s\beta_{\ell m}^{(n_0)}$, encompassing the infrared-divergent Weinberg Coulomb phase, finite digamma phase, and Teukolsky–Starobinsky parity-splitting phase (which generates a finite, IR-free helicity-reversing mixed term $\langle h'=-2|S-1|h=+2\rangle|_{\mathcal{O}(\varepsilon^6,\mathrm{abs})} = \frac{i}{4}\,{}_{-2}\beta_{2,m}^{(5)}\varepsilon^6$, reproduced identically by the 1-loop EFT unitarity cut). All Type I iterations are stripped to all orders by distorted-wave far-zone removal ${}_s\mathsf{S}_{\ell m}^{\mathrm{NZ}} = e^{-i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P}}\,{}_s\mathsf{S}_{\ell m}^P\,e^{-i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P}}$.
   - **Type II (On-Shell 1-Loop Sommerfeld Tail Inside $\eta_{\ell m}$):** $+\pi\,\mathrm{sgn}(\omega)\,\varepsilon^{n_0+1}\,{}_s\beta_{\ell m}^{(n_0)}$ inside ${}_s\eta_{\ell m}$ itself, arising from the real part of the same 1-loop gravitational rescattering diagram. Subtracting it isolates the scheme-independent local NLO absorptive Wilson coefficients ${}_s\beta_{\ell m}^{(n_0+1),\mathrm{local}}$.
   - We prove **${}_{-2}\beta_{2,m}^{(6),\mathrm{odd}}(\chi) \equiv \pi\,{}_{-2}\beta_{2,m}^{(5)}(\chi)$** identically, establishing **${}_{-2}\beta_{2,m}^{(6),\mathrm{odd},\mathrm{local}} \equiv 0$**. Consequently, the unsubtracted coefficients $c_{5,1}, c_{5,3}$ in `arXiv:2411.03382` Eqs. (28)–(31)—which generated spurious parity-violating terms $A_{5,2}, A_{5,4}, A_{5,7} \neq 0$ in Eq. (86)—must be set to $c_{5,1}^{\mathrm{local}} = c_{5,3}^{\mathrm{local}} = 0$, restoring exact parity invariance of general relativity.
   - We also prove the **Duhamel Projection Lemma (Lemma 2.1)** resolving the $\frac{1}{3}$ vs. $\frac{1}{2}$ tension between in-in worldline QFT and exponential/Magnusian matching noted in `arXiv:2611.31377`.

2. **Cancellation vs. Survival of Mixed Terms in Two-Body Observables (Theorem 2):** We derive the exact closed-form 1PM horizon Green's kernels ${}_0 K_0^H(\rho)$ and ${}_{-2} K_2^H(\rho)$ from both radial black-hole perturbation ODEs and the 1-loop worldline EFT tail diagram. While far-zone IR phases cancel identically out of inclusive observables, the $\pi\varepsilon$ Sommerfeld tail exhibits a sharp dynamical transition governed by $e^{-2i\rho}E_1(-2i\rho)$ ($\rho = \omega r$):
   - In the **near-zone / post-Newtonian limit** ($\rho \to 0^+$, $v \to 0$), the $+\frac{\pi}{2}$ from the Wronskian normalization cancels identically against $-\frac{\pi}{2}$ from $E_1(-2i\rho)$ (leaving $\mathcal{O}(v^2)$ suppression), explaining the absence of any $\pi$-tail term at 1PN in Tagoshi–Mano–Takasugi / `arXiv:2212.13095` Eq. (59).
   - In the **ultrarelativistic / wave-zone limit** ($\gamma \to \infty$, $\rho \gg 1$), $e^{-2i\rho}E_1(-2i\rho) \to 0$ and the tail **survives and saturates** to the full on-shell Sommerfeld enhancement $(1 + \pi\varepsilon)$, dominating the subleading probe odd-in-$\chi$ mass change at $\mathcal{O}(\gamma^4)$.

3. **Complete First Subleading $\mathcal{O}(G^7)$ Two-Body Kerr Mass Change $\Delta M_1^{(7)}$ and Spin Change $\Delta S_1^{(7)}$ (Theorem 3):** Applying the prescription, we compute all three physical sectors of $\Delta M_1^{(7)}$ (one power of $G$ beyond the known leading-order $\mathcal{O}(G^6)$ Kerr mass change) and the corresponding $\mathcal{O}(G^7)$ spin change $\Delta S_1^{(7)}$:
   - **Sector A (Even-in-$\chi$, $\mathcal{O}(G^7 m_1^6 m_2^2 / b^7)$):** Exact closed form for all $\chi \in (-1,1)$ (aligned and generic spin), matching Method 1 (iteration-subtracted EFT/KMOC) and Method 2 (direct Teukolsky $\ell=2$ mode integrals) identically on every horizon-dissipation structure $C_1, C_2, \kappa$ and the full Schwarzschild limit (with the residual being purely $\mathcal{O}(\chi^2, \chi^4)$ polynomial $(a\omega)^1$ spheroidal/spin-multipole mixing), yielding smooth Schwarzschild limits $\frac{5\pi}{16}\sqrt{\gamma^2-1}(21\gamma^4-14\gamma^2+1)$ and $\frac{\pi}{2}\gamma(7\gamma^2-3)$ matching `arXiv:2602.05766` Eqs. (4.18)–(4.19).
   - **Sector B (Odd-in-$\chi$ Recoil, $\mathcal{O}(G^7 m_1^5 m_2^3 / b^7)$ and $\mathcal{O}(G^7 m_1^5 m_2^3 / b^6)$):** Exact closed forms for $\Delta M_1^{(7),\mathrm{recoil}}$ and $\Delta S_1^{(7),\mathrm{recoil}}$ from Marck's Schwarzschild tidal tensors, verified to $<10^{-8}$ against exact non-perturbative Schwarzschild geodesics.
   - **Sector C (Odd-in-$\chi$ Probe, $\mathcal{O}(G^7 m_1^6 m_2^2 / b^7)$):** Exact 1PM Teukolsky horizon-flux integral evaluated to 14 digits across $\gamma \in [1.0005, 10]$, reproducing exact 0PN Newtonian mass symmetry with Sector B, exact 1PN probe-minus-recoil difference $-\frac{128}{35}\chi(1+3\chi^2)$ matching `arXiv:2212.13095` Eq. (57), and exact closed-form ultrarelativistic Sommerfeld tail asymptotics $\Delta M_1^{(7),\mathrm{probe, odd}} \sim -\frac{1024 G^7 m_1^6 m_2^2 \chi \gamma^4}{225 b^7}(8+9\chi^2)$.
   - **Exact Scalar ($s=0$) Companion Benchmark ($\mathcal{O}(G^3)$):** Exact closed-form recoil and keyhole-residue non-tail probe ratios, verified to $<6 \times 10^{-7}$ across $\gamma \in [1.01, 20]$ ($< 5 \times 10^{-12}$ at $\gamma = 1.01$).

---

## 1. Setup, Conventions, and Exact Partial-Wave Expansion

Consider a massless wave of spin weight $s \in \{0, -1, -2\}$ and frequency $\omega > 0$ scattering elastically off a Kerr black hole of mass $M$ and angular momentum $S = G M^2 \chi$ ($a = G M \chi$, $|\chi| < 1$, $\kappa = \sqrt{1 - \chi^2}$). Define the dimensionless post-Minkowskian frequency parameter
$$
\varepsilon := 2 G M \omega, \qquad \bar{a} := \frac{a}{2GM} = \frac{\chi}{2}.
$$
Following `arXiv:2411.03382` [1] and `arXiv:2611.31377` [3], the helicity-preserving ($f$) and helicity-reversing ($g$) elastic wave-scattering amplitudes decompose into spin-weighted spheroidal harmonics ${}_s S_{\ell m}(\theta; a\omega)$ and parity eigenstates $P = \pm 1$:
$$
f(\Omega) = \frac{\pi}{i\omega} \sum_{\ell \ge |s|} \sum_{m=-\ell}^{\ell} {}_s S_{\ell m}(\gamma; a\omega)\,{}_s S_{\ell m}(\theta; a\omega) e^{im\phi} \sum_{P=\pm 1} \big({}_s\mathsf{S}_{\ell m}^P(\omega) - 1\big),
$$
$$
g(\Omega) = \frac{\pi}{i\omega} \sum_{\ell \ge |s|} \sum_{m=-\ell}^{\ell} {}_s S_{\ell m}(\gamma; a\omega)\,{}_s S_{\ell m}(\pi-\theta; a\omega) e^{im\phi} (-1)^\ell \sum_{P=\pm 1} P\big({}_s\mathsf{S}_{\ell m}^P(\omega) - 1\big),
$$
where the partial-wave $S$-matrix element factorizes into a real absorption/superradiance factor ${}_s\eta_{\ell m}(\omega) > 0$ and real far-zone and near-zone phase shifts:
$$
{}_s\mathsf{S}_{\ell m}^P(\omega) = {}_s\eta_{\ell m}(\omega)\,\exp\!\Big[2i\big({}_s\delta_{\ell m}^{\mathrm{FZ},P}(\omega) + {}_s\delta_{\ell m}^{\mathrm{NZ}}(\omega)\big)\Big].
\tag{1.1}
$$
Here ${}_s\eta_{\ell m} < 1$ corresponds to net horizon absorption, while ${}_s\eta_{\ell m} > 1$ corresponds to superradiant amplification ($\omega < m\Omega_H$, where $\Omega_H = \frac{\chi}{2GM(1+\kappa)}$ is the horizon angular velocity).

### 1.1 Exact Low-Frequency MST / NS Expansions

From the MST / Nekrasov–Shatashvili connection formulas (`arXiv:2411.03382` Eq. (24) [1], `arXiv:2307.10391` [6], `arXiv:2611.31377` App. D [3]), the low-frequency expansion of ${}_s\eta_{\ell m}(\omega)$ takes the form
$$
{}_s\eta_{\ell m}(\omega) = 1 + {}_s\beta_{\ell m}^{(n_0)}(\chi)\,\varepsilon^{n_0} + {}_s\beta_{\ell m}^{(n_0+1)}(\chi)\,\varepsilon^{n_0+1} + \mathcal{O}(\varepsilon^{n_0+2}),
\tag{1.2}
$$
with $n_0 = 2\ell + 1$ for spinning Kerr modes ($m\chi \neq 0$, $|s| \ge 1$) and $n_0 = 2$ for scalar $s=0, \ell=0$:
- **Scalar ($s=0, \ell=0$):** ${}_0\eta_{0,0}(\omega) = 1 - \varepsilon^2 - \pi\varepsilon^3 + \mathcal{O}(\varepsilon^4)$ (for $\chi = 0$; for Kerr, ${}_0\beta_{0,0}^{(2)} = -\frac{1+\kappa}{2}$, ${}_0\beta_{0,0}^{(3)} = -\pi\frac{1+\kappa}{2}$).
- **Gravitational quadrupole ($s=-2, \ell=2$, $n_0 = 5$):**
  $$
  {}_{-2}\beta_{2,m}^{(5)}(\chi) = \frac{m\chi}{900}\big[(m^2 - 4)\chi^2 + 4\big]\big[(m^2 - 1)\chi^2 + 1\big],
  \tag{1.3}
  $$
  and at subleading order $\mathcal{O}(\varepsilon^6)$ (`arXiv:2411.03382` Eq. (24)):
  $$
  \begin{aligned}
  {}_{-2}\beta_{2,m}^{(6)}(\chi) &= \frac{1}{8100}\Big[45\pi\kappa^2 m^3\chi^3 + 36\kappa^4(\pi m\chi - 1) \\
  &\quad - 9\pi m\chi\big(4\kappa^4 + m^4\chi^4 + 5\kappa^2 m^2\chi^2\big)\coth\!\Big(\frac{\pi m\chi}{\kappa}\Big) \\
  &\quad + m^2\chi^2\Big(\chi^2\big(9\pi m^3\chi - 20m^2 + 5(m^4 - 5m^2 + 4)\chi^2 + 95\big) - 115\Big)\Big].
  \end{aligned}
  \tag{1.4}
  $$
Meanwhile, the leading $\mathcal{O}(\varepsilon)$ far-zone phase shift is (`arXiv:2611.31377` Eq. (D2) [3], `arXiv:2610.40101` Eq. (B10) [2]):
$$
{}_{-2}\delta_{\ell m}^{\mathrm{FZ},P,(1)} = \delta_{\mathrm{IR}}(\omega) - \frac{1}{2} - \frac{1}{2}\Psi_0(\ell) + \frac{3P}{L(L-2)}, \qquad L = \ell(\ell+1),
\tag{1.5}
$$
where $\delta_{\mathrm{IR}}(\omega) = -\frac{1}{2\epsilon_{\mathrm{IR}}} + \ln\frac{2\omega}{\mu}$ (in dimensional regularization $d = 4 - 2\epsilon_{\mathrm{IR}}$, matching the logarithmic phase $\ln(2\varepsilon)$ in the asymptotic radial coordinate) and for $\ell = 2$:
$$
-\frac{1}{2} - \frac{1}{2}\Psi_0(2) = \frac{\gamma_E}{2} - \frac{11}{12} \quad\text{(in } 2\delta\text{: } \gamma_E - \frac{11}{6}\text{; cf. } \psi(3) = \frac{3}{2}-\gamma_E\text{)}, \qquad \frac{3P}{L(L-2)} = \frac{P}{8}.
\tag{1.6}
$$

### 1.2 Exact Parity Separation of NLO Horizon Absorption

**Lemma 1.1 (Exact Odd-in-$m$ Tail Identity).** *Decompose ${}_{-2}\beta_{2,m}^{(6)}(\chi) = {}_{-2}\beta_{2,m}^{(6),\mathrm{even}}(\chi) + {}_{-2}\beta_{2,m}^{(6),\mathrm{odd}}(\chi)$ into parts even and odd under $m \mapsto -m$. Then identically for all $m \in \mathbb{Z}$ and $\chi \in (-1,1)$,*
$$
{}_{-2}\beta_{2,m}^{(6),\mathrm{odd}}(\chi) \equiv \pi\,{}_{-2}\beta_{2,m}^{(5)}(\chi).
\tag{1.7}
$$
*Moreover, the even-in-$m$ components reduce linearly to the three basis functions $C_1 := \pi\chi\coth(\pi\chi/\kappa)$, $C_2 := 2\pi\chi\coth(2\pi\chi/\kappa)$, and $\kappa = \sqrt{1-\chi^2}$:*
$$
\begin{aligned}
{}_{-2}\beta_{2,0}^{(6),\mathrm{even}}(\chi) &= -\frac{(1-\chi^2)^2(1+\kappa)}{225}, \\
{}_{-2}\beta_{2,\pm 1}^{(6),\mathrm{even}}(\chi) &= \frac{13\chi^4}{2700} - \frac{43\chi^2}{8100} - \frac{1}{225} + \left(\frac{\chi^2}{300} - \frac{1}{225}\right) C_1, \\
{}_{-2}\beta_{2,\pm 2}^{(6),\mathrm{even}}(\chi) &= \frac{2\chi^4}{675} - \frac{97\chi^2}{2025} - \frac{1}{225} - \left(\frac{\chi^2}{75} + \frac{1}{225}\right) C_2.
\end{aligned}
\tag{1.8}
$$

*Proof.* Under $m \mapsto -m$, the term $m\chi\coth(\pi m\chi/\kappa)$ is strictly even, as are $36\kappa^4(-1)$ and all terms containing even powers of $m$ in Eq. (1.4). Collecting the remaining odd-in-$m$ terms in Eq. (1.4) gives
$$
\begin{aligned}
{}_{-2}\beta_{2,m}^{(6),\mathrm{odd}}(\chi) &= \frac{\pi m\chi}{8100}\Big[45\kappa^2 m^2\chi^2 + 36\kappa^4 + 9 m^4\chi^4\Big] \\
&= \frac{\pi m\chi}{900}\Big[5(1-\chi^2)m^2\chi^2 + 4(1-\chi^2)^2 + m^4\chi^4\Big] \\
&= \frac{\pi m\chi}{900}\big[(m^2-4)\chi^2 + 4\big]\big[(m^2-1)\chi^2 + 1\big] = \pi\,{}_{-2}\beta_{2,m}^{(5)}(\chi).
\end{aligned}
$$
Evaluating the even part at $m = 0, \pm 1, \pm 2$ (using $\lim_{m\to 0} \pi m\chi\coth(\pi m\chi/\kappa) = \kappa$) yields Eq. (1.8). $\square$

**Physical origin & direct ODE verification:** In the MST / Coulomb wave transmission coefficient, the universal far-zone Coulomb normalization factor $|\Gamma(1 + i\varepsilon)|^{-2} = \frac{e^{2\pi\varepsilon} - 1}{2\pi\varepsilon} = 1 + \pi\varepsilon + \frac{2\pi^2}{3}\varepsilon^2 + \mathcal{O}(\varepsilon^3)$ multiplies the entire leading transmission probability for every spin $s$ and multipole $\ell$ (for general frequency sign, $1 + \pi\,\mathrm{sgn}(\omega)\,\varepsilon$). In Suite 1c of `verify_all.py`, we directly integrate the exact Kerr radial Teukolsky ODE ($s=-2, \ell=2$, with exact spin-weighted spheroidal eigenvalues $\lambda_{-2,2,m}(a\omega)$ and the exact Teukolsky–Press transmission relation) across $\chi \in \{0.0, 0.5, 0.8\}$ and $m \in \{+2, +1, -2\}$, confirming both Eqs. (1.3) and (1.4) directly from the PDE without invoking MST or NS formulas (3-point Richardson extrapolation eliminating $\mathcal{O}(\varepsilon)$ and $\mathcal{O}(\varepsilon\ln\varepsilon)$ matches ${}_{-2}\beta_{2,m}^{(6)}$ to $8.6 \times 10^{-5} - 2.8 \times 10^{-4}$ across all modes).

---

## 2. Theorem 1: Exact Two-Stage Iteration-Subtraction Prescription

Expanding the partial-wave $S$-matrix (1.1) through subleading absorption order $\mathcal{O}(\varepsilon^{n_0 + 1})$ yields
$$
{}_s\mathsf{S}_{\ell m}^P(\omega) - 1 = \underbrace{\big(e^{2i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P}} - 1\big)}_{\text{purely conservative}} + \underbrace{{}_s\beta_{\ell m}^{(n_0)}\varepsilon^{n_0}}_{\text{LO absorption}} + \underbrace{2i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P,(1)}\,{}_s\beta_{\ell m}^{(n_0)}\varepsilon^{n_0+1}}_{\text{Type I: far-zone phase }\times\text{ LO abs}} + \underbrace{\pi\,\mathrm{sgn}(\omega)\,{}_s\beta_{\ell m}^{(n_0)}\varepsilon^{n_0+1}}_{\text{Type II: 1-loop Sommerfeld tail}} + \underbrace{{}_s\beta_{\ell m}^{(n_0+1),\mathrm{local}}\varepsilon^{n_0+1}}_{\text{genuine NLO local absorption}} + \dots
\tag{2.1}
$$

### 2.1 Classification of Mixed Terms and 1-Loop EFT Origin

In the worldline effective field theory (EFT) of a spinning black hole coupled to gravitons via tidal operators $S_{\mathrm{int}} = \int d\tau\,(Q^E_{ij} E^{ij} + Q^B_{ij} B^{ij} + \dots)$ (`arXiv:2212.13095` [7], `arXiv:2307.10391` [6], `arXiv:2411.03382` [1]), the 1-loop gravitational rescattering of an incoming or outgoing massless wave off the black hole's static $GM/r$ potential multiplying the leading-order absorptive insertion produces a universal factor (`arXiv:2307.10391` Eq. (3.11) [6], `arXiv:2610.40101` Sec. 4.3 & App. B [2]):
$$
\mathcal{A}_{\mathrm{1\text{-}loop}}^{\mathrm{tail+IR}}(\omega) = \varepsilon\left[\pi\,\mathrm{sgn}(\omega) + i\left(-\frac{1}{\epsilon_{\mathrm{IR}}} + 2\ln\frac{2\omega}{\mu} + c_{\mathrm{scheme}}\right)\right]\mathcal{A}_{\mathrm{abs}}^{\mathrm{LO}}(\omega) + \mathcal{A}_{\mathrm{1\text{-}loop}}^{\mathrm{helicity\text{-}flip}}(\omega).
\tag{2.2}
$$
Comparing Eqs. (2.1) and (2.2) reveals that **both** the imaginary Type I phase mixing **and** the real Type II $\pi\varepsilon$ enhancement originate from the *exact same* 1-loop EFT iteration diagrams (the absorptive cut of the 1-loop triangle/bubble rescattering diagrams in the $s$- and $u$-channels).

**Explicit Helicity-Reversing Cut Check:** For $s=-2, \ell=2$, Eq. (1.5) gives ${}_{-2}\delta_{2,m}^{\mathrm{FZ},P,(1)} = \delta_{\mathrm{even}} + \frac{P}{8}$. Although LO absorption is strictly helicity-preserving ($\langle h'=-2|T_{\mathrm{abs}}^{\mathrm{LO}}|h=+2\rangle = 0$), the parity-odd phase $\frac{P}{8}$ generates a **finite, IR-divergent-free mixed term in the helicity-reversing channel**:
$$
\langle h'=-2 | \mathsf{S} - 1 | h=+2 \rangle\Big|_{\mathcal{O}(\varepsilon^6,\mathrm{abs})} = \frac{1}{2}\big({}_{-2}\mathsf{S}_{2,m}^{P=+1} - {}_{-2}\mathsf{S}_{2,m}^{P=-1}\big)\Big|_{\mathcal{O}(\varepsilon^6,\mathrm{abs})} = \frac{i}{4}\,{}_{-2}\beta_{2,m}^{(5)}\,\varepsilon^6
\tag{2.3}
$$
(giving $\frac{i}{2}\,{}_{-2}\beta_{2,m}^{(5)}\varepsilon^6$ in the parity sum of $g(\Omega)$). In the EFT, the tree-level Schwarzschild Compton amplitude has helicity-flip partial wave $\langle h'=-2|iT_{\mathrm{cons}}^{\mathrm{tree}}|h=+2\rangle = \frac{i}{4}\varepsilon$ and diagonal LO absorption $\langle h|iT_{\mathrm{abs}}^{\mathrm{LO}}|h\rangle = {}_{-2}\beta_{2,m}^{(5)}\varepsilon^5$. The 1-loop $s$-channel unitarity iteration is
$$
\langle h'=-2 | \frac{1}{2}\big\{iT_{\mathrm{cons}}^{\mathrm{tree}},\, iT_{\mathrm{abs}}^{\mathrm{LO}}\big\} | h=+2 \rangle = \frac{1}{2}\left[\left(\frac{i}{4}\varepsilon\right)\big({}_{-2}\beta_{2,m}^{(5)}\varepsilon^5\big) + \big({}_{-2}\beta_{2,m}^{(5)}\varepsilon^5\big)\left(\frac{i}{4}\varepsilon\right)\right] = \frac{i}{4}\,{}_{-2}\beta_{2,m}^{(5)}\,\varepsilon^6,
\tag{2.4}
$$
matching Eq. (2.3) identically. Thus, even *finite* non-IR far-zone phase shifts must be stripped before matching local contact operators.

### 2.2 Statement of Theorem 1 (Two-Stage Prescription)

**Theorem 1 (Exact Iteration-Subtraction Prescription for Wave-to-EFT Matching).** *To extract the gauge-invariant, IR-finite, scheme-independent local NLO absorptive Wilson coefficients from the Kerr partial-wave $S$-matrix ${}_s\mathsf{S}_{\ell m}^P(\omega)$ for matching into a two-body worldline EFT / in-in QFT description, perform the following two-stage subtraction:*
1. **Stage 1 (Distorted-Wave Far-Zone Phase Stripping — removes all Type I iterations to all orders in $\varepsilon$):**
   $$
   {}_s\mathsf{S}_{\ell m}^{\mathrm{NZ}}(\omega) := e^{-i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P}(\omega)}\,{}_s\mathsf{S}_{\ell m}^P(\omega)\,e^{-i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P}(\omega)} = {}_s\eta_{\ell m}(\omega)\,e^{2i\,{}_s\delta_{\ell m}^{\mathrm{NZ}}(\omega)}.
   \tag{2.5}
   $$
   *Equivalently, at the amplitude level in momentum/helicity space, subtract the symmetrized 1-loop Born/unitarity iteration $\frac{1}{2}\{i\mathcal{T}_{\mathrm{cons}}^{\mathrm{FZ}}, i\mathcal{T}_{\mathrm{abs}}^{\mathrm{LO}}\}$ (removing all $\frac{1}{\epsilon_{\mathrm{IR}}}$ poles, $\ln\frac{2\omega}{\mu}$ logarithms, finite digamma phases, and the finite helicity-reversing mixed term $\frac{i}{4}\,{}_{-2}\beta_{2,m}^{(5)}\varepsilon^6$).*
2. **Stage 2 (On-Shell Sommerfeld Tail Subtraction — removes Type II rescattering inside ${}_s\eta_{\ell m}$):**
   $$
   {}_s\beta_{\ell m}^{(n_0+1),\mathrm{local}}(\chi) := \operatorname{Re}\!\left[\frac{{}_s\mathsf{S}_{\ell m}^{\mathrm{NZ}}(\omega) - 1}{\varepsilon^{n_0+1}}\right]_{\text{coeff}} - \pi\,\mathrm{sgn}(\omega)\,{}_s\beta_{\ell m}^{(n_0)}(\chi).
   \tag{2.6}
   $$
   *Equivalently, in the 1-loop EFT matching equation $\mathcal{A}_{\mathrm{BHPT}}^{\mathrm{NLO,abs}} = \mathcal{A}_{\mathrm{iter}}^{\mathrm{FZ}\times\mathrm{abs}} + \mathcal{A}_{\mathrm{tail}}^{\mathrm{EFT,1\text{-}loop}} + \mathcal{A}_{\mathrm{ct}}^{\mathrm{NLO,local}}$, the local counterterm $\mathcal{A}_{\mathrm{ct}}^{\mathrm{NLO,local}}$ is matched exclusively to ${}_s\beta_{\ell m}^{(n_0+1),\mathrm{local}}(\chi)$, while the subtracted tail $\pi\,\mathrm{sgn}(\omega)\,{}_s\beta_{\ell m}^{(n_0)}$ is dynamically regenerated inside two-body observables by the 1-loop graviton-exchange (tail) Feynman diagrams (or equivalently the 1PM radial Green's kernel of Section 3).*

*Proof.* By Eq. (1.1), multiplying ${}_s\mathsf{S}_{\ell m}^P$ on left and right by $e^{-i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P}}$ cancels $\exp(2i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P})$ identically across all orders in $\varepsilon$ and for both parities $P = \pm 1$, eliminating the Weinberg IR divergence, the digamma phase, and the parity-dependent $\frac{3P}{L(L-2)}$ phase simultaneously; in particular ${}_s\mathsf{S}_{\ell m}^{\mathrm{NZ}}$ becomes strictly $P$-independent through $\mathcal{O}(\varepsilon^{n_0+1})$ (since ${}_s\delta_{\ell m}^{\mathrm{NZ}}$ is parity-independent at leading order). Taking the real part of $({}_s\mathsf{S}_{\ell m}^{\mathrm{NZ}} - 1)/\varepsilon^{n_0+1}$ extracts ${}_s\beta_{\ell m}^{(n_0+1)}$ (because $({}_s\delta_{\ell m}^{\mathrm{NZ}})^2$ enters only at $\mathcal{O}(\varepsilon^{2 n_0})$). Finally, by Eq. (2.2), the EFT 1-loop on-shell gravitational rescattering diagram already generates $\pi\,\mathrm{sgn}(\omega)\,{}_s\beta_{\ell m}^{(n_0)}\varepsilon^{n_0+1}$ with coefficient $1$ independent of the IR regulator $\epsilon_{\mathrm{IR}}$ and renormalization scale $\mu$. Subtracting this term in Eq. (2.6) prevents double counting and yields a strictly IR-finite, $\mu$-independent local Wilson coefficient. $\square$

### 2.3 Corollary 1.1: Resolution of the Parity-Violating Artifact in `arXiv:2411.03382` Eq. (86)

Applying Theorem 1 and Lemma 1.1 to the gravitational quadrupole ($s=-2, \ell=2$) yields immediately:
$$
{}_{-2}\beta_{2,m}^{(6),\mathrm{odd},\mathrm{local}}(\chi) = {}_{-2}\beta_{2,m}^{(6),\mathrm{odd}}(\chi) - \pi\,{}_{-2}\beta_{2,m}^{(5)}(\chi) \equiv 0.
\tag{2.7}
$$
**There is ZERO new local odd-in-$\chi$ contact operator at $\mathcal{O}(G^6)$ in the Kerr absorptive EFT.**

In `arXiv:2411.03382` [1], Eqs. (28)–(31) matched the full unsubtracted ${}_{-2}\beta_{2,m}^{(6)}(\chi)$ directly onto local tree-level contact operators, producing non-zero imaginary coefficients for the two odd-in-$\chi$ subleading structures:
$$
c_{5,1}^{\mathrm{raw}} = \frac{64i\pi(3\chi^2 + 1)}{45\chi^4}, \qquad c_{5,3}^{\mathrm{raw}} = \frac{8i\pi(33\chi^2 + 16)}{45\chi^4}.
\tag{2.8}
$$
Substituting Eq. (2.8) into `arXiv:2411.03382` Table II and Eq. (86) produces three non-vanishing **parity-violating** contributions to the two-body mass change $\Delta M_1^{(7)}$ proportional to the parity-odd scalars $\boldsymbol{p}\cdot\boldsymbol{S}$ and $(\boldsymbol{p}\cdot\boldsymbol{S})^3$:
$$
\begin{aligned}
A_{5,2}^{\mathrm{raw}} &= \frac{7\pi\gamma(\gamma^2-1)}{1024}\big[(3\gamma^2-7)c_{5,1}^{\mathrm{raw}} + (4-3\gamma^2)c_{5,3}^{\mathrm{raw}}\big] = \frac{7i\pi^2\gamma(\gamma^2-1)\big(3\gamma^2(5\chi^2) - 4(21\chi^2+4)\big)}{5760\chi^4} \neq 0, \\
A_{5,4}^{\mathrm{raw}} &= -\frac{7\pi\gamma(3\gamma^2-5)}{1024}\big(2c_{5,1}^{\mathrm{raw}} - c_{5,3}^{\mathrm{raw}}\big) = -\frac{7i\pi^2\gamma(3\gamma^2-5)}{384\chi^2} \neq 0, \\
A_{5,7}^{\mathrm{raw}} &= \frac{21\pi\gamma(\gamma^2-1)}{1024}\big(2c_{5,1}^{\mathrm{raw}} - c_{5,3}^{\mathrm{raw}}\big) = \frac{7i\pi^2\gamma(\gamma^2-1)}{128\chi^2} \neq 0,
\end{aligned}
\tag{2.9}
$$
since $2c_{5,1}^{\mathrm{raw}} - c_{5,3}^{\mathrm{raw}} = \frac{8i\pi}{3\chi^2} \neq 0$. General relativity with a spinning Kerr black hole is strictly parity-invariant, so no scalar observable $\Delta M_1$ can depend linearly on $\boldsymbol{p}\cdot\boldsymbol{S}$! Stage 2 subtraction (Eq. (2.7)) enforces
$$
c_{5,1}^{\mathrm{local}} = 0, \qquad c_{5,3}^{\mathrm{local}} = 0 \quad\Longrightarrow\quad A_{5,2}^{\mathrm{local}} = A_{5,4}^{\mathrm{local}} = A_{5,7}^{\mathrm{local}} \equiv 0,
\tag{2.10}
$$
eliminating all spurious parity-violating terms identically. Meanwhile, the five even-in-$\chi$ coefficients $c_{5,2}, c_{5,4}, c_{5,6}, c_{5,7}, c_{5,8}$ are completely unaffected by Type II subtraction and encode genuine local NLO horizon dissipation and $(a\omega)^1$ quadrupole–octupole spheroidal mixing.

### 2.4 Lemma 2.1: Duhamel Projection Lemma (Resolution of the `arXiv:2611.31377` In-In Magnusian Tension)

In `arXiv:2611.31377` Sec. 6 [3], it was noted that extending the exponential / Magnusian representation $\hat{S} = e^{i\hat{N}}$ to loop order with absorptive worldline operators creates a structural mismatch between in-in time-asymmetric vertices and Murua/Magnusian integrals. We isolate the exact algebraic cause and its resolution.

**Lemma 2.1 (Duhamel Projection Lemma).** *Let the full unitary Hilbert space decompose as $\mathcal{H} = \mathcal{H}_{\mathrm{el}} \oplus \mathcal{H}_{X}$, where $\mathcal{H}_{\mathrm{el}}$ carries the external graviton plus black hole and $\mathcal{H}_{X}$ carries the excited internal black-hole microstates after horizon absorption (no external graviton). Let $\hat{N}_{\mathrm{el}} = \mathrm{diag}(2\delta, 0)$ represent the elastic far-zone gravitational interaction (which vanishes on $\mathcal{H}_X$ because no external graviton is present) and $\hat{N}_{\mathrm{inel}} = \begin{pmatrix} 0 & g \\ g^\dagger & 0 \end{pmatrix}$ represent horizon absorption with width $\Gamma := g g^\dagger = -2\beta^{(n_0)}\varepsilon^{n_0}$. Then:*
1. *A single unfactorized exponential $\hat{S}_{\mathrm{Magnus}} = \exp[i(\hat{N}_{\mathrm{el}} + \hat{N}_{\mathrm{inel}})]$ projects onto $\mathcal{H}_{\mathrm{el}}$ at $\mathcal{O}(\delta\,\Gamma)$ as*
   $$
   \langle \mathrm{el} | \hat{S}_{\mathrm{Magnus}} | \mathrm{el} \rangle\Big|_{\mathcal{O}(\delta\Gamma)} = \frac{i^3}{3!}\Big(\hat{N}_{\mathrm{el}}\hat{N}_{\mathrm{inel}}^2 + \hat{N}_{\mathrm{inel}}\hat{N}_{\mathrm{el}}\hat{N}_{\mathrm{inel}} + \hat{N}_{\mathrm{inel}}^2\hat{N}_{\mathrm{el}}\Big)_{00} = -\frac{i}{6}(2\delta\Gamma + 0 + 2\delta\Gamma) = -\frac{2i}{3}\delta\Gamma,
   \tag{2.11}
   $$
   *which misses the exact cross-term $-i\delta\Gamma = 2i\delta(-\Gamma/2)$ by a factor of $\frac{2}{3}$ (coefficient $\frac{1}{3}$ instead of $\frac{1}{2}$ per side) because the middle term $\hat{N}_{\mathrm{inel}}\hat{N}_{\mathrm{el}}\hat{N}_{\mathrm{inel}}$ vanishes identically on $\mathcal{H}_X$.*
2. *In contrast, the causal distorted-wave time-ordered factorization (reflecting the fact that far-zone Coulomb scattering occurs at $r \gg GM$ before and after the localized near-zone horizon absorption at $r \sim GM$),*
   $$
   \hat{S}_{\mathrm{causal}} := e^{i\hat{N}_{\mathrm{el}}/2}\,e^{i\hat{N}_{\mathrm{inel}}}\,e^{i\hat{N}_{\mathrm{el}}/2},
   \tag{2.12}
   $$
   *projects onto $\mathcal{H}_{\mathrm{el}}$ as*
   $$
   \langle \mathrm{el} | \hat{S}_{\mathrm{causal}} | \mathrm{el} \rangle = e^{i\delta}\cos(\sqrt{\Gamma})\,e^{i\delta} = \left(1 - \frac{\Gamma}{2} + \dots\right)e^{2i\delta} = 1 + 2i\delta - \frac{\Gamma}{2} - i\delta\Gamma + \dots,
   \tag{2.13}
   $$
   *reproducing the exact Teukolsky factorization ${}_s\mathsf{S}_{\ell m}^P = {}_s\eta_{\ell m} e^{2i\delta^{\mathrm{FZ},P}}$ and the exact 1-loop retarded in-in EFT cross-term $-i\delta\Gamma$ with coefficient $1$.*

*Proof.* Direct $2\times 2$ matrix multiplication (verified symbolically in Suite 2b of `verify_all.py`):
$$
\hat{N}_{\mathrm{el}} = \begin{pmatrix} 2\delta & 0 \\ 0 & 0 \end{pmatrix}, \quad \hat{N}_{\mathrm{inel}} = \begin{pmatrix} 0 & g \\ g & 0 \end{pmatrix} \implies \hat{N}_{\mathrm{el}}\hat{N}_{\mathrm{inel}}^2 = \begin{pmatrix} 2\delta g^2 & 0 \\ 0 & 0 \end{pmatrix}, \quad \hat{N}_{\mathrm{inel}}\hat{N}_{\mathrm{el}}\hat{N}_{\mathrm{inel}} = \begin{pmatrix} 0 & 0 \\ 0 & 2\delta g^2 \end{pmatrix},
$$
so $\big((\hat{N}_{\mathrm{el}}+\hat{N}_{\mathrm{inel}})^3\big)_{00} = 4\delta g^2$, multiplying $\frac{i^3}{6} = -\frac{i}{6}$ to give $-\frac{2i}{3}\delta g^2$, whereas $(e^{i\hat{N}_{\mathrm{el}}/2} e^{i\hat{N}_{\mathrm{inel}}} e^{i\hat{N}_{\mathrm{el}}/2})_{00} = e^{2i\delta}\cos g = 1 + 2i\delta - \frac{g^2}{2} - i\delta g^2 + \dots$. $\square$

---

## 3. Theorem 2: Exact 1PM Horizon Green's Kernels and Cancellation vs. Survival in Two-Body Scattering

We now address the central physical question of `PC-006922`: **Which mixed terms cancel out of inclusive two-body observables such as $\Delta M_1$ and $\Delta S_1$, and which survive?**

### 3.1 Exact Cancellation of Far-Zone Phases vs. Dynamical Survival of the Tail

1. **Type I far-zone phases ($e^{2i\delta^{\mathrm{FZ},P}}$) cancel identically in single-wave absorption and IR-cancel in two-body KMOC:** For a single partial wave, the horizon absorption probability is $1 - |{}_s\mathsf{S}_{\ell m}^P|^2 = 1 - {}_s\eta_{\ell m}^2$, independent of ${}_s\delta_{\ell m}^{\mathrm{FZ},P}$. In the KMOC / in-in two-body formalism (`arXiv:2612.29257` [4], `arXiv:2310.00069` [9]), the Weinberg IR phase $e^{2i\delta_{\mathrm{IR}}(\omega)}$ is pure phase and cancels identically between the amplitude and its complex conjugate in the inclusive sum over final states.
2. **Type II Sommerfeld tail ($\pi\varepsilon$) does NOT simply multiply $\Delta M_1^{\mathrm{LO}}$—it is dynamically regulated by the source radius $r$:** A naive insertion of the unsubtracted on-shell factor $(1 + \pi\varepsilon)$ into a straight-line two-body tidal integral would predict a non-zero $\mathcal{O}(\pi v)$ tail correction in the post-Newtonian limit $v \to 0$, contradicting the known absence of any $\pi$-tail at 1PN in black-hole perturbation theory (`arXiv:2212.13095` Eq. (59) [7]). The resolution is that in a two-body encounter at impact parameter $b$, the companion sources off-shell/near-zone waves at finite radial coordinate $\rho = \omega r \sim \mathcal{O}(v)$ rather than asymptotic plane waves from $\rho \to \infty$.

### 3.2 Exact 1PM Horizon Green's Kernels

In black-hole perturbation theory (`arXiv:2602.05766` [8]), the horizon amplitude $Z_{\ell m}^H(\omega)$ sourced by a companion moving along a worldline $x_2^\mu(\tau)$ is given by integrating the Teukolsky/Klein–Gordon source against the horizon Green's kernel ${}_s K_{\ell}^H(\rho) = R_{\ell}^{\mathrm{up}}(\rho) / \mathcal{W}_\ell(\omega)$ (where $\rho := \omega r$, $\varepsilon = 2Gm_1\omega$, and $\mathcal{W}_\ell$ is the conserved radial Wronskian between $R^{\mathrm{in}}$ and $R^{\mathrm{up}}$).

**Theorem 2 (Exact 1PM Horizon Green's Kernels and Near-Zone/Wave-Zone Tail Transition).** *Expanding the exact Schwarzschild radial Klein–Gordon ($s=0, \ell=0$) and Teukolsky ($s=-2, \ell=2$) Green's kernels to first post-Minkowskian order $\mathcal{O}(\varepsilon)$ beyond leading order (at fixed $\rho = \omega r > 0$), one obtains the closed forms:*
1. **Scalar monopole ($s=0, \ell=0$):**
   $$
   {}_0 K_0^H(\rho) = -\frac{e^{i\rho}}{\rho}\left[1 + \varepsilon\left(\frac{1}{2\rho} + \frac{\pi}{2} + i\,e^{-2i\rho}E_1(-2i\rho) + i\ln\rho + i c_0\right)\right] + \mathcal{O}(\varepsilon^2),
   \tag{3.1}
   $$
   *where $E_1(z) = \int_z^\infty \frac{e^{-t}}{t}\,dt$ is the exponential integral and $c_0 \in \mathbb{R}$ is a pure constant phase that cancels identically out of $|Z_0^H(\omega)|^2$.*
2. **Gravitational quadrupole ($s=-2, \ell=2$):**
   $$
   {}_{-2} K_2^H(\rho) = \frac{\varepsilon^4}{60}\left[R_0^{\mathrm{up}}(\rho) + \varepsilon\left(\left(\frac{\pi}{2} + i\ln\rho + i c_0\right)R_0^{\mathrm{up}}(\rho) + e^{i\rho}\!\left(6\rho + 6i - \frac{6i}{\rho^2}\right) + \frac{12 e^{-i\rho}}{\rho}\,E_1(-2i\rho)\right)\right] + \mathcal{O}(\varepsilon^6),
   \tag{3.2}
   $$
   *where $R_0^{\mathrm{up}}(\rho) = e^{i\rho}\,\frac{y^4 - 4y^3 + 12y^2 - 24y + 24}{y}$ ($y := 2i\rho$) is the exact flat-space outgoing $s=-2, \ell=2$ Teukolsky mode.*
3. **Exact Equivalence with the 1-Loop Worldline EFT Tail Diagram:** *In the worldline EFT, the 1-loop graviton-exchange diagram attaching a static $Gm_1/r$ potential insertion to the retarded scalar propagator from $x_2 = (r',\hat n')$ to the horizon $x_1 = 0$ evaluates identically to*
   $$
   \mathcal{I}(r') = 2 G m_1 \omega^2 \int d^3 x\,\frac{e^{i\omega|\mathbf{x}|}}{4\pi|\mathbf{x}|}\,\frac{1}{|\mathbf{x}|}\,\frac{e^{i\omega|\mathbf{x}-\mathbf{x}'|}}{4\pi|\mathbf{x}-\mathbf{x}'|} = -\frac{e^{i\rho'}}{4\pi r'}\,\varepsilon\left[\frac{\pi}{2} + i\,e^{-2i\rho'}E_1(-2i\rho') + i\ln(2\rho') + i\gamma_E\right],
   \tag{3.3}
   $$
   *which reproduces the transcendental part of Eq. (3.1) term-for-term, while the rational piece $\frac{\varepsilon}{2\rho} = \frac{Gm_1}{r}$ matches the Schwarzschild-to-isotropic coordinate shift $r = r_{\mathrm{iso}} + Gm_1$ in $\frac{1}{r_{\mathrm{iso}}} = \frac{1}{r}(1 + \frac{Gm_1}{r})$.*
4. **Exact Three-Regime Transition of the Sommerfeld Tail:**
   - **Near-zone / PN limit ($\rho \to 0^+$, $v \to 0$):** Using $E_1(-2i\rho) = -\gamma_E - \ln(2\rho) + \frac{i\pi}{2} + \mathcal{O}(\rho)$, the $+\frac{\pi}{2}$ from the Wronskian normalization **cancels identically** against the imaginary part of $E_1(-2i\rho)$ in *both* Eqs. (3.1) and (3.2):
     $$
     \frac{\pi}{2} + i\,e^{-2i\rho}E_1(-2i\rho) = -i\big(\gamma_E + \ln(2\rho)\big) + \mathcal{O}(\rho\ln\rho),
     \tag{3.4a}
     $$
     $$
     \frac{\pi}{2}R_0^{\mathrm{up}}(\rho) + \frac{12 e^{-i\rho}}{\rho}E_1(-2i\rho) = \left(\frac{-6i\pi + 6i\pi}{\rho}\right) - \frac{12}{\rho}\big(\gamma_E + \ln(2\rho)\big) + \mathcal{O}(\ln\rho).
     \tag{3.4b}
     $$
     *Since the remaining $\ln(2\rho)$ is strictly in quadrature (purely imaginary relative to the leading real near-zone mode), the tail contribution to $|Z^H|^2$ vanishes at leading PN order and is suppressed by $\mathcal{O}(v^2)$ as $v \to 0$.*
   - **Wave-zone / ultrarelativistic limit ($\rho \to \infty$, $\gamma \to \infty$):** Using $e^{-2i\rho}E_1(-2i\rho) = \frac{i}{2\rho} + \mathcal{O}(\rho^{-2}) \to 0$, both kernels saturate to
     $$
     {}_s K_\ell^H(\rho) \underset{\rho \to \infty}{\sim} \left(1 + \frac{\pi}{2}\varepsilon + i\varepsilon\ln\rho + i\varepsilon c_0\right) {}_s K_\ell^{H,(0)}(\rho) \implies \big|{}_s K_\ell^H(\rho)\big|^2 \underset{\rho \to \infty}{\sim} (1 + \pi\varepsilon)\,\big|{}_s K_\ell^{H,(0)}(\rho)\big|^2,
     \tag{3.5}
     $$
     *recovering the exact on-shell Sommerfeld enhancement $(1 + \pi\varepsilon)$ from ${}_s\eta_{\ell m}$!*

*Proof.* Write the Schwarzschild radial Klein–Gordon ODE as $\frac{d}{d\rho}[\rho(\rho-\varepsilon)R'] + \frac{\rho^3}{\rho-\varepsilon}R = 0$ and expand $R^{\mathrm{up}} = R_0 + \varepsilon R_1 + \mathcal{O}(\varepsilon^2)$ with $R_0 = e^{i\rho}/\rho$. At $\mathcal{O}(\varepsilon)$, $R_1$ satisfies $\frac{d}{d\rho}(\rho^2 R_1') + \rho^2 R_1 = \frac{d}{d\rho}(\rho R_0') - \rho R_0$. Using the variation-of-parameters identity $\frac{d}{d\rho}[e^{-2i\rho}E_1(-2i\rho)] = -2i\,e^{-2i\rho}E_1(-2i\rho) - \frac{1}{\rho}$, direct differentiation (verified symbolically in Suite 1d of `verify_all.py`) shows that $R_1 = \frac{e^{i\rho}}{\rho}[\frac{1}{2\rho} + i\ln\rho + i\,e^{-2i\rho}E_1(-2i\rho)]$ satisfies the $\mathcal{O}(\varepsilon)$ ODE identically and is purely outgoing ($R_1 \sim \frac{e^{i\rho}}{\rho}(i\ln\rho + \mathcal{O}(\rho^{-1}))$) as $\rho \to \infty$. Matching the Wronskian $\mathcal{W}_0 = \rho(\rho-\varepsilon)(R^{\mathrm{in}} R^{\mathrm{up}\,\prime} - R^{\mathrm{up}} R^{\mathrm{in}\,\prime})$ at $\rho \to \infty$ using the MST Coulomb amplitude gives $\mathcal{W}_0^{-1} = -1 - \varepsilon(\frac{\pi}{2} + i c_0) + \mathcal{O}(\varepsilon^2)$, yielding Eq. (3.1).

Similarly, the $s=-2, \ell=2$ Schwarzschild radial Teukolsky ODE is
$$
(\rho-\varepsilon)^2 R'' - \frac{(2\rho-\varepsilon)(\rho-\varepsilon)}{\rho} R' + \left[\rho^2 + 4i\!\left(\rho - \frac{\varepsilon}{2}\right) - (8i\rho + 4)\frac{\rho-\varepsilon}{\rho}\right] R = 0.
$$
Expanding $R^{\mathrm{up}} = R_0^{\mathrm{up}} + \varepsilon R_1^{\mathrm{up}} + \mathcal{O}(\varepsilon^2)$, direct differentiation (verified symbolically in Suite 1e of `verify_all.py`) establishes that $R_1^{\mathrm{up}} = e^{i\rho}[i\ln\rho\,P_0(\rho) + 6\rho + 6i - \frac{6i}{\rho^2} + \frac{12}{\rho}e^{-2i\rho}E_1(-2i\rho)]$ satisfies the $\mathcal{O}(\varepsilon)$ ODE identically and has purely outgoing behavior $R_1^{\mathrm{up}} \sim i\ln\rho\,R_0^{\mathrm{up}} + \mathcal{O}(\rho^2 e^{i\rho})$ at $\rho \to \infty$. Multiplying by the 1PM MST Wronskian normalization $\mathcal{W}_2^{-1} = \frac{\varepsilon^4}{60}[1 + \varepsilon(\frac{\pi}{2} + i c_0) + \mathcal{O}(\varepsilon^2)]$ yields Eq. (3.2).

For the EFT tail integral (3.3), switching to prolate spheroidal coordinates $u = (|\mathbf{x}| + |\mathbf{x}-\mathbf{x}'|)/r' \in [1,\infty)$, $v = (|\mathbf{x}| - |\mathbf{x}-\mathbf{x}'|)/r' \in [-1,1]$ (with $d^3 x = \frac{r'^3}{8}(u^2-v^2)\,du\,dv\,d\phi$ and $|\mathbf{x}|^2 |\mathbf{x}-\mathbf{x}'| = \frac{r'^3}{8}(u+v)^2(u-v)$) collapses the 3D integral to
$$
\mathcal{I}(r') = \frac{G m_1 \omega^2}{4\pi}\int_1^\infty du\,e^{i\rho' u}\int_{-1}^{1}\frac{dv}{u+v} = \frac{G m_1 \omega^2}{4\pi}\int_1^\infty du\,e^{i\rho' u}\ln\!\left(\frac{u+1}{u-1}\right).
$$
Integrating by parts (with the UV regulator $|\mathbf{x}| \ge \delta \to 0$ supplying the pure phase $i\gamma_E$) evaluates identically to Eq. (3.3). Finally, substituting $E_1(-2i\rho) = -\gamma_E - \ln(2\rho) + \frac{i\pi}{2} + \mathcal{O}(\rho)$ into Eqs. (3.1) and (3.2) yields Eqs. (3.4a)–(3.4b), verified numerically in Suite 1f of `verify_all.py`. $\square$

---

## 4. Theorem 3: Complete First Subleading $\mathcal{O}(G^7)$ Two-Body Kerr Mass Change $\Delta M_1^{(7)}$ and Spin Change $\Delta S_1^{(7)}$

Consider hyperbolic two-body scattering of a Kerr black hole (mass $m_1$, dimensionless spin $\chi \in (-1,1)$, spin vector $\mathbf{S}_1 = G m_1^2 \chi\,\hat{\mathbf{s}}$) off a second compact body (mass $m_2$, treated as non-spinning so we isolate the Kerr horizon absorption of body 1) at covariant impact parameter $b$ and relative Lorentz factor $\gamma = u_1 \cdot u_2 = (1 - v^2)^{-1/2}$ ($p := \sqrt{\gamma^2 - 1} = \gamma v$).

### 4.1 Power Counting and Complete Decomposition at $\mathcal{O}(G^7)$

The known leading-order (LO) Kerr mass change (`arXiv:2411.03382` Eq. (85) [1], `arXiv:2611.31377` Eq. (68) [3]) and spin change (`arXiv:2611.31377` Eq. (69) [3]) for aligned spin ($\hat{\mathbf{s}} \parallel \hat{\mathbf{L}}$) are
$$
\Delta M_1^{(6)}\Big|_{\mathrm{aligned}} = -\frac{\pi G^6 m_1^5 m_2^2\,\chi\,\gamma}{64\,b^6}\Big[7\gamma^2(9\chi^2 + 8) + 33\chi^2 - 24\Big],
\tag{4.1}
$$
$$
\Delta S_1^{(6)}\Big|_{\mathrm{aligned}} = -\frac{\pi G^6 m_1^5 m_2^2\,\chi}{320\,b^5\sqrt{\gamma^2-1}}\Big[8(35\gamma^4 - 10\gamma^2 - 1) + 3\chi^2(105\gamma^4 + 70\gamma^2 + 17)\Big].
\tag{4.2}
$$
At the first subleading order in $G$ beyond LO—namely $\mathcal{O}(G^7 / b^7)$ for $\Delta M_1$ and $\mathcal{O}(G^7 / b^6)$ for $\Delta S_1$—dimensional analysis and mass-monomial counting (the horizon tidal dissipation vertex scales as $G^4 m_1^5$ at LO and $G^5 m_1^6$ at NLO, while two gravitational couplings to body 2 provide $G^2 m_2^2$ and one 1PM potential/deflection insertion provides either $G m_1$ or $G m_2$) restrict the complete NLO observable to **exactly two mass monomials and three mutually disjoint physical sectors**:
$$
\Delta M_1^{(7)} = \underbrace{\Delta M_1^{(7),\mathrm{even}}}_{\mathcal{O}(G^7 m_1^6 m_2^2 / b^7)} \;+\; \underbrace{\Delta M_1^{(7),\mathrm{recoil}}}_{\mathcal{O}(G^7 m_1^5 m_2^3 / b^7)} \;+\; \underbrace{\Delta M_1^{(7),\mathrm{probe, odd}}}_{\mathcal{O}(G^7 m_1^6 m_2^2 / b^7)},
\tag{4.3}
$$
and identically for $\Delta S_1^{(7)}$ (with $b^{-7} \to b^{-6}$).

---

### 4.2 Sector A: Exact Closed-Form Even-in-$\chi$ $\Delta M_1^{(7),\mathrm{even}}$ (All Orders in $\chi$, Aligned & Generic Spin)

**Theorem 3A (Exact Even-in-$\chi$ $\mathcal{O}(G^7 m_1^6 m_2^2 / b^7)$ Mass Change).** *Applying Theorem 1 ($c_{5,1}^{\mathrm{local}} = c_{5,3}^{\mathrm{local}} = 0$) in the iteration-subtracted EFT/KMOC amplitude (Method 1) gives a strictly parity-invariant generic-spin mass change given by `arXiv:2411.03382` Eq. (86) with $A_{5,2} = A_{5,4} = A_{5,7} \equiv 0$. For aligned spin, it simplifies to the exact closed form valid to all orders in $\chi \in (-1,1)$:*
$$
\begin{aligned}
\Delta M_1^{(7),\mathrm{even}}\Big|_{\mathrm{aligned}} &= \frac{\pi G^7 m_1^6 m_2^2\sqrt{\gamma^2-1}}{b^7}\Bigg[
\frac{(1+3\chi^2)(105\gamma^4 + 182\gamma^2 + 9)}{256}\,C_2 \\
&\quad + \frac{35(4 - 3\chi^2)(\gamma^2 - 1)(3\gamma^2 + 1)}{256}\,C_1 \\
&\quad + \frac{3(1 - \chi^2)^2(105\gamma^4 - 154\gamma^2 + 57)}{256}\,\kappa \\
&\quad + \frac{1260\gamma^4 - 840\gamma^2 + 60 + \chi^2(1785\gamma^4 + 4648\gamma^2 - 749) + \chi^4(1134\gamma^2 + 678)}{384}
\Bigg],
\end{aligned}
\tag{4.4}
$$
*where $C_1 = \pi\chi\coth(\pi\chi/\kappa)$, $C_2 = 2\pi\chi\coth(2\pi\chi/\kappa)$, and $\kappa = \sqrt{1-\chi^2}$.*

*Proof and Method 1 vs. Method 2 Cross-Check.*
- **Method 1 (Iteration-subtracted EFT / KMOC):** Starting from the aligned-spin projection of `arXiv:2411.03382` Eq. (87) with $c_{5,1}^{\mathrm{local}} = c_{5,3}^{\mathrm{local}} = 0$ and applying the exact hyperbolic identities $\tanh x(\coth^2 x + 1) = 2\coth(2x)$ and $\operatorname{csch}(2x) = \coth x - \coth(2x)$ ($x = \pi\chi/\kappa$) reduces all hyperbolic functions linearly to $C_1$ and $C_2$, yielding Eq. (4.4).
- **Method 2 (Direct BHPT / Teukolsky Horizon-Flux Integration + $(a\omega)^1$ Spheroidal Mixing):** Using the exact straight-line Schwarzschild horizon mode amplitudes $Z_{2,m}^H(u)$ (`arXiv:2602.05766` Eq. (4.16) [8]) and integrating $\int_0^\infty du\,u^2|Z_{2,m}^H(u)|^2$ via the exact Bessel identity $\int_0^\infty u^p K_a(u) K_b(u)\,du = \frac{2^{p-2}}{\Gamma(p+1)}\prod_{\pm,\pm}\Gamma(\frac{p+1\pm a\pm b}{2})$ gives the mode-by-mode Schwarzschild weights:
  $$
  E_{m=\pm 2} = \frac{105\gamma^4 + 182\gamma^2 + 9}{64}, \quad E_{m=\pm 1} = \frac{35(\gamma^2-1)(3\gamma^2+1)}{32}, \quad E_{m=0} = \frac{3(105\gamma^4 - 154\gamma^2 + 57)}{64},
  \tag{4.5}
  $$
  whose sum is $\frac{5}{16}(21\gamma^4 - 14\gamma^2 + 1)$. Weighting each $m$-sector by ${}_{-2}\beta_{2,m}^{(6),\mathrm{even}}(\chi) / (-\frac{2}{225})$ from Eq. (1.8) reproduces **100% identically** (`diff = 0` symbolically in Suite 3a of `verify_all.py`) all three transcendental/horizon-dissipation structures ($C_1, C_2, \kappa$) and the complete $\chi = 0$ Schwarzschild term of Eq. (4.4). The remaining difference between Eq. (4.4) and the pure $\ell=2$ spherical-harmonic mode sum is purely polynomial in $\chi^2, \chi^4$,
  $$
  \Delta_{\mathrm{spher}} = \frac{7\chi^2}{1152}\Big[(120\gamma^4 + 352\gamma^2 - 56) + \chi^2(135\gamma^4 + 666\gamma^2 + 87)\Big],
  $$
  arising from the $\mathcal{O}(a\omega)$ spin-weighted spheroidal harmonic mixing (${}_{-2}S_{2,m}(\theta; a\omega) = {}_{-2}Y_{2,m}(\theta) + a\omega\,d_{2,3,m}\,{}_{-2}Y_{3,m}(\theta)$) and spin-multipole operators ($c_{5,7}, c_{5,8}$ plus the rational $\mathcal{O}(a\omega)$ terms in $c_{5,2}, c_{5,4}, c_{5,6}$) multiplying ${}_{-2}\beta_{2,m}^{(5)}(\chi)$.
- **Smooth Schwarzschild limit ($\chi \to 0$, where $C_1, C_2, \kappa \to 1$):**
  $$
  \Delta M_1^{(7),\mathrm{even}}\Big|_{\chi \to 0} = \frac{5\pi G^7 m_1^6 m_2^2\sqrt{\gamma^2-1}(21\gamma^4 - 14\gamma^2 + 1)}{16\,b^7},
  \tag{4.6}
  $$
  reproducing the exact Schwarzschild tidal absorption formula (`arXiv:2602.05766` Eq. (4.18) [8]). Likewise, weighting the odd-in-$m$ angular momentum integrals $\int_0^\infty du\,m\,u(|Z_{+m}^H|^2 - |Z_{-m}^H|^2)$ at $\chi \to 0$ yields the exact Schwarzschild spin absorption
  $$
  \Delta S_1^{(7),\mathrm{even}}\Big|_{\chi \to 0} = \frac{\pi G^7 m_1^6 m_2^2\,\gamma(7\gamma^2 - 3)}{2\,b^6},
  \tag{4.7}
  $$
  matching `arXiv:2602.05766` Eq. (4.19) [8] identically (Suite 3c of `verify_all.py`). $\square$

---

### 4.3 Sector B: Exact Closed-Form Odd-in-$\chi$ Recoil $\Delta M_1^{(7),\mathrm{recoil}}$ and $\Delta S_1^{(7),\mathrm{recoil}}$

In the recoil sector $\mathcal{O}(G^7 m_1^5 m_2^3)$, body 1 (mass $m_1$, spin $\chi$) moves as a small spinning Kerr black hole along a hyperbolic geodesic of the exact Schwarzschild metric of body 2 (mass $m_2$), experiencing body 2's gravitational tidal fields $E_{ij}(\tau), B_{ij}(\tau)$ with ZERO self-field tail of body 1!

**Theorem 3B (Exact Closed-Form Recoil $\Delta M_1^{(7),\mathrm{recoil}}$ and $\Delta S_1^{(7),\mathrm{recoil}}$).** *For aligned spin, the exact $\mathcal{O}(G^7 m_1^5 m_2^3)$ recoil corrections to the mass and spin changes of the Kerr black hole are given in closed analytic form for all $\gamma > 1$ and $\chi \in (-1,1)$ by*
$$
\Delta M_1^{(7),\mathrm{recoil}}\Big|_{\mathrm{aligned}} = -\frac{256\,G^7 m_1^5 m_2^3\,\chi\,\gamma}{1575\,b^7(\gamma^2 - 1)}\Big[(160\gamma^4 - 104\gamma^2 + 7) + 9\chi^2(20\gamma^4 + 2\gamma^2 - 1)\Big],
\tag{4.8}
$$
$$
\Delta S_1^{(7),\mathrm{recoil}}\Big|_{\mathrm{aligned}} = -\frac{64\,G^7 m_1^5 m_2^3\,\chi}{1575\,b^6(\gamma^2 - 1)^{3/2}}\Big[2(320\gamma^6 - 240\gamma^4 + 24\gamma^2 + 1) + 9\chi^2(4\gamma^2 + 1)(20\gamma^4 - 5\gamma^2 - 1)\Big].
\tag{4.9}
$$

*Proof.* Along an equatorial hyperbolic geodesic of the Schwarzschild spacetime of mass $M = G m_2$ with energy per unit mass $\gamma$ and specific angular momentum $j = b\sqrt{\gamma^2 - 1} = bp$, the exact electric and magnetic tidal tensors in Marck's parallel-transported orthonormal triad $(e_1, e_2, e_3)$ (with $e_3 = \hat{\mathbf{s}}$ normal to the orbital plane) rotated by the Marck precession angle $\psi(\tau)$ ($\dot\psi = \omega_{\mathrm{AB}} := \frac{\gamma j}{j^2 + r^2}$) are
$$
E_{ij}^{(v)} = \mathrm{diag}\!\left(-\frac{M(3j^2 + 2r^2)}{r^5},\; \frac{M}{r^3},\; \frac{M(3j^2 + r^2)}{r^5}\right), \qquad B_{13}^{(v)} = B_{31}^{(v)} = \frac{3 M j\sqrt{j^2 + r^2}}{r^5},
$$
with covariant proper-time derivative $\dot T^{(v)} = \dot r\,\partial_r T^{(v)} + \omega_{\mathrm{AB}}[J_z, T^{(v)}]$ ($J_z = \begin{pmatrix} 0 & -1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 0 \end{pmatrix}$). Inserting $E^{(v)}, B^{(v)}$ into the exact covariant Kerr horizon tidal heating rate (`arXiv:2212.13095` Eq. (48) [7]),
$$
\frac{dM_1}{d\tau} = \frac{G^4 m_1^5}{2}\Big[f_1(\chi)\big(\dot E_{ik} E_{il} + \dot B_{ik} B_{il}\big)\hat S_{kl} + f_3(\chi)\big(\dot E_{ik} E_{jl} + \dot B_{ik} B_{jl}\big)\hat s_i \hat s_j \hat S_{kl}\Big],
$$
with $f_1(\chi) = \frac{16}{45}\chi(1+3\chi^2)$, $f_3(\chi) = -\frac{4}{3}\chi^3$, and $\hat S_{kl} = \epsilon_{kl3}$, all $\dot r$ terms cancel identically by antisymmetry of $\hat S_{kl}$, yielding the exact all-orders-in-$Gm_2/r$ proper-time heating and spin-down rates:
$$
\frac{dM_1}{d\tau}\Big|_{\mathrm{exact}} = -\frac{2 G^4 m_1^5 (G m_2)^2\,\chi\,\gamma\,j}{5\,r^{10}}\Big[4 r^2(1 + 3\chi^2) + j^2(8 + 9\chi^2)\Big],
\tag{4.10a}
$$
$$
\frac{dS_1}{d\tau}\Big|_{\mathrm{exact}} = -\frac{2 G^4 m_1^5 (G m_2)^2\,\chi\,(j^2 + r^2)}{5\,r^{10}}\Big[4 r^2(1 + 3\chi^2) + j^2(8 + 9\chi^2)\Big].
\tag{4.10b}
$$
Notice that along the exact Schwarzschild geodesic, the 1PM radial trajectory in dimensionless proper time $s = p\tau/b$ is
$$
\frac{r(s)}{b} = \sqrt{1 + s^2} + \frac{G m_2}{b}\left(-1 - \frac{1}{p^2} + \frac{s\operatorname{arcsinh} s}{p^2\sqrt{1+s^2}}\right) + \mathcal{O}\!\left(\frac{G^2 m_2^2}{b^2}\right).
\tag{4.11}
$$
Integrating Eqs. (4.10a)–(4.10b) over $s \in (-\infty, \infty)$ using the elementary master integrals $\int_{-\infty}^\infty (1+s^2)^{-k/2}\,ds = \sqrt{\pi}\,\Gamma(\frac{k-1}{2})/\Gamma(\frac{k}{2})$ and integration by parts for $\operatorname{arcsinh} s$:
- At $\mathcal{O}(G^6)$, this reproduces **both** Eq. (4.1) and Eq. (4.2) with zero residual (`diff = 0` symbolically).
- At $\mathcal{O}(G^7)$, it yields Eqs. (4.8) and (4.9) identically.
In Suite 3b of `verify_all.py`, Eqs. (4.8)–(4.9) are independently verified to $< 10^{-8}$ against direct numerical quadrature of Eqs. (4.10a)–(4.10b) along the exact non-perturbative Schwarzschild geodesic $\dot r^2 = \gamma^2 - (1 - \frac{2Gm_2}{r})(1 + \frac{j^2}{r^2})$ across $\gamma \in \{1.05, 1.5, 2.0, 5.0\}$ and $\chi \in \{0.3, 0.5, 0.8\}$. $\square$

**Low-velocity (PN) expansion of Sector B:** Setting $\gamma = \sqrt{1+p^2}$ ($p \to 0$) gives
$$
\frac{\Delta M_1^{(7),\mathrm{recoil}}}{G^7 m_1^5 m_2^3 / b^7} = -\frac{256\chi(1 + 3\chi^2)}{25\,p^2} - \frac{128\chi(11 + 21\chi^2)}{35} + \mathcal{O}(p^2).
\tag{4.12}
$$

---

### 4.4 Sector C: Exact 1PM Probe Odd-in-$\chi$ $\Delta M_1^{(7),\mathrm{probe, odd}}$ (and Exact 0PN, 1PN, and Ultrarelativistic Sommerfeld Asymptotics)

In the probe odd-in-$\chi$ sector $\mathcal{O}(G^7 m_1^6 m_2^2 / b^7)$, Theorem 1 proves that there is **zero** local $\mathcal{O}(G^6)$ odd-in-$\chi$ contact operator ($c_{5,1}^{\mathrm{local}} = c_{5,3}^{\mathrm{local}} = 0$). Therefore, 100% of $\Delta M_1^{(7),\mathrm{probe, odd}}$ comes from combining:
1. The **1PM horizon Green's kernel** ${}_{-2} K_2^H(\rho)$ of Theorem 2 (Eq. (3.2)), which incorporates the exact off-shell / finite-$r$ 1-loop gravitational tail;
2. The **1PM deflected trajectory** of body 2 in the Schwarzschild metric of body 1 ($r(s)$ from Eq. (4.11) with $m_2 \to m_1$, together with the 1PM coordinate time shift $\delta t(s)$ and azimuthal deflection $\delta\phi(s) = \frac{Gm_1}{b}\frac{(2p^2+1)\tanh\eta + \eta\operatorname{sech}^2\eta}{p^2}$);
3. The **1PM radial Teukolsky source operators** $\mathcal{L}_{0,1,2}$ (`arXiv:2602.05766` Eqs. (3.57)–(3.59) [8]) acting on ${}_{-2} K_2^H(\rho)$ along the deflected geodesic.

Writing $\Delta M_1^{(7),\mathrm{probe, odd}}\big|_{\mathrm{aligned}} = \frac{G^7 m_1^6 m_2^2}{b^7}\big[c_1^{\mathrm{probe}}(\gamma)\,\chi + c_3^{\mathrm{probe}}(\gamma)\,\chi^3\big]$, we evaluate the exact 1PM Teukolsky mode integrals
$$
\Delta M_1^{\mathrm{odd}} = -\frac{25 p^2}{\pi^2}\int_0^\infty du\,u\sum_{m=1}^{2} {}_{-2}\beta_{2,m}^{(5)}(\chi)\,\Big(|Z_{2,+m}^H(u)|^2 - |Z_{2,-m}^H(u)|^2\Big)
\tag{4.13}
$$
to $\mathcal{O}(G m_1 / b)$ via contour deformation $y = t + i\frac{\pi}{4}$ ($\eta = y - \operatorname{arcsinh} p$) and 160-point composite Gauss–Legendre quadrature (reproducing $\Delta M_1^{(6)}$ to $< 7 \times 10^{-14}$ for $\gamma \le 2$ and $< 3 \times 10^{-7}$ at $\gamma = 10$ in Suite 3d of `verify_all.py`):

| $\gamma$ | $c_1^{\mathrm{probe}}(\gamma)$ | $c_3^{\mathrm{probe}}(\gamma)$ | $c_1^{\mathrm{tail}}(\gamma)$ | $c_3^{\mathrm{tail}}(\gamma)$ |
|---:|---:|---:|---:|---:|
| $1.001$ | $-5161.471486$ | $-15440.359407$ | $-0.147453$ | $-0.441738$ |
| $1.010$ | $-554.797810$ | $-1618.787222$ | $-1.482263$ | $-4.384931$ |
| $1.100$ | $-108.967450$ | $-262.612928$ | $-15.819600$ | $-41.405472$ |
| $1.500$ | $-196.174844$ | $-329.459977$ | $-124.444620$ | $-217.776391$ |
| $2.000$ | $-586.820493$ | $-831.938471$ | $-469.516049$ | $-662.803791$ |
| $5.000$ | $-22379.477020$ | $-26228.304050$ | $-21966.886802$ | $-25707.373300$ |
| $10.000$ | $-361510.614699$ | $-410948.188828$ | $-360907.179250$ | $-410233.064140$ |

**Three Exact Analytic Limits of Sector C (all verified in Suite 3d of `verify_all.py`):**

1. **Exact 0PN Newtonian Mass Symmetry:** As $p \to 0$,
   $$
   c_1^{\mathrm{probe}}(\gamma) = -\frac{256}{25\,p^2} + \mathcal{O}(1), \qquad c_3^{\mathrm{probe}}(\gamma) = -\frac{768}{25\,p^2} + \mathcal{O}(1),
   \tag{4.14}
   $$
   matching Eq. (4.12) identically! Thus at 0PN the probe and recoil sectors combine cleanly into a function of the total mass $M = m_1 + m_2$:
   $$
   \Delta M_1^{(7),\mathrm{odd}}\Big|_{\mathrm{0PN}} = -\frac{256\,G^7 m_1^5 m_2^2(m_1 + m_2)\,\chi(1+3\chi^2)}{25\,b^7\,p^2}.
   \tag{4.15}
   $$
2. **Exact 1PN Limit & Cancellation of the Tail:** Subtracting Sector B (Eq. (4.12)) from Sector C as $p \to 0$ yields the exact finite 1PN probe-minus-recoil shift (verified numerically via Richardson extrapolation at $\gamma = 1.0005, 1.001$):
   $$
   c_1^{\mathrm{probe}} - c_1^{\mathrm{recoil}} \underset{p \to 0}{\longrightarrow} -\frac{128}{35}, \qquad c_3^{\mathrm{probe}} - c_3^{\mathrm{recoil}} \underset{p \to 0}{\longrightarrow} -\frac{384}{35},
   \tag{4.16}
   $$
   giving the exact 1PN probe expansion
   $$
   \frac{\Delta M_1^{(7),\mathrm{probe, odd}}}{G^7 m_1^6 m_2^2 / b^7} = -\frac{256\chi(1+3\chi^2)}{25\,p^2} - \frac{1536\chi(1+2\chi^2)}{35} + \mathcal{O}(p^2),
   \tag{4.17}
   $$
   with **zero $\pi$-tail term** (in exact agreement with Theorem 2, Eq. (3.4b), and with the $X_1$-dependent 1PN horizon-flux coefficient in Saketh–Steinhoff–Vines–Buonanno `arXiv:2212.13095` Eq. (57) [7]!).
3. **Exact Closed-Form Ultrarelativistic Sommerfeld Tail Asymptotics ($\gamma \to \infty$):** Replacing the finite-$r$ tail kernel by its wave-zone limit $(1 + \pi\varepsilon) = (1 + 2\pi \frac{Gm_1}{b} p u)$ in Eq. (4.13) evaluates in closed rational form (since $\pi$ from $|Z^H|^2$ cancels $1/\pi$ in the prefactor!):
   $$
   c_{1,\mathrm{somm}}(\gamma) = -\frac{1024}{225}\,\gamma\sqrt{\gamma^2 - 1}\,(8\gamma^2 - 3), \qquad c_{3,\mathrm{somm}}(\gamma) = -\frac{1024}{75}\,\gamma\sqrt{\gamma^2 - 1}\,(3\gamma^2 + 2),
   \tag{4.18}
   $$
   and similarly for the spin change,
   $$
   \Delta S_1^{(7),\mathrm{Somm}}\Big|_{\mathrm{aligned}} = -\frac{128\,G^7 m_1^6 m_2^2\,\chi}{225\,b^6}\Big[(32\gamma^4 + 6\gamma^2 - 3) + 3\chi^2(12\gamma^4 + 21\gamma^2 + 2)\Big].
   \tag{4.19}
   $$
   At $\gamma = 10$, Eq. (4.18) gives $c_{1,\mathrm{somm}}(10) = -360905.38$ vs. full numerical $c_1^{\mathrm{tail}}(10) = -360907.18$ (relative accuracy $5.0 \times 10^{-6}$!) and $c_{3,\mathrm{somm}}(10) = -410263.83$ vs. $c_3^{\mathrm{tail}}(10) = -410233.18$ ($7.5 \times 10^{-5}$). Consequently, as $\gamma \to \infty$, the Sommerfeld tail **strictly dominates** $\Delta M_1^{(7),\mathrm{probe, odd}}$ by a full power of $\gamma$ over the $\mathcal{O}(\gamma^3)$ recoil sector (while the even-in-$\chi$ Sector A grows as $\mathcal{O}(\gamma^5)$):
   $$
   \Delta M_1^{(7),\mathrm{probe, odd}} \underset{\gamma \to \infty}{\sim} -\frac{1024\,G^7 m_1^6 m_2^2\,\chi\,\gamma^4}{225\,b^7}(8 + 9\chi^2), \qquad \Delta S_1^{(7),\mathrm{probe, odd}} \underset{\gamma \to \infty}{\sim} -\frac{512\,G^7 m_1^6 m_2^2\,\chi\,\gamma^4}{225\,b^6}(8 + 9\chi^2).
   \tag{4.20}
   $$

---

### 4.5 Companion Exact Scalar ($s=0$) Two-Body NLO Benchmark ($\mathcal{O}(G^3)$)

To exhibit the exact same iteration-subtraction and near-zone/wave-zone tail mechanism in completely elementary closed form, consider a Schwarzschild black hole of mass $m_1$ with monopole scalar horizon absorption ($\sigma_0 = 16\pi G^2 m_1^2$) scattering off a scalar-charged companion of mass $m_2$ and scalar charge $q_2$. At LO, $\Delta M_1^{\mathrm{scalar, LO}} = \frac{\pi G^2 m_1^2 q_2^2 \sqrt{\gamma^2-1}}{2 b^3}$. At NLO ($\mathcal{O}(G^3)$):
- **Exact Recoil Ratio ($Gm_2/b$):** Along the exact Schwarzschild geodesic of body 2 with static scalar field $\partial_r \phi = -\frac{q_2}{r(r - 2Gm_2)}$, integrating $(\dot\phi)^2\,d\tau$ to $\mathcal{O}(Gm_2/b)$ yields
  $$
  R_{\mathrm{recoil}}^{\mathrm{scalar}}(\gamma) = \frac{32(8\gamma^2 - 3)}{15\pi(\gamma^2 - 1)} = \frac{32}{3\pi p^2} + \frac{256}{15\pi}.
  \tag{4.21}
  $$
- **Exact Probe Non-Tail Ratio ($Gm_1/b$):** Using ${}_0 K_0^H(\rho)$ from Theorem 2 (Eq. (3.1)), integrating over $\omega$ reduces the non-tail (deflection + coordinate shift + $\ln\rho$) contribution to a 1D integral evaluated in closed form by keyhole-contour residues around $x = \pm i, \pm i(\gamma+p)$:
  $$
  R_{\mathrm{nt}}^{\mathrm{scalar}}(\gamma) = \frac{32\gamma}{\pi(\gamma^2 - 1)^2}\left[\frac{\gamma\operatorname{arccosh}\gamma}{\sqrt{\gamma^2 - 1}} - 1\right].
  \tag{4.22}
  $$
  Expanding Eq. (4.22) as $p \to 0$ gives $R_{\mathrm{nt}}^{\mathrm{scalar}} = \frac{32}{3\pi p^2} - \frac{32}{15\pi} + \mathcal{O}(p^2)$, matching the exact Newtonian mass symmetry $\frac{32}{3\pi p^2}\frac{G(m_1+m_2)}{b}$ with Eq. (4.21)! Meanwhile, the scalar tail ratio $R_{\mathrm{tail}}^{\mathrm{scalar}}(\gamma)$ vanishes as $\frac{768}{35\pi}v^2$ at $v \to 0$ and saturates to $\frac{64\sqrt{\gamma^2-1}}{3\pi}$ as $\gamma \to \infty$. Thus:
  $$
  \frac{\Delta M_1^{\mathrm{scalar}}}{\Delta M_1^{\mathrm{scalar, LO}}} = 1 + \frac{G m_1}{b}\!\left[\frac{32\gamma}{\pi(\gamma^2-1)^2}\!\left(\frac{\gamma\operatorname{arccosh}\gamma}{\sqrt{\gamma^2-1}} - 1\right) + R_{\mathrm{tail}}^{\mathrm{scalar}}(\gamma)\right] + \frac{G m_2}{b}\!\left[\frac{32(8\gamma^2 - 3)}{15\pi(\gamma^2 - 1)}\right] + \mathcal{O}(G^2),
  \tag{4.23}
  $$
  verified to $< 6 \times 10^{-7}$ across $\gamma \in [1.01, 20]$ ($4.7 \times 10^{-12}$ at $\gamma = 1.01$) against 2D quadrature in Suite 3e of `verify_all.py`.

---

## 5. Hawking Second-Law Consistency and Verification Summary

By the first law of black-hole mechanics, the horizon area change satisfies $\frac{\kappa_H}{8\pi G}\Delta A_H = \Delta M_1 - \Omega_H \Delta S_1 \ge 0$, where $\Omega_H = \frac{\chi}{2Gm_1(1+\kappa)} \sim \mathcal{O}(G^{-1})$. Because $\Delta S_1^{(6)} \sim G^6 m_1^5 m_2^2 / b^5$ while $\Delta M_1^{(6)} \sim G^6 m_1^5 m_2^2 / b^6$, the leading contribution to $\Delta M_1 - \Omega_H \Delta S_1$ enters at $\mathcal{O}(G^5/b^5)$ via $-\Omega_H \Delta S_1^{(6)}$. From Eq. (4.2), for every $\gamma > 1$ and $\chi \in (-1,1)\setminus\{0\}$:
$$
35\gamma^4 - 10\gamma^2 - 1 > 24 > 0, \qquad 105\gamma^4 + 70\gamma^2 + 17 > 192 > 0 \implies -\Omega_H \Delta S_1^{(6)} > 0 \text{ strictly}.
\tag{5.1}
$$
Hence the horizon area strictly increases even in the superradiant regime where $\Delta M_1^{(6)} < 0$ (mass extraction is paid for by spin-down). Furthermore, at subleading order $\mathcal{O}(G^7/b^7)$, $\Delta M_1^{(7),\mathrm{even}} > 0$ strictly for all $\chi \in (-1,1)$ and $\gamma > 1$ (since $C_1, C_2 \ge 1$ and $\kappa > 0$), and $\chi \Delta S_1^{(7),\mathrm{recoil}} < 0$ strictly (since $320\gamma^6 - 240\gamma^4 + 24\gamma^2 + 1 > 105 > 0$ and $20\gamma^4 - 5\gamma^2 - 1 > 14 > 0$), confirming consistent second-law behavior across all computed sectors.

### Independent Verification Summary (`verify_all.py`)

| Suite | Check | Method | Result |
|---:|---|---|---|
| 1a–b | ${}_{-2}\beta_{2,m}^{(6),\mathrm{odd}} - \pi\,{}_{-2}\beta_{2,m}^{(5)} = 0$ & Sommerfeld factor | Exact SymPy | Exact `0` |
| 1c | Kerr radial Teukolsky ODE ($s=-2, \ell=2$; $\chi \in \{0, 0.5, 0.8\}$, $m \in \{+2,+1,-2\}$) | DOP853 + 3-pt Richardson | Max rel. err $< 3 \times 10^{-4}$ |
| 1d–f | 1PM Green's kernels ${}_0 K_0^H$, ${}_{-2} K_2^H$ & $\rho \to 0^+$ tail cancellation | Exact SymPy ODE + numerical | Exact `0` ODE residual; cancellation verified |
| 2a–c | Helicity-flip cut $\frac{i}{4}\beta_{2,m}^{(5)}\varepsilon^6$, Duhamel $\frac{2}{3}$ Lemma, `2411.03382` parity fix | Exact SymPy matrix & algebra | Exact `0` residuals |
| 3a | Sector A $\Delta M_1^{(7),\mathrm{even}}$: Method 1 (EFT/KMOC) vs. Method 2 (Teukolsky $\ell=2$) | Exact SymPy | Exact `0` diff on $C_1,C_2,\kappa,\chi=0$ |
| 3b–c | Sector B $\Delta M_1^{(7),\mathrm{recoil}}, \Delta S_1^{(7),\mathrm{recoil}}$ & Schw $J_{\mathrm{abs}}$ | SymPy + exact Schwarzschild geodesic | LO diff `0`; NLO rel. err $< 3 \times 10^{-9}$ |
| 3d | Sector C 1PM probe $\Delta M_1^{(7),\mathrm{probe, odd}}$ (0PN, 1PN, $\gamma=10$ Sommerfeld) | 160-pt Gauss–Legendre + SymPy | LO err $< 7 \times 10^{-14}$ ($\gamma \le 2$); 1PN & tail match |
| 3e | Scalar $s=0$ NLO recoil & keyhole non-tail closed form | SymPy + 2D quadrature | Max rel. err $< 6 \times 10^{-7}$ ($\gamma \le 20$) |
| 4a–b | Hawking second-law positivity ($-\Omega_H\Delta S_1^{(6)} > 0$, $\Delta M_1^{(7),\mathrm{even}} > 0$) | Grid over $\chi \in [-0.9,0.9], \gamma \in [1.01,15]$ | Strictly positive everywhere |

---

## References

1. Y. F. Bautista, Y.-T. Huang, and J.-W. Kim, *Absorptive Effects in Black Hole Scattering*, Phys. Rev. D **111**, 084020 (2025), https://arxiv.org/abs/2411.03382
2. N. E. J. Bjerrum-Bohr, G. Chen, K. Papadimos, N. Shah, and C. Su, *The Effective Kerr-Compton Tree Amplitude from Black Hole Perturbation Theory*, https://arxiv.org/abs/2610.40101
3. Y. F. Bautista, M. Driesse, K. Haddad, and G. U. Jakobsen, *A Kerr-black-hole worldline action to $\mathcal{O}(G^5)$*, https://arxiv.org/abs/2611.31377
4. R. Aoude, P. Marinellis, and A. Ochirov, *Superradiance from Scattering Amplitudes*, https://arxiv.org/abs/2612.29257
5. K. Aoki, T. Sano, and M. Tanaka, *On-shell Approach to Absorptive and Superradiant Scattering of Kerr Black Holes*, https://arxiv.org/abs/2612.34497
6. M. V. S. Saketh, Z. Zhou, and M. M. Ivanov, *Dynamical Tidal Response of Kerr Black Holes from Scattering Amplitudes*, Phys. Rev. D **109**, 064058 (2024), https://arxiv.org/abs/2307.10391
7. M. V. S. Saketh, J. Steinhoff, J. Vines, and A. Buonanno, *Modeling horizon absorption in spinning binary black holes using effective worldline theory*, Phys. Rev. D **107**, 084006 (2023), https://arxiv.org/abs/2212.13095
8. A. Cipriani, F. Fucito, C. Heissenberg, J. F. Morales, and R. Russo, *"Waveforms" at the Horizon*, https://arxiv.org/abs/2602.05766
9. C. R. T. Jones and M. S. Ruf, *Absorptive Effects and Classical Black Hole Scattering*, JHEP **03** (2024) 015, https://arxiv.org/abs/2310.00069
10. W. D. Goldberger, J. Li, and I. Z. Rothstein, *Non-conservative effects on Spinning Black Holes from World-Line Effective Field Theory*, JHEP **06** (2021) 053, https://arxiv.org/abs/2012.14869
