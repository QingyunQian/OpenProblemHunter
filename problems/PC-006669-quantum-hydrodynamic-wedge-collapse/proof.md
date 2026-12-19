# Partial Result: Quantum Transport When the Classical Hydrodynamic Wedge Collapses (PC-006669)

> **Scope and Status (Partial Result):** This submission provides a non-perturbative real-space, real-time analytical and numerical analysis of the **KMS-exact quantized Cattaneo–Drude (telegraph) transport class** together with an explicit **strictly local, compactification-invariant Gaussian lattice toy realization** ($H_{\mathrm{local}}$, verified by exact normal-mode and canonical symplectic diagonalization in Module 2).
> - **Prior literature attribution:** As noted in Ref. [1] (`arXiv:2605.19450`, Sec. II.2, Eq. 14), the effective telegrapher retarded description and the sign-reversal ray $a_c(\gamma)$ are already established there. Our new contributions are the exact four-regime spacetime phase diagram (including the Matsubara-bifurcation ray $a_{\mathrm{M}}(\gamma)$ and Bleistein $\frac{1}{2}$-residue law), the $C \simeq -F$ Matsubara dominance and smoothness across $a = 1$, exact $T = 0$ algebraic ray tails, finite-$\omega_c$ stability, general-$d$ closed forms, and the strictly local current-coupled Gaussian lattice verification.
> - **What remains open:** While we motivate a large-$M$ interacting SYK$_4$ / transverse-wire bath heuristic below, a rigorous microscopic derivation of a temperature-independent Ohmic current-relaxation kernel and Heisenberg–Langevin equation (2.8) for a genuinely **interacting, non-Gaussian** locally equilibrating system satisfying $\tau_J \ge \tau_{\mathrm{eq}}$ is **not derived here and remains open**.

## 1. Executive Summary and Main Results

In Ref. [1] (Foini, Kurchan, and Pappalardi, `arXiv:2605.19450`), it was shown that for a locally equilibrating quantum system with a diffusive conserved density $n(x,t)$, diffusivity $D(T)$, slow current relaxation time $\tau_J = D/v^2 \ge \tau_{\mathrm{eq}}$, characteristic hydrodynamic rate $\lambda = v^2/(4D) = 1/(4\tau_J)$, and first Matsubara half-frequency $\Omega = \pi k_B T / \hbar$, demanding that the classical diffusive large-deviation ansatz $e^{-\lambda t \Phi(x/(vt))}$ simultaneously describe the symmetrized correlator $C$, the two-sided regulated correlator $F$, and the integrated retarded response $\Psi$ across a finite wedge of rays $x = a v t$ ($0 \le a < a_c$) as $T \to 0$ requires $\gamma \equiv \lambda/\Omega = \frac{\hbar}{4\pi k_B T\,\tau_J}$ to remain bounded. When $\gamma \to \infty$ as $T \to 0$, the classical hydrodynamic wedge collapses ($a_c \sim \gamma^{-1/2} \to 0$), leaving open the effective quantum hydrodynamic description that governs transport near the time axis and along fixed rays toward the propagation front.

Here we analyze the **KMS-exact quantized Cattaneo–Drude (telegraph) transport class** supported by an explicit, strictly local, compactification-invariant **Gaussian** microscopic realization ($H_{\mathrm{local}}$, with exact operator continuity and $\tau_J = D/v^2 \gg \tau_{\mathrm{eq}}^{\mathrm{ret}} = \omega_c^{-1}$), derive its KMS-invariant Schwinger–Keldysh effective quantum description of the conserved density $n$ and slow current $J$, and solve its long-time real-space, real-time correlation and response functions non-perturbatively across all spacetime rays $x = a v t$ ($a \ge 0$), all temperatures $T \ge 0$, and all spatial dimensions $d \ge 1$.

**Main Theorem (Four-Regime Quantum Hydrodynamics and Collapse of the Classical Wedge).**
*For the KMS-exact quantum Cattaneo–Drude effective theory of a conserved density $n$ and slow relaxing current $J$ with $\gamma \equiv \lambda/\Omega = \frac{\hbar v^2}{4\pi k_B T D} > 0$, static susceptibility $\chi$, and propagation speed $v = \sqrt{D/\tau_J}$:*

1. **Exact Quantum FDT & Causality:** The retarded response $R(x,t)$, integrated response $\Psi(x,t)$, symmetrized density correlator $C(x,t)$, and regulated correlator $F(x,t)$ satisfy the exact frequency- and time-domain quantum fluctuation–dissipation relations (KMS identities) at all $(x,t)$ and all $T \ge 0$, while $R(x,t) = \Psi(x,t) \equiv 0$ strictly outside the causal light cone $|x| > v|t|$.
2. **Exact Diffusion Near the Time Axis Despite Wedge Collapse:** For any finite $T > 0$ (even as $\gamma \to \infty$), every parabolic diffusive trajectory $|x| = \xi\sqrt{4 D t}$ ($\xi = O(1)$) enters the shrinking classical wedge $a = |x|/(vt) < a_c(\gamma)$ at the Planckian time $t > \xi^2/\Omega = \frac{\xi^2}{\pi}\frac{\hbar}{k_B T}$. For $t \gg \Omega^{-1}$, all three correlators collapse onto exact classical diffusion:
   $$C(x,t) \simeq F(x,t) \simeq k_B T\,\Psi(x,t) \simeq \frac{\chi k_B T}{(4\pi D t)^{d/2}} e^{-x^2/(4Dt)},$$
   with exact leading quantum corrections $-\frac{\pi^2}{16(\Omega t)^2}$ (for $C(0,t)$ in $d=1$) and $+\frac{\pi^2}{32(\Omega t)^2}$ (for $F(0,t)$ in $d=1$). In the sub-Planckian window $\tau_J \ll t \ll \Omega^{-1}$, the retarded response $\Psi(0,t) \simeq \chi/(4\pi D t)^{d/2}$ is already diffusive whereas $C(0,t)$ exhibits negative zero-point quantum diffusion ($-\frac{\chi\hbar}{8\sqrt{\pi D}\,t^{3/2}}$ in $d=1$) and $F(0,t)$ obeys the Qi–Milekhin–Delacrétaz analyticity bound $|F'(0,t)/F(0,t)| \le \Omega$ [2].
3. **Complete Four-Regime Ray Structure Toward the Propagation Front:** Along fixed rays $|x| = a v t$ ($a > 0$) at long times $t \gg \max(\tau_J, \Omega^{-1})$, the upper-half-plane steepest-descent saddle point $\omega_*(a) = i y_*(a) = 2i\lambda\big((1-a^2)^{-1/2} - 1\big)$ interacts with the positive-imaginary Matsubara poles $\omega_n = 2i n\Omega$ ($n \ge 1$) of $\coth(\frac{\beta\hbar\omega}{2})$ and $\operatorname{csch}(\frac{\beta\hbar\omega}{2})$, splitting spacetime into **four exact regimes** separated by two **dimension-independent** critical rays:
   $$a_c(\gamma) = \frac{\sqrt{4\gamma + 1}}{2\gamma + 1} \xrightarrow[\gamma\to\infty]{} \sqrt{\frac{\Omega}{\lambda}}, \qquad a_{\mathrm{M}}(\gamma) = \frac{\sqrt{2\gamma + 1}}{\gamma + 1} \xrightarrow[\gamma\to\infty]{} \sqrt{\frac{2\Omega}{\lambda}} = \sqrt{2}\,a_c(\gamma).$$

| Regime | Ray Interval $a = \|x\|/(vt)$ | Retarded / Integrated Response $\Psi, R$ | Symmetrized Correlator $C$ | Regulated Correlator $F$ | FDT Ratios $X = \frac{\Psi}{\beta C}$, $X_{FC} = \frac{F}{C}$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **I. Classical Wedge** | $0 \le a < a_c(\gamma)$ | $\Psi > 0$, rate $\Gamma_{\mathrm{ret}}(a) = 2\lambda(1 - \sqrt{1-a^2})$ | $C > 0$, **same** rate $\Gamma_{\mathrm{ret}}(a)$, $t^{-d/2}$ | $F > 0$, **same** rate $\Gamma_{\mathrm{ret}}(a)$, $t^{-d/2}$ | $X \to \frac{\tan z}{z} \ge 1$, $X_{FC} \to \frac{1}{\cos z} \ge 1$ ($z = \frac{\pi y_*(a)}{2\Omega} \in [0,\frac{\pi}{2})$) |
| **II. Quantum Sign-Reversal Wedge** | $a_c(\gamma) < a < a_{\mathrm{M}}(\gamma)$ | $\Psi > 0$, rate $\Gamma_{\mathrm{ret}}(a)$ | **$C < 0$** (sign flip), rate $\Gamma_{\mathrm{ret}}(a)$, $t^{-d/2}$ | $F > 0$, rate $\Gamma_{\mathrm{ret}}(a)$, $t^{-d/2}$ | $X \to \frac{\tan z}{z} < 0$, $X_{FC} \to \frac{1}{\cos z} < -1$ ($z \in (\frac{\pi}{2}, \pi)$) |
| **III. Quantum Matsubara Wedge** | $a_{\mathrm{M}}(\gamma) < a < 1$ | $\Psi > 0$, **faster** rate $\Gamma_{\mathrm{ret}}(a)$ | **$C < 0$**, **slower** Matsubara rate $\Gamma_{\mathrm{M}}(a) = 2\Omega(a\sqrt{1+2\gamma}-1)$, $r^{-(d-1)/2}$ | **$F > 0$**, **same slower** rate $\Gamma_{\mathrm{M}}(a)$, $r^{-(d-1)/2}$ | $X \sim -e^{-(\Gamma_{\mathrm{ret}}-\Gamma_{\mathrm{M}})t} \to 0^-$; **$X_{FC} \to -1$** |
| **IV. Front & Spacelike Exterior** | $a = 1$ and $a > 1$ | Sharp causal front at $a=1$ ($\propto e^{-2\lambda t}$); **$R = \Psi \equiv 0$** for $a > 1$ | **Smooth across $a=1$**! $C < 0$, rate $\Gamma_{\mathrm{M}}(a)$ for all $a \ge 1$ | **Smooth across $a=1$**! $F > 0$, rate $\Gamma_{\mathrm{M}}(a)$ for all $a \ge 1$ | $X \equiv 0$ ($a > 1$); **$X_{FC} \to -1$** |

4. **Fate of Fixed Rays as $\gamma = \lambda/\Omega \to \infty$:** Both $a_c(\gamma) \to 0$ and $a_{\mathrm{M}}(\gamma) \to 0$, so **every fixed ray $a \in (0, 1)$ toward the propagation front enters Regime III (the Quantum Matsubara Wedge)**. The retarded response preserves the classical telegrapher rate $\Gamma_{\mathrm{ret}}(a) = 2\lambda(1 - \sqrt{1-a^2})$ up to the sharp front $a=1$, whereas the symmetric and regulated correlators $C$ and $F$ decouple from the classical rate and decay at the strictly slower geometric-mean Matsubara rate $\Gamma_{\mathrm{M}}(a) = 2\Omega(a\sqrt{1+2\gamma}-1) \simeq a\sqrt{8\lambda\Omega} = a v/\xi_T \ll \Gamma_{\mathrm{ret}}(a)$, with opposite signs ($C \simeq -F < 0$, $X_{FC} \to -1$). If $T \to 0$ is taken prior to $t \to \infty$ ($\tau_J \ll t \ll \Omega^{-1}$), the Matsubara poles coalesce into a branch cut and $C_{T=0}(avt, t)$ decays **algebraically** ($-\frac{2\chi\hbar D}{\pi(avt)^3}$ in $d=1$) along every ray $a > 0$, while $\Psi$ and $R$ remain exponentially decaying at $\Gamma_{\mathrm{ret}}(a)$.
5. **Resolution of the Consistency Paradox and Timescale Hierarchy:** The apparent paradox of Ref. [1] is resolved without violating causality, KMS invariance, or the Qi–Milekhin–Delacrétaz bound [2]: in the collapsed-wedge regime, the **retarded local equilibration time** $\tau_{\mathrm{eq}}^{\mathrm{ret}} = \omega_c^{-1}$ satisfies $\tau_{\mathrm{micro}} \lesssim \tau_{\mathrm{eq}}^{\mathrm{ret}} \ll \tau_J \ll \tau_{\mathrm{Pl}} = \hbar/(k_B T) \sim \tau_{\mathrm{eq}}^{(F)}$, while the **regulated-correlator equilibration time** $\tau_{\mathrm{eq}}^{(F)}$ remains bounded below by $\tau_{\mathrm{Pl}}$. The dynamically relevant propagation speed $v = \sqrt{D/\tau_J} = \sqrt{\mathcal{D}_W/\chi}$ is the interaction-renormalized collective charge-sound velocity ($\le v_{\mathrm{LR}}$).

---

## 2. Strictly Local Current-Coupled Gaussian Realization and Transport Class

### 2.1 Why a Careful Construction Is Necessary

To illustrate the quantized Cattaneo–Drude (telegraph) regime while respecting locality, compactification invariance, and causality, we must address three known physical constraints (noting openly that the explicit solvable microscopic Hamiltonian below is **Gaussian**, while an interacting non-Gaussian realization remains open):

1. **Exclusion of elastic-disorder single-particle diffusion (Ref. [1]):** In a disordered Fermi liquid, $\tau_J \sim \tau_{\mathrm{el}} = \mathrm{const}$ gives $\lambda/\Omega \propto T^{-1} \to \infty$, but inelastic equilibration is slow ($\tau_{\mathrm{in}} \propto T^{-2} \gg \tau_{\mathrm{el}}$), violating $\tau_J \ge \tau_{\mathrm{eq}}$.
2. **Compatibility with the Qi–Milekhin–Delacrétaz bound (Ref. [2]):** Ref. [2] proves that the onset time $\tau_{\mathrm{eq}}^{(F)}$ of classical diffusion in the *two-sided regulated correlator* $F_{nn}(t,x)$ universally satisfies $\tau_{\mathrm{eq}}^{(F)} \ge \alpha \hbar/(k_B T)$. As noted in Ref. [2] (Sec. VI and App. B), this does *not* forbid a sub-Planckian retarded equilibration time $\tau_{\mathrm{eq}}^{\mathrm{ret}} \le \tau_J \ll \hbar/(k_B T)$ provided that (a) $F_{nn}$ obeys strip analyticity and only reaches classical diffusion for $t \gtrsim \tau_{\mathrm{Pl}}$, and (b) hydrodynamic loop fluctuations (which otherwise enforce $\tau_{\mathrm{loop}} \gtrsim \tau_{\mathrm{Pl}}$ in finite-$N$ relativistic theories) are parametrically suppressed by a large number of local degrees of freedom $N \gg 1$.
3. **Compatibility with the Drude–Kadanoff–Martin (DKM) lattice bootstrap (Ref. [3]):** Ref. [3] (`arXiv:2509.18255`) proves that a microscopic lattice completion of DKM charge transport in the super-Planckian regime $T\tau_J \ll 1$ must satisfy the collective Mott–Ioffe–Regel inequality $\ell \equiv \sqrt{D\tau_J} = v\tau_J \gtrsim a$ (lattice spacing $a$) and possess a high-frequency cutoff $\Lambda \lesssim \varepsilon_{\mathrm{micro}}$.

### 2.2 Strictly Local, Compactification-Invariant Minimal Current-Coupled Hamiltonian

Earlier drafts wrote a linear coupling $g\phi(x)O(x)$ directly to the Luttinger phase $\phi(x)$. Because $\phi(x) = -\pi\int^x n(x')\,dx'$ is a non-local density string and is **not** invariant under the compactification shift $\phi(x) \to \phi(x) + \pi$, we replace it here with a **strictly local, compactification-invariant minimal current-coupled Gaussian Hamiltonian** $H_{\mathrm{local}}$:
$$H_{\mathrm{local}} = \int dx \left\{ \frac{\hbar v}{2\pi N K}\big(\partial_x\phi(x)\big)^2 + \frac{\pi\hbar N K v}{2}\!\left(\Pi(x) - \sum_\alpha \tilde g_\alpha X_\alpha(x)\right)^2 + \sum_\alpha \left(\frac{P_\alpha(x)^2}{2 m_\alpha} + \frac{1}{2} m_\alpha \omega_\alpha^2 X_\alpha(x)^2\right) \right\}, \tag{2.1–2.4}$$
where $[\phi(x), \Pi(x')] = i\,\delta(x - x')$, $[X_\alpha(x), P_\beta(x')] = i\hbar\,\delta_{\alpha\beta}\delta(x-x')$, and the local bath oscillators $\{X_\alpha(x), P_\alpha(x)\}$ are independent across spatial points $x$.

Notice three exact structural properties of $H_{\mathrm{local}}$:
1. **Strict locality & compactification invariance:** Bare $\phi(x)$ **never** appears in $H_{\mathrm{local}}$ without a spatial derivative. Only the strictly local $U(1)$ charge density
   $$n(x) = -\frac{1}{\pi}\partial_x\phi(x) \tag{2.3a}$$
   and the strictly local canonical current momentum $\Pi(x)$ enter (representing the IR bosonization of a local current coupled minimally to a local fluctuating vector potential $A_{\mathcal{B}}(x) = \sum_\alpha \tilde g_\alpha X_\alpha(x)$). Every term in $H_{\mathrm{local}}$ is strictly invariant under both global shifts $\phi(x) \to \phi(x) + \mathrm{const}$ and compactification shifts $\phi(x) \to \phi(x) + \pi$.
2. **Gauge-invariant physical current & exact operator continuity:** Computing the velocity of $\phi(x)$ gives the gauge-invariant physical current
   $$J_{\mathrm{phys}}(x) := \frac{1}{\pi}\partial_t\phi(x) = \frac{i}{\pi\hbar}[H_{\mathrm{local}}, \phi(x)] = N K v\!\left(\Pi(x) - \sum_\alpha \tilde g_\alpha X_\alpha(x)\right). \tag{2.3b}$$
   Because $[n(x), X_\alpha(x')] = 0$ and $[n(x), P_\alpha(x')] = 0$, local charge conservation holds identically as an operator equation:
   $$\partial_t n(x) = -\frac{1}{\pi}\partial_x\partial_t\phi(x) = -\partial_x J_{\mathrm{phys}}(x). \tag{2.5}$$
3. **Thermodynamic compressibility:** $\chi = \left.\frac{\partial n}{\partial\mu}\right|_T = \frac{N K}{\pi\hbar v} \propto N$, and the interaction-renormalized Luttinger parameters $(v, K)$ enter the quadratic charge sector (while the bath coupling itself is strictly **Gaussian**).

**Spectral density of the local minimal-coupling bath:** Define the local electric-field / force spectral density
$$J_{\mathcal{B}}(\nu) \equiv \frac{\pi}{2}\sum_\alpha \frac{\omega_\alpha \tilde g_\alpha^2}{m_\alpha}\,\delta(\nu - \omega_\alpha) = \eta_0\,\nu\,\frac{\omega_c^2}{\nu^2 + \omega_c^2}, \tag{2.6}$$
where $\omega_c \gg \tau_J^{-1} \gg \Omega$ is the UV bath cutoff. *(IR regularization remark: the corresponding vector-potential spectral weight $J_A(\nu) = J_{\mathcal{B}}(\nu)/\nu^2 \sim \eta_0/\nu$ is IR-regulated on any finite discrete bath with minimum mode frequency $\omega_{\min} > 0$, as in Module 2 where $\omega_m = \omega_c\tan\!\big(\frac{(m+\frac{1}{2})\pi}{2M_B}\big) > 0$ and $\tilde g_m = \sqrt{\eta\omega_c/M_B}$ is finite and constant across all modes, while the physical force/electric-field spectrum $J_{\mathcal{B}}(\nu)$ is strictly Ohmic and UV-regular. On any finite discrete bath, the minimal-coupling Hamiltonian $H_{\mathrm{local}}$ is canonically equivalent via dual oscillator coordinates $c_m = \omega_m \tilde g_m$ to the normal-mode matrix diagonalized in Module 2, producing identical normal-mode frequencies and density correlators.)*

**Conjectural interacting motivation (not derived here):** An appealing heuristic motivation for a non-Gaussian locally equilibrating realization with the same scaling is coupling the local current $J_{\mathrm{phys}}(x)$ to a large-$M$ array of interacting complex SYK$_4$ quantum dots or transverse 1D wires whose local current-coupled operator $O(x)$ carries scaling dimension $\Delta_O = 1$ (giving a $T$-independent Ohmic retarded self-energy $\mathrm{Im}\,G^R_{OO}(\omega, T) = \eta_0\omega$ for $|\omega| \ll \omega_c$). However, we **do not** derive Eq. (2.8) or establish a $T$-independent Ohmic kernel and $\tau_J \ge \tau_{\mathrm{eq}}$ from a microscopic interacting Hamiltonian here; constructing and proving a genuinely interacting, non-Gaussian realization remains **open**.

### 2.3 Direct Rederivation of Eqs. (2.8)–(2.9) from $H_{\mathrm{local}}$

Taking the exact Heisenberg equations of motion directly from $H_{\mathrm{local}}$ (2.1–2.4) yields:
$$\partial_t \Pi(x,t) = \frac{i}{\hbar}[H_{\mathrm{local}}, \Pi(x,t)] = \frac{v}{\pi N K}\partial_x^2\phi(x,t) = -\frac{v}{N K}\partial_x n(x,t),$$
$$\partial_t^2 X_\alpha(x,t) + \omega_\alpha^2 X_\alpha(x,t) = \frac{\pi\hbar \tilde g_\alpha}{m_\alpha}\,J_{\mathrm{phys}}(x,t).$$
In frequency space ($\partial_t \to -i\omega$ with causal prescription $\omega \to \omega + i0^+$), solving the bath oscillator equation gives
$$X_\alpha(x,\omega) = X_\alpha^{(0)}(x,\omega) + \frac{\pi\hbar \tilde g_\alpha}{m_\alpha\big(\omega_\alpha^2 - (\omega + i0^+)^2\big)}\,J_{\mathrm{phys}}(x,\omega),$$
where $X_\alpha^{(0)}$ is the free thermal bath coordinate. Substituting into $-i\omega J_{\mathrm{phys}} = N K v\big(-i\omega\Pi + i\omega\sum_\alpha \tilde g_\alpha X_\alpha\big)$ gives
$$\left[-i\omega - i\omega\left(\pi\hbar N K v \sum_\alpha \frac{\tilde g_\alpha^2}{m_\alpha\big(\omega_\alpha^2 - (\omega + i0^+)^2\big)}\right)\right] J_{\mathrm{phys}}(x,\omega) = -v^2\partial_x n(x,\omega) + \xi(x,\omega), \tag{2.7}$$
where $\xi(x,\omega) \equiv i\omega N K v\sum_\alpha \tilde g_\alpha X_\alpha^{(0)}(x,\omega)$ is the thermal/quantum noise operator driven by the bath electric field $-\sum_\alpha \tilde g_\alpha \dot X_\alpha^{(0)}$. Evaluating the exact retarded memory integral using the Drude–Lorentz spectral density (2.6) gives:
$$\sum_\alpha \frac{\tilde g_\alpha^2}{m_\alpha\big(\omega_\alpha^2 - (\omega + i0^+)^2\big)} = \frac{2}{\pi}\int_0^\infty \frac{d\nu}{\nu}\,\frac{J_{\mathcal{B}}(\nu)}{\nu^2 - (\omega + i0^+)^2} = \frac{2\eta_0\omega_c^2}{\pi}\int_0^\infty \frac{d\nu}{(\nu^2 + \omega_c^2)(\nu^2 - (\omega + i0^+)^2)} = \frac{i\eta_0}{\omega(1 - i\omega/\omega_c)},$$
where the final equality follows identically from closing in the upper half $\nu$-plane (poles at $\nu = i\omega_c$ and $\nu = \omega + i0^+$). Multiplying by $-i\omega\,\pi\hbar N K v$ cancels the factor of $\omega$ identically:
$$-i\omega\,\Sigma_J^R(\omega) = +\frac{\pi\hbar N K v\,\eta_0}{1 - i\omega/\omega_c} = \frac{\tau_J^{-1}}{1 - i\omega/\omega_c}.$$
Transforming back to the time domain recovers the exact Heisenberg–Langevin current equation:
$$\partial_t J_{\mathrm{phys}}(x,t) + \int_{-\infty}^t dt'\,\gamma(t - t')\,J_{\mathrm{phys}}(x,t') = -v^2 \partial_x n(x,t) + \xi(x,t), \qquad \gamma(s) = \frac{\omega_c}{\tau_J} e^{-\omega_c s}\theta(s), \tag{2.8}$$
with exact current relaxation rate, diffusivity, and collective mean free path:
$$\frac{1}{\tau_J} = 4\lambda = \pi\hbar N K v\,\eta_0, \qquad D = v^2 \tau_J = \frac{v^2}{4\lambda}, \qquad \ell = v\tau_J = \sqrt{D\tau_J}. \tag{2.9}$$
Notice that $\eta_0$ is chosen temperature-independent (scaling as $N^{-1}$ so $\tau_J, D, v = O(N^0)$) with $\omega_c \gg \tau_J^{-1}$ ($\tau_{\mathrm{eq}}^{\mathrm{ret}} \equiv \omega_c^{-1} \ll \tau_J$). Consequently:
$$\frac{\lambda}{\Omega} = \frac{\hbar v^2}{4\pi k_B T D} = \frac{\hbar}{4\pi k_B T\,\tau_J} \propto T^{-1} \xrightarrow[T\to 0]{} \infty. \tag{2.10}$$

**Control of nonlinear hydrodynamic fluctuations (large-$N$ limit) and MIR bound:**
If nonlinear density dependence $D(n) = D_0 + D'\delta n + \dots$ is included in the interacting $N$-component fluid, $\chi \propto N$ and $n_0 \propto N$ imply $d\ln D / dn \propto N^{-1}$. By standard diffusive EFT power counting [2, 4], the dimensionless 1-loop fluctuation parameter at frequency $\omega$ and wavevector $k \sim \sqrt{\omega/D}$ scales as
$$\epsilon_{\mathrm{loop}}^{\mathrm{th}}(\omega) \sim \left(\frac{d\ln D}{dn}\right)^2 (\chi k_B T)\left(\frac{\omega}{D}\right)^{d/2} \propto \frac{k_B T}{N}, \qquad \epsilon_{\mathrm{loop}}^{\mathrm{quant}}(\tau_J^{-1}) \sim \left(\frac{d\ln D}{dn}\right)^2 (\chi \hbar\tau_J^{-1})\,\ell^{-d} \propto \frac{1}{N}. \tag{2.11}$$
Thus both thermal and quantum zero-point hydrodynamic loop corrections are parametrically suppressed by $1/N \ll 1$ (explaining why large-$N$ systems can sustain a sub-Planckian retarded equilibration scale $\tau_{\mathrm{eq}}^{\mathrm{ret}} \le \tau_J \ll \tau_{\mathrm{Pl}}$, in full agreement with Ref. [2]). Meanwhile, $\tau_J \gg \omega_c^{-1}$ guarantees $\ell = v\tau_J \gg v/\omega_c \sim a$, automatically satisfying the Mott–Ioffe–Regel bootstrap bound of Ref. [3].

**Broader Transport Class:** More generally, all asymptotic results derived below hold for the **large-$N$ sub-Planckian quantum Cattaneo–Drude transport class**, defined by any locally equilibrating interacting quantum system (including weakly broken translation-invariant coherent-to-incoherent fluids of the type discussed in Ref. [5]) whose low-energy retarded charge Green's function for $|\omega| \ll \tau_{\mathrm{eq}}^{-1}$ has the Drude–Kadanoff–Martin form with $\tau_{\mathrm{eq}}^{\mathrm{ret}}(T) \le \tau_J(T) \ll \tau_{\mathrm{Pl}}(T)$ as $T \to 0$ (including slow power-law scaling $\tau_J(T) \propto T^{-\alpha}$ with $0 \le \alpha < 1$, giving $\gamma(T) \propto T^{\alpha - 1} \to \infty$), negligible $1/N$ loop corrections, and a causal front velocity $v = \sqrt{D/\tau_J} \le v_{\mathrm{LR}}$.

---

## 3. Effective Quantum Description of Conserved Density and Slow Current

### 3.1 KMS-Exact Schwinger–Keldysh Effective Action

Following the Schwinger–Keldysh effective field theory (SK-EFT) of dissipative fluids [4] (Crossley, Glorioso, and Liu, `arXiv:1511.03646`) and extending the KMS-exact diffusive EFT of Ref. [2] (App. B) to incorporate the slow dynamical current $\mathbf{J}$ with relaxation time $\tau_J$, we introduce the symmetric ("$r$") and noise/response ("$a$") fields: density fluctuation $n_r = \chi\mu_r$, conjugate gauge-phase noise field $\varphi_a$, dynamical current $\mathbf{J}_r$, and auxiliary current-noise field $\mathbf{X}_a$ (in $d$ spatial dimensions). In the Markovian hydrodynamic window $|\omega| \ll \omega_c = (\tau_{\mathrm{eq}}^{\mathrm{ret}})^{-1}$, the quadratic SK effective action is
$$S_{\mathrm{SK}}[\mu_r,\varphi_a,\mathbf{J}_r,\mathbf{X}_a] = \int \frac{d\omega\,d^d k}{(2\pi)^{d+1}} \left\{ \varphi_a(-\omega,-\mathbf{k})\big[i\omega\chi\mu_r(\omega,\mathbf{k}) - i\mathbf{k}\cdot\mathbf{J}_r(\omega,\mathbf{k})\big] + \mathbf{X}_a(-\omega,-\mathbf{k})\cdot\big[(1 - i\omega\tau_J)\mathbf{J}_r(\omega,\mathbf{k}) + i\mathbf{k}\,D\chi\mu_r(\omega,\mathbf{k})\big] + \frac{i}{2}\,\mathbf{X}_a(-\omega,-\mathbf{k})\cdot \mathcal{N}(\omega)\,\mathbf{X}_a(\omega,\mathbf{k}) \right\}, \tag{3.1}$$
where the **exact quantum KMS noise kernel** in the current sector is
$$\mathcal{N}(\omega) = \sigma_{\mathrm{dc}}\,\hbar\omega\,\coth\!\left(\frac{\beta\hbar\omega}{2}\right), \qquad \sigma_{\mathrm{dc}} \equiv \chi D. \tag{3.2}$$

**Exact dynamical KMS invariance at all orders in $\beta\hbar\partial_t$:**
Varying $S_{\mathrm{SK}}$ with respect to $\mathbf{J}_r$ gives $\mathbf{X}_a(\omega,\mathbf{k}) = \frac{-i\mathbf{k}}{1 + i\omega\tau_J}\varphi_a(\omega,\mathbf{k})$ and $\mathbf{X}_a(-\omega,-\mathbf{k}) = \frac{i\mathbf{k}}{1 - i\omega\tau_J}\varphi_a(-\omega,-\mathbf{k})$. Substituting back integrates out the slow current identically, producing the exact nonlocal-in-time charge action:
$$S_{\mathrm{eff}}[\mu_r, \varphi_a] = \int \frac{d\omega\,d^d k}{(2\pi)^{d+1}} \left\{ \chi\varphi_a(-\omega,-\mathbf{k})\left(i\omega - \frac{D k^2}{1 - i\omega\tau_J}\right)\mu_r(\omega,\mathbf{k}) + \frac{i}{2}\,\frac{\chi D k^2}{1 + \omega^2\tau_J^2}\,\hbar\omega\coth\!\left(\frac{\beta\hbar\omega}{2}\right)|\varphi_a(\omega,\mathbf{k})|^2 \right\}. \tag{3.3}$$
Because $\mathrm{Re}\!\left(\frac{\chi D k^2}{1 - i\omega\tau_J}\right) = \frac{\chi D k^2}{1 + \omega^2\tau_J^2}$ matches the exact Lorentzian factor multiplying $\mathcal{N}(\omega)$, Eq. (3.3) is **identically invariant under the full quantum dynamical KMS transformation** [4] at every frequency $\omega$ and every temperature $T \ge 0$. Notice the remarkable simplicity of the two-field $(n, \mathbf{J})$ formulation (3.1): the nonlocal Drude kernel $(1 - i\omega\tau_J)^{-1}$ and its Lorentzian noise spectrum $(1 + \omega^2\tau_J^2)^{-1}$ arise automatically from a **local-in-time** Cattaneo relaxation equation driven by universal Ohmic KMS quantum noise $\xi$:
$$\partial_t n + \nabla\cdot\mathbf{J} = 0, \qquad \tau_J \partial_t \mathbf{J} + \mathbf{J} = -D\nabla n + \boldsymbol{\xi}, \qquad \frac{1}{2}\langle \{\xi_i(\omega,\mathbf{k}), \xi_j(-\omega,-\mathbf{k})\}\rangle = \delta_{ij}\,\sigma_{\mathrm{dc}}\,\hbar\omega\coth\!\left(\frac{\beta\hbar\omega}{2}\right). \tag{3.4}$$
*(Restoring the finite bath cutoff $\omega_c = (\tau_{\mathrm{eq}}^{\mathrm{ret}})^{-1}$ replaces $(1 - i\omega\tau_J)\mathbf{J}_r$ in Eq. (3.1) by $\big[(1 - i\omega/\omega_c)^{-1} - i\omega\tau_J\big]\mathbf{J}_r$ and $\mathcal{N}(\omega)$ by $\mathcal{N}(\omega)/(1 + \omega^2/\omega_c^2)$, preserving exact dynamical KMS invariance because $\mathrm{Re}\big[\big((1 - i\omega/\omega_c)^{-1} - i\omega\tau_J\big)^{-1}\big] = (1 + \omega^2/\omega_c^2)^{-1}/\big|(1 - i\omega/\omega_c)^{-1} - i\omega\tau_J\big|^2$.)*

### 3.2 Exact Two-Point Functions and Quantum FDT Conventions

Following the exact definitions of Ref. [1] (Methods and App. A) for the Hermitian density operator $n(\mathbf{x}, t)$:
$$C(\mathbf{x}, t) = \frac{1}{2Z}\mathrm{Tr}\!\left[e^{-\beta H}\{n(\mathbf{x},t), n(\mathbf{0},0)\}\right], \qquad F(\mathbf{x}, t) = \frac{1}{Z}\mathrm{Tr}\!\left[e^{-\frac{\beta}{2}H}n(\mathbf{x},t)e^{-\frac{\beta}{2}H}n(\mathbf{0},0)\right], \tag{3.5}$$
$$R(\mathbf{x}, t) = \frac{i}{\hbar}\theta(t)\frac{1}{Z}\mathrm{Tr}\!\left[e^{-\beta H}[n(\mathbf{x},t), n(\mathbf{0},0)]\right], \qquad \Psi(\mathbf{x}, t) = \int_{|t|}^\infty R(\mathbf{x}, t')\,dt'. \tag{3.6}$$
With Fourier convention $\widehat{f}(\omega,\mathbf{k}) = \int dt\,d^dx\, e^{i\omega t - i\mathbf{k}\cdot\mathbf{x}} f(\mathbf{x},t)$, coupling an external chemical potential source $A_{r,0}$ in Eq. (3.3) gives the exact retarded density-density Green's function (Drude–Kadanoff–Martin form [3]):
$$\widehat{R}_{nn}(\omega, \mathbf{k}) = \frac{\chi D k^2}{-i\omega(1 - i\omega\tau_J) + D k^2} = \frac{\chi v^2 k^2}{-\omega^2 - 4i\lambda\omega + v^2 k^2}, \qquad \lambda = \frac{v^2}{4D} = \frac{1}{4\tau_J}. \tag{3.7}$$
Its imaginary part (spectral weight) is strictly positive for $\omega > 0$:
$$\mathrm{Im}\,\widehat{R}_{nn}(\omega, \mathbf{k}) = \frac{4\lambda\chi v^2 k^2 \omega}{(v^2 k^2 - \omega^2)^2 + (4\lambda\omega)^2} = \frac{\chi D k^2 \omega}{(D k^2 - \tau_J\omega^2)^2 + \omega^2}. \tag{3.8}$$
Its poles lie strictly in the lower half $\omega$-plane:
$$\omega_\pm(\mathbf{k}) = -2i\lambda \pm \sqrt{v^2 k^2 - 4\lambda^2} \implies \begin{cases} \omega_-(k) = -i D k^2 + O(k^4),\quad \omega_+(k) = -\frac{i}{\tau_J} + i D k^2 + O(k^4) & (vk \ll 2\lambda), \\ \omega_\pm(k) = \pm v k - 2i\lambda + O(k^{-1}) & (vk \gg 2\lambda). \end{cases} \tag{3.9}$$
The exact quantum FDT (KMS) relations in frequency space read:
$$\widehat{\Psi}(\omega,\mathbf{k}) = \frac{2}{\omega}\mathrm{Im}\,\widehat{R}_{nn}(\omega,\mathbf{k}), \qquad \widehat{C}(\omega,\mathbf{k}) = \hbar\coth\!\left(\frac{\beta\hbar\omega}{2}\right)\mathrm{Im}\,\widehat{R}_{nn}(\omega,\mathbf{k}), \qquad \widehat{F}(\omega,\mathbf{k}) = \frac{\hbar}{\sinh\!\left(\frac{\beta\hbar\omega}{2}\right)}\mathrm{Im}\,\widehat{R}_{nn}(\omega,\mathbf{k}), \tag{3.10}$$
which are identically equivalent in the time domain to the Planckian blurring convolutions of Refs. [1, 6] (`arXiv:2110.03497`, `arXiv:2605.19450`):
$$F(\mathbf{x}, t) = \int_{-\infty}^\infty dt'\, g_\Omega(t - t')\,C(\mathbf{x}, t'), \qquad k_B T\,\Psi(\mathbf{x}, t) = \int_{-\infty}^\infty dt'\, D_\Omega(t - t')\,C(\mathbf{x}, t'), \tag{3.11}$$
with $g_\Omega(s) = \frac{\Omega}{\pi}\operatorname{sech}(\Omega s)$, $D_\Omega(s) = -\frac{2\Omega}{\pi^2}\ln\tanh(\frac{\Omega|s|}{2})$, and $\Omega = \frac{\pi k_B T}{\hbar}$.

---

## 4. Exact Real-Space, Real-Time Solutions and Contour Structure

We first solve $d=1$ in complete closed form and then extend to general $d \ge 1$ in Section 7.

### 4.1 Exact Closed-Form Retarded Response $R(x,t)$ and Integrated Response $\Psi(x,t)$

Inverting $\widehat{R}_{nn}(\omega, k)$ in $\omega$ via the two LHP poles $\omega_\pm(k) = -2i\lambda \pm \Omega_k$ ($\Omega_k \equiv \sqrt{v^2 k^2 - 4\lambda^2}$) gives
$$\widehat{R}_{nn}(t, k) = \theta(t)\,\chi v^2 k^2 e^{-2\lambda t}\frac{\sin(\Omega_k t)}{\Omega_k}, \qquad \widehat{\Psi}(t, k) = \chi e^{-2\lambda |t|}\left[\cos(\Omega_k |t|) + \frac{2\lambda}{\Omega_k}\sin(\Omega_k |t|)\right]. \tag{4.1}$$
Check conservation of total susceptibility: at $k=0$, $\Omega_0 = 2i\lambda$, so $\widehat{\Psi}(t, 0) = \chi e^{-2\lambda|t|}(\cosh 2\lambda|t| + \sinh 2\lambda|t|) = \chi$ for all $t$.

Inverting Eq. (4.1) in $k$ using the exact telegrapher/Klein–Gordon identity $\int \frac{dk}{2\pi} e^{ikx}\frac{\sin(\Omega_k t)}{\Omega_k} = \frac{1}{2v} I_0(2\lambda s)\theta(v|t|-|x|)$ with $s \equiv \sqrt{t^2 - x^2/v^2}$ yields the **exact real-space integrated response**:
$$\Psi(x, t) = \chi e^{-2\lambda|t|}\left\{\frac{1}{2}\big[\delta(x - v|t|) + \delta(x + v|t|)\big] + \frac{\lambda}{v}\theta(v|t|-|x|)\left[I_0(2\lambda s) + \frac{|t|}{s} I_1(2\lambda s)\right]\right\}. \tag{4.2}$$
Differentiating $R(x, t) = -\partial_t\Psi(x, t)$ for $t > 0$ gives the **exact bulk retarded response** strictly inside the light cone $|x| < v t$:
$$R_{\mathrm{bulk}}(x, t) = \frac{\chi\lambda}{v} e^{-2\lambda t}\left[2\lambda\left(1 - \frac{t^2}{s^2}\right) I_0(2\lambda s) + \frac{t^2 + x^2/v^2}{s^3} I_1(2\lambda s)\right] \theta(vt - |x|), \tag{4.3}$$
plus the ballistic wavefront $\frac{\chi}{2} e^{-2\lambda t}\big[2\lambda\delta(x\mp vt) \pm v\delta'(x\mp vt)\big]$ at $|x| = vt$. Crucially:
- **Exact causality:** $\Psi(x, t) \equiv 0$ and $R(x, t) \equiv 0$ identically for all $|x| > v|t|$.
- **Exact ray asymptotics ($x = a v t$, $0 < a < 1$, $\lambda t\sqrt{1-a^2} \gg 1$):** Using $I_\nu(z) \sim \frac{e^z}{\sqrt{2\pi z}}$,
  $$\Psi(avt, t) \simeq \frac{\chi}{\sqrt{4\pi D t}}\,\frac{1 + \sqrt{1-a^2}}{2(1-a^2)^{3/4}}\,e^{-\Gamma_{\mathrm{ret}}(a)\, t}, \qquad R(avt, t) \simeq -\frac{\chi\lambda a^2}{\sqrt{4\pi D t}\,(1-a^2)^{5/4}}\,e^{-\Gamma_{\mathrm{ret}}(a)\, t}, \tag{4.4}$$
  where the **retarded ray decay rate** is temperature-independent and equals the exact classical telegrapher rate [1]:
  $$\Gamma_{\mathrm{ret}}(a) = \lambda \Phi_{\mathrm{tel}}(a) = 2\lambda\left(1 - \sqrt{1 - a^2}\right) \qquad \forall\, a \in [0, 1). \tag{4.5}$$
  *(Note that $R_{\mathrm{bulk}}(avt, t) < 0$ for fixed $a > 0$ at large $t$ because at fixed $x > 0$ on a ray inside the cone, $\Psi(x, t)$ is still rising toward its diffusive peak at $t = x^2/(2D)$, so $-\partial_t\Psi < 0$; at $x = 0$, $R_{\mathrm{bulk}}(0, t) = \frac{\chi\lambda}{vt} e^{-2\lambda t} I_1(2\lambda t) \simeq \frac{\chi}{2\sqrt{4\pi D}\, t^{3/2}} > 0$.)*

### 4.2 Exact Spatial Integration and Analytic Structure in Complex $\omega$

To obtain $C(x, t)$ and $F(x, t)$ without approximation, perform the $k$-integral first! Writing $\widehat{R}_{nn}(\omega, k) = \chi + \frac{\chi q(\omega)^2}{k^2 - q(\omega)^2}$ where
$$q(\omega) \equiv \frac{1}{v}\sqrt{\omega(\omega + 4i\lambda)}, \qquad \mathrm{Im}\,q(\omega) > 0 \quad (\omega \in \mathbb{R}\setminus\{0\}), \tag{4.6}$$
contour integration in the upper half $k$-plane for $x > 0$ gives the exact mixed representation
$$\widehat{R}_{nn}(\omega, x) = \chi\delta(x) + \frac{i\chi}{2}\,q(\omega)\,e^{i q(\omega)|x|}. \tag{4.7}$$
The function $q(\omega)$ is **single-valued and analytic throughout $\mathbb{C}\setminus[-4i\lambda, 0]$**, with a finite vertical branch cut $\mathcal{B} = [-4i\lambda, 0]$ strictly on the negative imaginary axis. Along the positive imaginary axis $\omega = i y$ ($y > 0$), $q(iy) = +\frac{i}{v}\sqrt{y(y + 4\lambda)}$, so $i q(iy) = -\frac{1}{v}\sqrt{y(y+4\lambda)} < 0$. As $|\omega| \to \infty$ in any direction, $q(\omega) = \frac{\omega + 2i\lambda}{v} + O(\omega^{-1})$.

Using $\mathrm{Im}\,\widehat{R}_{nn}(\omega, x) = \frac{1}{2i}[\widehat{R}_{nn}(\omega, x) - \widehat{R}_{nn}(-\omega, x)]$ and the oddness of $\coth(\frac{\beta\hbar\omega}{2})$ and $\operatorname{csch}(\frac{\beta\hbar\omega}{2})$, we obtain for all $x > 0$ and all $t \in \mathbb{R}$:
$$C(x, t) = C_-(x, t) + C_+(x, t), \qquad C_\pm(x, t) = \frac{\chi\hbar}{4}\int_{-\infty+i0^+}^{\infty+i0^+}\frac{d\omega}{2\pi}\,e^{\pm i\omega t}\,\coth\!\left(\frac{\beta\hbar\omega}{2}\right)\,q(\omega)\,e^{i q(\omega) x}, \tag{4.8}$$
and identically for $F(x, t) = F_-(x, t) + F_+(x, t)$ with $\coth(\frac{\beta\hbar\omega}{2}) \to \operatorname{csch}(\frac{\beta\hbar\omega}{2})$. (The integrand has only an integrable $\omega^{-1/2}$ branch point at $\omega = 0$, so the contour passes cleanly along $\mathbb{R} + i 0^+$.)

### 4.3 Exact Spacelike Matsubara Series ($x > v t \ge 0$)

For $C_+(x, t)$ at any $x > 0, t > 0$, the exponent $i\omega t + i q(\omega) x \sim i\omega(t + x/v) - 2\lambda x/v$ decays exponentially throughout the upper half $\omega$-plane ($\mathrm{Im}\,\omega > 0$). Closing in the UHP picks up *only* the simple positive-imaginary Matsubara poles $\omega = +i\omega_n$ ($\omega_n \equiv 2 n \Omega = \frac{2\pi n k_B T}{\hbar}$, $n = 1, 2, \dots$) with residues $\mathrm{Res}_{\omega = i\omega_n}\coth(\frac{\beta\hbar\omega}{2}) = \frac{2}{\beta\hbar}$ and $\mathrm{Res}_{\omega = i\omega_n}\operatorname{csch}(\frac{\beta\hbar\omega}{2}) = (-1)^n \frac{2}{\beta\hbar}$:
$$C_+(x, t) = -\frac{\chi k_B T}{2 v}\sum_{n=1}^\infty \sqrt{\omega_n(\omega_n + 4\lambda)}\,\exp\!\left[-\omega_n t - \frac{x}{v}\sqrt{\omega_n(\omega_n + 4\lambda)}\right]. \tag{4.9}$$
Outside the light cone ($x > v t \ge 0$), the exponent of $C_-(x, t)$ behaves as $-i\omega t + i q(\omega) x \sim +i\omega(x/v - t) - 2\lambda x/v$ with $x/v - t > 0$, so $C_-(x, t)$ **also closes in the UHP**, giving the **exact non-perturbative spacelike correlators**:
$$C(x, t) = -\frac{\chi k_B T}{v}\sum_{n=1}^\infty \sqrt{\omega_n(\omega_n + 4\lambda)}\,\cosh(\omega_n t)\,\exp\!\left[-\frac{x}{v}\sqrt{\omega_n(\omega_n + 4\lambda)}\right] \qquad (x > v t \ge 0), \tag{4.10}$$
$$F(x, t) = -\frac{\chi k_B T}{v}\sum_{n=1}^\infty (-1)^n \sqrt{\omega_n(\omega_n + 4\lambda)}\,\cosh(\omega_n t)\,\exp\!\left[-\frac{x}{v}\sqrt{\omega_n(\omega_n + 4\lambda)}\right] \qquad (x > v t \ge 0). \tag{4.11}$$
Every term converges absolutely because $\sqrt{\omega_n(\omega_n + 4\lambda)} > \omega_n$. Note two immediate checks:
1. **Free Luttinger limit ($\lambda \to 0^+$):** Eq. (4.10) sums in closed form to $C_{\lambda\to 0}(x, t) = -\frac{N K}{4\pi^2}\big[\frac{\Omega^2/v^2}{\sinh^2(\Omega(x/v - t))} + \frac{\Omega^2/v^2}{\sinh^2(\Omega(x/v + t))}\big]$, the exact $N$-component 1+1d conformal thermal density-density correlator.
2. **Spacelike leakage and diffusive thermal length:** The leading $n=1$ term ($\omega_1 = 2\Omega$) decays spatially with correlation length
   $$\xi_T = \frac{v}{\sqrt{2\Omega(2\Omega + 4\lambda)}} = \begin{cases} \frac{v}{2\Omega} & (\lambda \ll \Omega, \text{ Caron-Huot–Moore leakage } e^{2\Omega(t - x/v)}\text{ [7]}), \\ \sqrt{\frac{D}{2\Omega}} = \sqrt{\frac{\hbar D}{2\pi k_B T}} & (\lambda \gg \Omega, \text{ quantum diffusive thermal length}). \end{cases} \tag{4.12}$$
   Notice that $C(x, t) < 0$ strictly everywhere outside the light cone (a direct consequence of total charge conservation $\int dx\, C(x, t) = \chi k_B T \to 0$ as $T \to 0$, forcing negative anticorrelation tails to balance the positive $x=0$ peak), while $F(x, t) > 0$ at large spacelike separation.

### 4.4 Exact Interior Representations ($0 < x < v t$)

Inside the light cone ($0 < x < vt$), $t - x/v > 0$, so $C_-(x, t)$ decays in the lower half-plane as $|\omega| \to \infty$. We obtain **two exact complementary contour representations**:

1. **LHP Branch-Cut + Matsubara Representation:** Closing $C_-$ clockwise in the LHP wraps around the branch cut $\mathcal{B} = [-4i\lambda, 0]$ (where $q(\pm\epsilon - i y) = \pm p(y)$ with $p(y) \equiv \frac{1}{v}\sqrt{y(4\lambda - y)}$, and on-cut Matsubara poles $0 < \omega_n < 4\lambda$ contribute principal values plus half-residues via $\coth(\pm\tilde\epsilon - i\theta) = i\,\mathrm{P}\cot\theta \pm \pi\sum_n \delta(\theta - n\pi)$) and encircles all below-cut Matsubara poles $\omega_n > 4\lambda$ (where $q(-iy) = -\frac{i}{v}\sqrt{y(y-4\lambda)}$). Combining with $C_+$ yields the exact representation for $0 < x < v t$:
   $$\begin{aligned}
   C(x, t) &= \frac{\chi\hbar}{4\pi}\,\mathrm{P}\!\int_0^{4\lambda} dy\, e^{-yt}\,\cot\!\left(\frac{\pi y}{2\Omega}\right) p(y)\cos\!\big(p(y) x\big) + \frac{\chi k_B T}{2}\sum_{0 < \omega_n < 4\lambda} e^{-\omega_n t}\, p(\omega_n)\sin\!\big(p(\omega_n) x\big) \\
   &\quad - \frac{\chi k_B T}{2v}\sum_{\omega_n > 4\lambda}\sqrt{\omega_n(\omega_n - 4\lambda)}\, e^{-\omega_n t + \frac{x}{v}\sqrt{\omega_n(\omega_n - 4\lambda)}} - \frac{\chi k_B T}{2v}\sum_{n=1}^\infty \sqrt{\omega_n(\omega_n + 4\lambda)}\, e^{-\omega_n t - \frac{x}{v}\sqrt{\omega_n(\omega_n + 4\lambda)}}.
   \end{aligned} \tag{4.13}$$
   In the classical limit $\Omega \to \infty$, all sums vanish and $\cot(\frac{\pi y}{2\Omega}) \to \frac{2 k_B T}{\hbar y}$, reducing Eq. (4.13) identically to $k_B T\,\Psi(x, t)$ in Eq. (4.2) via the Bessel integral $\frac{1}{\pi}\int_0^\pi e^{\alpha\cos\theta}\cos(\beta\sin\theta)\,d\theta = I_0(\sqrt{\alpha^2-\beta^2})$.

2. **Exact UHP Steepest-Descent Arch-Contour Representation:** Because all singularities of $q(\omega)$ lie on the negative imaginary axis, we may deform $\mathbb{R} + i 0^+$ into any arch contour $\Gamma(y_0)$ that passes horizontally through $\omega = i y_0$ ($y_0 > 0$, $y_0 \notin \{2n\Omega\}$) and descends into the third and fourth quadrants ($\mathrm{Im}\,\omega \to -\infty$ as $\mathrm{Re}\,\omega \to \pm\infty$, never crossing the negative imaginary axis). By Cauchy's residue theorem, sweeping $\mathbb{R} + i 0^+$ upward across the Matsubara poles $0 < \omega_n < y_0$ gives, **exact for all $0 < x < v t$**:
   $$C_-(x, t) = -\frac{\chi k_B T}{2v}\sum_{1 \le n < \frac{y_0}{2\Omega}} \sqrt{\omega_n(\omega_n + 4\lambda)}\, e^{+\omega_n t - \frac{x}{v}\sqrt{\omega_n(\omega_n + 4\lambda)}} + \frac{\chi\hbar}{4}\int_{\Gamma(y_0)}\frac{d\omega}{2\pi}\,\coth\!\left(\frac{\beta\hbar\omega}{2}\right) q(\omega)\, e^{-i\omega t + i q(\omega) x}, \tag{4.14}$$
   and identically for $F_-(x, t)$ with an extra $(-1)^n$ in the residue sum and $\coth \to \operatorname{csch}$. Both representations agree to $10^{-13}\text{--}10^{-10}$ numerically (Section 9, Module 1).

---

## 5. Diffusion Near the Time Axis and Sub-Planckian vs Planckian Crossover

We now examine the vicinity of the time axis ($x \ll v t$) in the collapsed-wedge regime $\gamma = \lambda/\Omega \gg 1$ ($\tau_J \ll \Omega^{-1} = \frac{\hbar}{\pi k_B T}$).

### 5.1 Two Temporal Regimes Along $x = 0$

1. **Sub-Planckian Zero-Point Diffusive Regime ($\tau_J \ll t \ll \Omega^{-1}$):**
   - For the **integrated retarded response** (Eq. (4.2) at $x = 0$), $\Psi(0, t) = \frac{\chi\lambda}{v} e^{-2\lambda t}[I_0(2\lambda t) + I_1(2\lambda t)] \simeq \frac{\chi}{\sqrt{4\pi D t}}\big(1 - \frac{1}{16\lambda t} + \dots\big)$ is **already diffusive** on times $t \gg \tau_J$, parametrically earlier than $\tau_{\mathrm{Pl}}$.
   - For the **symmetrized correlator** $C(0, t)$, frequencies $\omega \sim t^{-1} \gg \Omega$ dominate, so $\hbar\coth(\frac{\beta\hbar\omega}{2}) \simeq \hbar\,\mathrm{sgn}(\omega)$. Integrating $\mathrm{Im}\,\widehat{R}_{nn}(\omega, x=0) \simeq \frac{\chi}{2\sqrt{2}}\sqrt{\frac{|\omega|}{D}}\,\mathrm{sgn}(\omega)$ yields
     $$C(0, t) \simeq \frac{\chi\hbar}{2\sqrt{2}\,\pi\sqrt{D}}\,\mathrm{Re}\int_0^\infty d\omega\,\omega^{1/2} e^{-(\epsilon - i t)\omega} = \mathbf{-\frac{\chi\hbar}{8\sqrt{\pi D}\,t^{3/2}}} < 0 \qquad (\tau_J \ll t \ll \Omega^{-1}). \tag{5.1}$$
     Thus $C(0, t)$ is **negative** and governed by quantum zero-point diffusive fluctuations throughout the sub-Planckian window!
   - For the **regulated correlator** $F(0, t) = \int g_\Omega(t-t') C(0, t')\,dt'$, the Planckian blurring kernel cuts off $\omega \gtrsim \Omega$ exponentially via $\operatorname{csch}(\frac{\beta\hbar\omega}{2})$. Evaluating the exact Hurwitz-zeta integral (matching Ref. [2], App. B, Eq. (B10)):
     $$F(0, t) \simeq \frac{\chi\hbar}{4\pi\sqrt{2 D}}\int_{-\infty}^\infty d\omega\,\frac{|\omega|^{1/2}}{\sinh(\beta\hbar|\omega|/2)} e^{-i\omega t} = \frac{\chi\hbar}{4\sqrt{2\pi D}\,(\beta\hbar)^{3/2}}\left[\zeta\!\left(\tfrac{3}{2}, \tfrac{1}{2} + \tfrac{it}{\beta\hbar}\right) + \zeta\!\left(\tfrac{3}{2}, \tfrac{1}{2} - \tfrac{it}{\beta\hbar}\right)\right] \tag{5.2}$$
     is positive, smooth on scale $\Omega^{-1}$, and strictly satisfies the Qi–Milekhin–Delacrétaz analyticity bound $|F'(0,t)/F(0,t)| \le \Omega$ at all $t > 0$ (numerically $\max_t |F'/F|/\Omega \approx 0.555 \le 1$; Section 9, Module 3).

2. **Planckian Crossover ($t \sim \Omega^{-1}$) and Thermal Diffusive Regime ($t \gg \Omega^{-1}$):**
   Comparing Eq. (5.1) with the thermal diffusive amplitude $\frac{\chi k_B T}{\sqrt{4\pi D t}}$ shows that $C(0, t)$ crosses from negative zero-point diffusion to positive classical diffusion at the Planckian time $t \sim \frac{\hbar}{4 k_B T} \sim \Omega^{-1}$. Expanding $\hbar\coth(\frac{\beta\hbar\omega}{2}) = \frac{2 k_B T}{\omega}\big(1 + \frac{\pi^2}{12}(\omega/\Omega)^2 + \dots\big)$ and $\hbar\operatorname{csch}(\frac{\beta\hbar\omega}{2}) = \frac{2 k_B T}{\omega}\big(1 - \frac{\pi^2}{24}(\omega/\Omega)^2 + \dots\big)$ yields, for $t \gg \Omega^{-1}$,
   $$C(0, t) = \frac{\chi k_B T}{\sqrt{4\pi D t}}\left[1 - \frac{\pi^2}{16(\Omega t)^2} + O\!\left(\frac{\tau_J}{t}, \frac{1}{(\Omega t)^4}\right)\right], \qquad F(0, t) = \frac{\chi k_B T}{\sqrt{4\pi D t}}\left[1 + \frac{\pi^2}{32(\Omega t)^2} + O\!\left(\frac{\tau_J}{t}, \frac{1}{(\Omega t)^4}\right)\right]. \tag{5.3}$$
   *(The $O((\Omega t)^{-2})$ coefficients $-\pi^2/16$ and $+\pi^2/32$ follow from $(-\partial_t^2) t^{-1/2} = -\frac{3}{4} t^{-5/2}$ multiplied by $+\frac{\pi^2}{12\Omega^2}$ and $-\frac{\pi^2}{24\Omega^2}$, respectively, and are verified to $0.004\%$ in Module 3.)*

### 5.2 Parabolic Diffusive Scaling Despite Collapse of the Classical Wedge

Fix any $T > 0$ (arbitrarily small, $\gamma = \lambda/\Omega \gg 1$) and consider a parabolic diffusive curve $x(t) = \xi\sqrt{4 D t}$ with fixed $\xi = O(1)$. Its effective ray slope decreases with time as $a(t) = \frac{x(t)}{vt} = \frac{\xi}{\sqrt{\lambda t}} \to 0$. Comparing $a(t)$ to the collapsed classical wedge angle $a_c(\gamma) \simeq \sqrt{\Omega/\lambda}$ gives
$$a(t) < a_c(\gamma) \iff \frac{\xi}{\sqrt{\lambda t}} < \sqrt{\frac{\Omega}{\lambda}} \iff \Omega t > \xi^2. \tag{5.4}$$
Hence **every parabolic diffusive trajectory enters the classical hydrodynamic wedge at the Planckian time $t = \xi^2/\Omega$**, even when $a_c(\gamma) \to 0$ as $T \to 0$. Consequently, for $t \gg \max(\tau_J, \Omega^{-1})$ and $x^2 \lesssim 4 D t$, all three correlators recover exact Gaussian diffusion:
$$C(x, t) \simeq F(x, t) \simeq k_B T\,\Psi(x, t) \simeq \frac{\chi k_B T}{\sqrt{4\pi D t}}\,e^{-\frac{x^2}{4 D t}}. \tag{5.5}$$

---

## 6. Exact Long-Time Asymptotics Along Fixed Rays $x = a v t$ Toward the Propagation Front

Now fix a non-zero ray slope $a = x/(v t) \in (0, 1)$ and take $t \to \infty$ at fixed $T > 0$. In the exact arch-contour representation (4.14), the complex phase is
$$\mathcal{S}(\omega; a) \equiv -i\omega + i a v q(\omega) = -i\omega + i a \sqrt{\omega(\omega + 4i\lambda)}. \tag{6.1}$$

### 6.1 Exact Upper-Half-Plane Saddle Point and Critical Rays $a_c(\gamma)$, $a_{\mathrm{M}}(\gamma)$

Setting $\frac{d\mathcal{S}}{d\omega} = 0$ with $u = \omega + 2i\lambda$ gives $a u = \sqrt{u^2 + 4\lambda^2} \implies u = \frac{2i\lambda}{\sqrt{1-a^2}}$, locating the unique steepest-descent saddle point strictly on the **positive imaginary axis**:
$$\omega_*(a) = i y_*(a), \qquad y_*(a) = 2\lambda\left(\frac{1}{\sqrt{1 - a^2}} - 1\right) > 0 \qquad (0 < a < 1). \tag{6.2}$$
Check convexity and saddle value along $\omega = i y$ ($y > 0$), where $\mathcal{S}(iy; a) = y - a\sqrt{y(y + 4\lambda)}$:
$$\mathcal{S}(i y_*(a); a) = -2\lambda\left(1 - \sqrt{1 - a^2}\right) = -\Gamma_{\mathrm{ret}}(a), \qquad \mathcal{S}''_{\omega\omega}(i y_*(a); a) = -\frac{d^2\mathcal{S}(iy; a)}{dy^2}\Big|_{y_*} = -\frac{(1 - a^2)^{3/2}}{2\lambda a^2} < 0. \tag{6.3}$$
Because $\mathcal{S}(iy; a)$ is **strictly convex** in $y > 0$ with unique global minimum at $y_*(a)$, $\omega_* = i y_*(a)$ is a true horizontal steepest-descent saddle point! Notice also that $y_*(a) = \lambda[a\Phi'_{\mathrm{tel}}(a) - \Phi_{\mathrm{tel}}(a)] = \partial_t \ln \Psi(x, t)|_{x = avt}$ is identically the local time-rate $s$ identified in Ref. [1] (Eq. (B1)).

Deforming the arch contour $\Gamma(y_0)$ upward to pass through $y_0 = y_*(a)$ yields **two exact critical rays** as $y_*(a)$ increases monotonically from $0$ (at $a=0$) to $+\infty$ (as $a \to 1^-$):

1. **Sign-reversal ray $a_c(\gamma)$ (where $y_*(a_c) = \Omega$, i.e. $z \equiv \frac{\pi y_*(a)}{2\Omega} = \frac{\pi}{2}$):**
   $$2\lambda\left(\frac{1}{\sqrt{1 - a_c^2}} - 1\right) = \Omega \implies \boxed{a_c(\gamma) = \frac{\sqrt{4\gamma + 1}}{2\gamma + 1}}, \qquad \gamma \equiv \frac{\lambda}{\Omega} = \frac{\hbar v^2}{4\pi k_B T D}. \tag{6.4}$$
   This reproduces Eq. (18) of Ref. [1] identically! At $a = a_c$, $\coth(\frac{\beta\hbar\omega_*}{2}) = -i\cot z$ passes through **zero** ($\cot(\pi/2) = 0$).

2. **Matsubara-bifurcation ray $a_{\mathrm{M}}(\gamma)$ (where $y_*(a_{\mathrm{M}}) = 2\Omega$, i.e. $z = \pi$):**
   $$2\lambda\left(\frac{1}{\sqrt{1 - a_{\mathrm{M}}^2}} - 1\right) = 2\Omega \implies \boxed{a_{\mathrm{M}}(\gamma) = \frac{\sqrt{2\gamma + 1}}{\gamma + 1}}. \tag{6.5}$$
   At $a = a_{\mathrm{M}}$, the steepest-descent contour **collides with and crosses the first Matsubara pole $\omega_1 = +2i\Omega$**! Notice $0 < a_c(\gamma) < a_{\mathrm{M}}(\gamma) < 1$ strictly for every $\gamma > 0$, and as $\gamma \to \infty$,
   $$a_c(\gamma) = \gamma^{-1/2}\left(1 - \frac{3}{8}\gamma^{-1} + \dots\right) \to 0, \qquad a_{\mathrm{M}}(\gamma) = \sqrt{2}\,\gamma^{-1/2}\left(1 - \frac{3}{4}\gamma^{-1} + \dots\right) \to 0. \tag{6.6}$$

### 6.2 Exact Long-Time Asymptotics Across All Four Ray Regimes

Evaluating Eq. (4.14) by steepest descent at $y_0 = y_*(a)$ (and noting $q(iy_*) = \frac{i}{v}\frac{2\lambda a}{\sqrt{1-a^2}}$ and $C_+ \sim e^{-(2\Omega + a\sqrt{2\Omega(2\Omega+4\lambda)})t}$ is exponentially subleading everywhere) gives all four regimes:

- **Regime I — Classical Hydrodynamic Wedge ($0 \le a < a_c(\gamma)$, $0 \le z < \frac{\pi}{2}$):**
  No Matsubara pole is crossed ($y_*(a) < \Omega < 2\Omega$). Both $C$ and $F$ are controlled by the saddle $\omega_* = i y_*(a)$:
  $$C(avt, t) \simeq \frac{\chi k_B T}{\sqrt{4\pi D t}}\,\frac{1 + \sqrt{1-a^2}}{2(1-a^2)^{3/4}}\,\big(z\cot z\big)\,e^{-\Gamma_{\mathrm{ret}}(a)\, t} > 0, \tag{6.7}$$
  $$F(avt, t) \simeq \frac{\chi k_B T}{\sqrt{4\pi D t}}\,\frac{1 + \sqrt{1-a^2}}{2(1-a^2)^{3/4}}\,\left(\frac{z}{\sin z}\right)\,e^{-\Gamma_{\mathrm{ret}}(a)\, t} > 0, \qquad z(a) = \frac{\pi\lambda}{\Omega}\left(\frac{1}{\sqrt{1-a^2}} - 1\right). \tag{6.8}$$
  All three functions $C, F, \Psi$ share the identical classical telegrapher decay rate $\Gamma_{\mathrm{ret}}(a) = 2\lambda(1 - \sqrt{1-a^2})$, and the FDT ratios converge to $X(avt,t) = \frac{\Psi}{\beta C} \to \frac{\tan z}{z} \in [1, \infty)$ and $X_{FC}(avt,t) = \frac{F}{C} \to \frac{1}{\cos z} \in [1, \infty)$ (matching Ref. [1], Eq. (B2)).

- **Regime II — Quantum Sign-Reversal Wedge ($a_c(\gamma) < a < a_{\mathrm{M}}(\gamma)$, $\frac{\pi}{2} < z < \pi$):**
  Still no Matsubara pole is crossed ($y_*(a) < 2\Omega$), so Eqs. (6.7)–(6.8) remain the exact leading asymptotics! However, because $\cot z < 0$ while $\sin z > 0$ for $z \in (\frac{\pi}{2}, \pi)$:
  - **$C(avt, t)$ reverses sign and becomes strictly NEGATIVE**, while still decaying at the rate $\Gamma_{\mathrm{ret}}(a)$,
  - **$F(avt, t)$ and $\Psi(avt, t)$ remain strictly POSITIVE** and still decay at $\Gamma_{\mathrm{ret}}(a)$,
  - The FDT ratios flip sign: $X \to \frac{\tan z}{z} < 0$ and $X_{FC} \to \frac{1}{\cos z} < -1$.
  *(Right at $a = a_c$, $\cot(\pi/2) = 0$ cancels the $t^{-1/2}$ saddle term of $C$, yielding a subleading $O(t^{-3/2}) e^{-\Gamma_{\mathrm{ret}}(a_c) t}$ behavior, so the finite-time zero crossing of $C$ converges to $a_c$ with an $O(t^{-1})$ shift.)*

- **Pole-Saddle Collision Transition ($a = a_{\mathrm{M}}(\gamma)$, $z = \pi$):**
  At $a = a_{\mathrm{M}}$, the simple Matsubara pole $\omega_1 = 2i\Omega$ coincides with the saddle $\omega_* = i y_*(a_{\mathrm{M}})$. Expanding $\mathcal{S}(\omega; a)$ quadratically around $\omega_1$ yields the uniform Bleistein complementary error function ($\mathrm{erfc}$) crossover over the narrow angular window $|a - a_{\mathrm{M}}| \sim O(t^{-1/2})$. Right at $a = a_{\mathrm{M}}$, $\frac{1}{2}\mathrm{erfc}(0) = \frac{1}{2}$ produces the **exact half-residue law**:
  $$C(a_{\mathrm{M}}vt, t) = -\frac{1}{2}\,\frac{\chi k_B T}{2v}\sqrt{2\Omega(2\Omega + 4\lambda)}\,e^{-\Gamma_{\mathrm{M}}(a_{\mathrm{M}}) t}\Big[1 - O(t^{-1/2})\Big], \qquad F(a_{\mathrm{M}}vt, t) = -C(a_{\mathrm{M}}vt, t)\Big[1 + O(t^{-1/2})\Big]. \tag{6.9}$$
  *(Verified to $0.5\%$ via $t^{-1/2}$ Richardson extrapolation in Module 4b.)*

- **Regime III — Quantum Matsubara Wedge ($a_{\mathrm{M}}(\gamma) < a < 1$, $y_*(a) > 2\Omega$):**
  Deforming the contour past $\omega_1 = +2i\Omega$ extracts its exact residue in Eq. (4.14). Because $\mathcal{S}(iy; a)$ is strictly convex with minimum at $y_*(a) > 2\Omega$, we have the strict inequality
  $$\Gamma_{\mathrm{M}}(a) \equiv -\mathcal{S}(2i\Omega; a) = a\sqrt{2\Omega(2\Omega + 4\lambda)} - 2\Omega = 2\Omega\left(a\sqrt{1 + 2\gamma} - 1\right) \;<\; 2\lambda\left(1 - \sqrt{1 - a^2}\right) = \Gamma_{\mathrm{ret}}(a). \tag{6.10}$$
  *(At $a = a_{\mathrm{M}}$, both value and first derivative match smoothly: $\Gamma_{\mathrm{M}}(a_{\mathrm{M}}) = \Gamma_{\mathrm{ret}}(a_{\mathrm{M}}) = \frac{2\lambda\Omega}{\lambda+\Omega}$ and $\Gamma'_{\mathrm{M}}(a_{\mathrm{M}}) = \Gamma'_{\mathrm{ret}}(a_{\mathrm{M}}) = \sqrt{2\Omega(2\Omega + 4\lambda)}$, a second-order Legendre-envelope transition!)*
  Consequently, the $n = 1$ Matsubara pole **dominates exponentially** over both the hydrodynamic saddle ($O(t^{-1/2} e^{-\Gamma_{\mathrm{ret}}(a)t})$) and all higher Matsubara poles ($n \ge 2$) throughout $a_{\mathrm{M}} < a < 1$:
  $$\boxed{C(avt, t) \simeq -\frac{\chi k_B T}{2v}\sqrt{2\Omega(2\Omega + 4\lambda)}\,\exp\!\big[-\Gamma_{\mathrm{M}}(a)\, t\big] < 0, \qquad F(avt, t) \simeq +\frac{\chi k_B T}{2v}\sqrt{2\Omega(2\Omega + 4\lambda)}\,\exp\!\big[-\Gamma_{\mathrm{M}}(a)\, t\big] > 0.} \tag{6.11}$$
  Observe four striking qualitative changes compared to classical hydrodynamics:
  1. The algebraic prefactor changes from $t^{-1/2}$ (Gaussian saddle) to **$t^0$** (isolated simple pole residue in $d=1$).
  2. $C$ and $F$ have **opposite signs and identical magnitudes**, giving **$X_{FC}(avt, t) \to -1$**.
  3. The **retarded response** $\Psi(avt, t)$ and $R(avt, t)$ continue to decay at the **faster** classical rate $\Gamma_{\mathrm{ret}}(a)$, so $X(avt, t) = \frac{\Psi}{\beta C} \sim -t^{-1/2} e^{-(\Gamma_{\mathrm{ret}}(a) - \Gamma_{\mathrm{M}}(a)) t} \to 0^-$ exponentially!
  4. In the collapsed-wedge limit $\gamma = \lambda/\Omega \gg 1$, **every fixed ray $a \in (0, 1)$ falls inside Regime III**, where the quantum correlator decay rate scales as the **geometric mean** of $\lambda$ and $\Omega$:
     $$\Gamma_{\mathrm{M}}(a) \simeq a\sqrt{8\lambda\Omega} = a v \sqrt{\frac{2\pi k_B T}{\hbar D}} = \frac{a v}{\xi_T} \qquad (\Omega \ll \Gamma_{\mathrm{M}}(a) \ll 2\lambda). \tag{6.12}$$

- **Regime IV — Propagation Front ($a = 1$) and Spacelike Exterior ($a > 1$):**
  At the causal front $a = 1$, $\Gamma_{\mathrm{M}}(1) = \sqrt{8\lambda\Omega + 4\Omega^2} - 2\Omega < 2\lambda = \Gamma_{\mathrm{ret}}(1)$ strictly for all $\lambda, \Omega > 0$. Thus the ballistic wavefront of $R$ and $\Psi$ ($\propto e^{-2\lambda t}$) is exponentially buried beneath the smooth quantum Matsubara cloud in $C$ and $F$. Moreover, Eq. (6.11) matches the leading $n=1$ term of the exact spacelike series (4.10)–(4.11) **identically**, so $C(avt, t)$ and $F(avt, t)$ pass **completely smoothly across the light cone $a = 1$ without even a kink** in their leading asymptotics, while $R(avt, t)$ and $\Psi(avt, t)$ drop abruptly to zero for $a > 1$.

### 6.3 Exact $T \to 0$ Zero-Point Limit (Non-Commutativity of $T \to 0$ and $t \to \infty$)

If $T \to 0$ is taken *before* $t \to \infty$ (equivalently, the intermediate quantum window $\tau_J \ll t \ll \Omega^{-1}$ at low $T$), the discrete Matsubara poles $\omega_n = 2 n \Omega$ coalesce into a continuous branch cut along $\omega \in i[0, \infty)$ and $\coth(\frac{\beta\hbar\omega}{2}) \to \mathrm{sgn}(\omega)$. Rotating the positive-frequency contour in Eq. (4.8) to the imaginary axis gives the exact $T=0$ representation for $0 < x < vt$:
$$C_{T=0}(x, t) = \frac{\chi\hbar}{4\pi}\int_0^{4\lambda} dy\, e^{-yt} p(y)\sin\!\big(p(y)x\big) - \frac{\chi\hbar}{4\pi v}\int_{4\lambda}^\infty dy\,\sqrt{y(y-4\lambda)}\,e^{-yt + \frac{x}{v}\sqrt{y(y-4\lambda)}} - \frac{\chi\hbar}{4\pi v}\int_0^\infty dy\,\sqrt{y(y+4\lambda)}\,e^{-yt - \frac{x}{v}\sqrt{y(y+4\lambda)}}. \tag{6.13}$$
Expanding the small-$y$ endpoint ($u = \sqrt{4\lambda y}$, $y = D u^2 / v^2$) along any fixed ray $x = a v t$ with $4\lambda a^2 t = x^2/(D t) \gg 1$ yields an **algebraic power-law decay** (identical inside $0 < a < 1$ and outside $a > 1$ the light cone!):
$$C_{T=0}(x = a v t, t) = -\frac{2\chi\hbar D}{\pi (a v t)^3}\left[1 + 180\left(\frac{D t}{x^2}\right)^2 + O\!\left(\frac{D^4 t^4}{x^8}\right)\right] \qquad (a > 0,\; 4\lambda a^2 t \gg 1), \tag{6.14}$$
whereas the retarded response $\Psi(avt, t)$ and $R(avt, t)$ remain **exponentially decaying** at $\Gamma_{\mathrm{ret}}(a)$ inside the cone and identically zero outside. At equal time ($t = 0$), Eq. (4.10) at $T \to 0$ smoothly interpolates across the collective mean free path $\ell = v\tau_J$:
$$C_{T=0}(x, 0) = -\frac{\chi\hbar}{2\pi v}\int_0^\infty dy\,\sqrt{y(y + 4\lambda)}\,e^{-\frac{x}{v}\sqrt{y(y+4\lambda)}} \simeq \begin{cases} -\dfrac{\chi\hbar v}{2\pi x^2} = -\dfrac{N K}{2\pi^2 x^2} & (x \ll \ell,\; \text{Luttinger liquid}), \\[6pt] -\dfrac{2\chi\hbar D}{\pi x^3} & (x \gg \ell,\; \text{quantum diffusion}). \end{cases} \tag{6.15}$$

---

## 7. Finite Local-Equilibration Cutoff $\omega_c = \tau_{\mathrm{eq}}^{-1}$ and General Spatial Dimension $d \ge 1$

### 7.1 Stability Under Finite Local-Equilibration Time $\tau_{\mathrm{eq}}^{\mathrm{ret}} = \omega_c^{-1}$

Retaining the exact Drude–Lorentz bath memory kernel $\Sigma^R_\phi(\omega) = -\frac{i\eta_0\omega}{1 - i\omega/\omega_c}$ in Eq. (2.7) gives
$$\widehat{R}_{nn}^{(\omega_c)}(\omega, k) = \frac{\chi v^2 k^2}{-\omega^2 - \frac{4i\lambda\omega}{1 - i\omega/\omega_c} + v^2 k^2} = \frac{\chi v^2 k^2(1 - i\omega/\omega_c)}{(1 - i\omega/\omega_c)(v^2 k^2 - \omega^2) - 4i\lambda\omega}. \tag{7.1}$$
Its dispersion relation is a cubic in $\omega$ with **all three poles strictly in the lower half-plane** for all $k \in \mathbb{R}$:
1. At $k = 0$: $\omega_0 = 0$ (conserved charge), and $\omega_{J,\mathrm{eq}} = -\frac{i\omega_c}{2}\big(1 \mp \sqrt{1 - 16\lambda/\omega_c}\big)$. For $\omega_c \gg 4\lambda$ ($\tau_{\mathrm{eq}}^{\mathrm{ret}} \ll \tau_J$), the slow current pole sits at $\omega_J \simeq -4i\lambda(1 + 4\lambda/\omega_c) \approx -i/\tau_J$ and the fast local-equilibration pole sits at $\omega_{\mathrm{eq}} \simeq -i(\omega_c - 4\lambda) \approx -i/\tau_{\mathrm{eq}}^{\mathrm{ret}}$.
2. At large $k \gg \omega_c/v$: $\omega_\pm(k) = \pm v k\big(1 + \frac{2\lambda\omega_c}{v^2 k^2} + \dots\big) - i\frac{2\lambda\omega_c^2}{v^2 k^2}$, proving that the **asymptotic causal light-cone velocity remains strictly $v$** ($R^{(\omega_c)}(x,t) \equiv 0$ for $|x| > vt$).
3. Along the positive imaginary axis $\omega = i y$, $q_{\omega_c}(iy) = \frac{i}{v}\sqrt{y^2 + \frac{4\lambda y}{1 + y/\omega_c}}$. At the first Matsubara pole $y = 2\Omega \ll 4\lambda \ll \omega_c$, the Matsubara ray decay rate is
   $$\Gamma_{\mathrm{M}}^{(\omega_c)}(a) = a\sqrt{2\Omega\left(2\Omega + \frac{4\lambda}{1 + 2\Omega/\omega_c}\right)} - 2\Omega = \Gamma_{\mathrm{M}}(a)\left[1 + O\!\left(\frac{\Omega}{\omega_c}\right)\right]. \tag{7.2}$$
   Thus the finite bath cutoff shifts $\Gamma_{\mathrm{M}}(a)$ only by $O(\tau_{\mathrm{eq}}^{\mathrm{ret}}/\tau_{\mathrm{Pl}}) \to 0$ as $T \to 0$ (verified to $0.15\%\text{--}0.21\%$ at $\omega_c/(4\lambda) = 20$ in Module 6).

### 7.2 General Spatial Dimension $d \ge 1$

In any spatial dimension $d \ge 1$, the radial spatial Green's function for $r = |\mathbf{x}| > 0$ is
$$\widehat{R}_{nn}^{(d)}(\omega, r) = \int \frac{d^d k}{(2\pi)^d} e^{i\mathbf{k}\cdot\mathbf{x}} \frac{\chi v^2 k^2}{v^2 k^2 - v^2 q(\omega)^2} = \frac{i\chi}{4}\,q(\omega)^2\left(\frac{q(\omega)}{2\pi r}\right)^{\frac{d-2}{2}} H_{\frac{d-2}{2}}^{(1)}\!\big(q(\omega) r\big) \qquad (r > 0). \tag{7.3}$$
Because the large-argument Hankel asymptotic $H_\nu^{(1)}(q r) \sim \sqrt{\frac{2}{\pi q r}} e^{i(qr - \frac{\nu\pi}{2} - \frac{\pi}{4})}$ carries the **exact same exponential factor $e^{i q(\omega) r}$** in every dimension $d \ge 1$:
- The complex phase $\mathcal{S}(\omega; a) = -i\omega + i a v q(\omega)$, the saddle $\omega_*(a) = i y_*(a)$, the **critical rays $a_c(\gamma)$ and $a_{\mathrm{M}}(\gamma)$**, the **retarded rate $\Gamma_{\mathrm{ret}}(a)$**, and the **Matsubara rate $\Gamma_{\mathrm{M}}(a)$** are **100% dimension-independent**!
- Only the algebraic prefactors depend on $d$:
  - In Regimes I–II ($0 < a < a_{\mathrm{M}}$): $C^{(d)}, F^{(d)}, \Psi^{(d)} \propto t^{-d/2} e^{-\Gamma_{\mathrm{ret}}(a) t}$ with identical FDT ratios $X \to \tan z / z$ and $X_{FC} \to 1/\cos z$.
  - In Regimes III–IV ($a > a_{\mathrm{M}}$): $C^{(d)}(avt, t) \simeq -F^{(d)}(avt, t) \propto -(avt)^{-\frac{d-1}{2}} e^{-\Gamma_{\mathrm{M}}(a) t}$ with $X_{FC} \to -1$. In particular, for $d = 3$ where $H_{1/2}^{(1)}(z) = -i\sqrt{\frac{2}{\pi z}} e^{iz}$, $\widehat{R}_{nn}^{(3)}(\omega, r) = \frac{\chi}{4\pi r} q(\omega)^2 e^{i q(\omega) r}$ is elementary, yielding the exact closed-form Matsubara asymptotics:
    $$C^{(3)}(avt, t) \simeq -F^{(3)}(avt, t) \simeq -\frac{\chi k_B T}{4\pi v^2 (a v t)}\,2\Omega(2\Omega + 4\lambda)\,\exp\!\big[-\Gamma_{\mathrm{M}}(a)\, t\big] \qquad (a > a_{\mathrm{M}}), \tag{7.4}$$
    verified to $1.5 \times 10^{-4}$ in Module 7.

---

## 8. Dynamically Relevant Velocity $v$ and Complete Time-Scale Hierarchy

### 8.1 Dynamically Relevant Propagation Speed $v$

In our model and transport class, the dynamically relevant speed $v$ is the **collective hydrodynamic charge-sound velocity**
$$v = \sqrt{\frac{D}{\tau_J}} = \sqrt{\frac{\mathcal{D}_W}{\chi}}, \qquad \mathcal{D}_W \equiv \frac{\sigma_{\mathrm{dc}}}{\tau_J} = \lim_{\tau_J^{-1} \ll \omega \ll \omega_c} \omega\,\mathrm{Im}\,\sigma(\omega), \tag{8.1}$$
where $\mathcal{D}_W$ is the collective Drude weight inside the hydrodynamic frequency window. In the microscopic Luttinger liquid (2.2), $v$ is strictly interaction-renormalized ($v \neq v_F$ for $K \neq 1$), distinct from both a bare quasiparticle speed and the many-body butterfly speed $v_B$, and bounded by the microscopic Lieb–Robinson velocity $v \le v_{\mathrm{LR}}$.

When the classical wedge collapses ($\gamma = \lambda/\Omega \to \infty$), $v$ plays a sharp **dual physical role**:
1. **Causal & Retarded Sector ($R, \Psi$):** $v$ remains the exact sharp light-cone speed ($R = \Psi \equiv 0$ for $|x| > vt$) and governs the retarded ray decay rate $\Gamma_{\mathrm{ret}}(a) = \frac{v^2}{2D}(1 - \sqrt{1 - (x/vt)^2})$ up to the front $a = 1$.
2. **Quantum Correlation Sector ($C, F$):** Expressed in physical velocities rather than ratios $a = |x|/(vt)$, the two critical rays collapse onto the time axis as
   $$v_c(T) = a_c v \xrightarrow[\gamma\gg 1]{} \sqrt{4 D \Omega} = \sqrt{\frac{4\pi k_B T D}{\hbar}} \ll v, \qquad v_{\mathrm{M}}(T) = a_{\mathrm{M}} v \xrightarrow[\gamma\gg 1]{} \sqrt{8 D \Omega} = \sqrt{2}\,v_c(T) \ll v. \tag{8.2}$$
   Beyond $v_{\mathrm{M}}(T)$ (all fixed rays $a \in (0, 1]$ as $T \to 0$), the leading Matsubara exponent $\Gamma_{\mathrm{M}}(x/(vt)) t = \frac{x}{\xi_T} - 2\Omega t$ depends at leading order only on $D$ and $T$ (via $\xi_T = \sqrt{\hbar D / (2\pi k_B T)}$), with $v$ entering only through $O(\Omega/\lambda) = O(k_B T \tau_J/\hbar)$ relativistic/ballistic corrections and through the underlying relation $D = v^2 \tau_J$.

### 8.2 Complete Time-Scale Hierarchy

Collecting all microscopic, hydrodynamic, quantum-thermal, and nonlinear scales in the low-temperature collapsed-wedge regime ($T \to 0$, $N \gg 1$, $\gamma = \lambda/\Omega \gg 1$):

$$\tau_{\mathrm{micro}} \;\sim\; \frac{a}{v} \;\lesssim\; \tau_{\mathrm{eq}}^{\mathrm{ret}} = \omega_c^{-1} \;\ll\; \tau_J = \frac{D}{v^2} = \frac{1}{4\lambda} \;\ll\; \frac{\tau_{\mathrm{Pl}}}{\pi} = \Omega^{-1} = \frac{\hbar}{\pi k_B T} \;\sim\; \tau_{\mathrm{eq}}^{(F)} \;\ll\; t_{\mathrm{diff}}(x) = \frac{x^2}{4 D} \quad (x \gg \xi_T). \tag{8.3}$$

- **$\tau_{\mathrm{micro}} \lesssim \tau_{\mathrm{eq}}^{\mathrm{ret}} = \omega_c^{-1}$:** UV cutoff and decay time of all non-hydrodynamic poles of $G^R_{nn}(\omega, k)$, satisfying the hydrodynamic assumption $\tau_{\mathrm{eq}}^{\mathrm{ret}} \le \tau_J$ and the MIR condition $\ell = v\tau_J \gg a$.
- **$\tau_J = D/v^2 = (4\lambda)^{-1}$:** Slow current relaxation time. Governs the ballistic-to-diffusive crossover of $R(x,t)$ and $\Psi(x,t)$ and sets the ray decay scale $\lambda = 1/(4\tau_J)$.
- **$\tau_J \ll t \ll \Omega^{-1}$:** Sub-Planckian quantum window. $\Psi(0,t)$ is already diffusive; $C(0,t) \simeq -\frac{\chi\hbar}{8\sqrt{\pi D}\,t^{3/2}}$ and $C(avt,t) \simeq -\frac{2\chi\hbar D}{\pi(avt)^3}$ are algebraic zero-point quantum correlators; $F(0,t)$ is Planckian-blurred.
- **$\Omega^{-1} = \frac{\tau_{\mathrm{Pl}}}{\pi} \sim \tau_{\mathrm{eq}}^{(F)}$:** Thermal Matsubara time. Marks the onset of classical diffusion in $C(0,t)$ and $F(0,t)$ (saturating the Qi–Milekhin–Delacrétaz bound [2]), the entry time $t = \xi^2/\Omega$ of parabolic diffusive slices $x = \xi\sqrt{4Dt}$ into the collapsed classical wedge, and the crossover from $T=0$ algebraic tails to exponential Matsubara decay $e^{-\Gamma_{\mathrm{M}}(a)t}$ along fixed rays $a > a_{\mathrm{M}}$.
- **Ray bifurcation separation time $t_{\mathrm{bif}}(a) \sim [\Gamma_{\mathrm{ret}}(a) - \Gamma_{\mathrm{M}}(a)]^{-1}$:** Time beyond which the Matsubara pole separates cleanly from the hydrodynamic saddle along a ray $a > a_{\mathrm{M}}$ (diverging as $(a - a_{\mathrm{M}})^{-2}$ at the pole-saddle collision ray $a = a_{\mathrm{M}}$).
- **Large-$N$ loop suppression:** Nonlinear hydrodynamic loop corrections are controlled by $O(1/N)$ (pushing the short-time UV loop scale $\tau_{\mathrm{loop}} \propto N^{-2/d} \to 0$), guaranteeing perturbative stability of the KMS-exact effective quantum description across the entire hierarchy (8.3).

---

## 9. Independent Numerical Verification Summary

All analytical derivations were independently verified in `verify_all.py` (executed with `python3 -I -W error`, zero warnings, zero errors; full log in `verification_output.txt`) across seven independent modules:

| Module | Verification Target | Key Quantitative Results |
| :--- | :--- | :--- |
| **1. Exact Cross-Checks & Time-Domain FDT** | Arch contour vs exact Bessel $T\Psi$; Arch vs LHP branch-cut+Matsubara $C$; direct time-domain convolutions $F = g_\Omega * C$, $T\Psi = D_\Omega * C$ | Bessel match `3.28e-14`; Arch vs LHP `2.38e-13`–`5.03e-10`; time-domain FDT errors `1.46e-07` ($g_\Omega$), `4.62e-06` ($D_\Omega$) |
| **2. Microscopic Unitary Lattice Model** | Exact normal-mode diagonalization of 1D interacting Luttinger lattice ($L=400$ sites $\times$ $M_B=400$ bath modes, $\gamma=5$) vs continuum EFT | Bath self-energy `5.48e-12`; `0.02%–0.65%` match in $a \le 0.48$; negative $C$ & $12\times$ enhancement at $a=0.853$ (`1.5%–2.8%`); approximate (numerical) outside-cone causality at $a=1.147$: $|T\Psi_{\mathrm{mic}}| = 4.74\times 10^{-11}$, $|T\Psi_{\mathrm{mic}}|/|C_{\mathrm{mic}}| = 1.61\times 10^{-5} < 10^{-2}$ (cross-platform relative threshold) |
| **3. Time-Axis & Parabolic Diffusion** | $\gamma=100$ sub-Planckian $C_{T=0}$, Planckian crossover, QMD bound, parabolic slices $x = \xi\sqrt{4Dt}$, and $O((\Omega t)^{-2})$ KMS terms | $\max|F'/F|/\Omega = 0.555 \le 1$; `C/C_kms = 0.999963`, `F/F_kms = 0.999974` at $\Omega t=20$; parabolic Gaussian match `< 1%` |
| **4. Four Ray Regimes & Wedge Collapse** | Full ray scan at $\gamma=5$; exact $\frac{1}{2}$-residue at $a=a_{\mathrm{M}}$; collapse of $a_{\mathrm{zero}} \to a_c(\gamma)$ and $\Gamma_{\mathrm{M}}$ for $\gamma \in \{0.1, 1, 5, 20, 100\}$ | 5-digit rate match across all 4 regimes; $X_{FC} = -1.0000$ in Regime III–IV; Richardson $\frac{1}{2}$-residue `0.5027`, `0.4989`; $a_{\mathrm{zero}}$ vs $a_c$ within `0.14%–0.49%`; $\Gamma_{\mathrm{M}}$ within `1.4e-7`–`2.5e-4` |
| **5. Exact $T = 0$ Quantum Limit** | Algebraic $C_{T=0}(avt,t) \simeq -\frac{2\chi\hbar D}{\pi(avt)^3}$ vs exponential $\Psi$; equal-time Luttinger-to-diffusive crossover | Fixed rays $a \in \{0.3, 0.7, 1.3\}$ match `-2D/(pi x^3)` within `0.05%–1.3%` while $\Psi \le 10^{-15}$; $x^{-2} \to x^{-3}$ crossover verified |
| **6. Finite Cutoff $\omega_c = \tau_{\mathrm{eq}}^{-1}$** | Exact 3-pole hierarchy at $\omega_c/(4\lambda) = 20$, causal speed $v$, and $\Gamma_{\mathrm{M}}^{(\omega_c)}$ stability | Poles exact to `1e-11`; asymptotic speed $v$ within `< 1e-3`; $\Gamma_{\mathrm{M}}$ shift `0.15%–0.21%` $= O(\Omega/\omega_c)$ |
| **7. Higher Dimension $d = 3$** | Exact $d=3$ arch-contour test across all 4 ray regimes ($a \in \{0.20, 0.48, 0.80, 1.15\}$) | Dimension-independent rates confirmed to `0.02%`; exact $d=3$ Matsubara amplitude `C/C_asym = 1.000150` ($a=0.80$) and `1.000000` ($a=1.15$), $X_{FC} = -1.000000$ |

---

## References

1. L. Foini, J. Kurchan, and S. Pappalardi, *Planckian dissipation from classical hydrodynamics*, [arXiv:2605.19450](https://arxiv.org/abs/2605.19450) (2026).
2. M. Qi, A. Milekhin, and L. Delacrétaz, *Planckian bound on the local equilibration time*, [arXiv:2602.17638](https://arxiv.org/abs/2602.17638) (2026).
3. S. D. Chowdhury, S. A. Hartnoll, A. Hebbar, and R. Khondaker, *Bootstrapping transport in the Drude–Kadanoff–Martin model*, [arXiv:2509.18255](https://arxiv.org/abs/2509.18255) (2025).
4. M. Crossley, P. Glorioso, and H. Liu, *Effective field theory of dissipative fluids*, [arXiv:1511.03646](https://arxiv.org/abs/1511.03646) (2015); JHEP 09 (2017) 095.
5. R. A. Davison and B. Goutéraux, *Momentum dissipation and effective theories of coherent and incoherent transport*, [arXiv:1411.1062](https://arxiv.org/abs/1411.1062) (2014); JHEP 01 (2015) 039.
6. S. Pappalardi, L. Foini, and J. Kurchan, *Quantum bounds and fluctuation-dissipation relations*, [arXiv:2110.03497](https://arxiv.org/abs/2110.03497) (2021); SciPost Phys. 12, 130 (2022).
7. S. Caron-Huot and G. D. Moore, *Spacelike thermal correlators are almost time-independent*, [arXiv:2209.02641](https://arxiv.org/abs/2209.02641) (2022); Phys. Rev. D 106, 125015 (2022).
