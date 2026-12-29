# One-Loop $\mathcal{O}(\alpha_s)$ QCD Corrections to All Subleading-Power Contributions to the $B \to \gamma\ell\nu$ Form Factors

**Problem ID**: `PC-015887` (High-Energy Physics)
**Author**: Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## Executive Summary

We compute the complete one-loop $\mathcal{O}(\alpha_s)$ QCD corrections, ultraviolet/infrared renormalization, renormalization-group (RG) evolution, and factorization-scale dependence for **every** next-to-leading-power (NLP) mechanism contributing to the $B^- \to \gamma\ell^-\bar\nu_\ell$ vector and axial-vector form factors $F_V(E_\gamma)$ and $F_A(E_\gamma)$ that was previously known only at tree level:

1. **Mechanism (A) — Local hard-collinear light-quark propagator expansion** ($\Delta\xi_{\rm hc}$): exact 1-loop hard matching $C_{\Delta\xi,\rm hc}^{(1)}(x,\mu_h)$, hard-collinear jet function $J_{\Delta\xi,\rm hc}^{(1)}(2E_\gamma\omega,\mu_{hc})$, exact $1/\epsilon$ and $\mu$-scale cancellation $+\frac{1}{2}-2+\frac{3}{2}=0$ against the HQET decay-constant factor $K^{-1}(\mu)$, single-logarithmic LL RG factor $U_{\Delta\xi}(\mu_h,\mu_{hc})$, and a **newly induced 1-loop symmetry-preserving piece** $\xi_{\Delta\xi,\rm hc}^{(1)}$.
2. **Mechanism (B) — Photon emission from the heavy $b$ quark** ($\Delta\xi_b$): exact UV/IR-finite, QCD-gauge-invariant, QED-Ward-identity-preserving 1-loop matching functions $C_V^{(b,1)}(x)$ and $C_A^{(b,1)}(x)$ in terms of the physical QCD decay constant $f_B$, including exact $x\to 0$ Low-theorem limits ($C_V^{(b,1)}(0)=0$, $C_A^{(b,1)}(0)=+6$) and a **newly induced 1-loop symmetry-preserving piece** $\xi_b^{(1)}$.
3. **Mechanism (C) — $1/m_b$ HQET expansion of the $b$-quark field in the weak current** ($\xi_{\rm hqe}$): exact all-orders-in-$\epsilon$ reparametrization-invariance (RPI) jet identity $J_{\rm hqe}^{(1)}=J_\perp^{(1)}$, exact RPI-derivative hard matching $x\partial_x C_\perp^{(1)}(x,\mu_h)$, opposite-chirality form factor $F_2^{(1)}(x)$, chromomagnetic matching $c_{\rm mag}(\mu_h)$, and a **newly induced 1-loop $1/m_b$ symmetry-breaking contribution** $\Delta\xi_{[\phi_+]}^{(1)}$ with exact $3-5+2=0$ scale cancellation.
4. **Mechanism (D) — Non-local hard-collinear propagator expansion & two-particle twist-4 $B$-meson LCDA** ($g_+(\omega), \phi_-(\omega)$): exact proof resolving an off-shell $k^2=0$ tree-level double-counting discrepancy between Cui–Shen–Wang–Wei (arXiv:2308.16436) and Beneke–Braun–Ji–Wei (arXiv:1804.04962), together with exact $D$-dimensional 1-loop hard-collinear jet functions $J_{g_+}^{(1)}$ and $J_{n\cdot k}^{(1)}$ and their $+C_F/\epsilon$ EOM mixing pole.
5. **Mechanism (E) — Three-particle higher-twist $B$-meson LCDAs** ($\Phi_3, \Psi_4, \widetilde\Psi_4$): proof by SCET soft-collinear decoupling that $\Phi_3$ inherits exact LP hard/jet functions $(C_\perp, J_\perp)$, plus a full 11-diagram $D$-dimensional SCET Wilson-line calculation for $\widetilde\Psi_4$ ($G_{\perp\perp}$) proving $F_V=F_A$ across all 11 diagrams, $1/\epsilon^2 = 2C_F + 0\cdot C_A$, and an **exact zero-residual symbolic match** of the $C_F$ $1/\epsilon$ pole to the Braun–Ji–Manashov (arXiv:1703.02446) evolution kernel $2(H^{22}_{qh}+\frac{5}{4})$.
6. **Mechanism (F) — Higher-twist photon-LCDA resolved-photon contributions** ($\psi^{(v)}, \psi^{(a)}, \mathbb{A}, \bar h_\gamma$ and 3PHT): exact 3-master 1-mass triangle reduction reproducing Twist-2 arXiv:2308.16436 Eq. (24) to literal zero symbolic residual and Eq. (26) to $10^{-9}$; exact symbolic 1-loop Twist-3 kernel $T_3^{(1)}$ with an analytic threshold-delta mass-shift splitting theorem for $\psi^{(v)}(1)\neq 0$; exact $D$-dimensional $-\frac{1}{16}\Box_q[(p\cdot q)\Pi_{\rm tw2}^{\rm bare}]$ NLO operator theorem (including the $\mathcal{O}(\epsilon)\times 1/\epsilon$ rational shift) for Twist-4 $\mathbb{A}(u)$ and $\bar h_\gamma(u)$; and **discovery and correction of a dimensional misprint** in arXiv:2308.16436 Eq. (27).

All analytical derivations, invariance/limit identities, and phenomenological tables are independently verified in [verify_all.py](verify_all.py) with archived output in [verification_output.txt](verification_output.txt).

---

## 1. Kinematics, Conventions & Exact Tree-Level NLP Classification

### 1.1 Kinematics and Form-Factor Decomposition
We follow the exact conventions of Beneke–Rohrwild (arXiv:1110.3228), Beneke–Braun–Ji–Wei (arXiv:1804.04962), and Cui–Shen–Wang–Wei (arXiv:2308.16436). For $B^-(p_B) \to \gamma(p)\ell^-\bar\nu_\ell$ with $p_B = m_B v$ ($v^2 = 1$) and $q = p_B - p$:
- Introduce light-cone vectors $n^\mu, \bar n^\mu$ satisfying $n^2 = \bar n^2 = 0$, $n\cdot\bar n = 2$, $v^\mu = \frac{1}{2}(n^\mu + \bar n^\mu)$, so $p^\mu = E_\gamma \bar n^\mu$ with $n\cdot p = 2 E_\gamma$, $q^2 = m_B^2 - 2 m_B E_\gamma$, and dimensionless photon-energy variable
$$x \equiv \frac{2 E_\gamma}{m_b} = \frac{n\cdot p}{m_b}, \qquad 0 < x \lesssim \frac{m_B}{m_b}.$$
- The hadronic tensor is defined by
$$T^{\mu\nu}(p,q) = \int d^4x\, e^{i p\cdot x} \langle 0 | T\{ j_{\rm em}^\nu(x), [\bar u \gamma^\mu (1-\gamma_5) b](0) \} | B^-(p_B) \rangle = v\cdot p \left( g^{\mu\nu} \hat F_A(E_\gamma) - i\varepsilon^{\mu\nu n v} F_V(E_\gamma) \right) + \cdots,$$
with $\varepsilon^{0123} = +1$, $Q_u = +\frac{2}{3}$, $Q_b = -\frac{1}{3}$, $Q_\ell = -1$, and physical axial form factor
$$F_A(E_\gamma) = \hat F_A(E_\gamma) + \frac{Q_\ell f_B}{E_\gamma}.$$
- The differential decay width for massless leptons is
$$\frac{d\Gamma}{dE_\gamma} = \frac{\alpha_{\rm em} G_F^2 |V_{ub}|^2}{6\pi^2} m_B E_\gamma^3 \left(1 - \frac{2 E_\gamma}{m_B}\right) \left( |F_V(E_\gamma)|^2 + |F_A(E_\gamma)|^2 \right).$$
- Separating leading-power (LP) and symmetry-preserving ($\xi$) / symmetry-breaking ($\Delta\xi$) NLP contributions:
$$F_V(E_\gamma) = \frac{Q_u m_B}{2 E_\gamma} R(E_\gamma) + \xi(E_\gamma) + \Delta\xi(E_\gamma), \qquad \hat F_A(E_\gamma) = \frac{Q_u m_B}{2 E_\gamma} R(E_\gamma) + \xi(E_\gamma) - \Delta\xi(E_\gamma).$$
- Perturbative expansions are expressed in dimensional regularization $D = 4 - 2\epsilon$ in the $\overline{\rm MS}$ scheme, with standard logarithms
$$L_h \equiv \ln\frac{\mu_h^2}{m_b^2}, \qquad L_p \equiv \ln\frac{2 E_\gamma \omega}{\mu_{hc}^2}, \qquad L_1 \equiv \ln\frac{2 E_\gamma \omega_1}{\mu_{hc}^2}, \qquad L_s \equiv \ln\frac{\mu^2}{\omega^2}, \qquad L_\nu \equiv \ln\frac{\nu^2}{m_b^2},$$
color factors $C_F = \frac{4}{3}$, $C_A = 3$, $T_F = \frac{1}{2}$, and static-to-QCD decay constant matching $\tilde f_B(\mu) = K^{-1}(\mu) f_B$ with
$$K^{-1}(\mu) = 1 + \frac{\alpha_s(\mu) C_F}{4\pi}\left(\frac{3}{2}\ln\frac{\mu^2}{m_b^2} + 2\right) + \mathcal{O}(\alpha_s^2), \qquad \frac{d\ln\tilde f_B(\mu)}{d\ln\mu} = +3 C_F \frac{\alpha_s(\mu)}{4\pi} + \mathcal{O}(\alpha_s^2).$$

### 1.2 Exact Tree-Level Off-Shell Double-Counting Theorem (`2308.16436` vs `1804.04962`)
Before computing $\mathcal{O}(\alpha_s)$ corrections, we must establish a non-redundant tree-level NLP basis. In Cui–Shen–Wang–Wei (arXiv:2308.16436 Eqs. (22)–(23)), the light-quark hard-collinear propagator $i(\slashed p - \slashed k)/[(p-k)^2 + i0]$ is expanded after prematurely setting $k^2 = 0$, yielding
$$\left.\frac{i(\slashed p - \slashed k)}{(p-k)^2}\right|_{k^2=0} = -\frac{i}{\bar n\cdot k}\frac{\slashed{\bar n}}{2} + \frac{i\,n\cdot k}{2 E_\gamma \bar n\cdot k}\frac{\slashed{\bar n}}{2} + \frac{i\slashed k_\perp}{2 E_\gamma \bar n\cdot k} + \frac{i}{2 E_\gamma}\frac{\slashed n}{2}.$$
**Theorem 1.1 (Exact Off-Shell Cancellation & Double-Counting Resolution).** *Retaining the exact off-shell virtuality $k^2 = (\bar n\cdot k)(n\cdot k) - k_\perp^2 = \omega\, n\cdot k - k_\perp^2$ of the soft spectator quark prior to the $1/(2 E_\gamma)$ expansion gives*
$$\frac{\slashed p - \slashed k}{(p-k)^2} = \frac{(2 E_\gamma - n\cdot k)\frac{\slashed{\bar n}}{2} - \omega\frac{\slashed n}{2} - \slashed k_\perp}{-2 E_\gamma \omega + \omega\, n\cdot k - k_\perp^2}.$$
*Expanding the $\frac{\slashed{\bar n}}{2}$ coefficient systematically in $1/(2 E_\gamma)$:*
$$-\frac{1}{\omega}\,\frac{1 - \frac{n\cdot k}{2 E_\gamma}}{1 - \frac{n\cdot k}{2 E_\gamma} + \frac{k_\perp^2}{2 E_\gamma\omega}} = -\frac{1}{\omega}\left[1 - \frac{k_\perp^2}{2 E_\gamma\omega} + \mathcal{O}\!\left(\frac{\Lambda^2}{E_\gamma^2}\right)\right].$$
*The linear $\frac{n\cdot k}{2 E_\gamma\omega}\frac{\slashed{\bar n}}{2}$ term from the numerator cancels **identically** against the denominator expansion.*

**Consequence:** The non-local $\mathcal{O}(n\cdot k)$ term $\xi^{\rm fac}_{\rm hc}$ in arXiv:2308.16436 Eq. (23) arises solely from dropping $k^2$ before expanding and **double-counts** the EOM/twist-4 dynamics already contained in $g_+(\omega)$ and $\xi^{\rm fac}_{\rm ht}$ of Beneke–Braun–Ji–Wei (arXiv:1804.04962 Eq. (3.5)). In the exact non-double-counted basis (verified symbolically in Suite 5 of `verify_all.py`), the six distinct physical NLP mechanisms are:
- **(A)** Local hard-collinear $\frac{\slashed n}{4 E_\gamma}$ propagator term: $\Delta\xi_{\rm hc}^{(0)} = \frac{Q_u \tilde f_B m_B}{(2 E_\gamma)^2}$.
- **(B)** Heavy $b$-quark photon emission: $\Delta\xi_b^{(0)} = \frac{Q_b f_B m_B}{2 m_b E_\gamma}$.
- **(C)** $1/m_b$ HQET expansion of the $b$-quark field in the weak current: $\xi_{\rm hqe}^{(0)}$.
- **(D)** Two-particle twist-4 $k_\perp^2$ propagator expansion ($g_+(\omega)$, related via QCD EOM to $\phi_-(\omega)$): $\xi_{{\rm ht},2p}^{(0)}$.
- **(E)** Three-particle higher-twist $B$-meson LCDAs ($\Phi_3$ in $\xi_{\rm hqe}$ and $\psi_4 - \widetilde\psi_4$ in $\xi_{{\rm ht},3p}$).
- **(F)** Higher-twist photon-LCDA resolved-photon contributions ($\psi^{(v)}, \psi^{(a)}, \mathbb{A}, \bar h_\gamma$, and NNLP 3PHT $S, \widetilde S, T_i, S_\gamma, T_4^\gamma$).

For completeness, we compute the exact 1-loop HC jet function for **both** the genuine $k_\perp^2$ operator $g_+(\omega)$ and the $\mathcal{O}(n\cdot k/(2E_\gamma\omega))$ operator, allowing direct comparison in either the non-double-counted (`1804.04962`) or `2308.16436` basis.

---

## 2. Mechanism (A): One-Loop QCD Corrections to Local Hard-Collinear Propagator Expansion ($\Delta\xi_{\rm hc}$)

At tree level, the $\frac{i}{2 E_\gamma}\frac{\slashed n}{2}$ term of the hard-collinear light-quark propagator yields the single largest symmetry-breaking NLP term,
$$\Delta\xi_{\rm hc}^{(0)}(E_\gamma) = \frac{Q_u \tilde f_B(\mu) m_B}{(2 E_\gamma)^2},$$
which shifts $F_A$ by $-30\text{--}40\%$ at $E_\gamma \approx 1.5\,\mathrm{GeV}$.

### 2.1 Hard Matching Coefficient $C_{\Delta\xi,\rm hc}^{(1)}(x, \mu_h)$ and Induced $\xi_{\Delta\xi,\rm hc}^{(1)}$
Matching full QCD onto the local NLP SCET$_{\rm I}$ operator $\mathcal{O}_{\Delta\xi} = \frac{Q_u}{2 E_\gamma} \bar q_s \gamma_\perp^\nu \frac{\slashed n}{2} \gamma_\perp^\mu (1-\gamma_5) h_v$ at one loop in $D = 4 - 2\epsilon$ (computing all 4 full-QCD diagrams — weak vertex, electromagnetic vertex, light-quark self-energy, and heavy-light box — in general covariant $R_\xi$ gauge and expanding to $\mathcal{O}(1/(2E_\gamma))$ in the local $\omega^0$ projection):
1. **QCD gauge invariance**: The $\xi_{\rm QCD}$-dependent part vanishes identically: $(0, 0)$ for both $1/\epsilon$ and finite parts.
2. **Exact vanishing of double poles**: The $1/\epsilon^2$ Sudakov cusp pole vanishes identically ($c_{-2} = 0$), because the local $\mathcal{O}(1/(2E_\gamma)^2)$ operator has no collinear Wilson-line cusp enhancement in the symmetry-breaking projection.
3. **Exact Hard Matching Function ($\overline{\rm MS}$)**:
$$C_{\Delta\xi,\rm hc}(x, \mu_h) = 1 + \frac{\alpha_s(\mu_h) C_F}{4\pi}\left[\frac{1}{2}\ln\frac{\mu_h^2}{m_b^2} - \frac{2(x-2)}{x-1}\ln x - (x + 2)\right] + \mathcal{O}(\alpha_s^2),$$
with bare IR pole $+\frac{\alpha_s C_F}{4\pi}\frac{1}{2\epsilon}$. Note the exact smoothness at $x \to 1$: $\lim_{x\to 1} C_{\Delta\xi,\rm hc}^{(1)}(x,\mu_h) = \frac{1}{2}\ln\frac{\mu_h^2}{m_b^2} - 1$.
4. **Newly Induced 1-Loop Symmetry-Preserving Contribution $\xi_{\Delta\xi,\rm hc}^{(1)}$**:
At $\mathcal{O}(\alpha_s)$, the hard-region projection of the local $\mathcal{O}(1/(2E_\gamma)^2)$ operator generates a UV- and IR-finite ($0/\epsilon^2 + 0/\epsilon$) symmetry-preserving form-factor shift (with **identically zero** hard-collinear counterpart, $J_{\xi,\rm loc}^{(1)} \equiv 0$):
$$\xi_{\Delta\xi,\rm hc}^{(1)}(E_\gamma) = -\frac{\alpha_s(\mu_h) C_F}{4\pi}\, x \left(\ln\frac{\mu_h^2}{m_b^2} + \frac{x}{x-1} - \frac{x\ln x}{(x-1)^2}\right) \Delta\xi_{\rm hc}^{(0)}(E_\gamma),$$
smooth at $x \to 1$ with limit $-(\ln\frac{\mu_h^2}{m_b^2} + \frac{1}{2})\Delta\xi_{\rm hc}^{(0)}$.

### 2.2 Hard-Collinear Jet Function $J_{\Delta\xi,\rm hc}^{(1)}(2 E_\gamma\omega, \mu_{hc})$ & Exact RG Cancellation
Computing the four 1-loop SCET$_{\rm I} \to \text{SCET}_{\rm II}$ hard-collinear diagrams on the local $\frac{\slashed n}{4 E_\gamma}$ insertion yields
$$J_{\Delta\xi,\rm hc}(2 E_\gamma\omega, \mu_{hc}) = 1 + \frac{\alpha_s(\mu_{hc}) C_F}{4\pi}\left[2\ln\frac{2 E_\gamma\omega}{\mu_{hc}^2} - 2\right] + \mathcal{O}(\alpha_s^2),$$
with bare UV/IR pole $-\frac{\alpha_s C_F}{4\pi}\frac{2}{\epsilon}$ and zero $1/\epsilon^2$ pole.

**Theorem 2.1 (Exact Pole Cancellation & Single-Log RG Resummation for $\Delta\xi_{\rm hc}$).** *Combining the Hard function, Hard-Collinear Jet function, and HQET static decay-constant matching $K^{-1}(\mu) = 1 + \frac{\alpha_s C_F}{4\pi}(\frac{3}{2}\ln\frac{\mu^2}{m_b^2}+2)$, both the $1/\epsilon$ poles and the $\mu$-dependence cancel identically:*
$$\left.\frac{d}{d\ln\mu^2}\left[C_{\Delta\xi,\rm hc}^{(1)}(x,\mu) + J_{\Delta\xi,\rm hc}^{(1)}(2E_\gamma\omega,\mu) + K^{-1(1)}(\mu)\right]\right|_{\text{1-loop}} = \frac{\alpha_s C_F}{4\pi}\left(+\frac{1}{2} - 2 + \frac{3}{2}\right) = 0,$$
*which also agrees identically with the Catani IR pole formula for the heavy-light color dipole. Resumming the single logarithm $\gamma_{\Delta\xi} = +C_F \frac{\alpha_s}{4\pi}$ between $\mu_h$ and $\mu_{hc}$ yields the closed-form LL RG evolution factor:*
$$U_{\Delta\xi}(\mu_h, \mu_{hc}) = \left(\frac{\alpha_s(\mu_{hc})}{\alpha_s(\mu_h)}\right)^{-\frac{C_F}{2\beta_0}}, \qquad \beta_0 = 11 - \frac{2 n_f}{3}.$$
*Thus the RG-improved NLO prediction for Mechanism (A) is:*
$$\Delta\xi_{\rm hc}^{\rm NLO}(E_\gamma) = \frac{Q_u \tilde f_B(\mu_{hc}) m_B}{(2 E_\gamma)^2} U_{\Delta\xi}(\mu_h, \mu_{hc})\, C_{\Delta\xi,\rm hc}(x, \mu_h) \int_0^\infty d\omega\, J_{\Delta\xi,\rm hc}(2 E_\gamma\omega, \mu_{hc})\,\phi_+(\omega, \mu_{hc}),$$
where $\int_0^\infty d\omega\,\phi_+(\omega,\mu) = 1$ normalizes the local tree term while $\int_0^\infty d\omega\,\ln(2E_\gamma\omega/\mu_{hc}^2)\phi_+(\omega,\mu_{hc})$ fixes the logarithmic scale. Verified symbolically in Suite 3 of `verify_all.py`.

---

## 3. Mechanism (B): One-Loop QCD Corrections to Heavy $b$-Quark Photon Emission ($\Delta\xi_b$)

Photon radiation directly from the heavy $b$ quark produces a local $1/m_b$ symmetry-breaking contribution at tree level:
$$F_V^{(b,0)}(E_\gamma) = +\Delta\xi_b^{(0)}(E_\gamma), \qquad \hat F_A^{(b,0)}(E_\gamma) = -\Delta\xi_b^{(0)}(E_\gamma), \qquad \Delta\xi_b^{(0)}(E_\gamma) = \frac{Q_b f_B m_B}{2 m_b E_\gamma}.$$

### 3.1 Exact $D$-Dimensional One-Loop Calculation in Physical $f_B$
Because the internal heavy quark propagator $1/[(p_b - p)^2 - m_b^2] = -1/(2 m_b E_\gamma)$ is hard ($\mathcal{O}(m_b^2)$) for $E_\gamma \sim \mathcal{O}(m_b)$ and the spectator soft light quark carries zero hard momentum, the entire 1-loop QCD correction factorizes into an exact hard-scale matching ratio between the $B\to\gamma$ amplitude and the physical QCD $B$-meson decay constant $f_B$ (defined via $\langle 0|\bar u\gamma^\mu\gamma_5 b|B^-\rangle = i f_B p_B^\mu$).

Computing all four 1-loop diagrams (weak vertex correction, heavy-quark QED vertex correction, heavy-quark self-energy with on-shell mass renormalization $\delta m_b^{\rm OS} = -m_b\frac{\alpha_s C_F}{4\pi}(\frac{3}{\epsilon}+4)$, and the heavy-light box diagram) in $D = 4 - 2\epsilon$ dimensions and dividing by the 1-loop QCD-to-HQET axial-current matching $K(\mu)$ to express the result directly in terms of the RG-invariant physical decay constant $f_B$:

**Theorem 3.1 (Exact One-Loop Heavy-Quark Photon-Emission Functions).** *In terms of the physical QCD decay constant $f_B$, the one-loop QCD corrections to heavy $b$-quark photon emission are **completely UV- and IR-finite** ($0/\epsilon^2 + 0/\epsilon$), **exact in $\xi_{\rm QCD}$** (gauge invariant), and satisfy the **$D$-dimensional QED Ward identity** $p_\nu T^{\mu\nu}_{(b)} = 0$ identically:*
$$F_V^{(b)}(E_\gamma) = +\Delta\xi_b^{(0)}(E_\gamma)\left[1 + C_V^{(b,1)}(x)\right], \qquad \hat F_A^{(b)}(E_\gamma) = -\Delta\xi_b^{(0)}(E_\gamma)\left[1 + C_A^{(b,1)}(x)\right],$$
*with exact closed-form one-loop coefficients:*
$$C_V^{(b,1)}(x) = \frac{\alpha_s(\mu_h) C_F}{4\pi}\left[-\frac{2\,\mathrm{Li}_2(1-x) - \frac{\pi^2}{3}}{x} + \frac{3x - 2}{x - 1}\ln x - 2\right],$$
$$C_A^{(b,1)}(x) = \frac{\alpha_s(\mu_h) C_F}{4\pi}\left[-\frac{6\,\mathrm{Li}_2(1-x) - \pi^2}{x} + \frac{3(x - 2)}{x - 1}\ln x\right].$$

### 3.2 Exact Symmetry & Kinematic Limit Checks
1. **Soft-photon Low-theorem limit ($x \to 0$)**: Using $\mathrm{Li}_2(1-x) = \frac{\pi^2}{6} + x(\ln x - 1) + \mathcal{O}(x^2\ln x)$, the logarithmic singularities cancel identically:
$$\lim_{x\to 0} C_V^{(b,1)}(x) = 0, \qquad \lim_{x\to 0} C_A^{(b,1)}(x) = +6\,\frac{\alpha_s C_F}{4\pi}.$$
The exact vanishing $C_V^{(b,1)}(0) = 0$ is a nontrivial manifestation of Low's soft-photon theorem and the exact cancellation between the Schwinger anomalous magnetic moment ($\kappa_b = \frac{\alpha_s C_F}{2\pi}$) and the 1-loop heavy-quark spin-symmetry breaking ratio $f_{B^*}/f_B = 1 - \frac{2\alpha_s C_F}{4\pi}$!
2. **Kinematic endpoint smoothness ($x \to 1$)**: Both expressions are analytic at $x = 1$:
$$C_V^{(b,1)}(1) = \frac{\alpha_s C_F}{4\pi}\left(\frac{\pi^2}{3} - 1\right), \qquad C_A^{(b,1)}(1) = \frac{\alpha_s C_F}{4\pi}\left(\pi^2 - 3\right).$$
3. **Symmetry-breaking & newly induced symmetry-preserving decomposition**:
$$\Delta\xi_b^{(1)}(E_\gamma) = \frac{1}{2}\left(C_V^{(b,1)}(x) + C_A^{(b,1)}(x)\right)\Delta\xi_b^{(0)}(E_\gamma), \qquad \xi_b^{(1)}(E_\gamma) = \frac{1}{2}\left(C_V^{(b,1)}(x) - C_A^{(b,1)}(x)\right)\Delta\xi_b^{(0)}(E_\gamma).$$
Verified symbolically and to $10^{-9}$ in Suite 2 of `verify_all.py`.

---

## 4. Mechanism (C): One-Loop QCD Corrections to the $1/m_b$ HQET Weak-Current Expansion ($\xi_{\rm hqe}$)

Expanding the heavy-to-light weak current $\bar u \gamma^\mu(1-\gamma_5) b$ in HQET up to $\mathcal{O}(1/m_b)$ generates three distinct operator structures at the hard scale $\mu_h$:
$$\bar u \gamma^\mu(1-\gamma_5) b \to C_\perp(x,\mu_h) \mathcal{O}_0^\mu + \frac{1}{2 m_b}\left[ C_{\rm RPI}^{(1)}(x,\mu_h)\,\bar\xi_{hc}\gamma_\perp^\mu(1-\gamma_5)i\slashed D_{s,\perp} h_v + C_{\bar n}^{(1)}(x,\mu_h)\,\bar\xi_{hc}\gamma_\perp^\mu(1-\gamma_5)i\bar n\cdot D_s h_v \right] + \frac{F_2(x,\mu_h)}{2 m_b}\mathcal{O}_{F_2}^\mu + \mathcal{L}_{\rm HQET}^{(1)},$$
where $\mathcal{L}_{\rm HQET}^{(1)} = \frac{1}{2m_b}\bar h_v \left( c_{\rm kin} (i D_\perp)^2 + c_{\rm mag}(\mu_h) \frac{g_s}{2}\sigma_{\mu\nu} G^{\mu\nu} \right) h_v$ gives the kinetic and chromomagnetic Lagrangian insertions.

**Theorem 4.1 (Exact RPI Matching, Jet Identity, and Induced $1/m_b$ Symmetry Breaking).** *At one loop $\mathcal{O}(\alpha_s)$:*
1. **Exact RPI protection of $i\slashed D_{s,\perp}/(2 m_b)$**: By Lorentz/reparametrization invariance (RPI-I and RPI-II), the hard matching coefficient equals $C_\perp(x, \mu_h)$ identically, and our direct $D$-dimensional SCET calculation confirms the hard-collinear jet function equals $J_\perp(2 E_\gamma\omega, \mu_{hc})$ **to all orders in $\epsilon$**:
$$J_{\rm hqe}^{(1)}(2 E_\gamma\omega, \mu_{hc}) - J_\perp^{(1)}(2 E_\gamma\omega, \mu_{hc}) \equiv 0 \quad (\text{exact in } D = 4-2\epsilon, \text{ gauge-invariant } (0,0)).$$
2. **Exact RPI-derivative hard matching of $i\bar n\cdot D_s / m_b$**: Expanding $C_\perp(n\cdot p / m_b, \mu_h)$ under the RPI-III shift $p_b \to p_b + k_s$ induces the exact hard matching coefficient on the $\frac{Q_u\tilde f_B m_B}{4 m_b E_\gamma}(\frac{\bar\Lambda}{\lambda_B} - 1)$ structure:
$$x\frac{\partial C_\perp^{(1)}(x,\mu_h)}{\partial x} = \frac{\alpha_s(\mu_h) C_F}{4\pi}\left[2\ln\frac{\mu_h^2}{m_b^2} + \frac{-2x^2 + 7x - 4}{(1-x)^2}\ln x + \frac{3x - 2}{1 - x}\right],$$
smooth at $x\to 1$ with limit $2\ln\frac{\mu_h^2}{m_b^2} - \frac{1}{2}$.
3. **Opposite-chirality form factor & HQET Lagrangian insertions**:
$$F_2^{(1)}(x) = \frac{\alpha_s(\mu_h) C_F}{4\pi}\frac{2}{1-x}\left(1 + \frac{x\ln x}{1-x}\right), \qquad c_{\rm kin} = 1, \qquad c_{\rm mag}(\mu_h) = 1 + \frac{\alpha_s(\mu_h)}{4\pi}\left[2 C_F + C_A\left(2 - \ln\frac{\mu_h^2}{m_b^2}\right)\right].$$
4. **Newly Induced 1-Loop $1/m_b$ Symmetry-Breaking Contribution $\Delta\xi_{[\phi_+]}^{(1)}$**:
At $\mathcal{O}(\alpha_s / m_b)$, the interference between $1/m_b$ recoil kinematics and the 1-loop gluon exchange generates a UV/IR-finite ($0/\epsilon^2 + 0/\epsilon$) symmetry-breaking contribution governed by $\phi_+(\omega)$ whose hard, hard-collinear, and soft regions satisfy **exact scale cancellation** ($+3 - 5 + 2 = 0$):
$$\Delta\xi_{[\phi_+]}^{(1)}(E_\gamma) = \frac{Q_u f_B m_B}{4 m_b E_\gamma}\,\frac{\alpha_s C_F}{4\pi}\left[\underbrace{\left(3 L_h - 5\ln x + 6\right)}_{\rm Hard} + \underbrace{\left(5 L_p - 10\right)}_{\rm HC} + \underbrace{\left(2 L_s + 4\right)}_{\rm Soft}\right].$$
Notice that at $\mu_h = \mu_{hc} = \mu_s = \mu$, both the $\ln\mu^2$ coefficients ($3 - 5 + 2 = 0$) and the rational constants ($6 - 10 + 4 = 0$) cancel identically! Verified symbolically in Suite 4 of `verify_all.py`.

---

## 5. Mechanism (D): One-Loop Hard-Collinear Jet Functions for Non-Local Propagator Expansion & Two-Particle Twist-4 $B$-LCDA ($g_+(\omega)$)

In the exact non-double-counted basis of Theorem 1.1, the two-particle twist-4 $B$-meson LCDA $g_+(\omega)$ enters via the $-\Box_k$ ($k_\perp^2 / (2 E_\gamma\omega^2)$) expansion of the hard-collinear light-quark propagator, whereas setting $k^2 = 0$ prematurely introduces an explicit $\mathcal{O}(n\cdot k / (2 E_\gamma\omega))$ projection.

Evaluating all four 1-loop SCET hard-collinear diagrams ($A_1, A_2, A_3, A_4$) in $D = 4 - 2\epsilon$ dimensions for both projections directly (normalized to their respective tree amplitudes):

**Theorem 5.1 (Exact $D$-Dimensional One-Loop Jet Functions for $g_+(\omega)$ and $\mathcal{O}(n\cdot k)$).**
1. *For the $\mathcal{O}(n\cdot k / (2 E_\gamma\omega))$ projection:*
$$J_{n\cdot k}^{\rm bare}(\epsilon) = \frac{\epsilon^2 + 4\epsilon - 3}{\epsilon(2\epsilon - 1)} \left(\frac{\mu_{hc}^2}{2E_\gamma\omega}\right)^\epsilon = \frac{3}{\epsilon} + (2 - 3 L_p) + \mathcal{O}(\epsilon).$$
2. *For the off-shell $k_\perp^2 / (2 E_\gamma\omega^2)$ projection ($-\Box_k$):*
$$J_{k_\perp^2}^{\rm bare}(\epsilon) - J_\perp^{\rm bare}(\epsilon) = \frac{4}{\epsilon} + (5 - 4 L_p) + \mathcal{O}(\epsilon), \qquad J_{k_\perp^2}^{\rm bare}(\epsilon) = \frac{\epsilon^4 + 2\epsilon^3 - 4\epsilon^2 - 2\epsilon + 2}{\epsilon^2(\epsilon-1)(2\epsilon-1)}\left(\frac{\mu_{hc}^2}{2E_\gamma\omega}\right)^\epsilon.$$
3. *Applying the exact light-quark on-shell EOM $k^2 = \omega\,n\cdot k - k_\perp^2 = 0$ (subtracting the redundant $n\cdot k$ projection) yields the physical renormalized two-particle twist-4 $g_+(\omega)$ hard-collinear jet function:*
$$J_{g_+}^{(1)}(2 E_\gamma\omega, \mu_{hc}) = J_\perp^{(1)}(2 E_\gamma\omega, \mu_{hc}) + \frac{\alpha_s(\mu_{hc}) C_F}{4\pi}\left[\frac{1}{\epsilon} + 3 - L_p\right],$$
*with Hard matching $C_{g_+}(x,\mu_h) = C_\perp(x,\mu_h)$.*

The residual $+\frac{\alpha_s C_F}{4\pi}\frac{1}{\epsilon}$ single UV/IR pole in $J_{g_+}^{(1)} - J_\perp^{(1)}$ reflects the exact QCD equation-of-motion operator mixing between the two-particle twist-4 function $g_+(\omega)$ (and $\phi_-^{\rm 3p}(\omega)$) and the three-particle twist-4 quark-antiquark-gluon distributions $\Psi_4(\omega_1,\omega_2), \widetilde\Psi_4(\omega_1,\omega_2)$ (Braun–Ji–Manashov, arXiv:1703.02446), whereas the Wandzura–Wilczek component $\phi_-^{\rm WW}(\omega)$ is fixed completely by $\phi_+(\omega)$ and its endpoint $\omega\to 0$ logarithm matches smoothly onto the resolved-photon dispersion sector without double counting. Verified symbolically in Suite 5 of `verify_all.py`.

---

## 6. Mechanism (E): One-Loop QCD Corrections to Three-Particle Higher-Twist $B$-Meson LCDAs ($\Phi_3, \Psi_4, \widetilde\Psi_4$)

### 6.1 Twist-3 Three-Particle LCDA $\Phi_3(\omega_1, \omega_2)$
The three-particle twist-3 distribution $\Phi_3(\omega_1, \omega_2)$ enters $\xi_{\rm hqe}$ through the soft-gluon insertion on the $1/m_b$ HQET operator identity (arXiv:1804.04962 Eq. (3.11)). Because the soft gluon attaches to the soft quark/heavy-quark Wilson line inside $\mathcal{O}_s^{(3)}$ rather than to the hard-collinear propagator, **SCET soft-collinear decoupling** holds exactly:
$$C_{\Phi_3}(x, \mu_h) = C_\perp(x, \mu_h), \qquad J_{\Phi_3}(2 E_\gamma\omega_1, \mu_{hc}) = J_\perp(2 E_\gamma\omega_1, \mu_{hc}),$$
while the scale evolution of $\Phi_3(\omega_1, \omega_2; \mu)$ obeys the exact Braun–Ji–Manashov twist-3 evolution equation $\gamma_3(x)$ of arXiv:1703.02446.

### 6.2 Twist-4 Three-Particle LCDA $\widetilde\Psi_4(\omega_1, \omega_2)$ ($G_{\perp\perp}$): Complete 11-Diagram SCET Calculation
The genuine three-particle twist-4 contribution to $\xi^{\rm fac}_{\rm ht}$ involves an explicit soft gluon with momentum $k_2 = \omega_2 \frac{\bar n}{2}$ emitted directly from the hard-collinear light-quark propagator carrying $p - k_1$ and $p - k_1 - k_2$ (with $r \equiv \omega_2 / \omega_1 > 0$), giving tree-level kernel
$$K_0(\omega_1, \omega_2) = \int_0^1 du\,\frac{1}{(\omega_1 + u\omega_2)^2} = \frac{1}{\omega_1(\omega_1 + \omega_2)}.$$

We calibrate our $D$-dimensional SCET Wilson-line engine on the four LP diagrams of Wang (arXiv:1606.03080), reproducing $A_1 = (2, 2-2L_1, L_1^2 - 2L_1 - \frac{\pi^2}{6} + 4)$, $A_2 = (0, -1, L_1 - 4)$, $A_3 = (0, -1, L_1 - 1)$, $A_4 = (0, 0)$, sum $= (2, -2L_1, L_1^2 - \frac{\pi^2}{6} - 1)$ identically, and compute all **11 one-loop SCET diagrams** for $\widetilde\Psi_4$ ($W_1, S_2, E_1, S_1, W_2, V_1, E_2, W_3, V_2, E_3, B_2$, with $B_1 \equiv 0$ identically):

**Theorem 6.1 (Exact 11-Diagram SCET One-Loop Hard-Collinear Jet Function for $\widetilde\Psi_4$ & Exact BJM Pole Match).**
1. *Large-recoil symmetry $F_V = F_A$ holds **diagram by diagram** across all 11 SCET topologies.*
2. *The $1/\epsilon^2$ Sudakov cusp pole is purely Abelian: $c_{-2} = +2 C_F + 0\cdot C_A$.*
3. *The exact Abelian ($C_F$) bare one-loop hard-collinear jet function (normalized to $K_0(\omega_1, \omega_2)$) is:*
$$J_{\widetilde\Psi_4, C_F}^{(1)}(L_1, r) = \frac{2}{\epsilon^2} + \frac{1}{\epsilon}\left[-2 L_1 + 2\ln\frac{r}{1+r} + \frac{2\ln(1+r)}{r}\right] + L_1^2 - 2 L_1\left(\ln\frac{r}{1+r} + \frac{\ln(1+r)}{r}\right) + \ln^2(1+r) - \ln^2 r - \ln(1+r) + \ln r - \frac{\ln^2(1+r)}{r} + \frac{2\ln(1+r)}{r} - 2 - \frac{\pi^2}{6}.$$
4. **Exact Zero-Residual Match to Braun–Ji–Manashov (`1703.02446`) Evolution Kernel**: *Acting with the dual BJM quark-heavy evolution kernel $H^{22}_{qh}$ on the tree-level hard-collinear kernel $K_0(\omega_1, \omega_2) = \frac{1}{\omega_1(\omega_1 + \omega_2)}$ yields*
$$\frac{[(H^{22}_{qh} + \frac{5}{4})\, K_0](\omega_1, \omega_2)}{K_0(\omega_1, \omega_2)} = -\int_0^1 \frac{dt}{1-t}\left(\frac{1+r}{t+r} - 1\right) - \int_1^\infty \frac{dt}{t-1}\left(\frac{1+r}{t(t+r)} - \frac{1}{t}\right) = \ln\frac{r}{1+r} + \frac{\ln(1+r)}{r},$$
*matching the non-$L_1$ $C_F$ $1/\epsilon$ pole of our 11-diagram SCET computation to **exact literal zero symbolic residual** for all $r > 0$!*
5. *The non-Abelian ($C_A$) hard-collinear sector (`W2, V1, E2, W3, V2, E3, B2`) has zero $1/\epsilon^2$ pole and zero $L_1/\epsilon$ cusp term, with single pole matching the $-\ln r$ BJM gluon-quark/gluon-heavy kernel $H^{22}_{gh} + H^{22}_{qg} - H^{22}_{qh}$ plus the $2\times 2$ mixing with $\Phi_4 / \Xi_4$ ($H^{12}, \overline{H}^{12}$), and hard matching $C_{\widetilde\Psi_4}(x,\mu_h) = C_\perp(x,\mu_h)$.*

Verified symbolically in Suite 6 of `verify_all.py`.

---

## 7. Mechanism (F): One-Loop QCD Corrections to Higher-Twist Photon-LCDA Resolved-Photon Contributions

The resolved-photon sector is evaluated via light-cone QCD sum rules (LCSR) in the standard dimensionless invariants
$$r_1 = \frac{(u p + q)^2}{m_b^2} = (1-u)r_2 + u r_3, \qquad r_2 = \frac{q^2}{m_b^2}, \qquad r_3 = \frac{(p+q)^2}{m_b^2} = \frac{s}{m_b^2}, \qquad \bar r_i \equiv 1 - r_i.$$

### 7.1 Exact 3-Master 1-Mass Triangle Reduction & Twist-2 Calibration
Every 1-loop QCD diagram ($W$ weak vertex, $B$ pseudoscalar $B$-current vertex, $S$ $b$-quark self-energy, and $X$ box) reduces algebraically via integration-by-parts (IBP) identities in $D = 4 - 2\epsilon$ onto three master integrals $\{A_0(1), B_0(R_1), B_0(R_2)\}$, verified against 30-digit `mpmath` Feynman-parameter integration to $< 10^{-20}$ in Suite 1 of `verify_all.py`. Applying this engine to Twist-2 $\phi_\gamma(u)$ (`PSL * GEP`):
- The Box diagram vanishes identically (`Box = 0`),
- The finite $\overline{\rm MS}$-renormalized amplitude `-W + B + S` reproduces Cui–Shen–Wang–Wei (arXiv:2308.16436 Eq. (24)) to **exact literal zero symbolic residual**,
- Direct Richardson extraction of $\frac{1}{\pi}\mathrm{Im}\,\Pi_{\rm tw2}^{(1)}(s+i0)$ matches arXiv:2308.16436 Eq. (26) to $4 \times 10^{-9}$ (Suite 7).

### 7.2 Discovery & Exact Correction of a Dimensional Misprint in arXiv:2308.16436 Eq. (27)
For Twist-4 two-particle photon LCDAs $\mathbb{A}(u)$ and $\bar h_\gamma(u)$, the correlator contains a triple pole $\int_0^1 du\,\rho^b(u) / [(u p + q)^2 - m_b^2]^3$. Changing variable to $s' = (m_b^2 - (1-u)q^2)/u$ ($u = \kappa(s') = (m_b^2 - q^2)/(s' - q^2)$, $|du|/u^3 = ds' / [(m_b^2-q^2)\kappa(s')]$) and integrating by parts twice on $[m_b^2, s_0]$ (using $\rho^b(1) = \rho^{b\prime}(1) = 0$) yields:
$$\mathcal{B}_{M^2}^{s_0}\!\left[\int_0^1 du\,\frac{\rho^b(u)}{[(u p+q)^2 - m_b^2]^3}\right] = \frac{1}{2(m_b^2-q^2)}\left\{e^{-s_0/M^2}\left[\left(\frac{1}{m_b^2-q^2} + \frac{1}{M^2\kappa_0}\right)\rho^b(\kappa_0) - \frac{\kappa_0}{m_b^2 - q^2}\frac{d\rho^b(\kappa_0)}{d\kappa_0}\right] + \frac{1}{M^4}\int_{m_b^2}^{s_0} ds\,e^{-s/M^2}\frac{\rho^b(\kappa(s))}{\kappa(s)}\right\}.$$
**Correction to Literature:** In arXiv:2308.16436 Eq. (27), the derivative term in the $s_0$ boundary bracket was misprinted as $+\frac{1}{\kappa_0}\frac{d}{d\kappa_0}\rho^b(\kappa_0)$ (which is dimensionless instead of $\mathrm{GeV}^{-2}$ and differs in sign and factor $\kappa_0^2/(m_b^2-q^2)$). Our corrected formula $-\frac{\kappa_0}{m_b^2-q^2}\frac{d}{d\kappa_0}\rho^b(\kappa_0)$ agrees with Wang–Shen (arXiv:1803.06667 Eq. (4.3)) and matches our independent $-\frac{1}{16}\Box_q$ operator transform to $2.4 \times 10^{-8}$ (Suite 7 of `verify_all.py`).

### 7.3 Exact One-Loop Amplitudes for Twist-3 ($\psi^{(v)}, \psi^{(a)}$) and Twist-4 ($\mathbb{A}, \bar h_\gamma$)
**Theorem 7.1 (Exact One-Loop Twist-3 Chiral-Even Hard Kernel & Threshold-Delta Splitting).** *The $\overline{\rm MS}$-renormalized one-loop hard kernel for the two-particle chiral-even Twist-3 photon LCDAs ($\psi^{(v)}$ entering $F_A$ only via $\frac{2}{s-q^2}\int_0^1 du\,\frac{\psi^{(v)}(u)}{m_b^2(r_1-1)}$, and $\psi^{(a)}$ entering $F_V$ only via $-(\partial_{q^2}+\partial_s)\int_0^1 du\,\frac{\psi^{(a)}(u)}{m_b^2(r_1-1)}$) is:*
$$T_3^{(1)}(r_1, r_2, r_3, L_\nu) = \left[-\frac{\bar r_2}{r_1-r_2}\ln\frac{\bar r_1}{\bar r_2} - \frac{\bar r_3}{r_1-r_3}\ln\frac{\bar r_1}{\bar r_3} + 5 - \frac{6}{\bar r_1}\right] L_\nu + \left(\frac{\bar r_2}{r_1-r_2}+\frac{\bar r_3}{r_1-r_3}\right)\!\left(\mathrm{Li}_2(r_1)+\ln^2\bar r_1\right)$$
$$-\frac{\bar r_2}{r_1-r_2}\!\left(\mathrm{Li}_2(r_2)+\ln^2\bar r_2\right) - \frac{\bar r_3}{r_1-r_3}\!\left(\mathrm{Li}_2(r_3)+\ln^2\bar r_3\right) - \frac{4 r_1^2 - 5 r_1 r_2 + r_1 + r_2 - 1}{r_1(r_1-r_2)}\ln\bar r_1 - \frac{\bar r_2^2}{r_2(r_1-r_2)}\ln\bar r_2 + \frac{\bar r_3}{r_3}\ln\bar r_3 + 6 - \frac{8}{\bar r_1},$$
*where the $+5 L_\nu$ constant splits cleanly into $+3 L_\nu$ from the explicit numerator $m_b(\nu)$ mass renormalization and $+2 L_\nu$ from the anomalous-dimension difference $\gamma_T - \gamma_V$ relative to Twist-2, while the collinear Box pinch cancels against the three-particle twist-3 $V(\alpha_i), A(\alpha_i)$ mixing counterterm.*

*Because $\psi^{(v)}(1) \neq 0$, naive integration of the double-pole self-energy term $-\frac{8+6 L_\nu}{\bar r_1(r_1-1)} = +\frac{8+6 L_\nu}{(r_1-1)^2}$ over $s > m_b^2$ misses a $\delta(s - m_b^2)$ threshold spike from integration by parts at $u = 1$. Splitting out the universal $\overline{\rm MS}$ mass-shift term analytically via the exact identity*
$$\mathcal{B}_{M^2}^{s_0}\!\left[\int_0^1 du\,\frac{\phi(u)}{m_b^2(r_1-1)}\left(-\frac{8 + 6 L_\nu}{1 - r_1}\right)\right] = (8 + 6 L_\nu)\, m_b^2\,\frac{\partial}{\partial m_b^2}\mathcal{B}_{M^2}^{s_0}\!\left[\int_0^1 du\,\frac{\phi(u)}{m_b^2(r_1-1)}\right]$$
*captures the exact threshold delta identically and leaves a purely simple-pole regularized kernel $T_3^{(1),\rm reg} = T_3^{(1)} + \frac{8+6 L_\nu}{1-r_1}$.*

**Theorem 7.2 (All-Orders $D$-Dimensional $\Box_q$ Theorem for Twist-4 $\mathbb{A}(u)$ and $\bar h_\gamma(u)$).** *Because $\mathbb{A}(u)$ enters the photon matrix element $\langle\gamma|\bar q(x)\sigma_{\alpha\beta}q(0)|0\rangle$ with the exact coordinate-space factor $\frac{x^2}{16}$ multiplying the Twist-2 tensor structure, the bare Twist-4 $\mathbb{A}(u)$ correlator satisfies the exact all-orders identity in $D = 4 - 2\epsilon$ dimensions:*
$$\Pi_\mu^{\mathbb{A}}(p, q) = -\frac{1}{16}\Box_q\left[\Pi_\mu^{\rm tw2}(p, q)\Big|_{\chi\phi_\gamma \to \mathbb{A}}\right], \qquad \Box_q = 2 D(\partial_s + \partial_{q^2}) + 4 s\partial_s^2 + 4 q^2\partial_{q^2}^2 + 4(s + q^2)\partial_s\partial_{q^2}.$$
*Crucially, the $\mathcal{O}(\epsilon)$ piece $-4\epsilon(\partial_s+\partial_{q^2})$ of $2 D = 8 - 4\epsilon$ hits the $1/\epsilon$ UV pole of $\Pi_{\rm tw2}^{\rm bare}$, generating an exact finite rational shift $+\frac{1}{4}(\partial_s+\partial_{q^2})[(p\cdot q)\Pi_{\rm tw2}^{\rm pole}]$ (contributing $+2.70\frac{\alpha_s C_F}{4\pi}$ relative to LO at $E_\gamma=1.5\,\mathrm{GeV}$). Integrating $\partial_s, \partial_s^2$ by parts in $s$ on $[m_b^2, s_0]$ removes all numerical $s$-derivatives from the dispersion integral. At $\nu = \overline{m}_b$, this gives clean perturbative NLO shifts of $-32.5\%$ for $\mathbb{A}(u)$ ($F_V = F_A$) and $-26.4\%$ for $\bar h_\gamma(u)$ ($F_A$ only). Three-particle twist-4 contributions ($S, \widetilde S, T_i, S_\gamma, T_4^\gamma$) are NNLP $\mathcal{O}((\Lambda/m_b)^{5/2})$ (arXiv:1803.06667 Eq. (4.10)) and are included with their exact one-loop RG evolution.*

---

## 8. Phenomenological Impact: Form Factors, Scale-Uncertainty Reduction & Belle II $\lambda_B$ Extraction

Using the standard inputs of Cui–Shen–Wang–Wei (arXiv:2308.16436 Table 1: $f_B = 0.190\,\mathrm{GeV}$, $\overline{m}_b(\overline{m}_b) = 4.198\,\mathrm{GeV}$, $m_b^{\rm pole} = 4.800\,\mathrm{GeV}$, $\lambda_B(1\,\mathrm{GeV}) = 0.350\,\mathrm{GeV}$, $\lambda_E^2(1\,\mathrm{GeV}) = 0.0625\,\mathrm{GeV}^2$, $\lambda_H^2(1\,\mathrm{GeV}) = 0.125\,\mathrm{GeV}^2$, $s_0 = 37.5\,\mathrm{GeV}^2$, $M^2 = 18.0\,\mathrm{GeV}^2$, $|V_{ub}| = 3.82\times 10^{-3}$, $\tau_B = 1.638\,\mathrm{ps}$), our LP NNLL implementation reproduces arXiv:2308.16436 Eq. (32) $R^{\rm NNLL}(2.2\,\mathrm{GeV})/(f_B/\lambda_B) = 0.6420$ to $1.64\%$ ($0.6525$). Note that the resolved-photon LCSR requires $q^2 < \overline{m}_b^2$, i.e. $E_\gamma > (m_B^2 - \overline{m}_b^2)/(2 m_B) = 0.971\,\mathrm{GeV}$; accordingly, we present predictions across the clean perturbative large-recoil domain $E_\gamma \in [1.25, 2.20]\,\mathrm{GeV}$ and Belle II cuts $E_{\rm cut} = 1.25, 1.50, 2.00\,\mathrm{GeV}$.

### 8.1 Mechanism-by-Mechanism LO-NLP vs NLO-NLP Breakdown
At $E_\gamma = 1.50\,\mathrm{GeV}$ ($\mathrm{LP}_{\rm NNLL} = +0.4991$, lepton radiation $Q_\ell f_B / E_\gamma = -0.1267$, $\lambda_B(1\,\mathrm{GeV}) = 0.350\,\mathrm{GeV}$, Exponential $B$-LCDA in the non-double-counted `1804.04962` basis):

| Mechanism | $F_V$ (LO-NLP) | $F_V$ (NLO-NLP) | $F_A$ (LO-NLP) | $F_A$ (NLO-NLP) | Dominant Physical Effect |
|---|---:|---:|---:|---:|---|
| **(A)** Local HC $\Delta\xi_{\rm hc} + \xi_{\rm ind}^{(1)}$ | $+0.0678$ | $+0.0569$ | $-0.0678$ | $-0.0572$ | $-16\%$ radiative suppression of largest symmetry-breaking term |
| **(B)** Heavy $b$-quark $Q_b$ | $-0.0232$ | $-0.0242$ | $+0.0232$ | $+0.0269$ | $+16\%$ enhancement in $F_A$; induced $\xi_b^{(1)} = +0.0014$ |
| **(C)** $1/m_b$ HQE $+ \Delta\xi_{[\phi_+]}^{(1)}$ | $-0.0190$ | $-0.0155$ | $-0.0190$ | $-0.0160$ | $-18\%$ radiative suppression via $C_\perp J_\perp$ + RPI derivative |
| **(D)** 2-particle twist-4 $g_+(\omega)$ | $-0.0770$ | $-0.0649$ | $-0.0770$ | $-0.0649$ | $-16\%$ radiative suppression |
| **(E)** 3-particle twist-4 $\psi_4 - \widetilde\psi_4$ | $-0.0385$ | $-0.0336$ | $-0.0385$ | $-0.0336$ | $-13\%$ radiative suppression ($C_F + C_A$ 11-diagram jet) |
| **(F-LT)** Twist-2 photon $\phi_\gamma$ (known NLO) | $+0.2607$ | $+0.2607$ | $+0.2607$ | $+0.2607$ | Held fixed at NLO benchmark |
| **(F-HT)** Higher-twist photon (2PHT + 3PHT) | $-0.0537$ | $-0.0493$ | $-0.0754$ | $-0.0505$ | $-33\%$ reduction in $F_A$ (Twist-4 $\mathbb{A}, \bar h_\gamma$ + Twist-3) |
| **Total Form Factor** (incl. LP & $Q_\ell$) | **$+0.6163$** | **$+0.6292$ ($+2.1\%$)** | **$+0.3788$** | **$+0.4379$ ($+15.6\%$)** | **Hadronic $F_V - \hat F_A$: $+0.1109 \to +0.0646$ ($-41.8\%$)** |

Across photon energies $E_\gamma = 1.25, 1.50, 2.00, 2.20\,\mathrm{GeV}$:

| $E_\gamma$ [GeV] | $\mathrm{LP}_{\rm NNLL}$ | $F_V$ (LO $\to$ NLO) | $F_A$ (LO $\to$ NLO) | $F_V - \hat F_A$ (LO $\to$ NLO) |
|---:|---:|---:|---:|---:|
| $1.25$ | $+0.6224$ | $+0.7550 \to +0.7618$ ($+0.9\%$) | $+0.4076 \to +0.5410$ ($+32.7\%$) | $+0.1954 \to +0.0688$ ($-64.8\%$) |
| $1.50$ | $+0.4991$ | $+0.6163 \to +0.6292$ ($+2.1\%$) | $+0.3788 \to +0.4379$ ($+15.6\%$) | $+0.1109 \to +0.0646$ ($-41.8\%$) |
| $2.00$ | $+0.3525$ | $+0.4370 \to +0.4444$ ($+1.7\%$) | $+0.2939 \to +0.3194$ ($+8.7\%$) | $+0.0480 \to +0.0300$ ($-37.6\%$) |
| $2.20$ | $+0.3141$ | $+0.3894 \to +0.3965$ ($+1.8\%$) | $+0.2668 \to +0.2872$ ($+7.7\%$) | $+0.0362 \to +0.0229$ ($-36.7\%$) |

### 8.2 Scale-Uncertainty Reduction at $E_\gamma = 1.50\,\mathrm{GeV}$
Varying the factorization scales in the NLP sector at $E_\gamma = 1.50\,\mathrm{GeV}$:
- **Hard-collinear scale $\mu_{hc} \in [1.0, 2.0]\,\mathrm{GeV}$**: $\delta F_A^{\rm NLP}$ drops nearly **$4\times$**, from $0.0138 \to 0.0036$ ($\delta F_V^{\rm NLP}$ remains tiny at $0.0075$, i.e. $1.2\%$ of $F_V$).
- **Hard scale $\mu_h \in [\overline{m}_b/2, 2\overline{m}_b]$**: residual NLO-NLP spread is $\delta F_V^{\rm NLP} = 0.0067$ ($1.1\%$ of $F_V$) and $\delta F_A^{\rm NLP} = 0.0117$ ($2.7\%$ of $F_A$), matching the NNLO-LP scale precision.
- **Resolved-photon LCSR scale $\nu \in [3.0, 6.0]\,\mathrm{GeV}$**: $\delta F_A^{\rm NLP}$ drops by **$40\%$**, from $0.0534 \to 0.0322$.

### 8.3 Belle II Partial Branching Fractions $\Delta\mathcal{B}(E_{\rm cut})$ & $\lambda_B$ Extraction Across Three $B$-LCDA Models
Evaluating $\Delta\mathcal{B}(E_{\rm cut}) = \tau_B \int_{E_{\rm cut}}^{m_B/2} dE_\gamma\,\frac{d\Gamma}{dE_\gamma}$ at $\lambda_B(1\,\mathrm{GeV}) = 0.350\,\mathrm{GeV}$ for three standard $B$-LCDA models — **Model I** (Exponential $\phi_+(\omega)=\frac{\omega}{\omega_0^2}e^{-\omega/\omega_0}$), **Model II** (Local Duality $\phi_+(\omega)=\frac{5\omega}{\omega_0^2}(1-\frac{\omega}{2\omega_0})^3\theta(2\omega_0-\omega)$, $\omega_0 = \frac{5}{2}\lambda_B$), and **Model III** (Two-Parameter BJM $\phi_+(\omega)=\frac{\omega}{\omega_0^2}e^{-\omega/\omega_0}[(1-c)+\frac{c\omega}{2\omega_0}]$, $c=0.5$):

| $B$-LCDA Model | $\Delta\mathcal{B}(1.25)$ [$10^{-6}$] | $\Delta\mathcal{B}(1.50)$ [$10^{-6}$] | $\Delta\mathcal{B}(2.00)$ [$10^{-6}$] | $\mathcal{R}(2.0, 1.5)$ | $\lambda_B$ @ $1.5\times 10^{-6}$ [MeV] | $\lambda_B$ @ $1.0\times 10^{-6}$ [MeV] |
|---|---:|---:|---:|---:|---:|---:|
| **Model I (Exp)** | $2.286 \to 2.529$ ($+10.6\%$) | $1.667 \to 1.817$ ($+9.0\%$) | $0.593 \to 0.638$ ($+7.6\%$) | $0.3557 \to 0.3512$ | $369.6 \to 388.2$ ($+18.6$, $+5.0\%$) | $458.4 \to 486.8$ ($+28.4$, $+6.2\%$) |
| **Model II (LD)** | $2.233 \to 2.472$ ($+10.7\%$) | $1.632 \to 1.780$ ($+9.1\%$) | $0.583 \to 0.627$ ($+7.7\%$) | $0.3571 \to 0.3526$ | $365.8 \to 384.3$ ($+18.6$, $+5.1\%$) | $454.7 \to 483.3$ ($+28.5$, $+6.3\%$) |
| **Model III (BJM)** | $2.258 \to 2.499$ ($+10.7\%$) | $1.648 \to 1.797$ ($+9.0\%$) | $0.587 \to 0.632$ ($+7.7\%$) | $0.3563 \to 0.3518$ | $367.6 \to 386.1$ ($+18.5$, $+5.0\%$) | $456.3 \to 484.8$ ($+28.4$, $+6.2\%$) |

**Key Phenomenological Finding:** Across all three $B$-LCDA models, the newly computed one-loop $\mathcal{O}(\alpha_s)$ NLP corrections increase $\Delta\mathcal{B}(E_\gamma > 1.50\,\mathrm{GeV})$ by **$+9.0\text{--}9.1\%$** and $\Delta\mathcal{B}(E_\gamma > 2.00\,\mathrm{GeV})$ by **$+7.6\text{--}7.7\%$** — quantitatively confirming the conjecture of Cui–Shen–Wang–Wei (arXiv:2308.16436) that $\mathcal{O}(\alpha_s)$ NLP corrections are comparable in magnitude to the NNLO corrections at leading power ($\sim 10\%$). Consequently, extracting $\lambda_B(1\,\mathrm{GeV})$ from a future Belle II measurement of $\Delta\mathcal{B}(1.50\,\mathrm{GeV})$ shifts the inferred inverse moment **upward by $+18.5\text{ to }+28.5\,\mathrm{MeV}$ ($+5.0\text{--}6.3\%$)**, almost completely independent of the $B$-LCDA model parametrization.

---

## 9. Summary of Independent Verification (`verify_all.py`)

Every symbolic identity and numerical result in this work is independently verified by the deterministic 8-suite Python script [verify_all.py](verify_all.py), whose complete execution log is archived in [verification_output.txt](verification_output.txt):
- **Suite 1**: 1-mass triangle IBP reductions $I(1,1,1), I(1,1,2), I(2,1,1), I(1,2,1)$ and $B_0(R)$ $\mathcal{O}(\epsilon^1)$ Laurent coefficient verified to $< 10^{-18}$ against 30-digit `mpmath` Feynman-parameter integration.
- **Suite 2**: Mechanism (B) $C_V^{(b,1)}, C_A^{(b,1)}$ soft-photon Low-theorem limits ($0, +6$), $x\to 1$ smoothness, and induced $\xi_b^{(1)}$.
- **Suite 3**: Mechanism (A) exact 1-loop scale cancellation ($+\frac{1}{2}-2+\frac{3}{2}=0$), pole sum, $x\to 1$ smoothness, and LL RG invariance.
- **Suite 4**: Mechanism (C) exact RPI derivative $x\partial_x C_\perp^{(1)}$, $F_2^{(1)}$, all-orders-in-$\epsilon$ jet identity $J_{\rm hqe}=J_\perp$, and induced $\Delta\xi_{[\phi_+]}^{(1)}$ exact $3-5+2=0$ scale cancellation.
- **Suite 5**: Mechanism (D) exact $D$-dimensional jet functions $J_{n\cdot k}, J_{k_\perp^2}, J_{g_+}$ and symbolic proof of the off-shell $k^2\neq 0$ double-counting theorem.
- **Suite 6**: Mechanism (E) exact zero-residual symbolic match of the 11-diagram SCET $C_F$ $1/\epsilon$ pole to the dual BJM (`1703.02446`) kernel $H^{22}_{qh}$, plus $\Phi_3$ SCET decoupling.
- **Suite 7**: Mechanism (F) exact $-\frac{1}{16}\Box_q$ operator proof, $2.4\times 10^{-8}$ verification of the corrected arXiv:2308.16436 Eq. (27) triple-pole formula, $10^{-14}$ Twist-3 dispersion check, $10^{-9}$ Twist-2 Eq. (26) check, and $T_3^{(1)}$ smoothness.
- **Suite 8**: Reproduction of arXiv:2308.16436 Eq. (32) $R^{\rm NNLL}(2.2\,\mathrm{GeV})$ to $1.64\%$, complete 6-mechanism LO-NLP vs NLO-NLP form-factor tables, scale-uncertainty reduction, and Belle II $\Delta\mathcal{B}(E_{\rm cut}) / \lambda_B$ extraction across three $B$-LCDA models.
