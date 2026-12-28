# Complete One-Loop Dyed $\operatorname{tr}(\phi^2)$ Integrand, Renormalization, and Massive-Tadpole Contributions to the Double Copy (`PC-005322`)

## Executive Summary

We complete the one-loop dyed Yang–Mills–scalar-Higgs ($\overline{\text{YMsH}}$) construction for the three-point process $q^{\bar H} \to 1^\phi + 2^\phi$ with one $\operatorname{tr}(\phi^2)$ insertion (linear in the Yukawa coupling $\lambda$), resolving all open points left in Appendix A of Li, Yang, and Zhu (`arXiv:2606.27022`). Specifically:

1. **Complete 8-Topology Color–Kinematics-Dual Integrand (Including Massive Tadpoles & External-Leg Bubbles):** We enumerate all one-loop cubic topologies at $O(g^2 \lambda)$—extending the four-topology truncated basis $\{(1),(2),(3),(4)\}$ of `arXiv:2606.27022` by the external-$\phi$ self-energy bubble $(5)$, the cubic massive-$H$ tadpoles $(6)$ and $(7)$ attached to $q^{\bar H}$ and $1^\phi, 2^\phi$, and the massless gluon tadpole $(8)$—and impose all six one-loop dual Jacobi identities and all graph-automorphism symmetries. While the three planar two-particle cuts leave a 4-parameter generalized-gauge family $(c_{1,1}, c_{1,2}, c_{3,1}, c_{3,2})$ in which the massive-tadpole coefficient $\alpha_1 = -\frac{1}{2}(c_{3,1}-c_{3,2}+1)$ inside Topology $(4)$ is unfixed, imposing the massive-$\bar H$ single cut (equivalently direct Feynman rules or the cubic massive-tadpole Jacobi identity $N_6(k) = N_4(k-q) - N_4(-k-q) = -4(k\cdot q)$) uniquely fixes
   $$\kappa \equiv c_{3,1} - c_{3,2} = 1 \qquad (\alpha_1 = -1).$$
   Requiring Topology $(5)$ to be free of spurious $1/p_1^2$ mass-shift poles narrows this to an exact 1-parameter family $(c_{1,1}=-3,\; c_{1,2}=c_{3,2}-4,\; c_{3,1}=c_{3,2}+1)$, with a canonical **mass-free integer representative** $(c_{1,1},c_{1,2},c_{3,1},c_{3,2})=(-3,-1,4,3)$ whose numerators contain no explicit $m^2$, satisfy $N_4 = N_4^{\text{feyn}}$ identically, and reproduce the exact off-shell $\operatorname{tr}(\phi^2)$ form factor for all $s_{12}$.

2. **Regulator, Off-Shell $R_\xi$ Invariance, and Exact On-Shell LSZ Renormalization of the 1PR Pole:** Keeping $q^2 = s_{12} = m^2 + \Delta \neq m^2$ off-shell in dimensional regularization $D = 4 - 2\epsilon$ (supplemented by a small gauge/graviton mass $\mu_g$ to display explicit UV/IR separation), we prove exact $R_\xi$ gauge invariance of the bare off-shell amplitude for all $\Delta$, derive the exact ${}_2F_1$ analytic plus $(-\Delta/m^2)^{D-3}$ branch-cut split of $B_0(q^2;0,m^2)$, and perform exact on-shell mass and LSZ wave-function renormalization ($\delta m_H^2 = \Sigma_H(m^2)$, $\delta Z_H = \Sigma_H'(m^2)$, $\mathcal{S}^{\text{OS}} = \mathcal{A}_{\text{1PI}}(m^2) + \frac{1}{2}\Sigma_H'(m^2)$) before taking $\Delta \to 0$:
   - In **gauge theory**, $\delta m_{H,\text{gauge}}^2 = \frac{2(D-1)}{D-3} A_0(m^2)$ and $\Sigma_H^{\text{gauge}\,\prime}(m^2) = 0$ identically in pure dimensional regularization (matching the gluon-mass result $2/\epsilon_{\text{UV}} - 2\ln(\mu_g^2/\mu^2) + 0$).
   - In the **gravitational double copy**, $\delta m_{H,\text{grav}}^2 = \frac{2(D+1)}{D-3} m^2 A_0(m^2)$ and $\Sigma_H^{\text{DC}\,\prime}(m^2) = 8 m^2 B_0(m^2; 0, m^2) - 3 A_0(m^2) = \frac{D+1}{D-3} A_0(m^2)$, yielding a non-zero LSZ half-residue $+\frac{1}{2}\Sigma_H^{\text{DC}\,\prime}(m^2) = 4 m^2 B_0(m^2;0,m^2) - \frac{3}{2} A_0(m^2)$.
   - We also document an algebraic expansion discrepancy in Appendix A Eq. (A.11)/(A.14) of `arXiv:2606.27022` (replacing $4 s_{12} \to 4 m^2$ inside $\mathbb{I}_4^{\text{div}}$ after expanding at fixed $s_{12}$ shifts $\mathbb{I}_4^{\text{fin}}$ from $+2\Pbas^{\text{B}}[1,0,1]$ to $-2\Pbas^{\text{B}}[1,0,1]$).

3. **Exact $U(1)$ Bleaching Recovery of the One-Loop $\operatorname{tr}(\phi^2)$ Form Factor:** Acting with the bleaching map $\blc_q$ ($T^q \to \mathbf{1}$) before internal color contraction $\cint$ eliminates all massive-$\bar H$ topologies $(3)$–$(8)$ (as well as $C_2=0$) and leaves only Topology $(1)$ (plus scaleless $(5)$). We identify a previously unnoted factor-of-2 non-commutativity even on Topology $(1)$, $\cint \circ \blc_q(C_1) = 4 N_c \delta^{a_1 a_2} = 2\,\blc_q \circ \cint(C_1)$, which ensures exact reproduction of the normalized one-loop $\operatorname{tr}(\phi^2)$ form factor and Catani's universal $-2/\epsilon^2$ IR double pole for both the bleached form factor and the dyed amplitude.

4. **Complete Gravitational Double Copy, 4-Class Tadpole Classification, and Independent $\mathcal{L}^{\text{grav}}$ Proof:** In the on-shell LSZ-renormalized gravitational double copy, all three residual generalized-gauge parameters $(c_{1,1}, c_{1,2}, c_{3,2})$ drop out identically, leaving dependence solely on $\kappa = c_{3,1} - c_{3,2}$. At the physical value $\kappa = 1$,
   $$\mathcal{M}_3^{(1),\text{OS}} = 4 m^4 C_0^{\text{A}}(m^2) + 8 m^4 C_0^{\text{B}}(m^2) + \frac{7D-6}{2(D-1)} m^2 B_0(m^2;0,0) + 12 m^2 B_0(m^2;0,m^2) - \left(\frac{17}{2} + \frac{4}{D}\right) A_0(m^2),$$
   whose $D = 4 - 2\epsilon$ expansion (stripping $c_\Gamma = \frac{i}{(4\pi)^{D/2}} \Gamma(1+\epsilon) (m^2)^{-\epsilon}$) is
   $$\frac{\mathcal{M}_3^{(1),\text{OS}}}{m^2\, c_\Gamma} = \frac{37}{6\epsilon} + \frac{4 i\pi}{\epsilon} + \frac{193}{9} - \frac{8\pi^2}{3} + \frac{11 i\pi}{3} + O(\epsilon).$$
   We give a complete four-class classification (**T1–T4**) of all tadpole terms, prove exact equality with direct one-loop Feynman diagrams of the underlying Einstein–dilaton–scalar double-copy Lagrangian $\mathcal{L}^{\text{grav}}$ (including its exact $H^2(\partial H)^2$, $(\partial\phi)^2 H^2$, $\sqrt{-g} e^{\frac{4}{\sqrt{D-2}}\varphi} H\phi^2$, and $H^3\phi^2$ interactions) via the field redefinition $H \to H + \frac{2}{3} H^3$, and verify all unitarity cuts (a), (b), (c), the optical theorem, physical pole residues, and Weinberg's gravitational IR theorem (exact cancellation of the $1/\epsilon^2$ collinear pole and exact Coulomb phase $+4i\pi/\epsilon$).

---

## 1. Theory, Color Normalization, and Exact Feynman Rules

Following Section 3.1 and Appendix A of `arXiv:2606.27022`, the dyed Yang–Mills–scalar-Higgs Lagrangian for the operator $\operatorname{tr}(\phi^2)$ is
$$\mathcal{L}^{\overline{\text{YMsH}}}_{\operatorname{tr}(\phi^2)} = -\frac{1}{4}\operatorname{tr}(F_{\mu\nu}F^{\mu\nu}) + \frac{1}{2}(D_\mu \phi)^a (D^\mu \phi)^a + \frac{1}{2}(D_\mu H)^a (D^\mu H)^a - \frac{1}{2} m^2 H^a H^a + \lambda d^{abc} H^a \phi^b \phi^c,$$
where $\phi = \phi^a T^a$ is a single massless real adjoint scalar (so $[\phi,\phi]=0$ and no $\phi^4$ interaction exists), $\bar H = H^a T^a$ is a massive real adjoint scalar of mass $m \equiv m_H$, and we work at order $g^2 \lambda$ (strictly one $\operatorname{tr}(\phi^2)$ insertion).

### 1.1 Color Conventions and Normalization Reconciliation
In `arXiv:2606.27022`, the structure constants are defined by
$$f^{abc} = \operatorname{tr}([T^a, T^b] T^c), \qquad d^{abc} = \operatorname{tr}(\{T^a, T^b\} T^c).$$
With the amplitudes normalization $\operatorname{tr}(T^a T^b) = \delta^{ab}$ (so $T^a = \sqrt{2} T^a_{\text{std}}$, $f^{abc} = i\sqrt{2} f_{\text{std}}^{abc}$, $d^{abc} = \sqrt{2} d_{\text{std}}^{abc}$, and each gauge vertex carries $g/\sqrt{2}$), the $SU(N_c)$ quadratic Casimir contraction satisfies
$$f^{a x y} f^{y x b} = +2 N_c \delta^{ab}.$$
As verified explicitly on $SU(3)$ in `verify_all.py`, this normalization reproduces the exact Appendix A Eq. (A.2) color ratios in terms of $\tilde{C} \equiv N_c\, d^{q a_1 a_2}$:
$$C_1 = d^{q b_1 b_3} f^{b_1 a_1 b_2} f^{b_2 a_2 b_3} = \tilde{C}, \qquad C_2 = d^{q b_1 b_3} f^{b_1 b_2 b_3} f^{b_2 a_1 a_2} = 0,$$
$$C_3 = f^{q b_1 b_3} f^{b_2 b_1 a_1} d^{b_3 b_2 a_2} = \tilde{C}, \qquad C_4 = f^{q b_1 b_3} f^{b_3 b_1 b_2} d^{b_2 a_1 a_2} = 2\tilde{C},$$
$$C_5 = d^{q b_2 a_2} f^{b_2 b_1 b_3} f^{b_3 b_1 a_1} = 2\tilde{C}, \qquad C_6 = C_7 = C_8 = 0,$$
where $C_6, C_7, C_8$ vanish identically because each contains a tadpole factor $f^{b_1 b_3 b_3} = 0$. (In Eq. (3.11) of `arXiv:2606.27022`, $\operatorname{tr}(T^a T^b)=\frac{1}{2}\delta^{ab}$ was mentioned for $d^{ab\mathbf{1}}=\delta^{ab}$; with $\operatorname{tr}(T^a T^b)=\delta^{ab}$, bleaching $T^q \to \mathbf{1}$ gives $\blc_q(d^{qbc}) = 2\delta^{bc}$ and $\blc_q(f^{qbc}) = 0$, which acts homogeneously on both tree and loop amplitudes so that all normalized ratios $\mathcal{F}^{(1)}/\mathcal{F}^{(0)}$ are convention-independent.)

### 1.2 Kinematics and Feynman Rules
All external momenta are outgoing: $p_1 + p_2 + q = 0$, with $p_1^2 = p_2^2 = 0$ and $q^2 = (p_1+p_2)^2 = 2 p_1\cdot p_2 = s_{12}$. Throughout the off-shell construction we treat $s_{12}$ and $m^2$ as independent variables and define the off-shellness parameter
$$\Delta \equiv s_{12} - m^2 = q^2 - m^2.$$
In mostly-minus metric $(+,-,\dots,-)$ and Feynman gauge ($\eta_{\mu\nu}$), the color-stripped vertices (all momenta outgoing, stripping coupling $g/\sqrt{2}$ per gauge vertex and $\lambda$ per $H\phi\phi$ vertex) are:
- $S(k_1, a_1) - S(k_2, a_2) - g_\mu(k_3, a_3)$ for $S \in \{\phi, \bar H\}$: $f^{a_1 a_2 a_3} (k_1 - k_2)_\mu$,
- $\bar H(a_1) - \phi(a_2) - \phi(a_3)$: $d^{a_1 a_2 a_3} \cdot 1$,
- Seagull vertices $H$-$H$-$g$-$g$ and $\phi$-$\phi$-$g$-$g$: $O(g^2)$ contact terms proportional to $\eta_{\mu\nu}$, generating purely scaleless massless gluon tadpoles $\int d^D\ell/\ell^2 = 0$ at one loop.

The two propagator bases of Appendix A are
$$\Pbas^{\text{A}} = \big\{D_1 = \ell^2,\; D_2 = (\ell + p_1)^2,\; D_{3A} = (\ell + p_1 + p_2)^2\big\},$$
$$\Pbas^{\text{B}} = \big\{D_1 = \ell^2,\; D_2 = (\ell + p_1)^2,\; D_{3B} = (\ell + p_1 + p_2)^2 - m^2\big\}.$$

---

## 2. Complete 8-Topology Basis & Color–Kinematics-Dual Integrand

### 2.1 Enumeration of All One-Loop Cubic Topologies at $O(g^2\lambda)$
Every connected one-loop cubic graph with external legs $(1^\phi, 2^\phi, q^{\bar H})$, one $H\phi\phi$ vertex, and two gauge vertices falls into one of eight topologies (up to the permutation $\sigma_2$ of $1^\phi \leftrightarrow 2^\phi$, plus scaleless massless $\phi$ tadpoles):

| Topology | Graph description | Propagators $D_i$ | Sym. $S_i$ | Color $C_i / \tilde{C}$ |
| :---: | :--- | :--- | :---: | :---: |
| **(1)** | Massless $(\phi, g, \phi)$ triangle | $D_1 D_2 D_{3A}$ | $2$ | $1$ |
| **(2)** | Massless $\phi$-loop bubble on $s_{12}$ gluon bridge | $s_{12}\, D_1 D_{3A}$ | $4$ | $0$ |
| **(3)** | Massive $(g, \phi, \bar H)$ triangle | $D_1 D_2 D_{3B}$ | $1$ | $1$ |
| **(4)** | 1PR massive $(g, \bar H)$ self-energy on $q^{\bar H}$ bridge | $\Delta\, D_1 D_{3B}$ | $2$ | $2$ |
| **(5)** | 1PR external massless $(g, \phi)$ bubble on $1^\phi$ bridge | $p_1^2\, D_1 D_2$ | $1$ | $2$ |
| **(6)** | Cubic massive $\bar H$-loop tadpole on $q^{\bar H}$ via $g(r)$ | $r^2 \Delta\, (k^2 - m^2)$ | $2$ | $0$ |
| **(7)** | Cubic massive $\bar H$-loop tadpole on $1^\phi$ via $g(r)$ | $r^2 (p_1+r)^2 (k^2 - m^2)$ | $1$ | $0$ |
| **(8)** | Cubic massless gluon tadpole on $q^{\bar H}$ via $g(r)$ | $r^2 \Delta\, \ell^2$ | $2$ | $0$ |

Here $k \equiv \ell + p_1 + p_2 = \ell - q$ is the massive $\bar H$ loop momentum and $r \to 0$ regulates the zero-momentum gluon/graviton tadpole bridge. (Massless $\phi$-loop tadpoles, Topology (9), likewise have vanishing color factors $f^{bbc}=0$ or $d^{abb}=0$ and are strictly scaleless in dimensional regularization at both gauge and gravity levels.)

The full one-loop dyed integrand is
$$\mathcal{I}_{3,(1)}^{\operatorname{tr}(\phi^2)}(1^\phi, 2^\phi, q^{\bar H}) = \sum_{\sigma_2} \sum_{i=1}^{8} \int \frac{d^D \ell}{(2\pi)^D} \frac{1}{S_i} \frac{C_i N_i}{D_i}.$$

### 2.2 Complete Set of Six One-Loop Color and Dual Kinematic Jacobi Identities
Applying the $ff$- and $df$-Jacobi identities on every internal propagator connecting two cubic vertices yields six independent relations:

1. **Edge $b_2$ (gluon) of Topology (1):**
   $$C_1(1,2) - C_1(2,1) = C_2 \quad \Longrightarrow \quad N_2(p_1, p_2, \ell) = N_1(p_1, p_2, \ell) - N_1(p_2, p_1, \ell).$$
2. **Edge $b_2$ (internal $\phi$) of Topology (3):**
   $$C_3(1,2) + C_3(2,1) = C_4 \quad \Longrightarrow \quad N_4(p_1, p_2, \ell) = N_3(p_1, p_2, \ell) + N_3(p_2, p_1, \ell).$$
3. **Edge $b_3$ (massive $\bar H$) of Topology (3) $\leftrightarrow$ Edge $b_1$ (internal $\phi$) of Topology (1):**
   Keeping the gluon $b_1$ (momentum $\ell$) and internal $\phi$ $b_2$ (momentum $\ell+p_1$) fixed at the $1^\phi$ vertex maps the loop momentum of Topology (1) with $(p_2, p_1)$ to $\ell_1 = \ell - p_2$:
   $$C_3(1,2) + C_1(2,1) = C_5(1,2) \quad \Longrightarrow \quad N_5(p_1, p_2, \ell) = N_3(p_1, p_2, \ell) + N_1(p_2, p_1, \ell - p_2).$$
4. **Edge $b_1$ (gluon) of Topology (4) $\leftrightarrow$ Cubic massive $\bar H$-tadpole (6):**
   Reversing the massive $\bar H$ momentum $k \to -k$ sends $\ell = k - (p_1+p_2) \to -k - (p_1+p_2) = -\ell - 2(p_1+p_2)$:
   $$C_4(k) - C_4(-k) = C_6(k) = 0 \quad \Longrightarrow \quad N_6(p_1, p_2, k) = N_4(p_1, p_2, \ell) - N_4(p_1, p_2, -\ell - 2p_1 - 2p_2).$$
5. **$q$-$1$-$2$ $df$-Jacobi of Topology (6) $\leftrightarrow$ Cubic massive $\bar H$-tadpoles (7):**
   $$C_7(1,2) + C_7(2,1) = C_6 = 0 \quad \Longrightarrow \quad N_7(p_1, p_2, k) + N_7(p_2, p_1, k) = N_6(p_1, p_2, k).$$
6. **Edge $b_3$ (massive $\bar H$) of Topology (4) $\leftrightarrow$ Massless gluon tadpole (8):**
   $$C_4(\ell) - C_4(-\ell) = C_8(\ell) = 0 \quad \Longrightarrow \quad N_8(p_1, p_2, \ell) = N_4(p_1, p_2, \ell) - N_4(p_1, p_2, -\ell).$$

(As in multi-flavor QCD, the $ff$-Jacobi move on the gluon line $b_1$ of Topology (3) connecting two distinct matter species $\bar H$ and $\phi$ has no flavor-changing $H$-$\phi$-$X$ vertex in $\mathcal{L}^{\overline{\text{YMsH}}}_{\operatorname{tr}(\phi^2)}$ and does not occur.)

### 2.3 Fixing the Massive-Tadpole Parameter $\kappa = c_{3,1} - c_{3,2} = 1$ and Canonical Solution
From Appendix A, imposing Topology (1) flip symmetry $N_1(p_1,p_2,\ell) = N_1(p_2,p_1,-\ell-p_1-p_2)$, Jacobi relations (1–2) and (3–4), and the three planar two-particle cuts (a), (b), (c) yields the 4-parameter family:
$$\begin{aligned}
N_1 &= -\tfrac{1}{2}(c_{1,1} - c_{1,2} + 2)m^2 + (c_{1,2} + 1)\ell^2 + c_{1,2}(\ell\cdot p_1) + (c_{1,2} + 2)(\ell\cdot p_2) + c_{1,1}(p_1\cdot p_2), \\
N_2 &= -2(\ell\cdot p_1) + 2(\ell\cdot p_2), \\
N_3 &= -\tfrac{1}{2}(c_{3,1} - 4)m^2 + \tfrac{1}{2}(c_{3,2} - 2)\ell^2 + c_{3,2}(\ell\cdot p_1) + (c_{3,1} - 3)(\ell\cdot p_2) + c_{3,1}(p_1\cdot p_2), \\
N_4 &= -(c_{3,1} - 4)m^2 + (c_{3,2} - 2)\ell^2 + (c_{3,1} + c_{3,2} - 3)(\ell\cdot p_1 + \ell\cdot p_2) + 2 c_{3,1}(p_1\cdot p_2).
\end{aligned}$$

Rewriting $N_4$ in terms of the Basis B propagators $(D_1, D_{3B})$ and $\Delta = s_{12} - m^2$ (holding $m^2$ fixed!) gives
$$N_4 = 4 m^2 + \underbrace{\frac{\kappa + 3}{2}}_{\alpha_\Delta} \Delta \underbrace{-\frac{\kappa + 1}{2}}_{\alpha_1} D_1 + \underbrace{\frac{c_{3,1} + c_{3,2} - 3}{2}}_{\alpha_3} D_{3B}, \qquad \kappa \equiv c_{3,1} - c_{3,2},$$
where note the exact constraint $\alpha_\Delta + \alpha_1 = +1$ independent of $(c_{3,1}, c_{3,2})$. Dividing by $\Delta D_1 D_{3B}$, the coefficient of the reducible massive $\bar H$ tadpole $\frac{1}{\Delta} \Pbas^{\text{B}}[0,0,1]$ is $\alpha_1 = -\frac{\kappa+1}{2}$.

Evaluating the new Jacobi relations (4–6) and (1–3–5) on this 4-parameter family gives two remarkable exact formulas:
$$N_6(p_1, p_2, k) = 2(\kappa + 1)(k\cdot p_1 + k\cdot p_2) = -2(\kappa + 1)(k\cdot q) = +4\alpha_1 (k\cdot q),$$
$$N_5(p_1, p_2, \ell) = \frac{c_{1,1} - c_{1,2} + c_{3,1} - 2}{2}\Delta + \left(c_{1,2} + \frac{c_{3,2}}{2}\right)\ell^2 + (c_{1,2} + c_{3,2} + 2)(\ell\cdot p_1) + (c_{3,1} - c_{1,2} - 5)(\ell\cdot p_2).$$
Notice that the $m^2$ term in $N_5$ vanishes **automatically**!

Now we fix the massive-tadpole data by **three independent, mutually consistent methods**:
1. **Direct Feynman rules on Topology (4):**
   $$N_4^{\text{feyn}} = (\ell + 2p_1 + 2p_2)^2 = \ell^2 + 4(\ell\cdot p_1 + \ell\cdot p_2) + 8(p_1\cdot p_2) = 4 m^2 + 2\Delta - D_1 + 2 D_{3B},$$
   which gives $\alpha_1 = -1 \iff \kappa = c_{3,1} - c_{3,2} = 1$.
2. **Cubic massive-tadpole Jacobi identity (4–6) / 5-point tree forward limit:**
   From $\mathcal{L}^{\overline{\text{YMsH}}}_{\operatorname{tr}(\phi^2)}$ (and equivalently from the tree-level five-point amplitude $\amp_5^{\text{tree}}(1^\phi, 2^\phi, q^{\bar H}, 4^{\bar H}, 5^{\bar H})$ with $p_4 = k + r/2,\; p_5 = -k + r/2,\; r\to 0$, whose 9 cubic Feynman numerators satisfy all 4 tree BCJ Jacobi relations identically when $p_q^2 = m^2$), the cubic massive-$\bar H$ tadpole numerator is $N_6^{\text{feyn}}(k) = (2q)\cdot(-2k) = -4(k\cdot q) = 4(k\cdot p_1 + k\cdot p_2)$. Matching $N_6 = -2(\kappa+1)(k\cdot q) = -4(k\cdot q)$ **uniquely forces $\kappa = 1$ ($\alpha_1 = -1$)**!
3. **Vanishing of spurious $1/p_1^2$ poles in Topology (5):**
   Requiring $N_5$ to have no $\ell\cdot p_2$ or $\Delta$ terms (so $N_5 / (p_1^2 D_1 D_2)$ produces no unphysical mass shift on the massless $\phi$ leg) sets $c_{3,1} - c_{1,2} - 5 = 0$ and $c_{1,1} - c_{1,2} + c_{3,1} - 2 = 0$. Together with $\kappa = c_{3,1} - c_{3,2} = 1$, this yields the exact 1-parameter family
   $$c_{1,1} = -3, \qquad c_{1,2} = c_{3,2} - 4, \qquad c_{3,1} = c_{3,2} + 1.$$

Choosing $c_{3,2} = 3$ selects the unique **mass-free integer canonical CK-dual solution** $(c_{1,1}, c_{1,2}, c_{3,1}, c_{3,2}) = (-3, -1, 4, 3)$:
$$\begin{aligned}
N_1(p_1, p_2, \ell) &= -3(p_1\cdot p_2) - (\ell\cdot p_1) + (\ell\cdot p_2), \\
N_2(p_1, p_2, \ell) &= -2(\ell\cdot p_1) + 2(\ell\cdot p_2), \\
N_3(p_1, p_2, \ell) &= \tfrac{1}{2}\ell^2 + 3(\ell\cdot p_1) + (\ell\cdot p_2) + 4(p_1\cdot p_2), \\
N_4(p_1, p_2, \ell) &= \ell^2 + 4(\ell\cdot p_1) + 4(\ell\cdot p_2) + 8(p_1\cdot p_2) = (\ell + 2p_1 + 2p_2)^2 = N_4^{\text{feyn}}, \\
N_5(p_1, p_2, \ell) &= \tfrac{1}{2}\ell^2 + 4(\ell\cdot p_1), \\
N_6(p_1, p_2, k)    &= 4(k\cdot p_1 + k\cdot p_2) = -4(k\cdot q) = N_6^{\text{feyn}}, \\
N_7(p_1, p_2, k)    &= 4(k\cdot p_1) = N_7^{\text{feyn}}, \\
N_8(p_1, p_2, \ell) &= 8(\ell\cdot p_1 + \ell\cdot p_2) = -8(\ell\cdot q) = N_8^{\text{feyn}}\big|_{D=4}.
\end{aligned}$$
Every single numerator is completely free of explicit $m^2$, satisfies all graph-automorphism symmetries and all 6 one-loop dual Jacobi identities identically, matches $N_4^{\text{feyn}}$ term-for-term (including both the massive tadpole $-D_1$ and massless tadpole $+2 D_{3B}$), and satisfies $N_1 = \frac{1}{2} D_1 - D_2 + \frac{1}{2} D_{3A} - 2 s_{12}$ so that Topology (1) reproduces the exact off-shell $\operatorname{tr}(\phi^2)$ form factor for **all** $s_{12}$.

### 2.4 Off-Shell Feynman Jacobi Defect, $R_\xi$ Gauge Invariance, and Appendix A Audit
Let us clarify three technical points in full detail:

1. **Why raw off-shell Feynman numerators violate Jacobi (3–4) by $O(\Delta)$:**
   Computing directly from the Feynman rules yields
   $$N_3^{\text{feyn}}(1,2) + N_3^{\text{feyn}}(2,1) - N_4^{\text{feyn}} = \ell\cdot(\ell + 2p_1 + 2p_2) = D_{3B} - \Delta.$$
   This defect is the exact off-shell longitudinal Ward identity of the $q^{\bar H}$ vertex ($\ell\cdot(2q-\ell) = -\Delta + D_{3B}$); in the 5-point parent $\amp_5^{\text{tree}}(1^\phi, 2^\phi, q^{\bar H}, 4^{\bar H}, 5^{\bar H})$ with $p_q^2 = m^2$ strictly on-shell, the defect vanishes identically. At the integrated gauge-theory level, the Passarino–Veltman reduction of our CK solution compared to the raw Feynman diagrams gives
   $$\frac{\amp_{\text{CK}} - \amp_{\text{feyn}}}{\tilde{C}} = \frac{\Delta(c_{1,1} - c_{1,2} + 2)}{2} C_0^{\text{A}}(s_{12}) + \Delta\, C_0^{\text{B}}(s_{12}) - \frac{\kappa - 1}{\Delta} A_0(m^2).$$
   Thus at $\kappa = 1$ (and $c_{1,1} - c_{1,2} = -2$, satisfied by the canonical solution), $\amp_{\text{CK}}$ and $\amp_{\text{feyn}}$ agree **identically** at $O(1/\Delta)$ and $O(\Delta^0)$ on every master integral, differing only by $\Delta C_0^{\text{B}}(s_{12}) = O(\Delta)$, which vanishes in the on-shell limit $\Delta \to 0$.

2. **Exact off-shell $R_\xi$ gauge invariance of the bare dyed amplitude:**
   Replacing the gluon propagator by $\frac{1}{k^2}(\eta_{\mu\nu} - (1-\xi)\frac{k_\mu k_\nu}{k^2})$ adds:
   - Topology (1): $-(1-\xi)\frac{D_1 D_{3A}}{D_1 D_2^2 D_{3A}} = -(1-\xi)\frac{1}{D_2^2} \to 0$ (scaleless);
   - Topology (3) (weighted by $2 C_3 / S_3 = 2\tilde{C}$): $2\tilde{C}(-(1-\xi))\frac{(D_{3B}-\Delta) D_2}{D_1^2 D_2 D_{3B}} \to +2\tilde{C}(1-\xi)\Delta\, I_{2,1}(s_{12}; 0, m^2)$;
   - Topology (4) (weighted by $2 C_4 / S_4 = 2\tilde{C}$): $2\tilde{C}(-(1-\xi))\frac{(D_{3B}-\Delta)^2}{\Delta D_1^2 D_{3B}} \to -2\tilde{C}(1-\xi)\Delta\, I_{2,1}(s_{12}; 0, m^2)$.
   The longitudinal $(1-\xi)$ terms cancel **identically for all off-shell $s_{12} = m^2 + \Delta$**.

3. **Audit of Appendix A Eq. (A.11) and Eq. (A.14) of `arXiv:2606.27022`:**
   For $N_4^{\text{feyn}} = -D_1 + 2 D_{3B} + 2 m^2 + 2 s_{12}$, expanding around the pole $\Delta = s_{12} - m^2 = 0$ at fixed physical mass $m^2$ gives $N_4^{\text{feyn}} = -D_1 + 2 D_{3B} + 4 m^2 + 2\Delta$, so
   $$\mathbb{I}_4^{\text{feyn}} = \mathbf{+2}\,\Pbas^{\text{B}}[1,0,1] + \frac{1}{\Delta}\Big[-\Pbas^{\text{B}}[0,0,1] + 2\Pbas^{\text{B}}[1,0,0] + 4 m^2 \Pbas^{\text{B}}[1,0,1]\Big].$$
   In Appendix A Eqs. (A.11) and (A.14), writing $2 m^2 + 2 s_{12} = 4 s_{12} - 2\Delta$ and subsequently substituting $4 s_{12} \to 4 m^2$ inside $\mathbb{I}_4^{\text{div}}$ dropped $\frac{4(s_{12}-m^2)}{s_{12}-m^2} = +4\Pbas^{\text{B}}[1,0,1]$, yielding $-2\Pbas^{\text{B}}[1,0,1]$ instead of $+2\Pbas^{\text{B}}[1,0,1]$ (and $\frac{1}{2}(c_{3,1}-c_{3,2}-5)$ instead of $\frac{1}{2}(c_{3,1}-c_{3,2}+3)$). Keeping $m^2$ fixed throughout resolves this cleanly and is essential for both the exact gauge derivative $\Sigma_H^{\text{gauge}\,\prime}(m^2)=0$ and the exact gravitational double copy.

---

## 3. Regulator, Renormalization, and Treatment of the 1PR Pole at $q^2 = m^2$

### 3.1 Dimensional Regularization and Off-Shell $B_0(q^2; 0, m^2)$ Expansion
We work in conventional dimensional regularization $D = 4 - 2\epsilon$ with off-shell external $H$ momentum $q^2 = m^2 + \Delta$ ($\Delta = -m^2 z$, $z = (m^2 - q^2)/m^2 > 0$ below threshold). With standard Minkowski propagators $+1/(\ell^2 - M^2 + i0)$ and loop factor $c_\Gamma \equiv \frac{i}{(4\pi)^{D/2}} \Gamma(1+\epsilon) (m^2)^{-\epsilon}$, the master integrals are:
$$\begin{aligned}
A_0(m^2) &= \int \frac{d^D\ell}{(2\pi)^D} \frac{1}{\ell^2 - m^2 + i0} = c_\Gamma\, \frac{m^2}{\epsilon(1-\epsilon)}, \\
B_0(q^2; 0, m^2) &= \int \frac{d^D\ell}{(2\pi)^D} \frac{1}{(\ell^2 + i0)((\ell+q)^2 - m^2 + i0)} = \frac{i}{(4\pi)^{D/2}}\Gamma\!\left(2-\frac{D}{2}\right)(m^2)^{D/2-2}\big[T_1(z) + T_2(z)\big],
\end{aligned}$$
where the exact Gauss hypergeometric connection formula separates the analytic part from the soft-massless branch cut:
$$T_1(z) = \frac{1}{D-3}\,{}_2F_1\!\left(2-\frac{D}{2},\, 1;\; 4-D;\; z\right) = \frac{1}{D-3}\left(1 + \frac{1}{2} z + O(z^2)\right),$$
$$T_2(z) = z^{D-3}\, \frac{\Gamma(D/2-1)\Gamma(3-D)}{\Gamma(2-D/2)}\,(1-z)^{1-D/2}.$$
Because the slope coefficient $\frac{2 - D/2}{4 - D} = +\frac{1}{2}$ holds identically for all $D$, analytic continuation from the IR-convergent domain $D > 4$ (where $z^{D-3}/z = z^{D-4} \to 0$ as $z \to 0$) yields the exact $D$-dimensional on-shell relations
$$B_0(m^2; 0, m^2) = \frac{D-2}{2(D-3)}\frac{A_0(m^2)}{m^2} = c_\Gamma\, \frac{1}{\epsilon(1-2\epsilon)}, \qquad B_0'(m^2; 0, m^2) = -\frac{1}{2 m^2} B_0(m^2; 0, m^2).$$
We also need the exact on-shell triangles and massless bubble:
$$B_0(s_{12}; 0, 0) = \frac{i}{(4\pi)^{D/2}} \frac{\Gamma(1+\epsilon) r_\Gamma}{\epsilon(1-2\epsilon)} (-s_{12} - i0)^{-\epsilon}, \qquad C_0^{\text{A}}(s_{12}) = \frac{i}{(4\pi)^{D/2}} \frac{\Gamma(1+\epsilon) r_\Gamma}{s_{12}\,\epsilon^2} (-s_{12} - i0)^{-\epsilon},$$
$$C_0^{\text{B}}(m^2) = -\frac{c_\Gamma}{2 m^2 \epsilon^2}, \qquad r_\Gamma \equiv \frac{\Gamma(1-\epsilon)^2}{\Gamma(1-2\epsilon)},$$
along with $B_0(0; 0, m^2) = A_0(m^2)/m^2$.

### 3.2 On-Shell Mass and LSZ Wave-Function Renormalization
Before taking $q^2 \to m^2$, write the bare off-shell amplitude (with tree normalization $1$) as
$$\mathcal{A}_{\text{bare}}(q^2) = \mathcal{A}_{\text{1PI}}(q^2) + \frac{\Sigma_H(q^2)}{q^2 - m^2}.$$
In the on-shell renormalization scheme, we introduce counterterms $\delta m_H^2$ and $Z_H = 1 + \delta Z_H$ such that the renormalized inverse propagator $G_{H,r}^{-1}(q^2) = q^2 - m^2 - \Sigma_H(q^2) + \delta m_H^2 + (q^2 - m^2)\delta Z_H$ has its pole at $q^2 = m^2$ with unit residue:
$$\delta m_H^2 = \Sigma_H(m^2), \qquad \delta Z_H = \Sigma_H'(m^2).$$
With $H_0 = Z_H^{1/2} H_r = (1 + \frac{1}{2}\delta Z_H) H_r$, the renormalized 1PR leg $\frac{\Sigma_H(q^2) - \delta m_H^2 - (q^2-m^2)\delta Z_H}{q^2 - m^2} \to 0$ vanishes cleanly as $q^2 \to m^2$, while the bare vertex $\lambda H_0 \phi^2$ supplies the exact LSZ half-residue $+\frac{1}{2}\delta Z_H = +\frac{1}{2}\Sigma_H'(m^2)$:
$$\mathcal{A}_{\text{ren}}^{\text{OS}} = \mathcal{A}_{\text{1PI}}(m^2) + \frac{1}{2}\Sigma_H'(m^2) \qquad (+ \text{UV coupling counterterm } \delta Z_\lambda \text{ if renormalizing UV}).$$
(Crucially, naive pole subtraction $\lim_{q^2\to m^2}[\mathcal{A}_{\text{1PI}}(q^2) + (\Sigma_H(q^2)-\Sigma_H(m^2))/(q^2-m^2)] = \mathcal{A}_{\text{1PI}}(m^2) + \Sigma_H'(m^2)$ misses the LSZ factor $\frac{1}{2}$ and fails to be invariant under nonlinear field redefinitions of $H$, as we prove explicitly in Section 5.3.)

### 3.3 Evaluation on the Gauge-Theory 1PR Self-Energy (and Explicit UV/IR Separation)
For the gauge-theory Topology (4) (summing $\sigma_2$ with $C_4/S_4 = \tilde{C}$, so weight $2\tilde{C}$),
$$\frac{\Sigma_H^{\text{gauge}}(q^2)}{\tilde{C}} = 2\Big[-A_0(m^2) + 2(q^2 + m^2) B_0(q^2; 0, m^2)\Big].$$
Evaluating at $q^2 = m^2$ gives:
$$\frac{\delta m_{H,\text{gauge}}^2}{\tilde{C}} = \frac{\Sigma_H^{\text{gauge}}(m^2)}{\tilde{C}} = 2\big[-A_0(m^2) + 4 m^2 B_0(m^2;0,m^2)\big] = \frac{2(D-1)}{D-3} A_0(m^2),$$
$$\frac{\Sigma_H^{\text{gauge}\,\prime}(m^2)}{\tilde{C}} = 2\big[2 B_0(m^2;0,m^2) + 4 m^2 B_0'(m^2;0,m^2)\big] = 2(2 B_0 - 2 B_0) = 0.$$
To make the UV/IR cancellation completely transparent, introducing an auxiliary gluon mass $\mu_g \ll m$ gives $m^2 B_0'(m^2; \mu_g^2, m^2) = -\frac{1}{2}\ln(\mu_g^2/m^2) - 1 + O(\mu_g^2/m^2)$, so
$$2 B_0(m^2; 0, m^2) + 4 m^2 B_0'(m^2; \mu_g^2, m^2) = 2\left(\frac{1}{\epsilon_{\text{UV}}} + 2 - \ln\frac{m^2}{\mu^2}\right) + 4\left(-\frac{1}{2}\ln\frac{\mu_g^2}{m^2} - 1\right) = \frac{2}{\epsilon_{\text{UV}}} - 2\ln\frac{\mu_g^2}{\mu^2} + 0,$$
confirming that the finite $+4$ and $-4$ terms cancel identically and pure dimensional regularization ($\ln(\mu_g^2/\mu^2) \to 1/\epsilon_{\text{IR}} = 1/\epsilon_{\text{UV}}$) gives $\Sigma_H^{\text{gauge}\,\prime}(m^2) = 0$ to all orders in $\epsilon$.

Restoring the coupling factor $g^2/2$ and dividing by the tree color factor $d^{q a_1 a_2}$, the on-shell mass-renormalized dyed gauge amplitude is
$$\frac{\amp_{3}^{(1),\text{OS}}}{\amp_3^{(0)}} = g^2 N_c \left[ \frac{1}{2}\big(-2 m^2 C_0^{\text{A}}(m^2) - B_0(m^2;0,0)\big) + 2 m^2 C_0^{\text{B}}(m^2) + B_0(m^2;0,m^2) - \frac{A_0(m^2)}{m^2} \right]$$
$$= g^2 N_c\, c_\Gamma \left[ -\frac{2}{\epsilon^2} - \frac{1 + 2 i\pi}{2\epsilon} + \frac{2\pi^2}{3} - \frac{i\pi}{2} + O(\epsilon) \right].$$
The $-2/\epsilon^2$ double pole splits into $-1/\epsilon^2$ from Topology (1) ($\mathbf{T}_1\cdot\mathbf{T}_2 = -N_c/2$) plus $2\times (-1/(2\epsilon^2)) = -1/\epsilon^2$ from Topology (3) ($\mathbf{T}_1\cdot\mathbf{T}_q = \mathbf{T}_2\cdot\mathbf{T}_q = -N_c/2$), matching Catani's universal one-loop IR dipole formula identically.

---

## 4. Exact $U(1)$ Decoupling (Bleaching) Verification

As established in Appendix A of `arXiv:2606.27022`, loop-level bleaching $\blc_q$ ($T^q \to \mathbf{1}$) must be applied **before** internal color contraction $\cint$. With $\operatorname{tr}(T^a T^b) = \delta^{ab}$:
$$\blc_q(f^{qbc}) = 0, \qquad \blc_q(d^{qbc}) = 2\delta^{bc}.$$
Applying $\cint \circ \blc_q$ across all eight topologies:
- **Topologies (3), (4), (6), (8):** Each contains $f^{q b_1 b_3}$ (or $f^{q b_2 b_1}$), so $\blc_q(C_{3,4,6,8}) = 0$ identically **before** contraction. Every massive-$\bar H$ loop and every 1PR $\bar H$-pole diagram drops out completely.
- **Topologies (2), (7):** $\blc_q(C_2) = 2\delta^{b_1 b_3} f^{b_1 b_2 b_3} f^{b_2 a_1 a_2} = 0$; $\blc_q(C_7) = 0$ since $f^{b_1 b_3 b_3}=0$.
- **Topology (5):** $\cint \circ \blc_q(C_5) = 2\delta^{b_2 a_2} f^{b_2 b_1 b_3} f^{b_3 b_1 a_1} = 4 N_c \delta^{a_1 a_2}$, multiplying a strictly scaleless massless external-$\phi$ bubble (vanishing in dimensional regularization).
- **Topology (1):**
  $$\cint \circ \blc_q(C_1) = 2\delta^{b_1 b_3} f^{b_1 a_1 b_2} f^{b_2 a_2 b_3} = 2(2 N_c \delta^{a_1 a_2}) = \mathbf{4 N_c \delta^{a_1 a_2}},$$
  whereas contracting first and bleaching second gives $\blc_q \circ \cint(C_1) = \blc_q(N_c d^{q a_1 a_2}) = 2 N_c \delta^{a_1 a_2}$. Thus $\cint$ and $\blc_q$ fail to commute by an exact **factor of 2 even on Topology (1)**!

Combining $\cint \circ \blc_q(C_1) = 4 N_c \delta^{a_1 a_2}$ with $\frac{g^2}{2}$, symmetry factor $\frac{1}{S_1} = \frac{1}{2}$, $\sum_{\sigma_2}$ (factor $2$), and dividing by the bleached tree form factor $\blc_q(d^{q a_1 a_2}) = 2\delta^{a_1 a_2}$ yields, for **all off-shell $q^2 = s_{12}$** in our canonical CK solution ($N_1 = \frac{1}{2} D_1 - D_2 + \frac{1}{2} D_{3A} - 2 s_{12}$):
$$\frac{\mathcal{F}^{(1)}_{\operatorname{tr}(\phi^2)}(s_{12})}{\mathcal{F}^{(0)}_{\operatorname{tr}(\phi^2)}} = \frac{(g^2/2) \cdot 2 \cdot (1/2) \cdot 4 N_c \delta^{a_1 a_2}}{2\delta^{a_1 a_2}} \int \frac{d^D\ell}{(2\pi)^D} \frac{N_1}{D_1 D_2 D_{3A}} = g^2 N_c \Big[-2 s_{12} C_0^{\text{A}}(s_{12}) - B_0(s_{12}; 0, 0)\Big]$$
$$= g^2 N_c\, \frac{i}{(4\pi)^{D/2}} \Gamma(1+\epsilon)(-s_{12} - i0)^{-\epsilon}\left[ -\frac{2}{\epsilon^2} - \frac{1}{\epsilon} - 2 + \frac{\pi^2}{3} + O(\epsilon) \right],$$
(or at $s_{12} = m^2$, extracting $c_\Gamma = \frac{i}{(4\pi)^{D/2}}\Gamma(1+\epsilon)(m^2)^{-\epsilon}$: $-\frac{2}{\epsilon^2} - \frac{1+2i\pi}{\epsilon} - 2 + \frac{4\pi^2}{3} - i\pi + O(\epsilon)$). This reproduces the exact one-loop $\operatorname{tr}(\phi^2)$ Sudakov form factor in Yang–Mills–scalar theory, with exact Catani IR double pole $-2 C_A / \epsilon^2$ (since $\mathbf{T}_1\cdot\mathbf{T}_2 = -C_A$ for a color singlet).

---

## 5. Complete Gravitational Double Copy & Exact Fate of Massive-Tadpole Terms

Replacing $C_i \to N_i$ in the full 8-topology integrand gives the gravitational double copy
$$\mathcal{M}_3^{(1)}(1^\phi, 2^\phi, q^H) = \sum_{\sigma_2} \sum_{i=1}^{8} \int \frac{d^D\ell}{(2\pi)^D} \frac{1}{S_i} \frac{N_i^2}{D_i}.$$

### 5.1 Complete Parameter Independence of $(c_{1,1}, c_{1,2}, c_{3,2})$ and Exact $\kappa$-Dependence
Performing exact $D$-dimensional Passarino–Veltman reduction on the full 4-parameter family $(c_{1,1}, c_{1,2}, c_{3,1}, c_{3,2})$ (with $\kappa = c_{3,1} - c_{3,2}$):
- **1PI massless sector (Topologies 1 + 2) at $q^2 = m^2$:**
  $$\mathcal{M}_{3,\text{1PI}}^{\text{A}}(m^2) = 4 m^4 C_0^{\text{A}}(m^2) + \frac{7D - 6}{2(D - 1)} m^2 B_0(m^2; 0, 0),$$
  strictly independent of all four parameters.
- **1PI massive sector (Topology 3) at $q^2 = m^2$:**
  $$\mathcal{M}_{3,\text{1PI}}^{\text{B}}(m^2) = 8 m^4 C_0^{\text{B}}(m^2) + 4(3 - \kappa) m^2 B_0(m^2; 0, m^2) + \frac{D(\kappa^2 + 2\kappa - 31) - 16}{4 D} A_0(m^2).$$
- **1PR gravitational self-energy (Topology 4, weight $2/S_4 = 1$):**
  $$\Sigma_H^{\text{DC}}(q^2) = \left[16 m^4 + 4(\kappa + 3) m^2 \Delta + \frac{(\kappa+3)^2}{4}\Delta^2\right] B_0(q^2; 0, m^2) + \left[\frac{(\kappa - 7)(\kappa + 1)}{2} m^2 - \frac{(\kappa + 1)(\kappa + 5)}{4}\Delta\right] A_0(m^2).$$
  Consequently, the on-shell mass counterterm and wave-function derivative are
  $$\delta m_{H,\text{DC}}^2 = \Sigma_H^{\text{DC}}(m^2) = \frac{D(\kappa^2 - 6\kappa + 9) - 3\kappa^2 + 18\kappa - 11}{2(D-3)} m^2 A_0(m^2),$$
  $$\Sigma_H^{\text{DC}\,\prime}(m^2) = 4(\kappa + 1) m^2 B_0(m^2; 0, m^2) - \frac{(\kappa + 1)(\kappa + 5)}{4} A_0(m^2).$$
- **Full LSZ-renormalized on-shell gravitational amplitude $\mathcal{M}_3^{(1),\text{OS}} = \mathcal{M}_{3,\text{1PI}}^{\text{A}} + \mathcal{M}_{3,\text{1PI}}^{\text{B}} + \frac{1}{2}\Sigma_H^{\text{DC}\,\prime}(m^2)$:**
  $$\mathcal{M}_3^{(1),\text{OS}}(\kappa) = 4 m^4 C_0^{\text{A}}(m^2) + 8 m^4 C_0^{\text{B}}(m^2) + \frac{7D-6}{2(D-1)} m^2 B_0(m^2;0,0) + 2(7 - \kappa) m^2 B_0(m^2;0,m^2) + \frac{D\kappa^2 - 2D\kappa - 67D - 32}{8D} A_0(m^2).$$

**Key theorem:** All three residual gauge parameters $(c_{1,1}, c_{1,2}, c_{3,2})$ cancel out **identically** from $\mathcal{M}_3^{(1),\text{OS}}$, $\delta m_{H,\text{DC}}^2$, and $\Sigma_H^{\text{DC}\,\prime}(m^2)$. Only the massive-tadpole parameter $\kappa = c_{3,1} - c_{3,2}$ survives, affecting **both** the $A_0(m^2)$ and $B_0(m^2;0,m^2)$ coefficients in $\mathcal{M}_3^{(1),\text{OS}}$ as well as $\delta m_{H,\text{DC}}^2$.

Setting the physical massive-tadpole value $\kappa = 1$ ($\alpha_1 = -1$) gives our complete closed-form gravitational amplitude:
$$\delta m_{H,\text{grav}}^2 = \frac{2(D+1)}{D-3} m^2 A_0(m^2), \qquad \Sigma_H^{\text{DC}\,\prime}(m^2) = 8 m^2 B_0(m^2;0,m^2) - 3 A_0(m^2) = \frac{D+1}{D-3} A_0(m^2),$$
$$\boxed{\mathcal{M}_3^{(1),\text{OS}} = 4 m^4 C_0^{\text{A}}(m^2) + 8 m^4 C_0^{\text{B}}(m^2) + \frac{7D - 6}{2(D - 1)} m^2 B_0(m^2; 0, 0) + 12 m^2 B_0(m^2; 0, m^2) - \left(\frac{17}{2} + \frac{4}{D}\right) A_0(m^2).}$$
Expanding in $D = 4 - 2\epsilon$ (stripping $c_\Gamma = \frac{i}{(4\pi)^{D/2}} \Gamma(1+\epsilon) (m^2)^{-\epsilon}$):
$$\frac{\mathcal{M}_3^{(1),\text{OS}}}{m^2\, c_\Gamma} = \frac{37}{6\epsilon} + \frac{4 i\pi}{\epsilon} + \frac{193}{9} - \frac{8\pi^2}{3} + \frac{11 i\pi}{3} + O(\epsilon).$$

### 5.2 Exact 4-Class Classification of Which Tadpole Terms Contribute to Gravity
Every tadpole term in the one-loop dyed theory falls into one of four classes with a definite fate after off-shell regularization, renormalization, and $q^2 \to m^2$:

| Class | Origin in Dyed Integrand | Fate in Gauge Theory | Fate in Gravitational Double Copy (after LSZ renorm. & $q^2 \to m^2$) |
| :---: | :--- | :--- | :--- |
| **T1** | Scaleless massless tadpoles ($\Pbas^{\text{A,B}}[1,0,0]$, seagulls, $\alpha_3 D_{3B}$ in $N_4$, Top 8 & 9) | Vanishes identically in dim-reg. | **DOES NOT CONTRIBUTE.** Every term involving $\alpha_3 D_{3B}$ in $N_4^2/(\Delta D_1 D_{3B})$ cancels $D_{3B}$ and integrates to $0$ in dim-reg. |
| **T2** | Reducible massive $H$-tadpole $\frac{\alpha_1}{\Delta}\Pbas^{\text{B}}[0,0,1]$ inside 1PR Topology (4) ($\alpha_1 = -1$) | $-\frac{2}{\Delta} A_0(m^2)$, 100% absorbed into $\delta m_{H,\text{gauge}}^2$; $0$ finite remainder. | **SURVIVES & CONTRIBUTES.** Produces $-6 m^2 A_0(m^2)$ in $\delta m_{H,\text{grav}}^2$ (matching Einstein–dilaton + $H^2(\partial H)^2$ mass shift) **and** a finite $O(\Delta^0)$ shift $(2\alpha_\Delta\alpha_1 + \alpha_1^2)A_0 = -3 A_0$ in $\Sigma_H^{\text{DC}\,\prime}(m^2)$, contributing **$-\frac{3}{2} A_0(m^2)$** to $\mathcal{M}_3^{(1),\text{OS}}$ via the LSZ half-residue. |
| **T3** | Reducible massive $H$-tadpoles & zero-momentum massive bubbles in 1PI Topology (3) ($N_3^2/(D_1 D_2 D_{3B})$) | $-\frac{2}{m^2} A_0(m^2)$ from $B_0(0;0,m^2)$ only (no 1-prop tadpole at gauge level). | **SURVIVES & CONTRIBUTES.** Degree-4 $N_3^2$ generates genuine 1-propagator massive tadpoles + tensor massive bubbles summing to **$(-7 - \frac{4}{D}) A_0(m^2)$** in $\mathcal{M}_3^{(1),\text{OS}}$. |
| **T4** | Genuine cubic massive $H$-tadpole graphs Top (6) ($N_6 = -4 k\cdot q$) and Top (7) ($N_7 = 4 k\cdot p_1$) | Vanishes identically ($C_6 = C_7 = 0$ and odd in $k$). | **DOES NOT CONTRIBUTE TO FLAT-SPACE S-MATRIX.** Top (7) vanishes identically on massless $\phi$ legs ($\int (k\cdot p_1)^2/(k^2-m^2) \propto p_1^2 = 0$). Top (6) gives $\frac{16 m^2 q^2}{D r^2 \Delta} A_0(m^2)$, which is the one-loop **vacuum cosmological-constant / dilaton tadpole** ($\langle T_{\mu\nu}\rangle = \frac{m^2}{D} A_0 \eta_{\mu\nu}$), canceled identically by flat-space vacuum tadpole counterterms $\delta\Lambda\sqrt{-g} + \delta t_\varphi\sqrt{-g}\,\varphi$. *(Crucially, Top (6) still determines $\kappa = 1$ at the integrand level via Jacobi (4–6)!)* |

Combined surviving massive-tadpole contribution to $\mathcal{M}_3^{(1),\text{OS}}$: $(-\frac{3}{2}) + (-7 - \frac{4}{D}) = \mathbf{-\frac{17}{2} - \frac{4}{D}}$ times $A_0(m^2)$.

### 5.3 Independent Cross-Check Against $\mathcal{L}^{\text{grav}}$ and Field-Redefinition Invariance
To prove independently that the double-copy massive-tadpole coefficient $-\frac{17}{2} - \frac{4}{D}$ and mass shift $\frac{2(D+1)}{D-3} m^2 A_0$ are exact physical gravitational results, we determine the tree-level Einstein-frame gravitational Lagrangian $\mathcal{L}^{\text{grav}}$ corresponding to $(\mathcal{L}^{\overline{\text{YMsH}}}_{\operatorname{tr}(\phi^2)})^{\otimes 2}$ through five points (with $\kappa_{\text{gr}} = 4$ matching $N_i^2$):
1. **3-point:** Minimal graviton coupling to $\phi$ and $H$, plus string-frame-induced dilaton mass coupling $-\frac{1}{2} m^2 e^{\frac{4}{\sqrt{D-2}}\varphi} H^2$ (giving $V_{HH\varphi} = -\frac{4 m^2}{\sqrt{D-2}}$, $V_{\phi\phi\varphi} = 0$) and $\sqrt{-g} e^{\frac{4}{\sqrt{D-2}}\varphi} H\phi^2$ (giving $V_{H\phi^2 h}^{\mu\nu} = -2\eta^{\mu\nu}$, $V_{H\phi^2 \varphi} = +\frac{4}{\sqrt{D-2}}$).
2. **4-point trees (verified symbolically in general $D$):**
   - $\mathcal{M}_4(\phi,\phi,\phi,\phi)$: exact pure Einstein gravity (zero $\phi^4$ contact term).
   - $\mathcal{M}_4(H,H,H,H) - \mathcal{M}_4^{\text{Ein+dil}} = s + t + u = p_1^2 + p_2^2 + p_3^2 + p_4^2$ ($= 4 m^2$ on-shell): a 2-derivative contact vertex $H^2(\partial H)^2$.
   - $\mathcal{M}_4(\phi_1,\phi_2,H_3,H_4) - \mathcal{M}_4^{\text{Ein}} = +s$: a 2-derivative contact vertex $(\partial\phi)^2 H^2$.
3. **5-point tree $\mathcal{M}_5(1^\phi, 2^\phi, q^H, 4^H, 5^H)$ (verified to exact `0` across multiple rational kinematics for symbolic $D$):**
   $$\mathcal{M}_5^{\text{DC}} = \mathcal{M}_5^{\text{Ein+dil}} + \sum_{(a,b)}\left(\frac{s_{ab}}{d_1} + \frac{s_{ab}}{d_2}\right) + \frac{4 m^2}{s_{12} - m^2} - 2,$$
   uniquely identifying a 5-point contact vertex $V_{H^3\phi^2} = -2$.

Computing all one-loop Feynman diagrams of $\mathcal{L}^{\text{grav}}$ in the massive-$H$ sector directly in de Donder gauge gives:
- **1PI massive sector:** $2\,\text{Tri}_{\text{Ein}} + \text{Bub}_{\text{Ein+dil}} + 2\,\text{Bub}_{(\partial\phi)^2 H^2} + \frac{1}{2}(-2) A_0 = 8 m^4 C_0^{\text{B}} + 8 m^2 B_0(m^2;0,m^2) + (-9 - \frac{4}{D}) A_0(m^2)$.
- **1PR self-energy:** $\Sigma_H^{\text{Lgrav}}(q^2) = (16 m^4 + 16 m^2 \Delta) B_0(q^2;0,m^2) - 8 m^2 A_0 + \frac{1}{2}(4 m^2 + 2\Delta) A_0 = (16 m^4 + 16 m^2\Delta) B_0(q^2;0,m^2) + (-6 m^2 + \Delta) A_0$, giving
  $$\delta m_{H,\text{Lgrav}}^2 = \frac{2(D+1)}{D-3} m^2 A_0(m^2) = \delta m_{H,\text{DC}}^2, \qquad \Sigma_H^{\text{Lgrav}\,\prime}(m^2) = 8 m^2 B_0(m^2;0,m^2) + A_0(m^2).$$
- **LSZ renormalized on-shell sum:**
  $$\mathcal{M}_{3,\text{1PI}}^{\text{Lgrav}} + \frac{1}{2}\Sigma_H^{\text{Lgrav}\,\prime}(m^2) = 8 m^4 C_0^{\text{B}} + 12 m^2 B_0(m^2;0,m^2) - \left(\frac{17}{2} + \frac{4}{D}\right) A_0(m^2) = \mathcal{M}_{3,\text{massive}}^{(1),\text{OS, DC}}!$$

The exact off-shell differences $\mathcal{M}_{\text{1PI}}^{\text{DC}} - \mathcal{M}_{\text{1PI}}^{\text{Lgrav}} = +2 A_0$ and $\Sigma_H^{\text{DC}\,\prime} - \Sigma_H^{\text{Lgrav}\,\prime} = -4 A_0$ are precisely generated by the nonlinear field redefinition $H \to H + c\, H^3$ with $c = \frac{2}{3}$ (which shifts $\delta\mathcal{M}_{\text{1PI}} = +3 c A_0 = +2 A_0$ and $\delta\Sigma_H'(m^2) = -6 c A_0 = -4 A_0$, leaving the physical LSZ amplitude $\mathcal{M}_{\text{1PI}} + \frac{1}{2}\Sigma_H'$ strictly invariant while exposing why naive pole subtraction fails).

---

## 6. Unitarity Cuts, Optical Theorem, Physical Pole Residues, and Weinberg IR Check

1. **Gravity Cut (a) (massless $\phi\phi$ cut, valid off-shell for all $s_{12}$):**
   $$\left.\frac{1}{2}\left(\frac{N_1(1,2)^2}{t} + \frac{N_1(2,1)^2}{u} + \frac{N_2^2}{s_{12}}\right)\right|_{\ell^2 = (\ell+q)^2 = 0} = \frac{1}{2} \mathcal{M}_3^{\text{tree}}(q^H, -\ell_1^\phi, -\ell_2^\phi)\, \mathcal{M}_4^{\text{tree}}(1^\phi, 2^\phi, \ell_2^\phi, \ell_1^\phi),$$
   with $\mathcal{M}_4^{\text{tree}} = -4(\frac{tu}{s_{12}} + \frac{s_{12} u}{t} + \frac{s_{12} t}{u})$.
2. **Gravity Cut (b) (massless $\phi$ + massive $H$ cut):**
   $$\left.\frac{N_3^2}{\ell^2}\right|_{(\ell+p_1)^2=0,\, (\ell+q)^2=m^2,\, \Delta=0} = \frac{(2\ell\cdot p_1 + 2 m^2)^2}{-2\ell\cdot p_1} = \mathcal{M}_4^{\text{tree}}(q^H, 1^\phi, -\ell_1^\phi, -\ell_2^H)\, \mathcal{M}_3^{\text{tree}}(2^\phi, \ell_1^\phi, \ell_2^H).$$
3. **Gravity Cut (c) (massless graviton + dilaton + $B$-field + massive $H$ cut):**
   At the 1PR pole residue $\Delta \to 0$, all four legs of $\mathcal{M}_4$ and all three legs of $\mathcal{M}_3$ are strictly on-shell, so $\ell\cdot(2q-\ell) = 0$ and the exact $D$-dimensional physical state sum $P_{\mu\rho} P_{\nu\sigma} = P_{\text{grav}} + P_{\text{dil}} + P_B$ collapses to $\eta_{\mu\rho}\eta_{\nu\sigma}$, yielding residue $16 m^4 / \Delta$ (matching $N_4^2/\Delta$) and exact $t,u$-channel pole residues $(2\ell\cdot p_1 + 2 m^2)^2/(2\ell\cdot p_1)$ (matching $N_3^2/D_2$).
4. **Optical Theorem at $q^2 = m^2$:**
   At $q^2 = m^2$, Cut (a) is the sole open physical two-body threshold. Integrating $\frac{1}{2}\mathcal{M}_4^{\text{tree}}(1^\phi, 2^\phi, \ell_2^\phi, \ell_1^\phi)$ over the exact $D = 4 - 2\epsilon$ two-body phase space gives
   $$\operatorname{Im}\!\left[\frac{\mathcal{M}_3^{(1),\text{OS}}}{m^2\, c_\Gamma}\right] = \frac{4\pi}{\epsilon} + \frac{11\pi}{3},$$
   matching the integrated imaginary part of $\mathcal{M}_3^{(1),\text{OS}}$ identically.
5. **Physical 1PR Pole Residues ($q^2 \to m^2$):**
   - Gauge theory: $\lim_{\Delta\to 0} \Delta\, \amp_3^{(1)}/\tilde{C} = \frac{2(D-1)}{D-3} A_0(m^2) = \delta m_{H,\text{gauge}}^2 / \tilde{C}$.
   - Gravity: $\lim_{\Delta\to 0} \Delta\, \mathcal{M}_3^{(1)} = \frac{2(D+1)}{D-3} m^2 A_0(m^2) = \delta m_{H,\text{grav}}^2$, matching $\Sigma_H^{\text{Lgrav}}(m^2)$ identically for all $D$.
6. **Weinberg Gravitational IR Theorem ($D = 4 - 2\epsilon$):**
   The $1/\epsilon^2$ collinear double poles cancel identically between the massless and massive triangles ($+4/\epsilon^2$ from $4 m^4 C_0^{\text{A}}$ and $-4/\epsilon^2$ from $8 m^4 C_0^{\text{B}}$), confirming the absence of collinear divergences in gravity. The triangle soft-graviton $1/\epsilon$ pole is purely imaginary, $+4 i\pi m^2/\epsilon$, matching Weinberg's universal soft Coulomb phase (with vanishing real triangle soft-log because $|2 p_i\cdot p_j|/m^2 = 1$ for all pairs $(1,2), (1,q), (2,q)$).

---

## References (Directly Opened and Verified)

- X. Li, G. Yang, and G. Zhu, *Dyeing form factors as amplitudes*, `https://arxiv.org/abs/2606.27022` (especially Sections 2–3 and Appendix A).
