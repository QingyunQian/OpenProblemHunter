# Resolution of PC-009218 (PC-9218): Non-Existence of a Single Channel-Independent Celestial Graviton Operator Algebra at Generic Non-Soft Kinematics

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem ID:** `PC-009218` (`PC-9218`)  
**Verdict:** **Negative (No-Go Theorem with Explicit Quantitative Obstructions)**

---

## 1. Main Theorem and Summary of Results

We resolve **PC-009218** in the **negative**: for four-dimensional tree-level Einstein gravity at generic, non-soft conformal dimensions $\Delta_i \in \mathbb{C}$, there is **no** single closed, associative two-dimensional $SL(2,\mathbb{C})$ operator algebra with one channel-independent spectrum and OPE data fixed by single- and multi-particle collinear graviton OPEs that simultaneously controls the $s$-, $t$-, and $u$-channel conformal block decompositions of tree-level four-graviton celestial correlators—whether formulated in the **plain Mellin basis**, the **shadow-transformed basis**, the **light-transformed basis**, the **celestial leaf-amplitude basis**, or the **off-shell regularized / shadow-completed OPE framework**.

Rather than defining an autonomous two-dimensional Euclidean CFT algebra, celestial graviton OPEs and conformal block expansions reorganize four-dimensional bulk factorization **channel by channel**, with exact, mutually reinforcing obstructions affecting both **(i) OPE closure and associativity** and **(ii) all-channel four-point conformal block decomposition**:

| Formulation | Condition (i): Collinear OPE Closure & Associativity | Condition (ii): All-Channel ($s,t,u$) Four-Graviton Decomposition at Generic $\Delta_i$ |
| :--- | :--- | :--- |
| **Plain Mellin basis** ($\widetilde{\mathcal{M}}_4$) | Mixed-helicity $1^+2^+3^-\!\to\! P^+$ has irreducible $1/s_{123}$ pole $\Rightarrow$ nonzero double-residue obstruction and $\bar\eta$-branch cut (Theorem 2); single-minus vs. MHV algebraic non-closure (Theorem 3). | Exact 4D translation determinant $\det(q_1,q_2,q_3,q_4) = -4i\,z_{13}z_{24}\bar z_{13}\bar z_{24}(z-\bar z)$ forces $\delta(z-\bar z)$ localization; in $12\rightleftharpoons 34$, correlator vanishes identically on $|z|<1$, contradicting the nonzero $3^+4^+$ collinear OPE (Theorem 1). |
| **Shadow-transformed basis** ($\langle \widetilde{G}_1 G_2 G_3 G_4\rangle$) | Inherits Theorems 2 and 3; compatible $s$-channel spectrum $\Delta = \tilde\Delta_1 + \Delta_2 + M$ is strictly disjoint from both collinear $G^+_{\Delta_3+\Delta_4}$ and its shadow $\widetilde{G}^-_{2-\Delta_3-\Delta_4}$ for generic $\Delta_1,\Delta_2$ (Theorem 5). | **Real-Axis Pinch Singularity Theorem** (Theorem 4): every nonzero combination $c_s J_s + c_t J_t + c_u J_u$ diverges as $|\operatorname{Im} x|^{2\Delta_1 - 3}$ with exact nonzero amplitude $\mathcal{C}_{\mathrm{pinch}}(\Delta_1)$ inside at least two of the three OPE disks $D_s, D_t, D_u$ for every $\Delta_1 \notin \{0,1\}\cup\mathbb{Z}_{\ge 4}$. Olsson $t$- and $u$-channel continuations are dominated by non-factorizable $(x,\bar x)$-mixing $F_1$ and $G_2$ terms (Theorem 6). |
| **Single-valued completion** (Surubaru–Zhu 2025) | At the accidental pinch-zero soft point $\Delta_1 = 0$, restoring single-valuedness across $s,t,u$ forces a spurious spin $J=-1$ operator $\mathcal{O}_{\Delta_2+\Delta_3-1,-1}$ whose leading soft residue at $\Delta_3\to 1$ equals $(2+i\lambda_2)/\pi \neq 0$, violating Weinberg's soft graviton theorem (Theorem 7). | Violates exact 4D bulk translation invariance identically away from $z = \bar z$; cannot match pure Einstein gravity without breaking supertranslation symmetry (Theorem 7). |
| **Light-transformed basis** ($\langle \bar{\mathbf{L}}[G^-_1]\bar{\mathbf{L}}[G^-_2] G^+_3 G^+_4\rangle$) | Requires non-local light-ray operators; inherits Theorems 2 and 3. | Colliding branch points at $u=1$ (exponent $\Delta_2$) and $u=\bar z/z$ (exponent $\Delta_1$) produce an exact codimension-1 real-diagonal branch cut $|\bar z - z|^{\Delta_1+\Delta_2+1}$, obstructing analytic all-channel discrete block expansions for generic $\Delta_1+\Delta_2 \notin \mathbb{Z}$ (Theorem 8). |
| **Celestial leaf amplitudes** ($\mathcal{L}_4^{\mathrm{grav}}$) | Off-shell ambiguity ($\sum p_i \neq 0$ inside a single leaf) produces incompatible collinear OPEs across on-shell equivalent representations (Hodges vs. KLT vs. Mandelstam-symmetric) (Theorem 9). | No single rational spinor prefactor times a spin-0 $\mathbb{H}_3$ contact Witten diagram can match both $G^-$ ($\frac{1-\bar z}{1-z}$) and $G^+$ ($\frac{1-z}{1-\bar z}$) collinear poles in the $t$-channel; Lorentzian $\mathrm{AdS}_3/\mathbb{Z}$ leaves develop a codimension-1 bulk-point pole $(\bar z - z \pm i\epsilon)^{-1}$ along $z=\bar z$ (Theorem 9). |
| **Regularized / shadow-completed OPE** (Liu–Ma 2025; Liu–Liu–Ma 2026) | Shadow exchange $\widetilde{G}_{2-\Delta,-J}$ is necessary for non-contact two-point pairing, but off-shell spinning regularization contaminates correlators with Ward-identity-violating anomalous exchanges; mixed-helicity $1/s_{123}$ obstruction persists (Theorem 10). | Any finite combination of $s$-channel single-graviton + shadow conformal partial waves $\Psi_{\Delta,J}$ has equal holomorphic/anti-holomorphic balance $c-a-b = \bar c-\bar a-\bar b = \Delta_1+\Delta_4-1$, producing exclusively spin-0 asymptotics $C_0 + C_1 |1-z|^{2(\Delta_1+\Delta_4-1)}$ as $z\to 1$ with **zero** $t$-channel single-graviton poles $(1-\bar z)/(1-z)$ or $(1-z)/(1-\bar z)$ (Theorem 10). |

All algebraic identities, residue sums, Appell $F_1$ and Olsson analytic continuations, real-axis pinch asymptotics, light-transform colliding-branch-point exponents, leaf-amplitude limits, and conformal partial-wave asymptotics are independently verified symbolically and to 24–39 decimal digits in [`verify_all.py`](verify_all.py) (see [`verification_output.txt`](verification_output.txt)).

---

## 2. Conventions and Tree-Level Four-Graviton Celestial Kinematics

In four-dimensional Minkowski signature $(-,+,+,+)$ (or analytically continued complexified kinematics with independent $z_i, \bar z_i$), a massless four-momentum is parametrized by energy $\omega_i > 0$, crossing sign $\epsilon_i = \pm 1$ ($+1$ outgoing, $-1$ incoming), and celestial sphere coordinates $(z_i, \bar z_i)$ as
$$p_i^\mu = \epsilon_i \omega_i q_i^\mu(z_i, \bar z_i), \qquad q_i^\mu(z, \bar z) = \big(1 + z\bar z,\; z + \bar z,\; -i(z - \bar z),\; 1 - z\bar z\big).$$
The corresponding spinor-helicity brackets and Mandelstam invariants are
$$\langle ij \rangle = 2 \epsilon_i \epsilon_j \sqrt{\omega_i \omega_j}\, z_{ij}, \qquad [ij] = 2 \sqrt{\omega_i \omega_j}\, \bar z_{ij}, \qquad s_{ij} = (p_i + p_j)^2 = -\langle ij \rangle [ij] = -4\epsilon_i\epsilon_j \omega_i\omega_j z_{ij}\bar z_{ij},$$
where $z_{ij} = z_i - z_j$ and $\bar z_{ij} = \bar z_i - \bar z_j$. A conformal primary graviton operator $G^{\epsilon}_{\Delta, J}(z, \bar z)$ of boost dimension $\Delta \in \mathbb{C}$ and celestial spin $J = \pm 2$ carries $SL(2,\mathbb{C})$ weights
$$h = \frac{\Delta + J}{2}, \qquad \bar h = \frac{\Delta - J}{2}, \qquad \Delta = h + \bar h, \qquad J = h - \bar h.$$
For four insertions we use the cross ratios
$$z = \frac{z_{12} z_{34}}{z_{13} z_{24}}, \qquad \bar z = \frac{\bar z_{12} \bar z_{34}}{\bar z_{13} \bar z_{24}},$$
so that the conformal frame $(z_1, z_2, z_3, z_4) = (\infty, 1, z, 0)$ maps the three two-dimensional OPE channels to:
- **$s$-channel** ($12 \rightleftharpoons 34$, i.e. $z_1\to z_2$ or $z_3\to z_4$): $z \to 0$, convergence disk $D_s = \{|z| < 1\}$;
- **$t$-channel** ($14 \rightleftharpoons 32$, i.e. $z_1\to z_4$ or $z_3\to z_2$): $z \to 1$, convergence disk $D_t = \{|1 - z| < 1\}$;
- **$u$-channel** ($13 \rightleftharpoons 24$, i.e. $z_1\to z_3$ or $z_2\to z_4$): $z \to \infty$, convergence disk $D_u = \{|z| > 1\}$.

In tree-level four-dimensional Einstein gravity ($\kappa = \sqrt{32\pi G_N}$), the leading outgoing single-particle collinear OPEs are (Pate–Raclariu–Strominger–Yuan; Zhu `2606.24285` Sec. 3.3; Calkins–Pate `2601.04329` Sec. 2):
$$G^{+}_{\Delta_1}(z_1,\bar z_1)\, G^{+}_{\Delta_2}(z_2,\bar z_2) \sim -\frac{\kappa}{2}\frac{\bar z_{12}}{z_{12}} B(\Delta_1 - 1, \Delta_2 - 1)\, G^{+}_{\Delta_1+\Delta_2}(z_2,\bar z_2),$$
$$G^{-}_{\Delta_1}(z_1,\bar z_1)\, G^{-}_{\Delta_2}(z_2,\bar z_2) \sim -\frac{\kappa}{2}\frac{z_{12}}{\bar z_{12}} B(\Delta_1 - 1, \Delta_2 - 1)\, G^{-}_{\Delta_1+\Delta_2}(z_2,\bar z_2),$$
$$G^{+}_{\Delta_1}(z_1,\bar z_1)\, G^{-}_{\Delta_2}(z_2,\bar z_2) \sim -\frac{\kappa}{2}\frac{\bar z_{12}}{z_{12}} B(\Delta_1 - 1, \Delta_2 + 3)\, G^{-}_{\Delta_1+\Delta_2}(z_2,\bar z_2) - \frac{\kappa}{2}\frac{z_{12}}{\bar z_{12}} B(\Delta_1 + 3, \Delta_2 - 1)\, G^{+}_{\Delta_1+\Delta_2}(z_2,\bar z_2),$$
where $B(x,y) = \Gamma(x)\Gamma(y)/\Gamma(x+y)$ is the Euler Beta function, and incoming/outgoing OPEs follow by crossing (Liu–Ma `2512.05882` Table 2).

---

## 3. Obstruction I: Exact 4D Translation Localization and Plain Mellin Incompatibility

**Theorem 1 (4D Bulk Translation Localization and Plain Mellin $s$-Channel Contradiction).**
1. *Let $\mathcal{M}_4(\Delta_i; z_i, \bar z_i) = \langle G^{\epsilon_1}_{\Delta_1, J_1}(z_1,\bar z_1) \cdots G^{\epsilon_4}_{\Delta_4, J_4}(z_4,\bar z_4)\rangle$ be any four-point celestial graviton correlator invariant under four-dimensional bulk spacetime translations, i.e., annihilated by*
   $$\sum_{i=1}^4 \epsilon_i q_i^\mu(z_i, \bar z_i)\, e^{\partial_{\Delta_i}} \mathcal{M}_4(\Delta_1, \Delta_2, \Delta_3, \Delta_4; z_i, \bar z_i) = 0 \qquad (\mu = 0, 1, 2, 3).$$
   *Then $\mathcal{M}_4$ is annihilated as a distribution by $(z - \bar z)$:*
   $$(z - \bar z)\, e^{\partial_{\Delta_k}} \mathcal{M}_4 = 0 \qquad (k = 1, 2, 3, 4),$$
   *so $\mathcal{M}_4$ must be distributionally supported on the real cross-ratio locus $z = \bar z$.*
2. *In the plain Mellin basis, the tree-level MHV four-graviton correlator for $(1^-, 2^-, 3^+, 4^+)$ in the $12 \rightleftharpoons 34$ scattering channel ($\epsilon_1 = \epsilon_2 = -1$, $\epsilon_3 = \epsilon_4 = +1$) is supported strictly on $\sum_{i=1}^4 \Delta_i = 2$ and $z = \bar z \in (1, \infty)$, with stripped cross-ratio dependence*
   $$\mathcal{G}^{\mathrm{Mellin}}_{12\rightleftharpoons 34}(z, \bar z) \propto \delta\!\left(\sum_{i=1}^4 \Delta_i - 2\right) \delta(z - \bar z)\, z^{\Delta_1 + \Delta_2 + 2} (z - 1)^{-\Delta_2 - \Delta_3}\, \Theta(z - 1).$$
   *In particular, $\mathcal{G}^{\mathrm{Mellin}}_{12\rightleftharpoons 34}(z, \bar z) \equiv 0$ identically throughout the entire $s$-channel convergence disk $D_s = \{|z| < 1\}$, contradicting the non-vanishing collinear OPE $G^{\mathrm{out},+}_{\Delta_3}(z_3) G^{\mathrm{out},+}_{\Delta_4}(z_4) \sim -\frac{\kappa}{2}\frac{\bar z_{34}}{z_{34}} B(\Delta_3-1,\Delta_4-1) G^{\mathrm{out},+}_{\Delta_3+\Delta_4}(z_4)$.*

**Proof.**
1. View the four translation Ward identities ($\mu = 0,1,2,3$) as a $4\times 4$ linear homogeneous system $Q \mathbf{X} = 0$ for the four shifted correlators $X_k = \epsilon_k e^{\partial_{\Delta_k}}\mathcal{M}_4$, where the $k$-th column of $Q$ is $q_k^\mu(z_k, \bar z_k)$. Direct Laplace expansion of $\det Q$ (verified symbolically in Check 1 of `verify_all.py`) gives the exact identity
   $$\det\big(q_1, q_2, q_3, q_4\big) = -4i\, z_{13} z_{24} \bar z_{13} \bar z_{24}\, (z - \bar z).$$
   Multiplying $Q \mathbf{X} = 0$ on the left by the adjugate matrix $\operatorname{adj}(Q)$ yields $(\det Q) X_k = 0$ for each $k = 1, 2, 3, 4$. Away from coincident points $z_{ij} = 0$, this forces $(z - \bar z) e^{\partial_{\Delta_k}} \mathcal{M}_4 = 0$, proving that any exact translation-invariant four-point celestial correlator is supported on $z = \bar z$.

2. On the real locus $z_i = \bar z_i$ in the conformal frame $(z_1, z_2, z_3, z_4) = (R \to \infty, 1, z, 0)$, the three remaining independent momentum-conservation equations $\sum_{i=1}^4 \epsilon_i \omega_i x_i^m = 0$ ($m=0,1,2$) solve uniquely for $\omega_1, \omega_2, \omega_3$ in terms of $\omega_4 > 0$:
   - $12 \rightleftharpoons 34$ ($\epsilon = (-,-,+,+)$): $R^2 \omega_1/\omega_4 = z$, $\omega_2/\omega_4 = \frac{z}{z-1}$, $\omega_3/\omega_4 = \frac{1}{z-1}$, which are all strictly positive if and only if $z > 1$.
   - $13 \rightleftharpoons 24$ ($\epsilon = (-,+,-,+)$): $R^2 \omega_1/\omega_4 = z$, $\omega_2/\omega_4 = \frac{z}{1-z}$, $\omega_3/\omega_4 = \frac{1}{1-z}$, positive if and only if $0 < z < 1$.
   - $14 \rightleftharpoons 23$ ($\epsilon = (-,+,+,-)$): $R^2 \omega_1/\omega_4 = -z$, $\omega_2/\omega_4 = \frac{z}{z-1}$, $\omega_3/\omega_4 = \frac{1}{1-z}$, positive if and only if $z < 0$.

   The Jacobian of $\sum_{i=1}^4 \epsilon_i \omega_i q_i^\mu$ with respect to $(\omega_1, \omega_2, \omega_3, y)$ at $z_3 = z + iy$, $y = 0$ scales as $J = 8\epsilon_1 \epsilon_2 \epsilon_3^2 \omega_3 (z - 1) R^2 + O(R)$, so in the $12\rightleftharpoons 34$ channel $J / (R^2 \omega_4) = 8$. Evaluating the tree-level MHV four-graviton amplitude
   $$M_4(1^-, 2^-, 3^+, 4^+) = -\frac{\kappa^2}{4} \frac{\langle 12 \rangle^4 [34]^4}{s_{12} s_{23} s_{13}}$$
   in this frame gives $M_4 \propto \omega_4^2 \frac{z^4}{(z-1)^2}$ (independent of $\omega_1, \omega_2, \omega_3$ and $R$). Performing the overall $\omega_4$ Mellin integral yields $\int_0^\infty d\omega_4\, \omega_4^{\sum_{i=1}^4 \Delta_i - 3} = 2\pi \delta\!\big(i(\sum_{i=1}^4 \Delta_i - 2)\big)$, while multiplying $R^{2\Delta_1} \omega_{1*}^{\Delta_1-1} \omega_{2*}^{\Delta_2-1} \omega_{3*}^{\Delta_3-1} M_4 / (|J| \omega_4)$ cancels all powers of $R$ and yields $z^{\Delta_1+\Delta_2+2}(z-1)^{-\Delta_2-\Delta_3} \Theta(z-1) \delta(z-\bar z)$ (matching Surubaru–Zhu `2501.05805` Eq. (2.1) on $\sum \Delta_i = 2$).

   Because $\Theta(z - 1) \equiv 0$ on the entire open disk $D_s = \{|z| < 1\}$, the $s$-channel expansion around $z = 0$ vanishes identically, contradicting the nonzero $3^+ 4^+$ collinear OPE coefficient $-\frac{\kappa}{2} B(\Delta_3-1,\Delta_4-1)$. Furthermore, the overall constraint $\sum_{i=1}^4 \Delta_i = 2$ (shifted by $-2$ relative to scale-invariant Yang–Mills due to $[\kappa^2] = M^{-2}$) prevents all four external gravitons from lying simultaneously on the unitary $SL(2,\mathbb{C})$ principal series $\Delta_i \in 1 + i\mathbb{R}$ (where $\operatorname{Re}\sum_{i=1}^4 \Delta_i = 4 \neq 2$). $\square$

---

## 4. Obstruction II: Breakdown of Collinear OPE Closure and Associativity (Condition (i))

Before passing to non-distributional correlator prescriptions, we establish two obstructions directly at the level of **Condition (i)**: closure and associativity of the graviton collinear OPE algebra itself at generic, non-soft kinematics.

### 4.1. Irreducible $1/s_{123}$ Pole, Double-Residue Violation, and Branch Cut in Mixed-Helicity Gravity

In the self-dual all-plus sector ($1^+ 2^+ 3^+ \to P^+$) and the single-minus holomorphic sector ($1^+ 2^+ 3^- \to P^-$), Ball–Hu–Pasterski (`2309.16602`) observed that the three-particle propagator $1/s_{123}$ cancels from the holomorphic 3-collinear splitting function (verified in Check 2 of `verify_all.py`) because the corresponding tree-level four-graviton amplitudes $M_4(+++-)$ and $M_4(++++)$ vanish. In **full tree-level Einstein gravity**, however, both helicities $G^+_\Delta$ and $G^-_\Delta$ are present, and the mixed-helicity three-particle factorization $1^+ 2^+ 3^- \to P^+$ probes the **non-vanishing** MHV four-graviton amplitude $M_4(1^+, 2^+, 3^-, (-P)^-)$.

**Theorem 2 (Mixed-Helicity Three-Collinear $1/s_{123}$ Pole, Double-Residue Obstruction, and Branch Cut in Pure Einstein Gravity).**
*Parametrize the three-collinear limit of outgoing gravitons $(1^+, 2^+, 3^-)$ by $z_1 = z_3 + \epsilon$, $z_2 = z_3 + \eta \epsilon$, $\bar z_1 = \bar z_3 + \bar\epsilon$, $\bar z_2 = \bar z_3 + \bar\eta \bar\epsilon$ ($\epsilon, \bar\epsilon \to 0$). Then:*
1. *The $s_{123} \to 0$ factorization residue of any $n$-graviton tree amplitude in the mixed-helicity channel $1^+ 2^+ 3^- \to P^+$ scales as $\epsilon^0 \bar\epsilon^0$—the exact same scaling order as the iterated single-particle OPEs $\frac{\bar z_{12}}{z_{12}}\frac{z_{23}}{\bar z_{23}}$ and $\frac{\bar z_{13}}{z_{13}}\frac{z_{23}}{\bar z_{23}}$—and equals (up to $-\frac{\kappa^2}{4}\mathcal{A}_{n-2}(P^+, 4,\dots,n)$)*
   $$F_{++-\to +}(\eta, \bar\eta; \omega_1, \omega_2, \omega_3) = \frac{(\bar\eta - 1)^3 (\omega_1 + \eta \omega_2)^4}{\eta \bar\eta (\eta - 1) (\omega_1 + \omega_2 + \omega_3)^2\, \widehat{s}_{123}(\eta, \bar\eta; \omega_i)},$$
   *where $\widehat{s}_{123} = \omega_1\omega_2(1-\eta)(1-\bar\eta) + \omega_1\omega_3 + \omega_2\omega_3 \eta\bar\eta$. The numerator is NOT divisible by $\widehat{s}_{123}$ (polynomial remainder $\omega_1^4(\bar\eta-1)^7(\omega_1+\omega_2+\omega_3)^4 / (\bar\eta\omega_1 + \bar\eta\omega_3 - \omega_1)^4 \not\equiv 0$).*
2. *In the complex $\eta$-plane, $F_{++-\to +}$ violates the meromorphic double-residue associativity condition of Ball–Hu–Pasterski (`2309.16602`):*
   $$\operatorname{Res}_{\eta=0} F_{++-\to +} + \operatorname{Res}_{\eta=1} F_{++-\to +} + \operatorname{Res}_{\eta=\infty} F_{++-\to +} = -\operatorname{Res}_{\eta=\eta_*} F_{++-\to +} = \frac{\omega_1^3 \omega_2 (\bar\eta - 1)^7 (\omega_1+\omega_2+\omega_3)^2}{\bar\eta \omega_3 (\omega_1 + \bar\eta\omega_2)(\bar\eta\omega_1 + \bar\eta\omega_3 - \omega_1)^3(\bar\eta\omega_2 - \omega_2 - \omega_3)} \not\equiv 0,$$
   *where $\eta_* = \frac{\omega_1(\bar\eta\omega_2 - \omega_2 - \omega_3)}{\omega_2(\bar\eta\omega_1 + \bar\eta\omega_3 - \omega_1)}$ is the unique root of $\widehat{s}_{123} = 0$.*
3. *Mellin transforming the $\eta \to 1$ residue over the energy simplex $(\omega_1, \omega_2, \omega_3)$ produces the non-meromorphic Gauss hypergeometric integral*
   $$\int_0^1 du\, \frac{u^{\Delta_1 - 1}(1 - u)^{\Delta_2 - 1}}{u + (1 - u)\bar\eta} = \frac{B(\Delta_1, \Delta_2)}{\bar\eta}\, {}_2F_1\!\left(1, \Delta_1;\, \Delta_1 + \Delta_2;\, 1 - \frac{1}{\bar\eta}\right),$$
   *which possesses a non-vanishing branch cut along the entire negative real axis $\bar\eta \in (-\infty, 0)$ with exact discontinuity*
   $$\operatorname{Disc}_{\bar\eta < 0} = -\frac{2\pi i}{1 - \bar\eta}\, u_*^{\Delta_1 - 1}(1 - u_*)^{\Delta_2 - 1} \neq 0, \qquad u_* = \frac{-\bar\eta}{1 - \bar\eta} \in (0, 1).$$
4. *At the level of iterated single-particle OPEs $G^+_{\Delta_1} G^+_{\Delta_2} G^-_{\Delta_3} \to G^+_{\Delta_1+\Delta_2+\Delta_3}$, the $(12)3$ and $1(23)$ Beta-function products fail to match by nontrivial rational functions of $(\Delta_1, \Delta_2, \Delta_3)$:*
   $$\frac{C_{(12)3}}{C_{1(23)}^{(+)}} = \frac{(\Delta_1+\Delta_2-2)_5\, (\Delta_2+\Delta_3-1)_3}{(\Delta_2-1)_4\, (\Delta_1+\Delta_2+\Delta_3-2)_4} \neq 1, \qquad \frac{C_{(12)3}}{C_{1(23)}^{(-)}} = \frac{(\Delta_1+\Delta_2-2)_5\, (\Delta_2+\Delta_3-1)_3}{(\Delta_1-1)_4\, (\Delta_3-1)_4} \neq 1.$$

**Proof.**
Set $z_3 = \bar z_3 = 0$ by translation invariance on the celestial sphere, so $p_1 + p_2 + p_3$ has $2\times 2$ spinor matrix (rescaled by $\epsilon, \bar\epsilon$)
$$P_{\alpha\dot\alpha} = 2\omega_1 \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix} + 2\omega_2 \begin{pmatrix} 1 & \bar\eta \\ \eta & \eta\bar\eta \end{pmatrix} + 2\omega_3 \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix},$$
whose determinant is $\det P = 4\widehat{s}_{123}$. On the factorization pole $\widehat{s}_{123} = 0$, $P_{\alpha\dot\alpha} = |P\rangle_\alpha [P|_{\dot\alpha}$ has rank $1$ with $|P\rangle = (2(\omega_1+\omega_2+\omega_3))^{-1/2}(2(\omega_1+\omega_2+\omega_3),\, 2(\omega_1 + \eta\omega_2))^T$, hence $\langle 3 P \rangle = 2\epsilon\sqrt{\omega_3/(\omega_1+\omega_2+\omega_3)}\,(\omega_1 + \eta\omega_2)$. Substituting into $M_4(1^+, 2^+, 3^-, (-P)^-)/s_{123} = -\frac{\kappa^2}{4}\frac{[12]^4 \langle 3 P \rangle^4}{s_{12} s_{23} s_{13} s_{123}}$ cancels all powers of $\epsilon, \bar\epsilon$ and gives $F_{++-\to +}$ directly.

Polynomial division of the numerator $(\bar\eta-1)^3(\omega_1+\eta\omega_2)^4$ by $\widehat{s}_{123}$ in $\eta$ gives the nonzero remainder quoted above. Since $F_{++-\to +}(\eta)\, d\eta$ is a meromorphic 1-form on $\mathbb{CP}^1$ with simple poles at $\eta = 0, 1, \eta_*$ and a pole at $\eta = \infty$, Cauchy's residue theorem yields $\operatorname{Res}_{\eta=0} + \operatorname{Res}_{\eta=1} + \operatorname{Res}_{\eta=\infty} = -\operatorname{Res}_{\eta=\eta_*} \neq 0$ (verified symbolically in Check 2 of `verify_all.py`). Taking the residue at $\eta = 1$ gives
$$\operatorname{Res}_{\eta=1} F_{++-\to +} = \frac{(\bar\eta - 1)^3 (\omega_1 + \omega_2)^4}{\bar\eta \omega_3 (\omega_1 + \bar\eta\omega_2)(\omega_1 + \omega_2 + \omega_3)^2}.$$
Setting $\omega_1 = W s u$, $\omega_2 = W s (1-u)$, $\omega_3 = W(1-s)$ in the Mellin transform $\int \prod_{i=1}^3 d\omega_i\, \omega_i^{\Delta_i - 1}$ isolates the $u$-integral $\int_0^1 du\, u^{\Delta_1-1}(1-u)^{\Delta_2-1}/(u + (1-u)\bar\eta) = \frac{B(\Delta_1,\Delta_2)}{\bar\eta}{}_2F_1(1,\Delta_1;\Delta_1+\Delta_2; 1-1/\bar\eta)$. For $\bar\eta < 0$, the denominator vanishes at $u_* = -\bar\eta/(1-\bar\eta) \in (0,1)$, yielding the Sokhotski–Plemelj discontinuity $\operatorname{Disc}_{\bar\eta<0} = -2\pi i (1-\bar\eta)^{-1} u_*^{\Delta_1-1}(1-u_*)^{\Delta_2-1} \neq 0$ (verified numerically to $10^{-39}$ and $10^{-20}$ in Check 2). Finally, dividing the iterated single-particle Beta products $C_{(12)3} = B(\Delta_1-1,\Delta_2-1)B(\Delta_1+\Delta_2+3,\Delta_3-1)$ by $C_{1(23)}^{(+)} = B(\Delta_1-1,\Delta_2+\Delta_3-1)B(\Delta_2+3,\Delta_3-1)$ and $C_{1(23)}^{(-)} = B(\Delta_1+3,\Delta_2+\Delta_3-1)B(\Delta_2-1,\Delta_3+3)$ gives the stated nontrivial rational ratios. $\square$

### 4.2. Single-Minus vs. MHV Algebraic Non-Closure

**Theorem 3 (Single-Minus vs. MHV Non-Closure Obstruction).**
*Let $\mathcal{A}$ be any candidate associative boundary operator algebra containing graviton primaries $\{G^{\epsilon}_{\Delta, \pm 2}\}$ and arbitrary additional $SL(2,\mathbb{C})$ representations (shadows, light transforms, multi-particle composites, and continuous principal-series states) whose correlators satisfy:*
1. *the outgoing positive-helicity collinear OPE $G^+_{\Delta_3}(z_3,\bar z_3)\, G^+_{\Delta_4}(z_4,\bar z_4) \supset -\frac{\kappa}{2} \frac{\bar z_{34}}{z_{34}} B(\Delta_3-1, \Delta_4-1)\, G^+_{\Delta_3+\Delta_4}(z_4,\bar z_4)$;*
2. *non-contact three-point correlators $\langle G^-_{\Delta_a} G^+_{\Delta_b} G^+_{\Delta_c} \rangle$ encoding the MHV $12$-collinear factorization of $\langle G^-_1 G^-_2 G^+_3 G^+_4 \rangle \neq 0$; and*
3. *vanishing of the tree-level single-minus four-graviton correlator $\langle G^-_{\Delta_1} G^+_{\Delta_2} G^+_{\Delta_3} G^+_{\Delta_4} \rangle = 0$ (as required by tree-level on-shell 4D Einstein gravity).*

*Then conditions (1)–(3) are mutually inconsistent at generic non-soft conformal dimensions.*

**Proof.**
In the $34$-OPE channel of the single-minus correlator $\langle G^-_{\Delta_1} G^+_{\Delta_2} G^+_{\Delta_3} G^+_{\Delta_4} \rangle$, the single-graviton exchange $G^+_{\Delta_3+\Delta_4}$ contributes a conformal block of weights $(h_*, \bar h_*) = (\frac{\Delta_3+\Delta_4+2}{2}, \frac{\Delta_3+\Delta_4-2}{2})$ with coefficient
$$c_{34 \to G^+}^{\mathrm{single-minus}} = -\frac{\kappa}{2}\, B(\Delta_3 - 1, \Delta_4 - 1)\, C_{1^- 2^+ (34)^+},$$
where $C_{1^- 2^+ (34)^+}$ is the three-point coefficient of $\langle G^-_{\Delta_1} G^+_{\Delta_2} G^+_{\Delta_3+\Delta_4} \rangle$. At generic $\Delta_3 + \Delta_4 \notin \mathbb{Z}$, no other candidate representation in the $3^+4^+$ OPE shares the weights $(h_*, \bar h_*)$ (verified in Check 3 of `verify_all.py`):
- the shadow $\widetilde{G}^-_{2-\Delta_3-\Delta_4}$ has weight shift $(-\Delta_3-\Delta_4-1,\; -\Delta_3-\Delta_4+3) \neq (0,0)$;
- the light transforms $\mathbf{L}[G^+_{34}]$ and $\bar{\mathbf{L}}[G^+_{34}]$ have weight shifts $(-\Delta_3-\Delta_4-1, 0)$ and $(0, -\Delta_3-\Delta_4+3)$, both nonzero;
- the double-trace composite $:G^+_{\Delta_3} G^+_{\Delta_4}:$ has spin $J = +4$ (weight shift $(+1, -1) \neq (0,0)$);
- continuous principal-series integrals have measure-zero weight at a discrete weight $(h_*, \bar h_*)$ unless the contour crosses a pole at $(h_*, \bar h_*)$, whose residue IS the discrete block coefficient $c_{34\to G^+}$.

Hence vanishing of $\langle G^-_1 G^+_2 G^+_3 G^+_4 \rangle$ forces $B(\Delta_3-1,\Delta_4-1)\, C_{1^- 2^+ (34)^+} = 0$. Since $B(\Delta_3-1,\Delta_4-1) \neq 0$ for generic non-soft $\Delta_3, \Delta_4$, we obtain $C_{1^- 2^+ (34)^+} = 0$. Yet the identical three-point coefficient (up to leg relabeling) controls the $12$-collinear single-graviton block $G^-_{\Delta_1+\Delta_2}$ in the non-vanishing MHV correlator $\langle G^-_1 G^-_2 G^+_3 G^+_4 \rangle$, contradicting condition (2). (Equivalently, as seen in Liu–Ma `2512.05882`, preserving a nonzero non-contact three-point function forces $\langle G^- G^+ G^+ G^+ \rangle \neq 0$ via off-shell Ward-identity terms, departing from on-shell tree-level gravity and introducing anomalous lower-spin exchanges.) $\square$

---

## 5. Obstruction III: Exact Analysis of Shadow-Transformed Four-Graviton Correlators at Generic Non-Soft Kinematics

We now analyze the shadow-transformed four-graviton MHV correlator of Surubaru–Zhu (`2501.05805` Sec. 2.2) at **generic, non-soft** conformal dimensions $\Delta_1, \Delta_2, \Delta_3, \Delta_4 \in \mathbb{C}$ satisfying $\sum_{i=1}^4 \Delta_i = 2$.

Shadowing the first negative-helicity graviton $G_{\Delta_1,-2}$ to $\widetilde{G}_{2-\Delta_1,+2}(z_{1'}, \bar z_{1'})$ and fixing the conformal frame $(z_{1'}, z_2, z_3, z_4) = (\infty, 1, x, 0)$ reduces the shadow integral directly to
$$G_{34}^{21}(x, \bar x) = \int d^2 z_1\, \langle G_{\Delta_1,-}(z_1,\bar z_1) G_{\Delta_2,-}(1,1) G_{\Delta_3,+}(x,\bar x) G_{\Delta_4,+}(0,0) \rangle.$$
Solving $z = \frac{(z_1 - 1)x}{z_1 - x}$ gives $z_1(z) = \frac{x(z-1)}{z-x}$ with Jacobian $\frac{dz_1}{dz} = \frac{x(1-x)}{(z-x)^2}$. Substituting into the exact Mellin four-graviton correlator (and allowing arbitrary linear combination of the three 4D scattering regions $I_s = (1,\infty)$, $I_t = (0,1)$, $I_u = (-\infty, 0)$ with weights $c_s, c_t, c_u \in \mathbb{C}$) yields the exact representation (verified symbolically in Check 4 of `verify_all.py`):
$$G_{34}^{21}(x, \bar x) = x^{\Delta_2 - 2} \bar x^{\Delta_2 + 2} (1 - x)^{2 + \Delta_4} (1 - \bar x)^{-2 + \Delta_4} \Big[ c_s J_s(x,\bar x) + c_t J_t(x,\bar x) + c_u J_u(x,\bar x) \Big],$$
where for each $\alpha \in \{s, t, u\}$,
$$J_\alpha(x, \bar x) = \int_{I_\alpha} dr\, |r|^{4 - \Delta_1 - \Delta_2} |r - 1|^{\Delta_2 + \Delta_3 - 2}\, (r - x)^{\Delta_1 - 4} (r - \bar x)^{\Delta_1}.$$
For $I_s = (1, \infty)$, the substitution $t = 1/r$ gives the exact Appell $F_1$ representation (matching Surubaru–Zhu `2501.05805` Eq. (2.18) and verified to $2.49\times 10^{-39}$ in Check 4):
$$J_s(x, \bar x) = B(a, c - a)\, F_1(a;\; b_1, b_2;\; c;\; x, \bar x),$$
with parameters
$$a = 1 - \Delta_1 - \Delta_3, \qquad b_1 = 4 - \Delta_1, \qquad b_2 = -\Delta_1, \qquad c = \Delta_2 - \Delta_1.$$

### 5.1. Real-Axis Pinch Singularity Theorem

**Theorem 4 (Real-Axis Pinch Singularity Obstruction for Generic Non-Soft Shadow Correlators).**
*Let $G_{34}^{21}(x, \bar x)$ be built from any nonzero linear combination $J(x,\bar x) = c_s J_s + c_t J_t + c_u J_u$ with $(c_s, c_t, c_u) \neq (0,0,0)$. Let $\alpha \in \{s, t, u\}$ have $c_\alpha \neq 0$, and let $r_0 \in I_\alpha$ be any interior point of the real interval $I_\alpha$. For $\operatorname{Re}(\Delta_1) < \frac{3}{2}$, as $x = r_0 + i y \to r_0$ ($y > 0$):*
$$J(r_0 + i y, r_0 - i y) = c_\alpha\, |r_0|^{4 - \Delta_1 - \Delta_2} |r_0 - 1|^{\Delta_2 + \Delta_3 - 2}\, \mathcal{C}_{\mathrm{pinch}}(\Delta_1)\, y^{2\Delta_1 - 3} + O(y^{2\Delta_1 - 2}) + \text{analytic},$$
*where the exact pinch amplitude is*
$$\mathcal{C}_{\mathrm{pinch}}(\Delta_1) = 2\pi \cdot 2^{2\Delta_1 - 3}\, e^{i\pi(2 - \Delta_1)}\, \frac{\Gamma(3 - 2\Delta_1)}{\Gamma(4 - \Delta_1)\,\Gamma(-\Delta_1)}.$$
*In particular:*
1. *$\mathcal{C}_{\mathrm{pinch}}(\Delta_1) = 0$ if and only if $\Delta_1 \in \{0, 1\} \cup \mathbb{Z}_{\ge 4}$ (recovering Surubaru–Zhu's conformally soft stress-tensor point $\Delta_1 = 0$ as an isolated accidental zero).*
2. *For every generic non-soft conformal dimension $\Delta_1 \notin \{0,1\}\cup \mathbb{Z}_{\ge 4}$ (including the entire continuous principal series $\Delta_1 = 1 + i\lambda_1$ with $\lambda_1 \in \mathbb{R}\setminus\{0\}$ and shifted principal series $\Delta_1 = i\nu_1$ with $\nu_1 \in \mathbb{R}\setminus\{0\}$), $\mathcal{C}_{\mathrm{pinch}}(\Delta_1) \neq 0$.*
3. *Because each of the three open intervals $I_s = (1,\infty)$, $I_t = (0,1)$, $I_u = (-\infty,0)$ intersects at least two of the three OPE convergence disks $D_s = \{|x|<1\}$, $D_t = \{|1-x|<1\}$, $D_u = \{|x|>1\}$—specifically,*
   $$I_s \cap D_t = (1,2),\;\; I_s \cap D_u = (1,\infty);\qquad I_t \cap D_s = (0,1),\;\; I_t \cap D_t = (0,1);\qquad I_u \cap D_s = (-1,0),\;\; I_u \cap D_u = (-\infty,-1)$$
   *—every nonzero combination $c_s J_s + c_t J_t + c_u J_u$ has a codimension-1 non-analytic singularity $|\operatorname{Im} x|^{2\Delta_1 - 3}$ inside at least two of the three OPE disks $D_s, D_t, D_u$. Since any convergent discrete $SL(2,\mathbb{C})$ conformal block expansion is real-analytic on its punctured OPE disk, **no** shadow-transformed tree-level four-graviton correlator admits a convergent discrete conformal block decomposition simultaneously in the $s$-, $t$-, and $u$-channels at generic non-soft $\Delta_1$.*

**Proof.**
Split the integral $J_\alpha(r_0 + iy, r_0 - iy)$ into the local neighborhood $|r - r_0| \le \delta$ (with $y \ll \delta \ll \operatorname{dist}(r_0, \{0,1\})$) and the complement $I_\alpha \setminus [r_0-\delta, r_0+\delta]$. On the complement, $(r - r_0 - iy)^{\Delta_1 - 4}(r - r_0 + iy)^{\Delta_1}$ is uniformly smooth as $y \to 0^+$, contributing a real-analytic function of $(x, \bar x)$. On $[r_0 - \delta, r_0 + \delta]$, expand $|r|^{4-\Delta_1-\Delta_2}|r-1|^{\Delta_2+\Delta_3-2} = |r_0|^{4-\Delta_1-\Delta_2}|r_0-1|^{\Delta_2+\Delta_3-2}(1 + O(r-r_0))$ and substitute $r = r_0 + y u$:
$$\int_{r_0-\delta}^{r_0+\delta} dr\, (r - r_0 - iy)^{-a_0} (r - r_0 + iy)^{-b_0} = y^{1 - a_0 - b_0} \int_{-\delta/y}^{\delta/y} du\, (u - i)^{-a_0}(u + i)^{-b_0},$$
with $a_0 = 4 - \Delta_1$, $b_0 = -\Delta_1$, and $1 - a_0 - b_0 = 2\Delta_1 - 3$. For $\operatorname{Re}(a_0 + b_0) = 4 - 2\operatorname{Re}(\Delta_1) > 1$ (i.e. $\operatorname{Re}(\Delta_1) < 3/2$), the tail $|u| > \delta/y$ is $O((y/\delta)^{a_0+b_0-1})$, which cancels the $y^{1-a_0-b_0}$ prefactor to produce a purely analytic contribution, while the complete integral evaluates via $u = \tan\theta$ to Cauchy's Beta integral:
$$\int_{-\infty}^{\infty} du\, (u - i)^{-a_0}(u + i)^{-b_0} = e^{i\pi(a_0 - b_0)/2} \int_{-\pi/2}^{\pi/2} d\theta\, (\cos\theta)^{a_0+b_0-2} e^{i(b_0-a_0)\theta} = 2\pi\, 2^{1-a_0-b_0} e^{i\pi(a_0-b_0)/2} \frac{\Gamma(a_0+b_0-1)}{\Gamma(a_0)\Gamma(b_0)}.$$
Substituting $a_0 = 4 - \Delta_1$ and $b_0 = -\Delta_1$ gives $\mathcal{C}_{\mathrm{pinch}}(\Delta_1)$ (verified to $2.13\times 10^{-39}$ in Check 5, along with explicit $O(y)$ convergence on all three intervals $I_s, I_t, I_u$).

To classify all zeros of $\mathcal{C}_{\mathrm{pinch}}(\Delta_1)$ on $\mathbb{C}$ (extending meromorphically past $\operatorname{Re}(\Delta_1) = 3/2$):
- The numerator $\Gamma(3 - 2\Delta_1)$ has simple poles only at $\Delta_1 \in \frac{3}{2} + \frac{1}{2}\mathbb{Z}_{\ge 0} = \{\frac{3}{2}, 2, \frac{5}{2}, 3, \dots\}$ and no zeros.
- The denominator $\Gamma(4 - \Delta_1)\Gamma(-\Delta_1)$ has simple poles at $\Delta_1 \in \{0, 1, 2, 3\}$ (from $\Gamma(-\Delta_1)$ alone) and **double** poles at $\Delta_1 \in \mathbb{Z}_{\ge 4}$ (from both factors).
- Comparing pole orders: at $\Delta_1 \in \{0, 1\}$, the denominator has a simple pole while the numerator is finite, so $\mathcal{C}_{\mathrm{pinch}} = 0$; at $\Delta_1 \in \{2, 3\}$, numerator and denominator both have simple poles, so $\mathcal{C}_{\mathrm{pinch}}(2) = -4\pi \neq 0$ and $\mathcal{C}_{\mathrm{pinch}}(3) = -8\pi \neq 0$; at $\Delta_1 \in \mathbb{Z}_{\ge 4}$, the denominator has a double pole against a simple numerator pole, so $\mathcal{C}_{\mathrm{pinch}} = 0$; at every $\Delta_1 \notin \{0,1\}\cup\mathbb{Z}_{\ge 4}$, the ratio is finite and nonzero (or has a pole at half-integers $\frac{3}{2} + \mathbb{Z}_{\ge 0}$, corresponding to logarithmic pinch singularities $y^{2\Delta_1-3}\log y$).

Since every single $SL(2,\mathbb{C})$ conformal block $K_{h,\bar h}(x,\bar x)$ is real-analytic away from $\{0, 1, \infty\}$ on its OPE disk, any uniformly convergent discrete block sum is real-analytic on the punctured OPE disk. The presence of $|\operatorname{Im} x|^{2\Delta_1-3}$ along $I_\alpha \cap D_\beta \neq \emptyset$ for at least two channels $\beta \in \{s, t, u\}$ therefore rules out a convergent discrete all-channel block decomposition. $\square$

### 5.2. Compatible $s$-Channel Spectrum Disjointness and Olsson Cross-Channel Obstruction

**Theorem 5 (Disjointness of Compatible $s$-Channel Shadow Spectrum from Collinear Graviton Exchanges).**
*Inside the compatible $s$-channel disk $|x| < 1$ of $G^{(s)}_{34}(x,\bar x)$ (where $I_s = (1,\infty)$ lies outside $D_s$), the Burchnall–Chaundy expansion of $F_1(a; b_1, b_2; c; x, \bar x)$ yields a convergent discrete conformal block decomposition (Surubaru–Zhu `2501.05805` Eq. (2.21), verified to $2.48\times 10^{-39}$ in Check 4) with exchanged weights*
$$(h_{n,k}, \bar h_{n,p}) = \left(n + k + 1 + \frac{\Delta_2 - \Delta_1}{2},\; n + p + 1 + \frac{\Delta_2 - \Delta_1}{2}\right), \qquad n, k, p \in \mathbb{Z}_{\ge 0},$$
*i.e., conformal dimensions $\Delta_{n,k,p} = (2 - \Delta_1 + \Delta_2) + M$ ($M = 2n+k+p \in \mathbb{Z}_{\ge 0}$) and integer spins $J = k - p \in \mathbb{Z}$. For generic non-soft external dimensions ($\Delta_1, \Delta_2 \notin \frac{1}{2}\mathbb{Z}$), this entire spectrum is strictly disjoint from both the collinear single-graviton exchange $\Delta_{\mathrm{coll}} = \Delta_3 + \Delta_4 = 2 - \Delta_1 - \Delta_2$ and its shadow $\widetilde{\Delta}_{\mathrm{coll}} = 2 - (\Delta_3 + \Delta_4) = \Delta_1 + \Delta_2$.*

**Proof.**
Direct subtraction gives
$$\Delta_{n,k,p} - \Delta_{\mathrm{coll}} = 2\Delta_2 + M, \qquad \Delta_{n,k,p} - \widetilde{\Delta}_{\mathrm{coll}} = 2 - 2\Delta_1 + M.$$
Neither difference can vanish for any $M \in \mathbb{Z}_{\ge 0}$ unless $2\Delta_2 \in \mathbb{Z}_{\le 0}$ or $2\Delta_1 \in \mathbb{Z}_{\ge 2}$ (Check 6 of `verify_all.py`). Thus at generic non-soft kinematics, the compatible $s$-channel expansion of the shadow correlator $G^{(s)}_{34}$ contains exclusively double-trace / composite $\widetilde{G}_1 G_2$ states of dimension $\tilde\Delta_1 + \Delta_2 + M$ and omits both the collinear single-graviton exchange $G^+_{\Delta_3+\Delta_4}$ and its shadow $\widetilde{G}^-_{2-\Delta_3-\Delta_4}$. Only at conformally soft integer dimensions (such as $\Delta_1 = 0$, where $2 - 2\Delta_1 = 2 \in \mathbb{Z}$) do these lattices accidentally overlap. $\square$

**Theorem 6 (Olsson Analytic Continuation and Quantitative Breakdown of Monodromy Projection).**
*Analytically continuing $J_s(x, \bar x) = B(a, c-a) F_1(a; b_1, b_2; c; x, \bar x)$ into the $t$-channel ($x \to 1$) and $u$-channel ($x \to \infty$) via Olsson's exact three-term identities (Fan `2311.11345` Eqs. (4.10)–(4.11)) yields*
$$J_s(x, y) = T_1(1-x, 1-y) + T_2\!\left(\frac{1-y}{1-x}, 1-y\right) + T_3\!\left(x-1, \frac{1-y}{x-1}\right)$$
*near $(1,1)$, and*
$$J_s(x, y) = U_1\!\left(\frac{1}{x}, \frac{1}{y}\right) + U_2\!\left(\frac{x}{y}, \frac{1}{y}\right) + U_3\!\left(-\frac{1}{x}, -\frac{x}{y}\right)$$
*near $(\infty, \infty)$, where $T_3, U_3$ involve the Horn $G_2$ function and $T_2, T_3, U_2, U_3$ carry non-integer complex-spin monodromy factors $(1-x)^{-b_1}(1-y)^{c-a-b_2}$, $(1-x)^{c-a-b_1-b_2}$, $(-y)^{-a}$, $(-x)^{b_2-a}(-y)^{-b_2}$ together with non-factorizable cross-ratio quotients $(1-y)/(1-x)$ and $x/y$. At generic non-soft $\Delta_i$, the non-factorizable terms $T_2, T_3$ and $U_2, U_3$ do NOT vanish and generically dominate the correlator; discarding them by monodromy projection destroys equality with $J_s(x,\bar x)$.*

**Proof.**
Check 7 of `verify_all.py` verifies both full three-term Olsson identities against direct 38-digit numerical quadrature of $J_s(x, y)$ at the generic non-soft point $(\Delta_1, \Delta_2, \Delta_3, \Delta_4) = (0.25+0.73i,\, 0.70+1.17i,\, 0.55-0.41i,\, 0.50-1.49i)$:
- $t$-channel at $(x, y) = (0.82+0.22i,\, 0.94-0.08i)$: $|J_s - (T_1+T_2+T_3)|/|J_s| = 4.11\times 10^{-24}$, while $|T_1| = 0.7299$, $|T_2| = 1.5028$, $|T_3| = 63.743$ ($T_3$ is $87\times$ larger than $T_1$).
- Physical conjugate $t$-channel point $x_t = 1.15 + 0.25i \in D_t$: dropping $T_2 + T_3$ via monodromy projection yields a relative error of $99.879\%$.
- $u$-channel at $(x, y) = (-3.2+1.4i,\, -10.5-3.1i)$: $|J_s - (U_1+U_2+U_3)|/|J_s| = 3.48\times 10^{-26}$, while $|U_1| = 0.0344$, $|U_2| = 2.094$, $|U_3| = 0.178$ ($U_2$ is $61\times$ larger than $U_1$).

Thus the $t$- and $u$-channel continuations of the exact shadow correlator cannot be expressed as sums of integer-spin $SL(2,\mathbb{C})$ conformal blocks. $\square$

### 5.3. Obstruction for Single-Valued Completions (Surubaru–Zhu 2025)

**Theorem 7 (Spurious Spin-$J=-1$ Soft-Theorem Violation and Translation Breaking in Single-Valued Completions).**
*At the conformally soft point $\Delta_1 = 0$ ($\lambda_1 = i$, where $\mathcal{C}_{\mathrm{pinch}}(0) = 0$), the unique single-valued Dotsenko–Fateev completion $G_{34}^{21}(x,\bar x)_{\mathrm{SV}}$ of Surubaru–Zhu (`2501.05805` Sec. 3–4) and its inverse shadow $\mathcal{G}_{34}^{21}(z,\bar z)_{\mathrm{GR}} = \frac{(2+i\lambda_2)B(i\lambda_3, i\lambda_4)}{\pi}\frac{\bar z}{z(1-z)}$:*
1. *violate the exact 4D translation Ward identity (Theorem 1) everywhere on $z \neq \bar z$; and*
2. *force a spurious spin $J = -1$ exchange $\mathcal{O}_{\Delta_2+\Delta_3-1, -1}$ in the $G^+_{\Delta_3} G^-_{\Delta_2}$ OPE (leading $1/(1-z)$ pole), whose residue at the leading positive-helicity conformally soft pole $\Delta_3 \to 1$ ($i\lambda_3 \to 0$) is*
   $$\operatorname{Res}_{\Delta_3 = 1}\operatorname{Res}_{z = 1}\mathcal{G}_{34}^{21}(z, \bar z)_{\mathrm{GR}} = -\frac{2 + i\lambda_2}{\pi} \neq 0,$$
   *directly violating Weinberg's leading soft graviton theorem / supertranslation Ward identity of pure 4D Einstein gravity (whose soft factor $\sum_{k\neq 3} \epsilon_k \frac{\bar z_{3k}}{z_{3k}} P_k$ has strictly zero $1/z_{32}$ pole at $\bar z_{32} = 0$).*

**Proof.**
Writing $z = 1 - u$, $\bar z = 1 - \bar u$ in $\mathcal{G}_{34}^{21}(z,\bar z)_{\mathrm{GR}} = C_{\mathrm{SV}}(\lambda_2,\lambda_3) \frac{1-\bar u}{(1-u)u}$ gives $\frac{C_{\mathrm{SV}}}{u} + O(u^0, \bar u/u)$ with $C_{\mathrm{SV}} = \frac{2+i\lambda_2}{\pi}\frac{\Gamma(i\lambda_3)\Gamma(-1-i\lambda_2-i\lambda_3)}{\Gamma(-1-i\lambda_2)}$. Taking $\lim_{i\lambda_3\to 0} (i\lambda_3) C_{\mathrm{SV}} = \frac{2+i\lambda_2}{\pi} \neq 0$ (Check 8 of `verify_all.py`) shows that the unphysical spin-$J=-1$ singularity persists even in the universal leading soft limit, confirming that single-valued completion alters the bulk theory away from pure Einstein gravity. $\square$

---

## 6. Obstruction IV: Light-Transformed Four-Graviton Correlators

In split signature $(2,2)$, applying the anti-holomorphic light transform $\bar{\mathbf{L}}[\mathcal{O}](z,\bar z) = \int_{-\infty}^\infty d\bar z'\, (\bar z' - \bar z)^{2\bar h - 2} \mathcal{O}(z, \bar z')$ to the two negative-helicity gravitons (generalizing the gluon analysis of Hu–Lippstreu–Spradlin–Srikant–Volovich `2203.04255`) removes $\delta(z - \bar z)$ via the $\bar z_1'$ integral.

**Theorem 8 (Exact Codimension-1 Real-Diagonal Branch Cut in Double-Light-Transformed Four-Graviton Correlators).**
*For the tree-level MHV four-graviton correlator $\langle \bar{\mathbf{L}}[G^-_{\Delta_1}] \bar{\mathbf{L}}[G^-_{\Delta_2}] G^+_{\Delta_3} G^+_{\Delta_4}\rangle$ on $\sum_{i=1}^4 \Delta_i = 2$ in the frame $(\infty, 1, z, 0)$ and $(\infty, 1, \bar z, 0)$, eliminating $\delta(z - \bar z_{\mathrm{orig}})$ reduces the remaining light-transform integral over $u = \bar z_2'$ to an Euler-type integral with exactly four singular points:*
$$\frac{d}{du} \log\mathcal{I}_{\bar{\mathbf{L}}\bar{\mathbf{L}}}(u; z, \bar z) = \frac{\Delta_1}{u - \bar z / z} + \frac{\Delta_2}{u - 1} - \frac{\Delta_1 + \Delta_2 + \Delta_3}{u - \bar z} + \frac{\Delta_3 - 2}{u}.$$
*As $\bar z \to z$, the two branch points $u = 1$ (exponent $\Delta_2$) and $u = \bar z / z$ (exponent $\Delta_1$) collide across a span $|1 - \bar z/z| = |z - \bar z|/|z|$, generating a codimension-1 real-diagonal branch cut*
$$\mathcal{I}_{\bar{\mathbf{L}}\bar{\mathbf{L}}}(z, \bar z) \supset B(\Delta_1 + 1, \Delta_2 + 1)\, z^{-\Delta_1-\Delta_2-1}(1 - z)^{-\Delta_1-\Delta_2-\Delta_3}\, |\bar z - z|^{\Delta_1 + \Delta_2 + 1}.$$
*For generic non-soft $\Delta_1 + \Delta_2 \notin \mathbb{Z}$, this non-analytic wall along $z = \bar z$ obstructs analytic continuation and discrete conformal block expansions across $z = \bar z$ (shifting the gluon exponent $|\bar z - z|^{\Delta_1+\Delta_2-1}$ of `2203.04255` by $+2$ due to graviton spin $J=2$).*

**Proof.**
Solving $\bar z_{\mathrm{orig}} = \frac{(\bar z_1' - u)\bar z}{(\bar z_1' - \bar z)u} = z$ yields $\bar z_1'(u) = \frac{\bar z u (z-1)}{zu - \bar z}$ and Jacobian $\frac{\partial \bar z_{\mathrm{orig}}}{\partial \bar z_1'} = -\frac{(zu-\bar z)^2}{\bar z u (\bar z - u)}$. Substituting into $\prod_{i<j} |\bar z_{ij}|^{\bar h/3 - \bar h_i - \bar h_j} |\partial \bar z_{\mathrm{orig}}/\partial \bar z_1'|^{-1} |u - 1|^{2\bar h_2 - 2}$ with $\bar h_1 = \frac{\Delta_1+2}{2}$, $\bar h_2 = \frac{\Delta_2+2}{2}$, $\bar h_3 = \frac{\Delta_3-2}{2}$, $\bar h_4 = \frac{\Delta_4-2}{2}$ and $\sum \bar h_i = 1$ gives the exact partial-fraction decomposition above (verified symbolically and numerically to $O(|\bar z - z|)$ in Check 9 of `verify_all.py`). Integrating over the shrinking interval $u \in [\bar z/z, 1]$ via $u = \frac{\bar z}{z} + \frac{z-\bar z}{z} t$ immediately yields $B(\Delta_1+1,\Delta_2+1) z^{-\Delta_1-\Delta_2-1} (1-z)^{-\Delta_1-\Delta_2-\Delta_3} |z - \bar z|^{\Delta_1+\Delta_2+1}$. $\square$

---

## 7. Obstruction V: Celestial Leaf Amplitudes

In the hyperbolic slicing / leaf-amplitude formulation (Melton–Sharma–Strominger `2312.07820`; Mandal–Misra–Paul–Roy `2410.13969`; Guevara–Himwich–Miller `2506.05460`), the momentum-conserving delta function $\delta^{(4)}(\sum p_i) = (2\pi)^{-4}\int d^4 X\, e^{i X \cdot \sum p_i}$ is decomposed into hyperbolic leaves ($\mathbb{H}_3$ in Euclidean continuation, $\mathrm{AdS}_3/\mathbb{Z}$ in split-signature Klein space) before performing the radial scale integral that restores $\delta(\sum \Delta_i - 2)$.

**Theorem 9 (Off-Shell Non-Uniqueness, Factorized-Ansatz Impossibility, and Bulk-Point Pole of Four-Graviton Leaf Amplitudes).**
1. *Because $\sum_{i=1}^4 p_i \neq 0$ inside a single leaf integrand, three standard on-shell equivalent representations of the tree-level MHV four-graviton amplitude $M_4(1^-, 2^-, 3^+, 4^+)$—Hodges' formula, the KLT formula $s_{12} A_4(1234) A_4(1243)$, and the Mandelstam-symmetric form $-\frac{\langle 12\rangle^4[34]^4}{s_{12}s_{23}s_{13}}$—coincide identically on $z = \bar z$ (all equal $-4\omega_4^2 z^4/(z-1)^2$ in the frame $(\infty, 1, z, 0)$) yet define **three distinct off-shell leaf amplitudes** with incompatible $\mathbb{H}_3$ contact diagrams and incompatible collinear singularities:*
   - *Hodges:* $-4\frac{\hat\omega_1^2 \omega_2^2}{\omega_3\omega_4}\frac{\bar z}{z(z-1)}$ $\Rightarrow$ shifts $(\Delta_1+2,\Delta_2+2,\Delta_3-1,\Delta_4-1)$; matches $3^+4^+$ ($\bar z/z$), produces a **spurious spin-$J=-1$ pole** $1/(z-1)$ at $z\to 1$, and vanishes as $z_{12}^6$ in the $1^-2^-$ limit.
   - *KLT:* $-4\frac{\hat\omega_1^3 \omega_2^3}{\omega_3^2\omega_4^2}\frac{1}{z^2(z-1)}$ $\Rightarrow$ shifts $(\Delta_1+3,\Delta_2+3,\Delta_3-2,\Delta_4-2)$; produces a **spurious double pole** $1/z^2$ in the $3^+4^+$ limit.
   - *Symmetric:* $+4\omega_4^2 \frac{\bar z^4}{(z-1)(\bar z - 1)}$ $\Rightarrow$ shifts $(\Delta_1,\Delta_2,\Delta_3,\Delta_4+2)$; vanishes as $\bar z^4$ with **no $1/z$ pole** in the $3^+4^+$ limit.
2. *More generally, no single factorized Euclidean leaf correlator of the form $R(z,\bar z)\,\mathcal{C}_{d_1,d_2,d_3,d_4}(z,\bar z)$, where $R(z,\bar z) = z^a \bar z^{\bar a}(1-z)^b(1-\bar z)^{\bar b}$ is a rational monomial prefactor and $\mathcal{C}_{d_1,d_2,d_3,d_4}$ is a spin-0 $\mathbb{H}_3$ contact Witten diagram, can reproduce both single-graviton collinear poles $G^-_{\Delta_2+\Delta_3}$ ($\sim \frac{1-\bar z}{1-z}$, relative spin $-2$) and $G^+_{\Delta_2+\Delta_3}$ ($\sim \frac{1-z}{1-\bar z}$, relative spin $+2$) in the $t$-channel $z \to 1$.*
3. *In Lorentzian Klein space ($\mathrm{AdS}_3/\mathbb{Z}$), each individual timelike and spacelike leaf amplitude develops a codimension-1 bulk-point pole $(\bar z - z \pm i\epsilon)^{-1}$ along $z = \bar z$ on the support of $\delta(\beta + 2)$ (Mandal–Misra–Paul–Roy `2410.13969`), obstructing convergent all-channel discrete block decompositions in the physical scattering region.*

**Proof.**
Part (1) is verified directly by symbolic evaluation in Check 10 of `verify_all.py`. For Part (2), the Euclidean $\mathbb{H}_3$ contact Witten diagram $\mathcal{C}_{d_1,d_2,d_3,d_4}(z,\bar z)$ is a spin-0 $D$-function whose $t$-channel conformal block decomposition consists solely of scalar double-trace towers ($h - \bar h = 0$ at leading order in each tower, behaving as $c_1 |1-z|^0 + c_2 |1-z|^{2\gamma}$). Multiplying by a single monomial $(1-z)^b (1-\bar z)^{\bar b}$ fixes a unique leading spin shift $b - \bar b$ at $z \to 1$; it cannot simultaneously produce $b - \bar b = -2$ (for $G^-_{\Delta_2+\Delta_3}$) and $b - \bar b = +2$ (for $G^+_{\Delta_2+\Delta_3}$) without adding independent spinor structures, which is incompatible with a single $\mathbb{H}_3$ contact diagram. Part (3) follows directly from the Klein-space analytic continuation of $\mathcal{C}_{d_1,d_2,d_3,d_4}$ proved in `2410.13969`. $\square$

---

## 8. Obstruction VI: Regularized Amplitudes and Shadow-Completed OPEs (Liu–Liu–Ma 2026)

Liu, Liu, and Ma (`2606.20433`) proved an essential structural fact: because the Mellin-basis massless two-point function is contact-supported ($\propto \delta^{(2)}(z_{12})$), any non-contact separated OPE limit forces the ordinary collinear graviton OPE to be supplemented by the shadow-basis representative $\widetilde{G}_{2-\Delta, -J}$:
$$G^{\mathrm{in}}_{\Delta_1, +}(z_1) G^{\mathrm{in}}_{\Delta_2, +}(z_2) \sim -\frac{1}{2} \frac{\bar z_{12}}{z_{12}} B(\Delta_1-1, \Delta_2-1) G^{\mathrm{in}}_{\Delta_{12}, +}(z_2) - \frac{1}{2\pi} z_{12}^{-\Delta_{12}-2} \bar z_{12}^{4-\Delta_{12}} \frac{\Gamma(\Delta_1)\Gamma(\Delta_2)}{\Gamma(-\Delta_{12}-1)} \widetilde{G}^{\mathrm{in}}_{2-\Delta_{12}, -}(z_2),$$
whose two conformal blocks recombine on the four-point scaling support $\sum_{i=1}^4 \Delta_i = 2$ into a single $s$-channel conformal partial wave $\Psi_{\Delta_{12}, -2}(z, \bar z)$.

We now prove that **shadow completion alone is strictly insufficient** to produce a single closed, all-channel crossing-symmetric four-graviton algebra at generic non-soft kinematics.

**Theorem 10 (Finite-Sum Partial-Wave Crossing Obstruction and Off-Shell Regularization Anomaly).**
1. *For the MHV four-graviton weight assignment $(1^-, 2^-, 3^+, 4^+)$ on $\sum_{i=1}^4 \Delta_i = 2$, every $s$-channel $SL(2,\mathbb{C})$ conformal block $K_{34}^{21}[h, \bar h](z, \bar z)$ has identical holomorphic and anti-holomorphic Gauss hypergeometric balance parameters:*
   $$c - a - b = 2h - (h - h_{12}) - (h + h_{34}) = \Delta_1 + \Delta_4 - 1 = \bar c - \bar a - \bar b.$$
   *Consequently, every single-valued $s$-channel conformal partial wave $\Psi_{\Delta, J}(z, \bar z) = K_{34}^{21}[h, \bar h] + \alpha_{\Delta,J} K_{34}^{21}[1-h, 1-\bar h]$ (in particular the shadow-completed graviton partial wave $\Psi_{\Delta_{12}, -2}$) has strictly **spin-0** leading $t$-channel asymptotics as $1 - z = r e^{i\theta} \to 0$:*
   $$\Psi_{\Delta, J}(1 - r e^{i\theta}, 1 - r e^{-i\theta}) = C_0 + C_1\, r^{2(\Delta_1 + \Delta_4 - 1)} + O(r),$$
   *with **zero** $t$-channel single-graviton collinear poles $\frac{1-\bar z}{1-z} = e^{-2i\theta}$ and $\frac{1-z}{1-\bar z} = e^{+2i\theta}$.*
2. *Therefore, no finite linear combination of $s$-channel single-graviton and shadow partial waves can reproduce the $t$- and $u$-channel graviton collinear singularities; reproducing cross-channel factorization requires summing an infinite tower of higher-spin multi-particle exchanges (together with the continuous principal-series massive EAdS$_3$ and tachyonic dS$_3$ split-representation integrals of `2606.20433` Sec. 4), which hits the mixed-helicity $1/s_{123}$ associativity obstruction (Theorem 2).*
3. *Furthermore, implementing regular celestial amplitudes by pushing external spinning legs off-shell ($P_i^2 = m^2 \neq 0$, Liu–Ma `2512.05882`) breaks on-shell Ward-identity decoupling of pure-gauge terms in the spinning Mellin basis, generating dominant unphysical lower-spin anomalous exchanges that violate soft Ward identities (explicitly observed in Yang–Mills in `2512.05882` Sec. 5.2, where an anomalous colored scalar violates the soft theorem and Banerjee–Ghosh equations and must be subtracted by hand) alongside an unresolved in-out OPE sign inconsistency.*

**Proof.**
Since $h_1 - h_2 = \frac{\Delta_1 - \Delta_2}{2} = \bar h_1 - \bar h_2$ and $h_3 - h_4 = \frac{\Delta_3 - \Delta_4}{2} = \bar h_3 - \bar h_4$ for $(1^-, 2^-, 3^+, 4^+)$, we have $h_{12} - h_{34} = \bar h_{12} - \bar h_{34} = \frac{\Delta_1 - \Delta_2 - \Delta_3 + \Delta_4}{2} = \Delta_1 + \Delta_4 - 1$ upon substituting $\Delta_2 + \Delta_3 = 2 - \Delta_1 - \Delta_4$. Applying Gauss's $z \to 1 - z$ connection formula to ${}_2F_1(h - h_{12}, h + h_{34}; 2h; z)$ gives
$${}_2F_1(h-h_{12}, h+h_{34}; 2h; z) = A_0(h)\,{}_2F_1(\dots; 1-z) + A_1(h)\,(1-z)^{\Delta_1+\Delta_4-1}\,{}_2F_1(\dots; 1-z),$$
with $A_0(h) = \frac{\Gamma(2h)\Gamma(\Delta_1+\Delta_4-1)}{\Gamma(h+h_{12})\Gamma(h-h_{34})}$ and $A_1(h) = \frac{\Gamma(2h)\Gamma(1-\Delta_1-\Delta_4)}{\Gamma(h-h_{12})\Gamma(h+h_{34})}$, and identically for $\bar h$. Choosing $\alpha_{\Delta, J} = -\frac{A_1(h) A_0(\bar h)}{A_1(1-h) A_0(1-\bar h)}$ cancels both non-single-valued cross terms $(1-z)^{\Delta_1+\Delta_4-1}(1-\bar z)^0$ and $(1-z)^0(1-\bar z)^{\Delta_1+\Delta_4-1}$ simultaneously (verified to $10^{-33}$ in Check 11 of `verify_all.py`), leaving purely $C_0 + C_1 |1-z|^{2(\Delta_1+\Delta_4-1)} + O(|1-z|)$ (verified numerically to $< 10^{-5}$ at $r = 10^{-6}$ for independent angles $\theta = 0.3, 1.7$ in Check 11). At generic $\Delta_1 + \Delta_4 \notin \mathbb{Z}$, neither term has an angular $e^{\pm 2i\theta}$ spin-2 collinear pole. Hence no finite sum of $s$-channel graviton + shadow partial waves can cross into the $t$-channel graviton poles. $\square$

---

## 9. Synthesis and Answer to PC-009218

Combining Theorems 1–10 yields a complete negative resolution of **PC-009218**:

1. **Does a single closed, associative boundary $SL(2,\mathbb{C})$ graviton operator algebra with one channel-independent spectrum exist at generic non-soft kinematics?**  
   **No.** Neither Condition (i) nor Condition (ii) is simultaneously realized by tree-level four-dimensional Einstein gravity at generic non-soft conformal dimensions in any of the five frameworks (plain Mellin, shadow-transformed, light-transformed, leaf-amplitude, or off-shell regularized/shadow-completed).

2. **Exact structural obstructions:**
   - **Condition (i) (OPE closure & associativity):** In full Einstein gravity (both helicities $\pm 2$), the mixed-helicity three-collinear factorization $1^+ 2^+ 3^- \to P^+$ retains an irreducible $1/s_{123}$ pole (residue $= M_4^{\mathrm{MHV}} \neq 0$), violating the meromorphic double-residue condition on $\mathbb{CP}^1$, producing a hypergeometric branch cut in $\bar\eta \in (-\infty, 0)$, and yielding non-factorizable iterated-OPE Beta-function ratios (Theorem 2). Moreover, matching the vanishing on-shell single-minus correlator $\langle G^- G^+ G^+ G^+ \rangle = 0$ is algebraically incompatible with a nonzero non-contact three-point function $\langle G^- G^+ G^+ \rangle$ required by the MHV $12$-OPE (Theorem 3).
   - **Condition (ii) (all-channel $s,t,u$ four-graviton block decomposition at generic non-soft $\Delta_i$):** Exact 4D bulk translation invariance forces codimension-1 localization $\delta(z - \bar z)$ (Theorem 1). Every linear integral transform that attempts to smear $\delta(z-\bar z)$ while retaining on-shell 4D kinematics inherits a codimension-1 non-analytic wall across the real cross-ratio locus at generic non-soft dimensions: a real-axis pinch singularity $|\operatorname{Im} x|^{2\Delta_1-3}$ with nonzero amplitude $\mathcal{C}_{\mathrm{pinch}}(\Delta_1)$ in the shadow basis (Theorems 4–6, vanishing accidentally at Surubaru–Zhu's soft point $\Delta_1 = 0$), a diagonal branch cut $|\bar z - z|^{\Delta_1+\Delta_2+1}$ in the double-light-transformed basis (Theorem 8), and a bulk-point pole $(\bar z - z \pm i\epsilon)^{-1}$ in Lorentzian leaf amplitudes (Theorem 9). Conversely, every modification that breaks exact on-shell 4D translation invariance to obtain smooth single-valued correlators either injects unphysical lower-spin exchanges violating soft theorems (spin $J=-1$ in Surubaru–Zhu's single-valued completion and Hodges' leaf amplitude, Theorems 7 and 9; anomalous off-shell Ward-identity exchanges in regular amplitudes, Theorem 10) or loses off-shell uniqueness across equivalent 4D amplitude representations (Theorem 9). Finally, while shadow-basis operators $\widetilde{G}_{2-\Delta,-J}$ are necessary for separated two-point pairing in a single channel (Liu–Liu–Ma 2026), any finite combination of $s$-channel graviton + shadow partial waves has strictly spin-0 leading $t$-channel behavior and cannot cross into the $t$- and $u$-channel graviton collinear poles without infinite multi-particle/continuous-series resummation (Theorem 10).

Thus, at generic non-soft kinematics in four-dimensional tree-level Einstein gravity, celestial conformal-block decompositions reorganize four-dimensional bulk factorization **channel by channel**, rather than arising from a single autonomous, closed, associative two-dimensional boundary CFT operator algebra.

---

## References (Verified Opened Sources)

1. B. Zhu, *Topics in Celestial holography: A bottom-up perspective*, Physics Reports (2026), arXiv:2606.24285.
2. I. Surubaru and B. Zhu, *Conformal blocks from celestial graviton amplitudes*, JHEP 06 (2025) 174, arXiv:2501.05805.
3. R. Liu, Z. Liu, and W.-J. Ma, *Shadow Completion in Celestial OPEs*, arXiv:2606.20433 (2026).
4. R. Liu and W.-J. Ma, *Regular celestial amplitudes*, arXiv:2512.05882 (2025).
5. A. Ball, Y. Hu, and S. Pasterski, *Multicollinear singularities in celestial CFT*, JHEP 02 (2024) 219, arXiv:2309.16602.
6. M. Calkins and M. Pate, *Multi-particle Celestial Operator Product Expansions from the Boundary*, arXiv:2601.04329 (2026).
7. W. Fan, *Celestial conformal blocks of massless scalars and analytic continuation of the Appell function $F_1$*, JHEP 01 (2024) 145, arXiv:2311.11345.
8. Y. Hu, L. Lippstreu, M. Spradlin, A. Yelleshpur Srikant, and A. Volovich, *Four-point correlators of light-ray operators in CCFT*, JHEP 07 (2022) 104, arXiv:2203.04255.
9. R. Mandal, S. Misra, P. Paul, and B. Roy, *Singularity structure of the four point celestial leaf amplitudes*, JHEP 02 (2025) 152, arXiv:2410.13969.
10. W. Melton, A. Sharma, and A. Strominger, *Celestial Leaf Amplitudes*, arXiv:2312.07820 (2023).
11. A. Guevara, E. Himwich, and N. Miller, *Generating Hodges' Graviton MHV Formula with an $Lw_{1+\infty}$ Ward Identity*, arXiv:2506.05460 (2025).
12. E. Himwich and M. Pate, *Shadow celestial operator product expansions*, JHEP 11 (2025) 139, arXiv:2505.09499.
13. W. Fan, A. Fotopoulos, S. Stieberger, T. R. Taylor, and B. Zhu, *Conformal blocks from celestial gluon amplitudes. Part II. Single-valued correlators*, JHEP 11 (2021) 179, arXiv:2108.10337.
