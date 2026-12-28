# Stückelberg Lifting of $C_4$ Axions in Large-$h^{1,1}$ F-Theory Compactifications

**Problem ID:** `PC-005761` (`PC-5761`)  
**Primary Posed & Restated Sources:**
- S. Vander Ploeg Fallon, J. Halverson, L. McAllister, Y. Zhu, *F-theory Axiverse*, `arXiv:2511.20458`
- S. Vander Ploeg Fallon, J. Halverson, L. McAllister, D. J. E. Marsh, *A Supernova Constraint on F-theory*, `arXiv:2606.14575`

---

## Executive Summary of Main Results

We give a complete analytical and computational resolution of `PC-005761` across explicit smooth toric F-theory bases $B_3$ matching the **Skeleton** (`arXiv:1710.11235`, $h^{1,1}(B_3) \in [4, 2249]$) and **Tree** (`arXiv:1706.02299`, $h^{1,1}(B_3) \in [35, 1000]$) ensembles of *F-theory Axiverse* (`arXiv:2511.20458`) and *A Supernova Constraint on F-theory* (`arXiv:2606.14575`). We establish **six core theorems** and verify every claim independently to machine precision ($10^{-16}\text{–}10^{-10}$) in `verify_all.py`:

1. **Admissible Quantized $G_4$ Fluxes & Exact Charge Matrix (Theorem 1):**
   On a smooth resolved elliptic Calabi–Yau fourfold $\pi: \hat Y_4 \to B_3$ over a smooth compact toric threefold $B_3$ ($h^{2,1}(B_3) = 0$), every vertical $U(1)$-gauging flux $G_4 = \sum_{I,i} \pi^* F_{iI} \wedge E_{iI} + \sum_A \pi^* F_A \wedge \sigma(s_A)$ (with $E_{iI}$ Cartan resolution divisors of non-Higgsable gauge groups $G_I$ and $\sigma(s_A)$ Shioda maps of Mordell–Weil sections) satisfies 4D Poincaré transversality identically, obeys Witten quantization $G_4 + \frac{1}{2} c_2(\hat Y_4) \in H^4(\hat Y_4, \mathbb{Z})$ (with spin parity on each smooth toric surface $\Sigma_I$ determined by $\kappa^{IJJ} \equiv 0 \pmod 2\ \forall J \in \mathrm{Nbr}(I)$), and induces the exact 4D Stückelberg charge matrix
   $$\Theta_{\alpha,(iI)} = \int_{\hat Y_4} \pi^*\omega_\alpha \wedge E_{iI} \wedge G_4 = -\sum_{j=1}^{\mathrm{rk}(G_I)} \mathfrak{C}^I_{ij} \left(M_{\Sigma_I} f_{jI}\right)_\alpha, \qquad \Theta_{\alpha,A} = -\sum_{B=1}^{r_{\mathrm{MW}}} \left(M_{b_{AB}} f_B\right)_\alpha,$$
   where $\mathfrak{C}^I_{ij} = \frac{|\alpha_{\max}|^2}{|\alpha_j|^2} C^I_{ij}$ is the symmetric even positive-definite integer Cartan bilinear form (`arXiv:1806.01854`), $(M_{\Sigma_I})_{\alpha\beta} = \int_{\Sigma_I} \omega_\alpha \wedge \omega_\beta$, and $b_{AB} = -\pi_*(\sigma(s_A)\cdot \sigma(s_B))$ is the Mordell–Weil height pairing. Pure-$C_4$ $D$-term flatness ($D_m = \frac{M_{\mathrm{pl}}^2}{4\pi\mathcal{V}} t^\alpha \Theta_{\alpha m} = 0$ with vanishing charged-matter VEVs) is equivalent to $t \in \ker(\Theta^T) \cap \mathcal{K}_{c_2}$, which by homogeneity is nonempty iff $\ker(\Theta^T) \cap \mathcal{K}_1 \neq \varnothing$, automatically enforces $N_{\mathrm{flux}} = \frac{1}{2}\int_{\hat Y_4} G_4 \wedge G_4 > 0$ via the Hodge Index Theorem on $\Sigma_I$, and guarantees that the universal volume axion direction $\tau_\alpha$ ($K^{\alpha\beta}\tau_\beta = t^\alpha/(2\mathcal{V})$) can never be eaten.

2. **Exact Stückelberg Vector Masses & $\mathcal{N}=1$ SUSY Saxion Degeneracy (Theorem 2):**
   With Abelian gauge kinetic matrix $G_{mn} = \mathrm{Re}\, f_{mn} = \frac{1}{2\pi} b_{mn}^\alpha \tau_\alpha$ and Kähler metric $K^{\alpha\beta} = \frac{1}{2}\partial_{\tau_\alpha}\partial_{\tau_\beta}(-2\ln\mathcal{V})$ (inverse $(K^{-1})_{\alpha\beta} = 2(\tau_\alpha\tau_\beta - \mathcal{V}\kappa_{\alpha\beta\gamma} t^\gamma)$), the canonical Stückelberg vector mass-squared matrix is
   $$M_V^2 = \frac{M_{\mathrm{pl}}^2}{(2\pi)^2} \, G^{-1/2} \left(\Theta^T K \Theta\right) G^{-1/2},$$
   whose $r = \operatorname{rank}(\Theta)$ positive eigenvalues coincide identically with the $r$ nonzero $D$-term saxion mass-squared eigenvalues of $M_{\mathrm{sax}}^2 = \frac{M_{\mathrm{pl}}^2}{(2\pi)^2} \widehat{\Theta} G^{-1} \widehat{\Theta}^T$ ($\widehat{\Theta} = L^{-1}\Theta$, $K^{-1} = L L^T$). Across our explicit large-$h^{1,1}$ Skeleton and Tree ladders ($h^{1,1} = 35 \to 500$), the vector masses sit strictly inside the 4D EFT below the string scale ($M_{V,\max} \lesssim 0.47\, m_s$) while spanning $2.2$ to $4.2$ orders of magnitude ($M_V \in [3.99 \times 10^8,\, 6.19 \times 10^{12}]\text{ GeV}$ at $h^{1,1}=500$ vs $m_s = 1.32 \times 10^{13}\text{ GeV}$).

3. **Three Hierarchical Lower Bounds on the Surviving Fraction $f_{\mathrm{surv}}$ (Theorem 3 — Hodge Index + Serre Mod-8 Lattice–Tadpole Bound):**
   The naive Cartan-rank estimate $N_{\mathrm{surv}} \ge h^{1,1}(B_3) - \mathrm{rk}(G)$ of `arXiv:2511.20458` Eq. (3.3) is vacuous ($\le 0$) throughout the intermediate regime $h^{1,1} \in [35, 950]$ (where $\mathrm{rk}(G)/h^{1,1}$ peaks at $2.47\text{–}3.26$), and gives only $f_{\mathrm{surv}} \ge 0.3264$ at the Skeleton endpoint $h^{1,1} = 2249$ ($G = E_8^{33}\times F_4^{94}\times G_2^{250}\times SU(2)^{375}$). We prove two strictly sharper universal obstructions for primitive $C_4$-sector Cartan fluxes:
   - **Hodge-Index Surface-Pullback Bottleneck:** Each NHC divisor $\Sigma_I$ can lift at most $\min(\mathrm{rk}(G_I), \rho(\Sigma_I) - 1)$ primitive axions, where $\rho(\Sigma_I) = \operatorname{rank}(M_{\Sigma_I}) \le d_I - 2$ ($d_I$ = fan valency; in particular $\Sigma_I \cong \mathbb{P}^2$ has $\rho = 1$ and zero primitive lifting capacity). At $h^{1,1} = 2249$, this alone raises the bound to $f_{\mathrm{surv}} \ge 0.4678$.
   - **Lattice–Tadpole + Serre Mod-8 Theorem:** For any integral primitive Cartan flux on $\Sigma_I$ lifting $k_I = \operatorname{rank}(\Theta|_{\Sigma_I})$ axions, $A_I = \mathfrak{C}^I S_I \in \mathbb{Z}^{r_I \times r_I}$ has $e_{k_I}(A_I) \in \mathbb{Z}_{\ge 1}$, and equality $\frac{1}{2}\operatorname{Tr}(\mathfrak{C}^I S_I) = k_I/2$ requires an even unimodular positive-definite lattice of rank $k_I$, which exists iff $k_I \equiv 0 \pmod 8$ (Serre). Hence
     $$N_{\mathrm{flux}}(\Sigma_I) \ge \begin{cases} \lfloor k_I / 2 \rfloor + 1, & 1 \le k_I \le 7,\\ 4, & k_I = 8 \text{ (only } G_I = E_8\text{)}, \end{cases} \qquad N_{\mathrm{flux}}(\Sigma_I) \ge \left\lceil \frac{r_I}{2}\det(\mathfrak{C}^{G_I})^{1/r_I} \right\rceil \text{ at } k_I = r_I$$
     (with a factor of $\frac{1}{4}$ for half-integer shifted fluxes on non-spin divisors). Combined with $\chi(\hat Y_4)/24 \approx 0.420\, h^{1,1}(B_3)$ at large-$h^{1,1}$ endpoints, this proves an absolute floor $f_{\mathrm{surv}} \ge 0.5167$ at $h^{1,1} = 2249$ (and $\ge 0.51$ asymptotically, including K2 at $h^{1,1} = 181{,}200$). On actual constructible $D$-flat integer fluxes across both Skeleton ($h^{1,1} = 35 \to 500$) and Tree ($h^{1,1} = 100, 300$) ladders, the mean tadpole cost per lifted axion converges universally to $\overline{\Delta N_{\mathrm{flux}}} = 1.92 \pm 0.04$, yielding $f_{\mathrm{surv}}$ rising from $0.457$ ($h^{1,1}=35$) to $0.706$ ($h^{1,1}=500$) and asymptotically $f_{\mathrm{surv}} \to 1 - 0.420/1.92 \approx 0.78$.

4. **Exact Unified Mixing Theorem for Non-$C_4$ Axions (Theorem 4):**
   When $N_{\mathrm{ext}}$ extra axions $\eta$ (closed-string $C_2$ odd axions with $B_2$-induced off-diagonal kinetic mixing $K_{12} \neq 0$ as in `arXiv:1107.3842`, or open-string charged-matter phases $\Phi_r = v_r e^{i\vartheta_r}$ with $f_r = \sqrt{2 K_{r\bar r}} v_r$) couple to the same $U(1)$s via $\mathcal{Q}_{\mathrm{ext}} = (\frac{1}{2\pi}\Theta;\, \tilde Q)$, the surviving inverse kinetic metric is exactly $\mathcal{K}_{\mathrm{ext,surv}}^{-1} = \mathcal{K}_{\mathrm{ext}}^{-1} - \mathcal{Q}_{\mathrm{ext}}(\mathcal{Q}_{\mathrm{ext}}^T \mathcal{K}_{\mathrm{ext}} \mathcal{Q}_{\mathrm{ext}})^+ \mathcal{Q}_{\mathrm{ext}}^T$. In the block-diagonal limit ($K_{12} = 0$), the $C_4$ sub-block is
   $$\left(\mathcal{K}_{\mathrm{ext,surv}}^{-1}\right)_{C_4,C_4} = \frac{1}{M_{\mathrm{pl}}^2} K^{-1} - \frac{1}{(2\pi)^2} \Theta \left(\frac{M_{\mathrm{pl}}^2}{(2\pi)^2} \Theta^T K \Theta + \tilde Q^T K_\eta \tilde Q\right)^+ \Theta^T.$$
   The heavier decay constant is preferentially eaten:
   - **Closed-string $C_2$ odd axions** ($f_{C_2} \sim \sqrt{g_s} M_{\mathrm{pl}} \mathcal{V}^{-1/3} \gg f_{C_4} \sim M_{\mathrm{pl}} \mathcal{V}^{-2/3}$) are eaten, **restoring** the $C_4$ axions and their photon couplings ($\mathcal{R}_{\mathrm{EM}} \to 1$; verified explicitly on $B_3^{(4)}$ with $b^1 = 0.3$ where $\mathcal{R}_{\mathrm{EM}}$ jumps from $0.9597$ to $0.9970$).
   - **Open-string charged-matter phases** ($f_r \ll f_{C_4}$, e.g. $D$-term triggered Higgsing $f_r = \sqrt{2|\xi_m / q_{rm}|}$): if unpaired to photons ($\tilde q_{\mathrm{EM}} = 0$), $\mathcal{R}_{\mathrm{EM}}$ saturates at the pure-$C_4$ kinetic-mixing floor; if anomaly-paired to photons/gluons ($q_{\mathrm{EM}}^T \Theta + 2\pi \tilde q_{\mathrm{EM}}^T \tilde Q = 0$, KSVZ/DFSZ mechanism), the open-string phase **amplifies** $g_{a\gamma\gamma}$ and $m_{\mathrm{QCD}}$ by $f_{C_4}/f_r \gg 1$.

5. **Exact Electromagnetic Projection Sum Rule & Kinetic-Mixing Leakage Theorem (Theorem 5):**
   For any visible-sector electromagnetic divisor vector $q_{\mathrm{EM}}$ with unbroken massless photon ($\Theta_{\cdot,\mathrm{EM}} = 0$), the surviving canonical mass eigenstates $\varphi_I$ ($I = 1, \dots, N_{\mathrm{surv}}$) satisfy the potential-independent sum rule
   $$\sum_{I=1}^{N_{\mathrm{surv}}} g_{a\gamma\gamma, I}^2 = \frac{\alpha_{\mathrm{EM}}^2}{M_{\mathrm{pl}}^2} \, q_{\mathrm{EM}}^T K_{\mathrm{surv}}^{-1} q_{\mathrm{EM}} = \frac{\alpha_{\mathrm{EM}}^2}{M_{\mathrm{pl}}^2}\left[q_{\mathrm{EM}}^T K^{-1} q_{\mathrm{EM}} - q_{\mathrm{EM}}^T \Theta \left(\Theta^T K \Theta\right)^+ \Theta^T q_{\mathrm{EM}}\right],$$
   and identically for $q_{\mathrm{QCD}}$ ($f_{\mathrm{QCD,eff}} = f_{\mathrm{QCD}}/\mathcal{R}_{\mathrm{QCD}}$, $m_{\mathrm{QCD,eff}} = \mathcal{R}_{\mathrm{QCD}}\, m_{\mathrm{QCD}}$). Crucially:
   - **Complete decoupling** ($\mathcal{R}_{\mathrm{EM}} = 0$) occurs **if and only if** the metric-aligned condition $K^{-1} q_{\mathrm{EM}} \in \operatorname{im}(\Theta)$ holds (measure-zero in the integer flux lattice for generic real Kähler moduli $t_\star$).
   - **Direct coordinate-aligned gauging** ($\Theta = [q_{\mathrm{EM}}]$) does **not** eliminate the photon coupling; large-$h^{1,1}$ kinetic mixing leaves an exact remnant
     $$\mathcal{R}_{\mathrm{leak}} = \sqrt{1 - \frac{1}{(q_{\mathrm{EM}}^T K q_{\mathrm{EM}})(q_{\mathrm{EM}}^T K^{-1} q_{\mathrm{EM}})}} \in [0.869,\, 0.997]$$
     across all Skeleton and Tree models tested ($h^{1,1} = 35 \to 500$), preserving $87\%\text{–}99.7\%$ of $g_{\mathrm{eff}}$!

6. **Phenomenological Impact on CAST, IAXO, Chandra (`arXiv:2511.20458`) & SN1987A (`arXiv:2606.14575`) (Theorem 6):**
   - **Hidden-sector neutral lifting** ($\Theta^T q_{\mathrm{EM}} = \Theta^T q_{\mathrm{QCD}} = 0$): leaves $\mathcal{R}_{\mathrm{EM}} = \mathcal{R}_{\mathrm{QCD}} = 1$ identically, while $D$-flat restriction $\mathcal{K}_{c_2} \cap \ker(\Theta^T)$ inflates the compactification volume ($\mathcal{V}_{\mathrm{df}}/\mathcal{V}_0 \in [1.01, 6.90]$), **tightening** the CAST/Chandra/SN1987A constraints (e.g., $\mathcal{V}_{\mathrm{df}}/\mathcal{V}_0 = 2$ lowers $h_{\mathrm{SN}}^{95\%}$ from $8{,}791$ to $\approx 7{,}636$).
   - **Visible-anomalous intersecting lifting** ($\Theta^T q_{\mathrm{vis}} \neq 0$): generic intersecting fluxes yield $\mathcal{R}_{\mathrm{EM}} \in [0.09, 0.93]$ and $\mathcal{R}_{\mathrm{QCD}} \in [0.26, 1.00]$, shifting the critical $h^{1,1}$ exclusion thresholds upward by only $\mathcal{R}^{-1/2.5} \approx 1.04\text{–}1.32$ (still well below $h^{1,1} = 181{,}200$). Moreover, charging $D_{\mathrm{EM}}$ under a Stückelberg $U(1)_m$ forbids the bare QED ED3-instanton $e^{-2\pi T_{\mathrm{EM}}}$ (`arXiv:1105.3193`), **removing the QED light threshold $m_{\mathrm{QED}}$** and boosting Chandra X-ray couplings by up to $10^{15}\times$ (e.g. Tree $h^{1,1}=300$: $g_{\mathrm{Chandra}}$ rises from $2.10 \times 10^{-32}$ to $2.99 \times 10^{-16}\text{ GeV}^{-1}$).

---

## Part I. Large-$h^{1,1}$ Toric F-Theory Compactifications & Admissible Quantized $G_4$ Fluxes

### 1.1 Toric Threefold Bases, Intersection Ring, and Kähler Geometry

Let $B_3 = X_\Sigma$ be a smooth, compact, projective toric threefold defined by a complete, unimodular 3D fan $\Sigma$ in $N_{\mathbb{R}} = N \otimes \mathbb{R} \cong \mathbb{R}^3$ with $N_{\mathrm{rays}} = h^{1,1}(B_3) + 3$ primitive ray generators $\{u_\rho\}_{\rho=1}^{h^{1,1}+3} \subset \mathbb{Z}^3$ and $2 h^{1,1}(B_3) + 2$ smooth 3D cones $\sigma = (\rho_1, \rho_2, \rho_3)$ satisfying $|\det(u_{\rho_1}, u_{\rho_2}, u_{\rho_3})| = 1$. Since $B_3$ is smooth and toric, $h^{p,q}(B_3) = 0$ for $p \neq q$ (in particular $h^{2,1}(B_3) = 0$, so there are no RR bulk $C_4$ Abelian gauge fields).

Choosing any unimodular 3D cone $\sigma_0 = (e_1, e_2, e_3) \in \Sigma(3)$, the linear equivalence relations $\sum_{\rho=1}^{h^{1,1}+3} \langle m, u_\rho \rangle D_\rho \sim 0$ ($m \in M = \mathbb{Z}^3$) solve over $\mathbb{Z}$ for the three eliminated divisors in terms of the remaining $N := h^{1,1}(B_3)$ prime toric divisors $\{X_\alpha\}_{\alpha=1}^N$:
$$D_I \sim \sum_{\alpha=1}^N P_{I\alpha} X_\alpha, \qquad P \in \mathbb{Z}^{(N+3)\times N}, \qquad \sum_{I=1}^{N+3} u_I P_{I\alpha} = 0.$$
Thus $\{X_\alpha\}_{\alpha=1}^N$ is an exact $\mathbb{Z}$-basis of $H_4(B_3, \mathbb{Z}) \cong H^{1,1}(B_3, \mathbb{Z})$, with Poincaré-dual $(1,1)$-forms $\omega_\alpha \in H^{1,1}(B_3, \mathbb{Z})$ and exact integer triple intersection numbers $\kappa_{\alpha\beta\gamma} = \int_{B_3} \omega_\alpha \wedge \omega_\beta \wedge \omega_\gamma \in \mathbb{Z}$. For every prime toric divisor $D_I$:
- For distinct rays $(I, J, K)$: $\kappa^{IJK} = 1$ if $\{I, J, K\} \in \Sigma(3)$ and $0$ otherwise.
- For each 2D cone $\{I, J\}$ shared by 3D cones $\{I, J, K_1\}$ and $\{I, J, K_2\}$, the unique smooth wall relation $u_{K_1} + u_{K_2} + a u_I + b u_J = 0$ ($a, b \in \mathbb{Z}$) gives $\kappa^{IIJ} = a$, $\kappa^{IJJ} = b$.
- For each ray $I$, picking $m \in \mathbb{Z}^3$ with $\langle m, u_I \rangle = 1$ gives $\kappa^{III} = -\sum_{J \in \mathrm{Nbr}(I)} \langle m, u_J \rangle \kappa^{IIJ}$.
- As an exact topological integrity check on every constructed base, Hirzebruch–Riemann–Roch requires $\int_{B_3} c_1(B_3) \wedge c_2(B_3) = \sum_{(I,J)\in\Sigma(2)} (2 + \kappa^{IIJ} + \kappa^{IJJ}) = 24$.

Matching the conventions of *F-theory Axiverse* (`arXiv:2511.20458` App. B), we expand the base Kähler form as $J = \sum_{\alpha=1}^N t^\alpha \omega_\alpha$, giving:
$$\mathcal{V} = \frac{1}{6} \kappa_{\alpha\beta\gamma} t^\alpha t^\beta t^\gamma, \qquad \tau_\alpha = \frac{1}{2} \kappa_{\alpha\beta\gamma} t^\beta t^\gamma, \qquad t^\alpha \tau_\alpha = 3\mathcal{V},$$
and complexified Kähler coordinates $T_\alpha = \tau_\alpha + i \theta_\alpha$ where $\theta_\alpha = \int_{D_\alpha} C_4 \sim \theta_\alpha + 1$ are the $N = h^{1,1}(B_3)$ candidate $C_4$ axions. From $\mathcal{K} = -2\ln\mathcal{V} + \mathcal{K}_{\mathrm{other}}$ (`arXiv:1008.4133`, `arXiv:2511.20458` Eq. (3.17)), the kinetic term is
$$\mathcal{L}_{\mathrm{kin}} = -\frac{1}{2} M_{\mathrm{pl}}^2 \, K^{\alpha\beta} \left(\partial_\mu \tau_\alpha \partial^\mu \tau_\beta + \partial_\mu \theta_\alpha \partial^\mu \theta_\beta\right),$$
where, setting $\kappa_{\alpha\beta} := \kappa_{\alpha\beta\gamma} t^\gamma$,
$$K^{\alpha\beta} = \frac{1}{2} \frac{\partial^2 \mathcal{K}}{\partial \tau_\alpha \partial \tau_\beta} = -\frac{1}{2\mathcal{V}}\left((\kappa^{-1})^{\alpha\beta} - \frac{t^\alpha t^\beta}{2\mathcal{V}}\right), \qquad (K^{-1})_{\alpha\beta} = 2\left(\tau_\alpha \tau_\beta - \mathcal{V} \kappa_{\alpha\beta}\right).$$
Direct multiplication confirms the exact homogeneity identities used throughout:
$$K^{\alpha\beta} \tau_\beta = \frac{t^\alpha}{2\mathcal{V}}, \qquad (K^{-1})_{\alpha\beta} t^\beta = 2\mathcal{V} \tau_\alpha, \qquad K^{\alpha\beta} \tau_\alpha \tau_\beta = \frac{3}{2}, \qquad \frac{\partial \mathcal{K}}{\partial T_\alpha} = -\frac{t^\alpha}{2\mathcal{V}}.$$

### 1.2 Elliptic CY4 Weierstrass Models, Non-Higgsable Clusters & Finite-Distance Ensembles

Over $B_3$, a Weierstrass model $y^2 = x^3 + f x z^4 + g z^6$ with $f \in \Gamma(\mathcal{O}(-4K_{B_3}))$ and $g \in \Gamma(\mathcal{O}(-6K_{B_3}))$ is specified by the lattice polytopes $\mathcal{F} = \{m \in \mathbb{Z}^3 : \langle m, u_\rho\rangle \ge -4\ \forall \rho\}$ and $\mathcal{G} = \{m \in \mathbb{Z}^3 : \langle m, u_\rho\rangle \ge -6\ \forall \rho\}$. By Proposition 1 of `arXiv:2511.20458`, requiring $(0,0,0) \in \operatorname{int}(\operatorname{conv}(\mathcal{G}))$ guarantees $\operatorname{mult}_D(f,g) < (4,6)$, $\operatorname{mult}_C(f,g) < (8,12)$, and $\operatorname{mult}_p(f,g) < (12,18)$ on all toric subvarieties, keeping $Y_4$ at finite distance in moduli space.

Following `arXiv:2511.20458` §2.2, `arXiv:1706.02299`, and `arXiv:1710.11235`, we construct genuine smooth toric bases in both primary ensembles:
- **Skeleton Ensemble:** Starting from $\mathbb{P}^3$ ($h^{1,1} = 1$), iteratively applying smooth toric curve ($u_e = u_i + u_j$) and point ($u_e = u_i + u_j + u_k$) blowups preserving $(0,0,0) \in \operatorname{int}(\operatorname{conv}(\mathcal{G}))$ all the way to the terminal endpoint $h^{1,1}(B_3) = 2249$ (where our exact run reproduces Taylor–Wang's exact endpoint gauge group $E_8^{33} \times F_4^{94} \times G_2^{250} \times SU(2)^{375}$ of `arXiv:1710.11235` §4.1!).
- **Tree Ensemble:** Starting from an explicit smooth regular unimodular triangulation of the $h^{1,1} = 35$ 3D reflexive polytope $\Delta_1^\circ = \operatorname{conv}\{(-1,-1,-1), (-1,-1,5), (-1,5,-1), (1,-1,-1)\}$ (38 rays, 72 smooth 3D cones), iteratively applying height-$\le 6$ face and edge blowups (which automatically preserve $\Delta_1 \subseteq \operatorname{conv}(\mathcal{G})$) up to $h^{1,1}(B_3) = 1000$.

On each prime toric divisor $D_I$, the generic vanishing orders $\operatorname{ord}_{D_I}(f) = \min_{m\in\mathcal{F}}(\langle m, u_I\rangle + 4)$ and $\operatorname{ord}_{D_I}(g) = \min_{m\in\mathcal{G}}(\langle m, u_I\rangle + 6)$ determine the geometrically non-Higgsable gauge group $G_I \in \{SU(2), SU(3), G_2, SO(7), SO(8), F_4, E_6, E_7, E_8\}$, rank $r_I = \mathrm{rk}(G_I)$, and dual Coxeter number $c_2(G_I)$ (with $c_2 = 1$ if no NHC resides on $D_I$). To control $\alpha'$ and gauge-instanton corrections, we work inside the **dual-Coxeter stretched Kähler cone** (`arXiv:2511.20458` Eq. (A.26)):
$$\mathcal{K}_{c_2} = \left\{ J \in \mathcal{K}(B_3) \;:\; \int_C J \ge 1\ \forall \text{ toric curves } C, \quad \frac{1}{2}\int_{D_I} J \wedge J \ge c_2(G_I)\ \forall I = 1, \dots, N+3 \right\},$$
which is convex by Proposition 3 of `arXiv:2511.20458`.

For a resolved elliptic CY4 $\hat Y_4$ over $B_3$ with $h^{2,1}(\hat Y_4) = 0$, the Shioda–Tate–Wazir formula gives $h^{1,1}(\hat Y_4) = h^{1,1}(B_3) + 1 + \sum_I \mathrm{rk}(G_I) + r_{\mathrm{MW}} + N_{\mathrm{blp}}$, and the Euler characteristic satisfies $\chi(\hat Y_4) = 6(8 + h^{1,1}(\hat Y_4) + h^{3,1}(\hat Y_4))$, yielding the D3-brane tadpole budget
$$\frac{\chi(\hat Y_4)}{24} = 2 + \frac{h^{1,1}(\hat Y_4) + h^{3,1}(\hat Y_4)}{4}.$$

### 1.3 Abelian Gauge Sectors & Exact Admissible Quantized $G_4$ Fluxes

Over a toric base $B_3$ ($h^{2,1}(B_3) = 0$), all 4D Abelian gauge fields $A_\mu^m$ ($m = 1, \dots, n_A$) arise from expanding the M-theory 3-form $C_3 = \frac{1}{2\pi} \sum_m A^m \wedge \omega_m + \dots$ along three classes of 2-forms $\omega_m$ on $\hat Y_4$ (`arXiv:1008.4133`, `arXiv:1107.3842`, `arXiv:1806.01854`):
1. **Cartan resolution divisors** $\omega_{(iI)} = E_{iI} \in H^{1,1}(\hat Y_4, \mathbb{Z})$ ($i = 1, \dots, r_I$) over NHC/tuned 7-brane divisors $\Sigma_I = D_I$, obeying (`arXiv:1806.01854` Eq. (3.13)):
   $$\int_{\hat Y_4} E_{iI} \wedge E_{jJ} \wedge \pi^*\omega_\alpha \wedge \pi^*\omega_\beta = -\delta_{IJ} \, \mathfrak{C}^I_{ij} \int_{\Sigma_I} \omega_\alpha \wedge \omega_\beta = -\delta_{IJ} \, \mathfrak{C}^I_{ij} \, (M_{\Sigma_I})_{\alpha\beta},$$
   where $\mathfrak{C}^I_{ij} = \frac{|\alpha_{\max}|^2}{|\alpha_j|^2} C^I_{ij}$ is the symmetrized Cartan bilinear form (always a symmetric, **even-diagonal**, positive-definite integer matrix: e.g. $\mathfrak{C}(G_2) = \bigl(\begin{smallmatrix} 6 & -3 \\ -3 & 2 \end{smallmatrix}\bigr)$, $\det = 3$; $\mathfrak{C}(F_4)$ has diagonal $(2,2,4,4)$, $\det = 4$; $\mathfrak{C}(E_8)$ has $\det = 1$).
2. **Mordell–Weil Shioda classes** $\omega_A = \sigma(s_A) \in H^{1,1}(\hat Y_4, \mathbb{Q})$ ($A = 1, \dots, r_{\mathrm{MW}}$) of independent rational sections $s_A$ (`arXiv:1806.01854` §7.1), with base height-pairing divisors $b_{AB} = -\pi_*(\sigma(s_A)\cdot \sigma(s_B))$:
   $$\int_{\hat Y_4} \sigma(s_A) \wedge \sigma(s_B) \wedge \pi^*\omega_\alpha \wedge \pi^*\omega_\beta = -\int_{B_3} b_{AB} \wedge \omega_\alpha \wedge \omega_\beta = -(M_{b_{AB}})_{\alpha\beta}.$$
   Note that at large $h^{1,1}(B_3)$ in the Skeleton/Tree endpoints, $h^{3,1}(\hat Y_4) = \mathcal{O}(1)$ (e.g. $h^{3,1} = 2\text{–}12$), severely limiting complex-structure tunings so that $r_{\mathrm{MW}} = \mathcal{O}(1) \ll \sum_I \mathrm{rk}(G_I)$.
3. **Non-harmonic diagonal $U(1)$ 2-forms** $\tw_{0A}$ (`arXiv:1107.3842` §3.2) present in orientifold/Sen limits with $h^{1,1}_- > 0$, which gauge $C_2$ odd axions geometrically via $d\tw_{0A} = N_A C_A^a \alpha_a$ and $C_4$ axions via flux; these necessarily couple to non-$C_4$ axions and are treated in full in Part III.

Consider a vertical Abelian gauge flux
$$G_4 = \sum_{I} \sum_{i=1}^{r_I} \pi^* F_{iI} \wedge E_{iI} + \sum_{A=1}^{r_{\mathrm{MW}}} \pi^* F_A \wedge \sigma(s_A), \qquad F_{iI} = f_{iI}^\beta \omega_\beta,\quad F_A = f_A^\beta \omega_\beta.$$

**Theorem 1 (Admissibility Conditions & Exact $C_4$ Stückelberg Charges).**
*The flux $G_4$ defines a consistent 4D $\mathcal{N}=1$ F-theory vacuum with gaugings confined to the $C_4$ sector ($\langle \Phi_r \rangle = 0$) and unbroken visible gauge group $G_{\mathrm{vis}}$ if and only if:*
1. **Poincaré transversality & visible gauge invariance:** $\int_{\hat Y_4} G_4 \wedge S_0 \wedge \pi^*\omega_\alpha = 0$ and $\int_{\hat Y_4} G_4 \wedge \pi^*\omega_\alpha \wedge \pi^*\omega_\beta = 0$ hold identically for all $E_{iI}, \sigma(s_A)$ by $S_0 \cdot E_{iI} = S_0 \cdot \sigma(s_A) = 0$ and $\pi_* E_{iI} = \pi_* \sigma(s_A) = 0$. Leaving $G_{\mathrm{vis}}$ unbroken (and $U(1)_{\mathrm{EM}}$ strictly massless) requires setting pullback Cartan fluxes $f_{i,\mathrm{vis}} = 0$ along unbroken visible generators (while any GUT breaking to $U(1)_Y$ uses a remainder flux in $H^{2,2}_{\mathrm{rem}}(\hat Y_4)$ with $\iota_* F_Y = 0 \in H_2(B_3)$, inducing zero Stückelberg mass for the photon).
2. **Witten / Freed–Witten quantization:** $G_4 + \frac{1}{2} c_2(\hat Y_4) \in H^4(\hat Y_4, \mathbb{Z})$. On each smooth toric surface $\Sigma_I$, adjunction $-2 = (K_{\Sigma_I} + C_{IJ})\cdot_{\Sigma_I} C_{IJ}$ implies $K_{\Sigma_I}\cdot C_{IJ} \equiv C_{IJ}^2 = \kappa^{IJJ} \pmod 2$; hence $\Sigma_I$ is spin iff $\kappa^{IJJ} \in 2\mathbb{Z}$ for all $J \in \mathrm{Nbr}(I)$. Integral classes $f_{iI} \in \mathbb{Z}^N$ satisfy quantization whenever $c_2(\hat Y_4)$ is even along the Cartan resolution classes (always on spin $\Sigma_I$ and for even shifts), while non-spin Freed–Witten shifts allow $f_{iI} \in \mathbb{Z}^N + \frac{1}{2}\delta_{iI}$.
3. **Exact 11D Chern–Simons gauging & charge matrix:** Reducing $S_{11} = -2\pi \int (\frac{1}{2} G_4 \wedge * G_4 + \frac{1}{6} C_3 \wedge G_4 \wedge G_4)$ with $C_3 = \frac{1}{2\pi} A^m \wedge \omega_m + A^\alpha \wedge \pi^*\omega_\alpha$ gives the 3D cross term $-\Theta_{\alpha m} \int A^m \wedge F^\alpha$, where
   $$\Theta_{\alpha m} := \int_{\hat Y_4} \pi^*\omega_\alpha \wedge \omega_m \wedge G_4, \qquad \Theta_{\alpha,(iI)} = -\sum_{j=1}^{r_I} \mathfrak{C}^I_{ij} (M_{\Sigma_I} f_{jI})_\alpha, \qquad \Theta_{\alpha,A} = -\sum_{B=1}^{r_{\mathrm{MW}}} (M_{b_{AB}} f_B)_\alpha.$$
   Dualizing $F^\alpha$ with Lagrange multiplier $2\pi \theta_\alpha dF^\alpha$ (matching period $\theta_\alpha \sim \theta_\alpha + 1$) and lifting to 4D yields the exact gauge-covariant derivative
   $$D_\mu \theta_\alpha = \partial_\mu \theta_\alpha + \frac{\Theta_{\alpha m}}{2\pi} A_\mu^m, \qquad \delta \theta_\alpha = -\frac{\Theta_{\alpha m}}{2\pi} \Lambda^m.$$
   *Independent checks:* Under $\delta \theta_\alpha = -\frac{\Theta_{\alpha m}}{2\pi} \Lambda^m$, an ED3/M5-instanton $e^{-2\pi T_\alpha}$ acquires exact integer $U(1)_m$ charge $+\Theta_{\alpha m} = \int_{\pi^{-1}(D_\alpha)} \omega_m \wedge G_4$ (`arXiv:1105.3193`), and the gauge theta term $-\frac{1}{4}(\frac{b_{IJ}^\alpha \theta_\alpha}{2\pi}) F^I \tilde F^J$ cancels the 1-loop mixed anomaly with exact integer coefficient $\mathcal{A}_{mIJ} = -b_{IJ}^\alpha \Theta_{\alpha m}$.
4. **Primitivity, $D$-term flatness & positivity of $N_{\mathrm{flux}}$:** The 4D Fayet–Iliopoulos $D$-term is $D_m = -\frac{M_{\mathrm{pl}}^2}{2\pi} K_{T_\alpha} \Theta_{\alpha m} = \frac{M_{\mathrm{pl}}^2}{4\pi \mathcal{V}} t^\alpha \Theta_{\alpha m}$. Vanishing $D$-terms with $\langle \Phi_r \rangle = 0$ require $t \in \ker(\Theta^T) \cap \mathcal{K}_{c_2}$. Because $\Theta^T(\lambda t) = 0$ is homogeneous, $\ker(\Theta^T) \cap \mathcal{K}_{c_2} \neq \varnothing \iff \ker(\Theta^T) \cap \mathcal{K}_1 \neq \varnothing$. Furthermore, by the Hodge Index Theorem on every smooth projective surface $\Sigma_I$ (`arXiv:2511.20458` Lemma 1), $M_{\Sigma_I}$ has exact signature $(1, \rho(\Sigma_I)-1)$ with positive direction along $J|_{\Sigma_I}$ ($t^T M_{\Sigma_I} t = 2\tau_{\Sigma_I} > 0$). Thus $t^T \Theta = 0$ forces every flux $F_{iI}|_{\Sigma_I}$ into the negative-definite subspace $J|_{\Sigma_I}^\perp$, automatically guaranteeing strict positivity of the D3-brane tadpole contribution:
   $$N_{\mathrm{flux}} := \frac{1}{2} \int_{\hat Y_4} G_4 \wedge G_4 = -\frac{1}{2}\sum_I \sum_{i,j=1}^{r_I} \mathfrak{C}^I_{ij} \left(f_{iI}^T M_{\Sigma_I} f_{jI}\right) - \frac{1}{2}\sum_{A,B=1}^{r_{\mathrm{MW}}} f_A^T M_{b_{AB}} f_B > 0,$$
   and tadpole cancellation requires $N_{D3} = \frac{\chi(\hat Y_4)}{24} - N_{\mathrm{flux}} \ge 0$.
5. **Protection of the universal volume axion:** Since $K^{\alpha\beta}\tau_\beta = \frac{t^\alpha}{2\mathcal{V}}$, every $D$-flat charge column satisfies $\tau^T K \Theta_{\cdot, m} = \frac{1}{2\mathcal{V}} t^T \Theta_{\cdot, m} = 0$. Therefore $\operatorname{rank}(\Theta) \le h^{1,1}(B_3) - 1$ strictly, and the universal volume axion direction $\vec\tau$ can never be eaten by any $D$-flat $C_4$-sector gauging. $\square$

---

## Part II. Pure $C_4$-Sector Gaugings: Vector Masses & Universal Surviving-Fraction Bounds

### 2.1 Exact Stückelberg Vector Mass Matrix & $\mathcal{N}=1$ SUSY Saxion Degeneracy

From the 11D M-theory kinetic term $-\frac{2\pi}{2}\int dC_3 \wedge *dC_3$ with $C_3 = \frac{1}{2\pi} A^m \wedge \omega_m$, the F-theory limit gives the 4D Abelian gauge kinetic matrix (`arXiv:1806.01854` §7.2):
$$\mathcal{L}_{4\mathrm{D}} \supset -\frac{1}{2} M_{\mathrm{pl}}^2 K^{\alpha\beta}\left(\partial_\mu \theta_\alpha + \frac{\Theta_{\alpha m}}{2\pi} A_\mu^m\right)\left(\partial^\mu \theta_\beta + \frac{\Theta_{\beta n}}{2\pi} A^{\mu n}\right) - \frac{1}{4} G_{mn} F_{\mu\nu}^m F^{n\,\mu\nu},$$
with $G_{mn} = \mathrm{Re}\, f_{mn} = \frac{1}{2\pi} b_{mn}^\alpha \tau_\alpha$ ($G_{(iI),(jJ)} = \delta_{IJ} \frac{\tau_{\Sigma_I}}{2\pi} \mathfrak{C}^I_{ij}$ for Cartan $U(1)$s, consistent with $\alpha_{\mathrm{YM}}^{-1} = \tau_{\Sigma_I}$ in coroot normalization; $G_{AB} = \frac{1}{2\pi}\mathrm{vol}(b_{AB})$ for Mordell–Weil $U(1)$s).

**Theorem 2 (Canonical Vector & Saxion Mass Spectra).**
*Let $K^{-1} = L L^T$ (Cholesky factorization), $\widehat{\Theta} := L^{-1}\Theta \in \mathbb{R}^{N \times n_A}$, and $r := \operatorname{rank}(\Theta) = \operatorname{rank}(\widehat{\Theta})$. Passing to canonical gauge fields $\hat A_\mu = G^{1/2} A_\mu$ and canonical $C_4$ scalars $(\sigma, \phi) = M_{\mathrm{pl}} L^{-1} (\tau, \theta)$, the canonical vector mass-squared matrix and $D$-term saxion mass-squared matrix around any $D$-flat point $t_\star \in \ker(\Theta^T) \cap \mathcal{K}_{c_2}$ are:*
$$M_V^2 = \frac{M_{\mathrm{pl}}^2}{(2\pi)^2} G^{-1/2} \left(\Theta^T K \Theta\right) G^{-1/2} = \frac{M_{\mathrm{pl}}^2}{(2\pi)^2} \left(\widehat{\Theta} G^{-1/2}\right)^T \left(\widehat{\Theta} G^{-1/2}\right),$$
$$M_{\mathrm{sax}}^2 = \frac{M_{\mathrm{pl}}^2}{(2\pi)^2} \left(\widehat{\Theta} G^{-1/2}\right)\left(\widehat{\Theta} G^{-1/2}\right)^T.$$
*Consequently, $M_V^2$ and $M_{\mathrm{sax}}^2$ share the exact same $r$ strictly positive eigenvalues $\{M_{V,1}^2, \dots, M_{V,r}^2\}$ (reflecting 4D $\mathcal{N}=1$ supersymmetric massive vector multiplets), while $n_A - r$ Abelian vectors remain massless and $N_{\mathrm{surv}} = N - r = \dim\ker(\Theta^T)$ chiral multiplets $(T_{\mathrm{surv}})$ remain $D$-flat.*

*Proof:* Differentiating $D_m = \frac{M_{\mathrm{pl}}^2}{4\pi \mathcal{V}} t^\alpha \Theta_{\alpha m}$ using $\partial_{\tau_\alpha}\!\left(\frac{t^\beta}{2\mathcal{V}}\right) = -\frac{1}{2}\partial_{\tau_\alpha}\partial_{\tau_\beta}\mathcal{K} = -K^{\alpha\beta}$ gives $\partial_{\tau_\alpha} D_m = -\frac{M_{\mathrm{pl}}^2}{2\pi} K^{\alpha\gamma}\Theta_{\gamma m}$. Expanding $V_D = \frac{1}{2} G^{mn} D_m D_n$ around $D_m(t_\star) = 0$ yields $\partial_{\tau_\alpha}\partial_{\tau_\beta} V_D = \frac{M_{\mathrm{pl}}^4}{(2\pi)^2} K^{\alpha\gamma} \Theta_{\gamma m} G^{mn} \Theta_{\delta n} K^{\delta\beta}$. Converting to canonical saxions $\sigma = M_{\mathrm{pl}} L^{-1} \tau$ gives $M_{\mathrm{sax}}^2 = M_{\mathrm{pl}}^{-2} L^T (\partial^2 V_D) L = \frac{M_{\mathrm{pl}}^2}{(2\pi)^2} \widehat{\Theta} G^{-1} \widehat{\Theta}^T$. For any real matrix $B := \frac{M_{\mathrm{pl}}}{2\pi} \widehat{\Theta} G^{-1/2}$, $B^T B = M_V^2$ and $B B^T = M_{\mathrm{sax}}^2$ have identical nonzero spectra. $\square$

### 2.2 Exact Universal Lower Bounds on the Surviving Fraction $f_{\mathrm{surv}}$

The surviving fraction of $C_4$ axions is
$$f_{\mathrm{surv}} := \frac{\dim\ker(\Theta^T)}{h^{1,1}(B_3)} = 1 - \frac{\operatorname{rank}(\Theta)}{h^{1,1}(B_3)}.$$
We prove two sharp, universal structural bounds that dramatically tighten the naive Cartan-rank estimate $f_{\mathrm{surv}} \ge 1 - \mathrm{rk}(G)/h^{1,1}(B_3)$ of `arXiv:2511.20458` Eq. (3.3).

**Theorem 3A (Hodge-Index Surface-Pullback Bottleneck).**
*For any primitive ($D$-term flat) Cartan $G_4$ flux on a smooth toric base $B_3$ with NHC divisors $\{\Sigma_I\}$ and $r_{\mathrm{MW}}$ Mordell–Weil $U(1)$s, let $\rho(\Sigma_I) := \operatorname{rank}(M_{\Sigma_I}) \le h^{1,1}(\Sigma_I) = d_I - 2$ (where $d_I$ is the fan valency of ray $u_I$). Then the rank contributed by divisor $\Sigma_I$ satisfies*
$$k_I := \operatorname{rank}\!\left(\Theta|_{\Sigma_I}\right) \le \min\!\big(\mathrm{rk}(G_I),\; \rho(\Sigma_I) - 1\big),$$
*and therefore*
$$\operatorname{rank}(\Theta) \le \min\!\left(h^{1,1}(B_3) - 1,\; \sum_I \min\!\big(\mathrm{rk}(G_I),\; \rho(\Sigma_I) - 1\big) + r_{\mathrm{MW}}\right).$$
*In particular, any NHC divisor with $\Sigma_I \cong \mathbb{P}^2$ ($d_I = 3, \rho(\Sigma_I) = 1$) has **zero** primitive $C_4$-lifting capacity, and any Hirzebruch divisor $\Sigma_I \cong \mathbb{F}_n$ ($d_I = 4, \rho(\Sigma_I) = 2$) can lift at most $1$ axion regardless of $\mathrm{rk}(G_I)$.*

*Proof:* For fixed $I$, every column $\Theta_{\cdot,(iI)} = -M_{\Sigma_I}\!\left(\sum_j \mathfrak{C}^I_{ij} f_{jI}\right)$ lies in $\operatorname{im}(M_{\Sigma_I}) \cap t_\star^\perp$. Since $t_\star^T M_{\Sigma_I} t_\star = 2\tau_{\Sigma_I} > 0$, $M_{\Sigma_I} t_\star \in \operatorname{im}(M_{\Sigma_I})$ has strictly positive inner product with $t_\star$, so $\dim(\operatorname{im}(M_{\Sigma_I}) \cap t_\star^\perp) = \rho(\Sigma_I) - 1$. Since there are only $\mathrm{rk}(G_I)$ columns on $\Sigma_I$, $k_I \le \min(\mathrm{rk}(G_I), \rho(\Sigma_I) - 1)$. Summing over $I$ and adding at most $r_{\mathrm{MW}}$ Mordell–Weil columns (and combining with Theorem 1(5)) gives the bound. $\square$

**Theorem 3B (Integer-Eigenvalue AM–GM & Serre Mod-8 Lattice–Tadpole Theorem).**
*For any admissible **integral** primitive Cartan flux $G_{4,I} = \sum_{i=1}^{r_I} \pi^* F_{iI} \wedge E_{iI}$ ($F_{iI} \in H^{1,1}(B_3, \mathbb{Z})$) on $\Sigma_I$ with $k_I = \operatorname{rank}(\Theta|_{\Sigma_I}) \ge 1$, the D3-brane tadpole contribution $N_{\mathrm{flux}}(\Sigma_I) = \frac{1}{2}\int_{\hat Y_4} G_{4,I} \wedge G_{4,I} \in \mathbb{Z}_{>0}$ obeys the sharp lower bounds:*
$$N_{\mathrm{flux}}(\Sigma_I) \ge \mu_{\min}(G_I, k_I) := \begin{cases} k_I, & G_I \in \{SU(2), SU(3), G_2, SO(7)\}, \\ \lfloor k_I / 2 \rfloor + 1, & 1 \le k_I \le 7 \text{ and } G_I \in \{SO(8), F_4, E_6, E_7, E_8\}, \\ 4, & k_I = 8 \text{ (only } G_I = E_8\text{)}, \end{cases}$$
*and at full rank $k_I = r_I$, $N_{\mathrm{flux}}(\Sigma_I) \ge \left\lceil \frac{r_I}{2} (\det \mathfrak{C}^{G_I})^{1/r_I} \right\rceil$. Consequently, any integral primitive Cartan flux satisfies*
$$\sum_I \mu_{\min}(G_I, k_I) \le \frac{\chi(\hat Y_4)}{24},$$
*which yields a strictly positive universal lower bound $f_{\mathrm{surv}} \ge f_{\mathrm{surv}}^{\mathrm{(tad)}}$ for all large-$h^{1,1}$ bases. (For half-integer Witten-shifted fluxes $2F_{iI} \in H^{1,1}(B_3,\mathbb{Z})$ on non-spin divisors, replacing $S_I \mapsto 4 S_I$ replaces $\mu_{\min}$ by $\frac{1}{4}\mu_{\min}$.)*

*Proof:* Define the $r_I \times r_I$ symmetric integer Gram matrix $(S_I)_{ij} := -f_{iI}^T M_{\Sigma_I} f_{jI} \in \mathbb{Z}$. By primitivity ($t_\star^T M_{\Sigma_I} f_{iI} = 0$) and the Hodge Index Theorem, $-M_{\Sigma_I}|_{t_\star^\perp}$ is positive definite on $\operatorname{im}(M_{\Sigma_I}) \cap t_\star^\perp$, so $S_I \succeq 0$ and $\operatorname{rank}(S_I) = \operatorname{rank}(M_{\Sigma_I} \mathbf{f}_I) = \operatorname{rank}(\Theta|_{\Sigma_I}) = k_I$. Because $\mathfrak{C}^I$ is symmetric positive definite with even diagonal and integer entries, $N_{\mathrm{flux}}(\Sigma_I) = \frac{1}{2}\operatorname{Tr}(\mathfrak{C}^I S_I) \in \mathbb{Z}_{>0}$, and $A := \mathfrak{C}^I S_I \in \mathbb{Z}^{r_I \times r_I}$ is similar to the symmetric PSD matrix $(\mathfrak{C}^I)^{1/2} S_I (\mathfrak{C}^I)^{1/2}$, hence has $k_I$ strictly positive real eigenvalues $\mu_1, \dots, \mu_{k_I} > 0$ and $r_I - k_I$ zero eigenvalues. Since $A$ has integer entries, its $k_I$-th elementary symmetric polynomial $e_{k_I}(A) = \prod_{a=1}^{k_I} \mu_a = \sum_{|K|=k_I} \det(A_{K,K}) \in \mathbb{Z}_{\ge 1}$. By AM–GM:
$$\operatorname{Tr}(\mathfrak{C}^I S_I) = \sum_{a=1}^{k_I} \mu_a \ge k_I \left(e_{k_I}(A)\right)^{1/k_I} \ge k_I \implies N_{\mathrm{flux}}(\Sigma_I) \ge \frac{k_I}{2}.$$
At $k_I = r_I$, $e_{r_I}(A) = \det(\mathfrak{C}^I)\det(S_I) \ge \det(\mathfrak{C}^I)$, giving $N_{\mathrm{flux}}(\Sigma_I) \ge \lceil \frac{r_I}{2} (\det \mathfrak{C}^I)^{1/r_I} \rceil$, which evaluates directly to $1, 2, 2, 3, 3, 3, 4, 4, 4$ for $SU(2), SU(3), G_2, SO(7), SO(8), F_4, E_6, E_7, E_8$ (in particular $\ge k_I$ for $SU(2), SU(3), G_2, SO(7)$ at all $k_I$; note $k_I = 1$ always gives $S_I = d \mathbf{v}\mathbf{v}^T$ with $\frac{d}{2}\mathbf{v}^T\mathfrak{C}^I\mathbf{v} \ge 1$).

Crucially, suppose equality $N_{\mathrm{flux}}(\Sigma_I) = k_I / 2$ holds for some even $k_I \in \{2, 4, 6, 8\}$. Equality in AM–GM forces $\mu_1 = \dots = \mu_{k_I} = 1$, hence $A^2 = A$ (since $A$ is diagonalizable), i.e., $S_I \mathfrak{C}^I S_I = S_I$. Let $W \in \mathbb{Z}^{r_I \times k_I}$ be a $\mathbb{Z}$-basis of the saturated sublattice $\Lambda := \operatorname{im}_{\mathbb{R}}(S_I) \cap \mathbb{Z}^{r_I} \cong \mathbb{Z}^{k_I}$; then $S_I = W \hat S W^T$ with $\hat S \in \mathbb{Z}^{k_I \times k_I}$ positive definite, and $S_I \mathfrak{C}^I S_I = S_I$ implies $(W^T \mathfrak{C}^I W) \hat S = I_{k_I}$, hence $\det(W^T \mathfrak{C}^I W) = 1$. Thus $(\Lambda, W^T \mathfrak{C}^I W)$ is an **even unimodular positive-definite lattice** of rank $k_I$. By the classification of even unimodular lattices (Serre), such a lattice exists **if and only if $k_I \equiv 0 \pmod 8$**. Therefore, for all $1 \le k_I \le 7$, $N_{\mathrm{flux}}(\Sigma_I) > k_I/2$, and since $N_{\mathrm{flux}}(\Sigma_I) \in \mathbb{Z}$, we obtain $N_{\mathrm{flux}}(\Sigma_I) \ge \lfloor k_I/2 \rfloor + 1$. At $k_I = 8$ on $E_8$, $S_I = (\mathfrak{C}^{E_8})^{-1} \in \mathbb{Z}^{8\times 8}$ saturates $N_{\mathrm{flux}} = 4$ identically. $\square$

---

## Part III. Exact Mixing When Other Axions Participate ($C_2$ Odd Axions & Charged-Matter Phases)

Suppose $N_{\mathrm{ext}}$ additional axionic fields $\eta \in \mathbb{R}^{N_{\mathrm{ext}}}$ couple alongside the $N$ $C_4$ axions $\theta$ to the same $n_A$ Abelian gauge fields $A_\mu^m$:
- **Class A (Closed-string $C_2$ odd axions $c^a$ from $h^{1,1}_-(X_3)$ / non-harmonic 3-forms $(\alpha_a,\beta^a)$ of `arXiv:1107.3842`):** Gauge-covariant derivatives $D_\mu c^a = \partial_\mu c^a - Q^a{}_m A_\mu^m$ (purely geometric wrapping numbers) and $D_\mu \theta_\alpha = \partial_\mu \theta_\alpha + \frac{\Theta_{\alpha m}}{2\pi} A_\mu^m$ (flux-induced), with $C_2$ kinetic scale $K_{C_2} \sim g_s \mathcal{V}^{-2/3} \gg K_{C_4} \sim \mathcal{V}^{-4/3}$ and $B_2$-induced off-diagonal kinetic mixing $K_{\alpha a} = -b^c \mathcal{K}_{\alpha c d} \dots$ from $T_\alpha = \tau_\alpha + i(c_\alpha - \mathcal{K}_{\alpha bc} c^b b^c) + \dots$ (`arXiv:1107.3842` Eq. (2.17)).
- **Class B (Open-string charged-matter phases $\Phi_r = v_r e^{i\vartheta_r}$):** Physical decay constants $f_r = \sqrt{2 K_{r\bar r}}\, v_r$ and integer charges $q_{rm} \in \mathbb{Z}$, $D_\mu \vartheta_r = \partial_\mu \vartheta_r - q_{rm} A_\mu^m$. Whenever a non-primitive $G_4$ flux generates a nonzero FI parameter $\xi_m = \frac{M_{\mathrm{pl}}^2}{4\pi\mathcal{V}} t^\alpha \Theta_{\alpha m} \neq 0$, $D$-term flatness $\sum_r q_{rm} \frac{f_r^2}{2} + \xi_m = 0$ dynamically triggers $v_r \neq 0$ with $f_r \sim \sqrt{|\xi_m|}$.

**Theorem 4 (Unified Extended Projection & Schur-Complement Restoration Theorem).**
*Assemble $\Xi = (\theta,\, \eta)^T \in \mathbb{R}^{N + N_{\mathrm{ext}}}$, symmetric positive-definite kinetic matrix $\mathcal{K}_{\mathrm{ext}} = \bigl(\begin{smallmatrix} M_{\mathrm{pl}}^2 K & M_{\mathrm{pl}} K_{12} \\ M_{\mathrm{pl}} K_{12}^T & K_\eta \end{smallmatrix}\bigr)$, and charge matrix $\mathcal{Q}_{\mathrm{ext}} = \bigl(\begin{smallmatrix} \frac{1}{2\pi}\Theta \\ \tilde Q \end{smallmatrix}\bigr)$. Then:*
1. *The exact extended vector mass-squared matrix is $M_{V,\mathrm{ext}}^2 = G^{-1/2} (\mathcal{Q}_{\mathrm{ext}}^T \mathcal{K}_{\mathrm{ext}} \mathcal{Q}_{\mathrm{ext}}) G^{-1/2} \succeq M_{V, C_4}^2$ (strictly increasing in Loewner order when $K_{12} = 0$).*
2. *The total number of surviving light axions is $N_{\mathrm{surv,tot}} = N + N_{\mathrm{ext}} - \operatorname{rank}(\mathcal{Q}_{\mathrm{ext}})$, and the exact surviving inverse kinetic metric on $\Xi$ is*
   $$\mathcal{K}_{\mathrm{ext,surv}}^{-1} = \mathcal{K}_{\mathrm{ext}}^{-1} - \mathcal{Q}_{\mathrm{ext}} \left(\mathcal{Q}_{\mathrm{ext}}^T \mathcal{K}_{\mathrm{ext}} \mathcal{Q}_{\mathrm{ext}}\right)^+ \mathcal{Q}_{\mathrm{ext}}^T, \qquad \mathcal{Q}_{\mathrm{ext}}^T \mathcal{K}_{\mathrm{ext}} \mathcal{K}_{\mathrm{ext,surv}}^{-1} = 0.$$
3. *For block-diagonal kinetic terms ($K_{12} = 0$), the $C_4$ sub-block reduces in closed form to*
   $$\left(\mathcal{K}_{\mathrm{ext,surv}}^{-1}\right)_{C_4, C_4} = \frac{1}{M_{\mathrm{pl}}^2} K^{-1} - \frac{1}{(2\pi)^2} \Theta \left(\frac{M_{\mathrm{pl}}^2}{(2\pi)^2}\Theta^T K \Theta + \tilde Q^T K_\eta \tilde Q\right)^+ \Theta^T.$$
   *Consequently:*
   - *When $f_{\mathrm{ext}} \gg f_{C_4}$ (generic **$C_2$ odd axions**, where $f_{C_2}/f_{C_4} \sim \sqrt{g_s}\mathcal{V}^{1/3} \gg 1$, or high-scale Higgsing), $\tilde Q^T K_\eta \tilde Q$ dominates the inverse, the extra axion $\eta$ is eaten, and $\left(\mathcal{K}_{\mathrm{ext,surv}}^{-1}\right)_{C_4,C_4} \to M_{\mathrm{pl}}^{-2} K^{-1}$, **restoring** the $C_4$ axions and their original photon/gluon couplings.*
   - *When $f_{\mathrm{ext}} \ll f_{C_4}$ (low-scale charged-matter Higgsing $v_r \ll f_{C_4}$), the $C_4$ axion is eaten and the surviving mode is $\eta$-dominated with $f_{\mathrm{surv}}^{-2} \approx f_{C_4}^{-2} + f_r^{-2} \approx f_r^{-2}$. If $\eta$ carries no direct photon anomaly ($\tilde q_{\mathrm{EM}} = 0$), the $C_4$-induced photon coupling saturates at its pure-$C_4$ kinetic-mixing value; if $\eta$ is **anomaly-paired** to photons/gluons ($q_{\mathrm{EM}}^T \Theta + 2\pi \tilde q_{\mathrm{EM}}^T \tilde Q = 0$, KSVZ/DFSZ mechanism), the gauge-invariant coupling vector $q_{\mathrm{ext}} = (q_{\mathrm{EM}}, \tilde q_{\mathrm{EM}})^T \in \ker(\mathcal{Q}_{\mathrm{ext}}^T)$ yields*
     $$g_{\mathrm{eff,no\text{-}cut}}^2 = \frac{\alpha_{\mathrm{EM}}^2}{M_{\mathrm{pl}}^2} q_{\mathrm{EM}}^T K^{-1} q_{\mathrm{EM}} + \alpha_{\mathrm{EM}}^2 \tilde q_{\mathrm{EM}}^T K_\eta^{-1} \tilde q_{\mathrm{EM}},$$
     *which **enhances** $g_{a\gamma\gamma}$ and $m_{\mathrm{QCD}}$ by $\sim f_{C_4}/f_r \gg 1$!* $\square$

---

## Part IV. Nonperturbative Potentials, Visible-Sector Embeddings & Axion–Photon Bounds

### 4.1 Surviving Potential, Exact Electromagnetic Sum Rule & Kinetic-Mixing Leakage Theorem

Following `arXiv:2511.20458` App. B and `arXiv:2606.14575` Eq. (4), we specify a consistent visible-sector embedding on an intersecting pair of prime toric NHC divisors $(D_{\mathrm{QCD}}, D_{\mathrm{EM}})$ with $G_{\mathrm{QCD}} \supseteq SU(3)$ (generically $G_2$ or $SU(3)$) and $G_{\mathrm{EM}} = SU(2)$ broken to massless $U(1)_{\mathrm{EM}}$ by a remainder flux ($\Theta_{\cdot,\mathrm{EM}} = 0$), selecting pairs with $\alpha_{\mathrm{EM,UV}}^{-1} = \tau_{\mathrm{EM}} \in [19.5, 50]$ where available, and setting all pullback fluxes on $D_{\mathrm{QCD}}$ and $D_{\mathrm{EM}}$ to zero. The nonperturbative potential is
$$V(\theta) = \sum_{I=1}^{N+3} \Lambda_I^4 \left[1 - \cos\!\left(2\pi P_{I\alpha} \theta^\alpha\right)\right], \qquad \Lambda_I^4 = \begin{cases} (75.5\text{ MeV})^4, & I = \mathrm{QCD}, \\ \frac{g_s^4}{128} \frac{8\pi W_0}{\mathcal{V}^2} \frac{\tau_I}{c_2(D_I)} e^{-2\pi \tau_I / c_2(D_I)} M_{\mathrm{pl}}^4, & I \neq \mathrm{QCD}, \end{cases}$$
with $g_s = W_0 = \mathcal{A}_I = 1$ (and $c_2(D_{\mathrm{EM}}) = 1$ for the QED ED3-instanton of `arXiv:2511.20458` §3.1). Crucially, under $U(1)_m$ gauge invariance (`arXiv:1105.3193`), an unfluxed bare superpotential term $e^{-2\pi P_I^T T / c_2(D_I)}$ is allowed only when $P_I^T \Theta = 0$; charged terms ($P_I^T \Theta \neq 0$) vanish identically at $\langle \Phi_r \rangle = 0$ (`strict_neutral_W`), or enter suppressed by charged-matter VEV insertions when $\langle \Phi_r \rangle \neq 0$.

Let $U_{\mathrm{surv}} \in \mathbb{R}^{N \times N_{\mathrm{surv}}}$ have orthonormal columns spanning $\ker(\widehat{\Theta}^T)$ ($L_{\mathrm{surv}} := L U_{\mathrm{surv}}$). In unitary gauge, $\theta|_{\mathrm{surv}} = \frac{1}{M_{\mathrm{pl}}} L_{\mathrm{surv}} \phi_{\mathrm{surv}}$, and diagonalizing the surviving mass-squared matrix by an orthogonal matrix $H_{\mathrm{surv}}$ gives mass eigenstates $\varphi = H_{\mathrm{surv}}^T \phi_{\mathrm{surv}}$ with masses $m_{a,I}$ and canonical axion–photon couplings
$$g_{a\gamma\gamma, I} = \frac{\alpha_{\mathrm{EM,IR}}}{M_{\mathrm{pl}}} \left(q_{\mathrm{EM}}^T L_{\mathrm{surv}} H_{\mathrm{surv}}\right)_I, \qquad \alpha_{\mathrm{EM,IR}} \simeq \frac{1}{137.036}.$$

**Theorem 5 (Electromagnetic Projection Sum Rule & Kinetic-Mixing Leakage Theorem).**
*Independent of the nonperturbative potential $V(\theta)$, the surviving axion–photon couplings obey:*
$$g_{\mathrm{eff,no\text{-}cut}}^2 := \sum_{I=1}^{N_{\mathrm{surv}}} g_{a\gamma\gamma, I}^2 = \frac{\alpha_{\mathrm{EM,IR}}^2}{M_{\mathrm{pl}}^2} \left[q_{\mathrm{EM}}^T K^{-1} q_{\mathrm{EM}} - q_{\mathrm{EM}}^T \Theta \left(\Theta^T K \Theta\right)^+ \Theta^T q_{\mathrm{EM}}\right] = \mathcal{R}_{\mathrm{EM}}^2 \left(g_{\mathrm{eff,no\text{-}cut}}^{\mathrm{pre\text{-}St}}\right)^2.$$
*Consequently:*
1. *(Hidden-sector invariance)* If $\Theta^T q_{\mathrm{EM}} = 0$ (zero mixed $U(1)_m\text{–}U(1)_{\mathrm{EM}}^2$ anomaly), then $\mathcal{R}_{\mathrm{EM}} = 1$ identically, regardless of kinetic mixing or how many hidden $C_4$ axions are lifted.
2. *(Exact complete decoupling criterion)* $\mathcal{R}_{\mathrm{EM}} = 0$ **if and only if** $K^{-1} q_{\mathrm{EM}} \in \operatorname{im}(\Theta)$.
3. *(Kinetic-Mixing Leakage)* If a single anomalous $U(1)$ directly gauges the electromagnetic divisor coordinate itself ($\Theta = c\, q_{\mathrm{EM}}$), complete decoupling **fails** whenever $K$ has off-diagonal kinetic mixing, leaving an exact remnant
   $$\mathcal{R}_{\mathrm{leak}} = \sqrt{1 - \frac{1}{(q_{\mathrm{EM}}^T K q_{\mathrm{EM}})(q_{\mathrm{EM}}^T K^{-1} q_{\mathrm{EM}})}} \in [0, 1).$$
4. *(QCD axion analogue)* For $q_{\mathrm{QCD}}$, $f_{\mathrm{QCD,eff}} = f_{\mathrm{QCD}}/\mathcal{R}_{\mathrm{QCD}}$ and $m_{\mathrm{QCD,eff}} = \mathcal{R}_{\mathrm{QCD}}\, m_{\mathrm{QCD}} = 5.7\,(10^9\text{ GeV}/f_{\mathrm{QCD,eff}})\text{ meV}$.

*Proof:* Since $H_{\mathrm{surv}} H_{\mathrm{surv}}^T = I_{N_{\mathrm{surv}}}$ and $L_{\mathrm{surv}} L_{\mathrm{surv}}^T = L(I_N - \widehat{\Theta}(\widehat{\Theta}^T\widehat{\Theta})^+\widehat{\Theta}^T)L^T = K^{-1} - \Theta(\Theta^T K \Theta)^+\Theta^T$, summing $g_{a\gamma\gamma,I}^2$ yields the identity immediately. For (2), $\|U_{\mathrm{surv}}^T L^T q_{\mathrm{EM}}\|^2 = 0 \iff L^T q_{\mathrm{EM}} \in \operatorname{im}(L^{-1}\Theta) \iff K^{-1} q_{\mathrm{EM}} \in \operatorname{im}(\Theta)$. Substituting $\Theta = c\, q_{\mathrm{EM}}$ yields (3) directly (with $(q^T K q)(q^T K^{-1} q) \ge 1$ by Cauchy–Schwarz). $\square$

---

## Part V. Explicit Verification Results Across Benchmarks & Large-$h^{1,1}$ Toric Ladders

All numerical results below are reproduced verbatim by `verify_all.py` (archived in `verification_output.txt`).

### 5.1 Exact Analytic Benchmark: $B_3^{(4)} = \mathrm{Bl}_3(\mathbb{P}^3)$ ($h^{1,1} = 4$, $r_{\mathrm{MW}} = 1$)

Starting from $\mathbb{P}^3$ with rays $u_0=(1,0,0), u_1=(0,1,0), u_2=(0,0,1), u_3=(-1,-1,-1)$, we perform three $\mathbb{Z}_2$-symmetric curve blowups: $D_4$ along $(0,1)$ ($u_4=(1,1,0)$), $D_5$ along $(2,3)$ ($u_5=(-1,-1,0)$), and $D_6$ along $(0,2)$ ($u_6=(1,0,1)$). Eliminating the unimodular cone $[0,4,6]$ leaves the $\mathbb{Z}$-basis $\{X_1,X_2,X_3,X_4\} = \{D_1, D_2, D_3, D_5\}$, in which $\bar K = (1,1,2,2)$, $\bar K^3 = 38$, and $c_1 \cdot c_2 = 24$.

Tuning a $U(1)$-restricted Tate model ($a_6 \equiv 0$, $\mathrm{Bl}^1\mathbb{P}_{231}[6]$ fibration; `arXiv:1806.01854` §7.3) engineers Mordell–Weil rank $r_{\mathrm{MW}} = 1$ with Shioda map $\sigma(s_1) = S_1 - S_0 - \bar K$, height pairing $b_{SS} = 2\bar K$, and $\chi(\hat Y_4) = 12(24) + 216(38) = 8{,}496$ ($\chi/24 = 354.0$). Turning on the explicit integer flux $F = D_4 - D_5 = (-1, 0, 1, 0)$ yields:
- Exact integer charge vector $\Theta_{\mathrm{MW}} = -2 M_{\bar K} F = (-4, 4, 4, -4)^T$ ($\operatorname{rank} = 1$, $f_{\mathrm{surv}} = 3/4 = 0.7500$);
- Exact tadpole $N_{\mathrm{flux}} = -F^T M_{\bar K} F = 4 \le 354.0$ ($N_{D3} = 350$);
- Exact $D$-flat $\mathcal{K}_1$ tip: $\mathcal{V} = 17/3 \approx 5.6667$, $m_s = 2.886 \times 10^{17}\text{ GeV}$, $|\Theta^T t| = 0.00$;
- Exact Stückelberg vector mass $M_V = 2.5809 \times 10^{17}\text{ GeV} = 0.8944\, m_s$, matching the $D$-term saxion mass to $0.00$ relative error;
- Direct $3\times 3$ `eigh` vs hierarchical block diagonalization agrees to $1.95 \times 10^{-15}$, with electromagnetic sum-rule error $1.23 \times 10^{-16}$ and $\mathcal{R}_{\mathrm{EM}} = 0.959747$;
- Adding a single $C_2$ odd axion with $B_2$-induced off-diagonal kinetic mixing ($b^1 = 0.3$, $K_{C_2} = 10\,\bar K_{C_4}$, geometric charge $Q^1 = 1$) satisfies $\mathcal{Q}_{\mathrm{ext}}^T \mathcal{K}_{\mathrm{ext}} \mathcal{K}_{\mathrm{ext,surv}}^{-1} = 0$ to $1.11 \times 10^{-16}$, raises $M_V$ to $9.308 \times 10^{17}\text{ GeV}$, and restores $\mathcal{R}_{\mathrm{EM}}$ from $0.959747 \to 0.996963$.

### 5.2 Topological, Surface-Rank & Lattice–Tadpole Bounds Across Large-$h^{1,1}$ Ensembles

Every base in the table below passes exact unimodularity, completeness, $(0,0,0) \in \operatorname{int}(\operatorname{conv}(\mathcal{G}))$, $c_1\cdot c_2 = 24$, and Hodge Index signature $(1, \rho(\Sigma_I)-1)$ on every NHC divisor:

| Ensemble | $h^{1,1}(B_3)$ | NHC divs | $\mathrm{rk}(G)$ | $\sum \min(r_I,\rho_I-1)$ | $\chi(\hat Y_4)/24$ | $f_{\mathrm{surv}}^{(\mathrm{rk})}$ | $f_{\mathrm{surv}}^{(\mathrm{surf})}$ | $f_{\mathrm{surv}}^{(\mathrm{tad})}$ (Thm 3B) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Skeleton | 35 | 27 | 84 | 63 | 64.8 | 0.0000 | 0.0000 | **0.0286** |
| Skeleton | 100 | 69 | 247 | 194 | 91.5 | 0.0000 | 0.0000 | **0.0100** |
| Skeleton | 250 | 146 | 444 | 360 | 176.8 | 0.0000 | 0.0000 | **0.0040** |
| Skeleton | 500 | 250 | 650 | 542 | 290.2 | 0.0000 | 0.0000 | **0.2020** |
| Skeleton | 1000 | 423 | 984 | 807 | 498.8 | 0.0160 | 0.1930 | **0.3690** |
| Skeleton (endpoint) | **2249** | 752 | 1515 | 1197 | 943.8 | 0.3264 | 0.4678 | **0.5167** |
| Tree ($\Delta_1^\circ$) | 35 | 0 | 0 | 0 | 103.8 | 1.0000 | 1.0000 | **1.0000** |
| Tree | 100 | 79 | 326 | 229 | 125.0 | 0.0000 | 0.0000 | **0.0100** |
| Tree | 300 | 204 | 673 | 546 | 246.8 | 0.0000 | 0.0000 | **0.0033** |
| Tree | 600 | 338 | 927 | 796 | 385.2 | 0.0000 | 0.0000 | **0.0483** |
| Tree | 1000 | 482 | 1171 | 1030 | 546.0 | 0.0000 | 0.0000 | **0.2480** |

### 5.3 Explicit $D$-Flat Quantized $G_4$ Fluxes, Stückelberg Masses & Visible-Sector Spectra

Constructing explicit integer primitive fluxes $F = p D_{j_1} - q D_{j_2}$ on NHC divisors (excluding $(D_{\mathrm{QCD}}, D_{\mathrm{EM}})$ to preserve unbroken $SU(3)_c \times U(1)_{\mathrm{EM}}$), verifying exact $D$-flatness $|\Theta^T t_{\mathrm{df}}| \le 1.5 \times 10^{-9}$ inside $\mathcal{K}_{c_2}$, exact $\mathcal{N}=1$ SUSY saxion degeneracy ($\le 1.3 \times 10^{-9}$), and exact sum rule ($\le 10^{-12}$):

| Model & Visible Pair $(\tau_{\mathrm{QCD}}, \tau_{\mathrm{EM}})$ | Scenario | $\operatorname{rk}(\Theta)$ | $f_{\mathrm{surv}}$ | $N_{\mathrm{flux}} / (\chi/24)$ | $\mathcal{V}_{\mathrm{df}}/\mathcal{V}_0$ | $M_V$ range (GeV) | $\mathcal{R}_{\mathrm{EM}}$ | $g_{\mathrm{CAST}}$ ($\mathrm{GeV}^{-1}$) | $g_{\mathrm{Chandra}}$ ($\mathrm{GeV}^{-1}$) | $m_{\mathrm{QCD}}$ (meV) |
|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| **Skel 35** $(16.8,\, 2.0)$ | 0 (unfluxed) | 0 | 1.0000 | 0 / 64.8 | 1.00 | — | 1.0000 | $3.82 \times 10^{-34}$ | $2.08 \times 10^{-34}$ | $1.94 \times 10^{-5}$ |
| | 1 (hidden) | 19 | 0.4571 | 48 / 64.8 | 6.90 | $[1.37\text{e}12,\, 9.00\text{e}13]$ | **1.0000** | $9.92 \times 10^{-34}$ | — | $7.77 \times 10^{-5}$ |
| | 2 (anomalous) | 22 | 0.3714 | 55 / 64.8 | 2.40 | $[2.69\text{e}12,\, 2.23\text{e}14]$ | 0.0888 | $3.59 \times 10^{-33}$ | $2.68 \times 10^{-19}$ (strictW) | $8.97 \times 10^{-6}$ |
| **Skel 100** $(486.2,\, 30.8)$ | 0 (unfluxed) | 0 | 1.0000 | 0 / 91.5 | 1.00 | — | 1.0000 | $4.87 \times 10^{-17}$ | $3.51 \times 10^{-17}$ | $3.36 \times 10^{-4}$ |
| | 1 (hidden) | 46 | 0.5400 | 89 / 91.5 | 3.55 | $[4.59\text{e}10,\, 5.19\text{e}13]$ | **1.0000** | $1.01 \times 10^{-16}$ | — | $7.83 \times 10^{-4}$ |
| | 2 (anomalous) | 45 | 0.5500 | 86 / 91.5 | 3.00 | $[5.52\text{e}10,\, 7.13\text{e}13]$ | 0.5238 | $6.57 \times 10^{-29}$ | $5.24 \times 10^{-17}$ (strictW) | $5.49 \times 10^{-4}$ |
| **Skel 250** $(17.3,\, 28.5)$ | 0 (unfluxed) | 0 | 1.0000 | 0 / 176.8 | 1.00 | — | 1.0000 | $2.06 \times 10^{-16}$ | $1.56 \times 10^{-16}$ | $1.52 \times 10^{-3}$ |
| | 1 (hidden) | 90 | 0.6400 | 171 / 176.8 | 1.69 | $[4.54\text{e}9,\, 1.09\text{e}13]$ | **1.0000** | $2.98 \times 10^{-16}$ | — | $2.27 \times 10^{-3}$ |
| | 2 (anomalous) | 89 | 0.6440 | 168 / 176.8 | 1.48 | $[5.72\text{e}9,\, 1.17\text{e}13]$ | 0.9054 | $2.50 \times 10^{-16}$ | $2.51 \times 10^{-16}$ (strictW) | $1.78 \times 10^{-3}$ |
| **Skel 500** $(4.1,\, 30.4)$ | 0 (unfluxed) | 0 | 1.0000 | 0 / 290.2 | 1.00 | — | 1.0000 | $8.70 \times 10^{-16}$ | $8.47 \times 10^{-16}$ | $3.54 \times 10^{-3}$ |
| | 1 (hidden) | 147 | **0.7060** | 280 / 290.2 | 1.01 | $[3.99\text{e}8,\, 6.19\text{e}12]$ | **1.0000** | $8.70 \times 10^{-16}$ | — | $3.54 \times 10^{-3}$ |
| | 2 (anomalous) | 147 | **0.7060** | 283 / 290.2 | 1.00 | $[3.99\text{e}8,\, 6.19\text{e}12]$ | 0.8133 | $1.39 \times 10^{-16}$ | $7.96 \times 10^{-16}$ (strictW) | $3.54 \times 10^{-3}$ |
| **Tree 100** $(42.5,\, 6.0)$ | 0 (unfluxed) | 0 | 1.0000 | 0 / 125.0 | 1.00 | — | 1.0000 | $3.67 \times 10^{-33}$ | $2.39 \times 10^{-33}$ | $1.38 \times 10^{-4}$ |
| | 1 (hidden) | 58 | 0.4200 | 122 / 125.0 | 6.14 | $[1.00\text{e}11,\, 2.51\text{e}13]$ | **1.0000** | $1.29 \times 10^{-32}$ | — | $6.05 \times 10^{-4}$ |
| | 2 (anomalous) | 58 | 0.4200 | 119 / 125.0 | 8.40 | $[8.39\text{e}10,\, 2.43\text{e}13]$ | 0.2333 | $1.15 \times 10^{-29}$ | $2.27 \times 10^{-17}$ (strictW) | $4.76 \times 10^{-4}$ |
| **Tree 300** $(13.8,\, 24.6)$ | 0 (unfluxed) | 0 | 1.0000 | 0 / 246.8 | 1.00 | — | 1.0000 | $1.55 \times 10^{-16}$ | $2.10 \times 10^{-32}$ | $9.41 \times 10^{-4}$ |
| | 1 (hidden) | 124 | 0.5867 | 243 / 246.8 | 2.16 | $[4.90\text{e}9,\, 3.94\text{e}13]$ | **1.0000** | $2.50 \times 10^{-16}$ | — | $1.56 \times 10^{-3}$ |
| | 2 (anomalous) | 123 | 0.5900 | 239 / 246.8 | 3.08 | $[3.72\text{e}9,\, 3.27\text{e}13]$ | 0.8411 | $3.39 \times 10^{-16}$ | $2.99 \times 10^{-16}$ (strictW) | $1.65 \times 10^{-3}$ |

**Direct Coordinate-Aligned Kinetic Leakage vs Metric-Aligned Decoupling:**
Across all six large-$h^{1,1}$ bases, setting $\Theta = [q_{\mathrm{EM}}]$ (Scenario 2b) leaves $\mathcal{R}_{\mathrm{EM}} = \mathcal{R}_{\mathrm{leak}} \in \{0.9578, 0.9953, 0.9970, 0.8690, 0.9269, 0.9037\}$ (agreeing with Theorem 5(3) to $< 10^{-14}$), whereas setting $\Theta = [K^{-1} q_{\mathrm{EM}}]$ (Scenario 2c) gives $\mathcal{R}_{\mathrm{EM}} < 5 \times 10^{-15}$ identically.

**Explicit Mode Identification at `Skel h^{1,1} = 500`:**
The three dominant surviving modes below the CAST cutoff ($m_a < 10^{-2}\text{ eV}$) are:
- *Scenario 1 (hidden):* $(m = 9.67 \times 10^{-9}\text{ eV},\, |g_{a\gamma\gamma}| = 6.23 \times 10^{-16}\text{ GeV}^{-1})$, $(m = 9.20 \times 10^{-18}\text{ eV},\, |g_{a\gamma\gamma}| = 5.12 \times 10^{-16}\text{ GeV}^{-1})$ (controlling Chandra X-rays!), and $(m = 2.49 \times 10^{-6}\text{ eV},\, |g_{a\gamma\gamma}| = 3.12 \times 10^{-16}\text{ GeV}^{-1})$.
- *Scenario 2 (anomalous):* $(m = 1.47 \times 10^{-18}\text{ eV},\, |g_{a\gamma\gamma}| = 8.17 \times 10^{-17}\text{ GeV}^{-1})$, $(m = 1.49 \times 10^{-6}\text{ eV},\, |g_{a\gamma\gamma}| = 7.10 \times 10^{-17}\text{ GeV}^{-1})$, and $(m = 4.16 \times 10^{-9}\text{ eV},\, |g_{a\gamma\gamma}| = 7.03 \times 10^{-17}\text{ GeV}^{-1})$.

**Mixing Crossover Curve (`Skel h^{1,1} = 100`, $\Theta = q_{\mathrm{EM}}$, $f_{C_4} = 2.47 \times 10^{14}\text{ GeV}$):**
For $\log_{10}(f_{\mathrm{ext}}/f_{C_4}) \in \{-6, -3, -1, 0, +1, +3, +6\}$, explicit $(N+1)\times(N+1)$ projection agrees with Theorem 4(3) to $< 10^{-12}$: $\mathcal{R}_{\mathrm{unpaired}}$ rises monotonically from the kinetic-mixing floor $0.995342$ ($10^{-6}$) through $0.997674$ ($10^0$) to $1.000000$ ($\ge 10^3$), while anomaly-paired $\mathcal{R}_{\mathrm{paired}}$ scales as $1.0000$ ($10^3$) $\to 1.0046$ ($10^0$) $\to 96.41$ ($10^{-3}$) $\to 9.64 \times 10^4$ ($10^{-6}$).

### 5.4 Quantitative Implications for Large-$h^{1,1}$ Exclusion Bounds (`arXiv:2511.20458` & `arXiv:2606.14575`)

Combining our verified projection factors $\mathcal{R}$ and $D$-flat volume inflation with the exact large-$h^{1,1}$ scaling fits of `arXiv:2511.20458` Eq. (4.10) ($\log_{10}(g_{\mathrm{eff}}\cdot\mathrm{GeV}) = 2.508\log_{10} h^{1,1} - 21.371$) and `arXiv:2606.14575` Eq. (7) ($\log_{10}(m_{\mathrm{QCD}}/\mathrm{eV}) = 2.46\log_{10} h^{1,1} - 11.45$, 95% SN1987A bound at $h^{1,1} \ge 8{,}791$):
- **Hidden-sector neutral Stückelberg lifting ($\mathcal{R}=1$, typical $\mathcal{V}_{\mathrm{df}}/\mathcal{V}_0 \simeq 2 \implies \mathcal{R}_{\mathrm{eff}} \simeq \sqrt{2}$):** Strengthens exclusions, shifting the mean CAST threshold downward from $h^{1,1} \approx 28{,}969 \to 25{,}230$ and the 95% SN1987A threshold downward from $8{,}791 \to 7{,}636$.
- **Direct coordinate-aligned gauging ($\mathcal{R}_{\mathrm{leak}} \approx 0.90$):** Shifts $h_{\mathrm{CAST}} \to 30{,}212$ and $h_{\mathrm{SN}}^{95\%} \to 9{,}176$ ($< 5\%$ shift).
- **Generic intersecting anomalous gauging ($\mathcal{R} \approx 0.50$):** Shifts $h_{\mathrm{CAST}} \to 38{,}192$ and $h_{\mathrm{SN}}^{95\%} \to 11{,}652$ (while simultaneously removing the QED light threshold for Chandra X-ray constraints whenever $D_{\mathrm{EM}}$ is charged).
- **Even strongly aligned anomalous gauging ($\mathcal{R} = 0.10$):** Shifts $h_{\mathrm{SN}}^{95\%} \to 22{,}415$, leaving the vast bulk of the F-theory landscape (including K2 at $h^{1,1} = 181{,}200$) firmly inside the constrained region.

---

## References (All Opened & Verified Directly)

1. S. Vander Ploeg Fallon, J. Halverson, L. McAllister, Y. Zhu, *F-theory Axiverse*, `arXiv:2511.20458` (2025).
2. S. Vander Ploeg Fallon, J. Halverson, L. McAllister, D. J. E. Marsh, *A Supernova Constraint on F-theory*, `arXiv:2606.14575` (2026).
3. T. W. Grimm, *The $\mathcal{N}=1$ effective action of F-theory compactifications*, Nucl. Phys. B 845 (2011) 48–92, `arXiv:1008.4133`.
4. T. W. Grimm, M. Kerstan, E. Palti, T. Weigand, *On Fluxed Instantons and Moduli Stabilisation in IIB Orientifolds and F-theory*, Phys. Rev. D 84 (2011) 066001, `arXiv:1105.3193`.
5. T. W. Grimm, M. Kerstan, E. Palti, T. Weigand, *Massive Abelian Gauge Symmetries and Fluxes in F-theory*, JHEP 12 (2011) 004, `arXiv:1107.3842`.
6. J. Halverson, C. Long, B. Sung, *Algorithmic universality in F-theory compactifications*, Phys. Rev. D 96 (2017) 126006, `arXiv:1706.02299`.
7. W. Taylor, Y.-N. Wang, *Scanning the skeleton of the 4D F-theory landscape*, JHEP 01 (2018) 111, `arXiv:1710.11235`.
8. T. Weigand, *TASI Lectures on F-theory*, PoS TASI2017 (2018) 016, `arXiv:1806.01854`.
