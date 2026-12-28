# No Microscopic Unitary Large-$N$ Realization of Four-Dimensional Crossing-Symmetric 2PRR Scattering

**Problem:** Physics Commons `PC-3705` (`PC-003705`) — *A microscopic large-$N$ realization of four-dimensional 2PRR scattering*  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## Executive Summary and Main Verdict

**Answer: No.** There is **no** unitary microscopic quantum field theory—whether deterministic or disordered (quenched or annealed random-coupling ensembles)—whose leading large-$N$ elastic $2 \to 2$ scattering amplitude in any physical two-particle channel reproduces the four-dimensional crossing-symmetric two-particle-recursively-reducible (2PRR / parquet) scalar amplitude with its $\frac{\lambda}{4!}\phi^4$ weights.

This impossibility holds at **two independent, mutually reinforcing levels**, and resolves both interpretations of 2PRR amplitudes appearing in the primary literature (`arXiv:2601.22145`, `arXiv:2303.08839`):

1. **Model-Independent Unitarity Obstruction for Feynman-Graph 2PRR (Theorem 1):**  
   The literal sum of crossing-symmetric 2PRR Feynman diagrams of $\frac{\lambda}{4!}\phi^4$ theory—and even its dressed-propagator extension retaining the 3-loop "frog" (sunset-inserted bubble) graph while omitting only the non-2PRR open-envelope $K_4$ graph—**directly violates $S$-wave inelastic unitarity ($|S_0(s)| \le 1$) at order $\lambda^4$ (three loops) for every energy above the four-particle threshold $s > 16m^2$**, and violates forward optical-theorem positivity ($\operatorname{Im}_{4\text{-body}} T(s, t=0) \ge 0$) on $16m^2 < s \lesssim 430\,m^2$. At the four-particle threshold $s \to 16m^2$, the exact ratio of the five three-loop four-particle cut topologies is
   $$\text{FROG} : \text{EYE} : \text{KITE} : \text{AKS} : K_4 \;=\; (+4) : (+12) : (-96) : (+48) : (+96),$$
   so full $\phi^4$ yields $+64 > 0$, whereas **Feynman-graph 2PRR** (`EYE + KITE + AKS`) yields **$-36 = -\frac{9}{16}\times(\text{full }\phi^4) < 0$** and **dressed-propagator parquet** (`FROG + EYE + KITE + AKS`) yields **$-32 = -\frac{1}{2}\times(\text{full }\phi^4) < 0$**. Consequently, **no** unitary theory of *any* kind (arbitrary fields, spins, internal indices, symmetries, higher-point vertices, auxiliary mediators, or non-local interactions) can reproduce Feynman-graph 2PRR or dressed-propagator crossing-symmetric parquet in any physical elastic channel.

2. **Disproof of the Conjectured 3-Loop Equivalence Between Feynman-Graph 2PRR and Dispersive Atkinson–Mandelstam 2PRR (Theorem 2):**  
   The dispersive Atkinson–Mandelstam 2PRR amplitude defined by Eq. (2.23) of `arXiv:2601.22145` (setting $\rho_{\mathrm{MP}}=0$, $\eta_{\mathrm{MP}}=0$, and fixing $\eta_0 = \eta_{\mathrm{2PRR}}^{\mathrm{FG}}$ via Froissart–Gribov continuation of $\rho_{\mathrm{el}}(t,s)$ to $J=0$) **diverges from the Feynman-graph 2PRR series already at three loops ($O(\lambda^4)$)**. The 2PRR graphs `EYE` ($G_{4.2}$) and `KITE` ($G_{4.5}$) depend solely on $s$ and therefore have identically vanishing double spectral density ($\rho_{\mathrm{eye}}(s,t) = \rho_{\mathrm{kite}}(s,t) \equiv 0$), yet possess strictly nonzero $s$-channel four-particle cuts whose sum is strictly negative for all $s > 16m^2$ ($+12 - 96 = -84$ at threshold). In `arXiv:2303.08839` Appendix C, only the six spacelike Type-$B$ $2\to 4$ trees (`AKS` and $K_4$) were included, omitting the four timelike Type-$A$ trees (`FROG`, `EYE`, and `KITE`). Thus the dispersive Atkinson–Mandelstam 2PRR equation implicitly adds a strictly positive non-2PRR $S$-wave multiparticle counter-contribution $\Delta\eta_0^{(3)}(s) = -(\eta_{\mathrm{EYE}}(s) + \eta_{\mathrm{KITE}}(s)) > 0$ (ratio $+84/64 = +21/16$ of full $\phi^4$ at threshold), leaving only $\eta_{\mathrm{AKS}}(s) > 0$.

3. **Exact Algebraic Obstructions for All Unitary Multi-Index Local Quartic QFTs and Random-Coupling Ensembles—Excluding Also Dispersive AM-2PRR and Arbitrary Rescaled Parquet (Theorems 3A, 3B, 3C):**  
   For **any** unitary local quartic scalar theory with arbitrary finite or large-$N$ flavor/index space $\mathcal{H}_1 = \mathbb{C}^D$ and totally symmetric real coupling tensor $\lambda_{abcd} \in \mathrm{Sym}^4(\mathbb{R}^D)$ (including complex scalars, multi-matrix, rank-$r$ tensor, multi-species models, arbitrary heavier fields $m_B > m$, arbitrary unitary Hubbard–Stratonovich auxiliary mediators, and arbitrary quenched or annealed probability ensembles $\mu(\lambda)$ over Hermitian quartic Hamiltonians such as bosonic Kraichnan random-phase models), and **any** normalized two-particle scattering channel $|C\rangle \in \mathcal{H}_1 \otimes \mathcal{H}_1$ ($\|C\|_F = 1$, symmetric or non-symmetric):
   - **1-Loop Crossing–Sunset Bound (Theorem 3A):** $|\mathbb{E}[w_{1,t}]|,\, |\mathbb{E}[w_{1,u}]| \le \frac{1}{2}\big(\mathbb{E}[w_{\mathrm{sunset},C}^{(1)}] + \mathbb{E}[w_{\mathrm{sunset},C}^{(2)}]\big)$ (for symmetric $C$: $|\mathbb{E}[w_{1,t}]| = |\mathbb{E}[w_{1,u}]| \le \mathbb{E}[w_{\mathrm{sunset},C}]$). Keeping $O(1)$ crossed-channel bubbles forces an $O(1)$ 2-loop sunset self-energy on the propagators, ruling out bare-propagator realizations of **both** Feynman-2PRR and dispersive AM-2PRR already at one loop.
   - **2-Loop Wineglass–Frog–Sunset Bound (Theorem 3B):** $|\mathbb{E}[w_{\mathrm{wg}}]|^2 \le \mathbb{E}[w_{\mathrm{frog},s}] \cdot \mathbb{E}[w_{\mathrm{sunset},C}^{(2)}]$. Matching the 2-loop wineglass ($w_{\mathrm{wg}} = 1$) with finite 2-loop self-energy forces a strictly positive 3-loop `FROG` diagram, excluding dispersive AM-2PRR as well.
   - **3-Loop $10\times 10$ Four-Particle Unitarity Gram Matrix Positivity (Theorem 3C):** The $S_4$-equivariant Gram matrix $G = \big(\mathbb{E}[\langle v_\alpha | v_\beta \rangle]\big)_{\alpha,\beta=1}^{10} \succeq 0$ decomposes into three exact $S_4$-irrep blocks ($1_A\oplus 1_B$, $3_A\oplus 3_B$, $2_B$), imposing five sharp inequalities:
     $$w_{\mathrm{frog}} \ge w_{\mathrm{eye}}, \qquad w_{\mathrm{Aks},t} \ge w_{\mathrm{Aks},u}, \qquad w_{\mathrm{Aks},t} + w_{\mathrm{Aks},u} \ge 2\,w_{K_4},$$
     $$(w_{\mathrm{frog}}-w_{\mathrm{eye}})(w_{\mathrm{Aks},t}-w_{\mathrm{Aks},u}) \ge 2\,(w_{\mathrm{kite,in}}-w_{\mathrm{kite,out}})^2,$$
     $$(w_{\mathrm{frog}}+3\,w_{\mathrm{eye}})(w_{\mathrm{Aks},t}+w_{\mathrm{Aks},u}+4\,w_{K_4}) \ge 6\,(w_{\mathrm{kite,in}}+w_{\mathrm{kite,out}})^2.$$
     Pure 2PRR violates $w_{\mathrm{frog}} \ge w_{\mathrm{eye}}$ (eigenvalue $-1$, multiplicity $3$) and the trivial block ($6 < 24$, eigenvalue $\frac{5-\sqrt{97}}{2} \approx -2.424429$). Dressed crossing-symmetric parquet ($w_{\mathrm{frog}} = w_{\mathrm{eye}} = w_{\mathrm{kite}} = w_{\mathrm{Aks},t} = w_{\mathrm{Aks},u} = 1$) uniquely pins **$w_{K_4} = 1$** ($1 \le w_{K_4} \le 1$). Suppressing $K_4$ to zero while keeping $w_{\mathrm{eye}} = w_{\mathrm{kite}} = w_{\mathrm{Aks},t} = w_{\mathrm{Aks},u} = 1$ requires a **ninefold enhancement** of the non-2PRR frog graph, $w_{\mathrm{frog}} \ge 9$.
   - **Single-Flavor Decoupling Rigidity (Corollary 3D):** For elastic scattering of a single self-conjugate field ($C = e_1 e_1^T$), matching merely $w_{1,s} = w_0^2$ and $w_{\mathrm{Aks}} = w_0^4$ forces $\sum_{(a,b,c)\ne(1,1,1)} \lambda_{1abc}^2 = 0$, decoupling $\phi_1$ completely and pinning $w_{K_4} = w_{\mathrm{frog}} = w_0^4$.

4. **Exact Accounting of Standard Large-$N$ Models and Sharpness of Unitarity (Theorems 4 and 5):**
   - **Hermitian matrix models** (`hep-th/9605005`) evade $K_4$ only by breaking $s\leftrightarrow t\leftrightarrow u$ crossing and enhancing `FROG`: in the planar ordered adjoint channel $C_{\mathrm{ord}}$, $(w_{\mathrm{frog}},w_{\mathrm{eye}},w_{\mathrm{kite,in}},w_{\mathrm{kite,out}},w_{\mathrm{Aks},t},w_{\mathrm{Aks},u},w_{K_4}) \propto (3,1,\frac{1}{2},\frac{1}{2},1,0,0)$; in the boson-symmetrized adjoint channel $C_{\mathrm{sym}}$, the ratios become $(6,2,1,1,1,1,0)$ (with $w_{1,t} = w_{1,u} = \frac{1}{2}w_{1,s}$), both **exact zeros** of the trivial $1$-irrep determinant.
   - **$O(N)^r$ rank-$r$ tensor models** (`arXiv:1611.08915`): any crossing-symmetric quartic invariant has equal channel color counts $(k_s,k_t,k_u) = (k,k,k)$ ($r = 3k$), yielding $3k$ closed color loops in the 2-loop melon versus only $k$ loops in the 1-loop bubble, and gluing two $(k,k,k)$ vertices produces $(k,2k,0)$ or $(k,0,2k)$ pillow invariants (breaking crossing symmetry) rather than $(k,k,k)$. This obstructs even non-channel invariant-tensor extractions.
   - **Hermitian bosonic Kraichnan random-phase models** (`arXiv:2209.12200` adapted to real scalars) preserve Hermiticity realization-by-realization and therefore satisfy Theorems 3A–3C identically after disorder averaging.
   - **Sharpness of Unitarity (Proposition 5):** Dropping unitarity—either via complex non-Hermitian symmetric couplings or real couplings with a single negative-norm ghost ($\eta = \mathrm{diag}(+1,+1,-1)$ at $D = 3$)—removes the positivity obstruction and allows all eleven 0–3 loop weights (`w0=w1s=w1t=wwg=we=wki=wat=wau=1`, `wsun=wf=wk4=0`) to be satisfied simultaneously to machine precision ($< 10^{-14}$), while leaving the 4-loop planar cross $W_4 \ne 0$.

---

## 1. Exact Combinatorial Specification of 4D 2PRR Graphs (0 through 4 Loops)

In single-component scalar $\mathcal{L}_{\mathrm{int}} = -\frac{\lambda}{4!}\phi^4$ theory, a connected, amputated, tadpole-free 1PI four-point Feynman graph $G$ with $V$ vertices ($L = V - 1$ loops) is **two-particle-recursively-reducible (2PRR)** (`arXiv:2601.22145`, Sec. 1; `arXiv:2303.08839`, Sec. 2.4) if either $V = 1$ (the quartic contact vertex), or $G$ contains no two-point self-energy subdiagram (no nonempty subset $S \subsetneq V(G)$ carrying zero external legs with $\le 2$ edges leaving $S$) and admits a two-edge cut partitioning $V(G)$ into $S$ and $V(G)\setminus S$, each carrying exactly two external legs, such that the resulting four-point subgraphs $G_1$ and $G_2$ (with the two cut edges promoted to external legs) are both 1PI and 2PRR.

Exhaustive canonical multigraph enumeration (`verify_all.py`, Check 1), excluding zero-momentum snail/tadpole subdiagrams (nonempty zero-external-leg subsets attaching to the rest of the graph at a single vertex), reproduces Table 1 of Tourkine & Zhiboedov (`arXiv:2303.08839`) identically through four loops ($V = 5$):

| Vertices $V$ | Loops $L$ | All 1PI (tadpole-free) | Planar (ext. on outer face) | 2PRR (parquet) | Non-2PRR topologies |
| :---: | :---: | :---: | :---: | :---: | :--- |
| 1 | 0 | 1 | 1 | 1 | — |
| 2 | 1 | 1 | 1 | 1 | — |
| 3 | 2 | 2 | 2 | 2 | — |
| 4 | 3 | 8 | 7 | 6 | `FROG` (planar, 2-pt SE), $K_4$ open envelope (non-planar, 2PI in $s,t,u$) |
| 5 | 4 | 26 | 23 | 19 | 4 planar with 2-pt SE, 1 planar 2PI ($W_4$ planar cross), 2 non-planar ($K_4$+bubble, $K_4$-dressed) |

*(Note: At $V=5$, allowing zero-momentum 2-loop snail subdiagrams attached at a single vertex adds exactly one planar graph, giving 27/24/19; excluding snails yields 26/23/19 matching Table 1 of `arXiv:2303.08839`.)*

The complete catalog of all 1PI topologies through three loops ($V = 1, \dots, 4$), with exact rational symmetry factors $1/S_G = \big(|\operatorname{Aut}_v(G_{\mathrm{lab}})| \prod_{u<v} m_{uv}!\big)^{-1}$ and number of distinct labeled crossing images `#cross`, is:

| ID | Loops | Topology | Ext. leg partition | Internal edge mults. | 2PRR? | Planar? | 2-pt SE? | `#cross` | $1/S_G$ | $s$-cut $10\times 10$ weight |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $G_{1.1}$ | 0 | Contact vertex $X$ | $(4)$ | $()$ | Yes | Yes | No | 1 | $1$ | — |
| $G_{2.1}$ | 1 | Bubble | $(2,2)$ | $(2)$ | Yes | Yes | No | 3 | $1/2$ | — |
| $G_{3.1}$ | 2 | Bubble chain | $(2,2,0)$ | $(0,2,2)$ | Yes | Yes | No | 3 | $1/4$ | — |
| $G_{3.2}$ | 2 | Wineglass (bubble-triangle) | $(2,1,1)$ | $(1,1,2)$ | Yes | Yes | No | 6 | $1/2$ | — |
| $G_{4.1}$ | 3 | 3-bubble chain | $(2,2,0,0)$ | $(0,0,0,2,2,2)$ | Yes | Yes | No | 3 | $1/8$ | $0$ |
| $G_{4.2}$ | 3 | **EYE** ($t/u$-bubble in $s$-bubble) | $(2,2,0,0)$ | $(0,1,1,1,1,2)$ | **Yes** | Yes | No | 3 | $1/4$ | **$12$** |
| $G_{4.3}$ | 3 | **FROG** (sunset on bubble) | $(2,2,0,0)$ | $(0,0,1,1,1,3)$ | **No** | Yes | Yes | 3 | $1/6$ | **$4$** |
| $G_{4.4}$ | 3 | Bubble + wineglass | $(2,1,1,0)$ | $(0,0,1,1,2,2)$ | Yes | Yes | No | 6 | $1/4$ | $0$ |
| $G_{4.5}$ | 3 | **KITE** (nested wineglass) | $(2,1,1,0)$ | $(0,1,1,1,1,2)$ | **Yes** | Yes | No | 12 | $1/2$ | **$48$** |
| $G_{4.6}$ | 3 | Double-wineglass | $(2,1,1,0)$ | $(0,0,1,1,2,2)$ | Yes | Yes | No | 6 | $1/4$ | $0$ |
| $G_{4.7}$ | 3 | **AKS** (double-bubble box) | $(1,1,1,1)$ | $(0,0,1,1,2,2)$ | **Yes** | Yes | No | 6 | $1/4$ | **$12$** |
| $G_{4.8}$ | 3 | **$K_4$ open envelope** | $(1,1,1,1)$ | $(1,1,1,1,1,1)$ | **No** | No | No | 1 | $1$ | **$24$** |

At four loops ($V = 5$), the first planar 2PI graph with no two-point self-energy subdiagram is the **planar cross** (wheel $W_4$, vertex degree partition $(1,1,1,1,0)$ with 4 rim edges and 4 spokes to the central vertex, `#cross = 3`, $1/S = 1$), whose Landau curve bounds $\rho_{\mathrm{MP}}(s,t)$ in Eq. (2.11) of `arXiv:2601.22145`.

---

## 2. Direct 3-Loop Four-Particle Unitarity Violation of Feynman-Graph 2PRR (Theorems 1 and 2)

### 2.1. Exact $10 \times 10$ Decomposition of the 3-Loop Four-Particle Cut

In $\mathcal{L}_{\mathrm{int}} = -\frac{\lambda}{4!}\phi^4$ with Minkowski metric $(+,-,-,-)$, the complete tree-level $2 \to 4$ scattering amplitude for $p_1 + p_2 \to q_5 + q_6 + q_7 + q_8$ consists of $\frac{1}{2}\binom{6}{3} = 10$ two-vertex tree diagrams:
$$\mathcal{M}_{2\to 4}^{\mathrm{tree}}(p_1, p_2; q_5, q_6, q_7, q_8) = -\lambda^2 \left( \sum_{i=5}^8 f_{A_i}(p_1,p_2;q) + \sum_{5\le i<j\le 8} f_{B_{ij}}(p_1,p_2;q) \right),$$
where the 4 **Type-$A$** ($s$-channel decay) propagators and 6 **Type-$B$** ($t/u$-channel exchange) propagators are
$$f_{A_i}(p_1,p_2;q) \equiv \frac{1}{(p_1 + p_2 - q_i)^2 - m^2}, \qquad f_{B_{ij}}(p_1,p_2;q) \equiv \frac{1}{(p_1 - q_i - q_j)^2 - m^2}.$$

**Lemma 2.1 (Uniform Opposite Signs on 4-Body Phase Space $\Phi_4$).**  
For every on-shell four-particle configuration $(q_5,q_6,q_7,q_8) \in \Phi_4(p_1+p_2)$ at $s = (p_1+p_2)^2 > 16m^2$:
1. $P_{A_i} = p_1+p_2-q_i = \sum_{k\ne i} q_k$ is timelike with $P_{A_i}^2 \ge (3m)^2 = 9m^2$, so $f_{A_i} > 0$ strictly everywhere on $\Phi_4$.
2. Setting $Q_{ij} = q_i+q_j$ ($Q_{ij}^2 = m_{ij}^2 \ge 4m^2$) and $Q_{\overline{ij}} = p_1+p_2-Q_{ij}$ ($Q_{\overline{ij}}^2 = m_{\overline{ij}}^2 \ge 4m^2$), in the center-of-mass frame $p_1 = (\frac{\sqrt{s}}{2}, \vec p)$ with $|\vec p| = \frac{\sqrt{s-4m^2}}{2}$ and $Q_{ij} = (E_{ij}, \vec Q_{ij})$ with $E_{ij} = \frac{s+m_{ij}^2-m_{\overline{ij}}^2}{2\sqrt{s}}$ and $|\vec Q_{ij}| = \frac{\sqrt{\tilde K}}{2\sqrt{s}}$ (where $\tilde K = \lambda(s,m_{ij}^2,m_{\overline{ij}}^2) \ge 0$), we have
   $$(p_1 - Q_{ij})^2 - m^2 = m_{ij}^2 - \sqrt{s}\,E_{ij} + 2|\vec p||\vec Q_{ij}|\cos\theta = -\frac{\sqrt{(s-4m^2)\tilde K}}{2\sqrt{s}}\,(z^0 - \cos\theta) < 0,$$
   since $z^0 = \frac{\sqrt{s}(s - m_{ij}^2 - m_{\overline{ij}}^2)}{\sqrt{(s-4m^2)\tilde K}} > 1$: writing $\tilde K = (s - m_{ij}^2 - m_{\overline{ij}}^2)^2 - 4 m_{ij}^2 m_{\overline{ij}}^2$, one obtains identically
   $$(z^0)^2 - 1 = \frac{4m^2(s - m_{ij}^2 - m_{\overline{ij}}^2)^2 + 4(s - 4m^2) m_{ij}^2 m_{\overline{ij}}^2}{(s - 4m^2)\tilde K} > 0,$$
   with both numerator terms strictly positive for $s > 16m^2$ and $m_{ij}, m_{\overline{ij}} \ge 2m$. Thus $f_{B_{ij}} < 0$ strictly everywhere on $\Phi_4$. $\square$

By the optical theorem in full $\frac{\lambda}{4!}\phi^4$ theory, the 3-loop four-particle $s$-channel discontinuity is
$$2\operatorname{Im}_{4\text{-body}} T_{\phi^4}^{(3)}(s, t) = \frac{\lambda^4}{4!}\int d\Phi_4(q_5,q_6,q_7,q_8)\,\sum_{\alpha,\beta=1}^{10} f_\alpha(p_1,p_2;q)\,f_\beta(p_3,p_4;q).$$
Gluing each left tree $\alpha \in \{A_5,\dots,A_8, B_{56},\dots,B_{78}\}$ to each right tree $\beta$ across the four cut lines $(q_5,q_6,q_7,q_8)$ maps the 100 ordered pairings bijectively onto the five 3-loop topologies with $s$-channel four-particle cuts (independently verified against Wick symmetry factors $24 \cdot (1/S_G) \cdot (\#\text{cuts})$ in `verify_all.py`, Check 2):
- **4 diagonal $A_i A_i$ pairings:** `FROG` ($G_{4.3}$, non-2PRR; $24 \times \frac{1}{6} \times 1 = 4$),
- **12 off-diagonal $A_i A_j$ ($i\ne j$) pairings:** `EYE` ($G_{4.2}$, **2PRR**; $24 \times \frac{1}{4} \times 2 = 12$),
- **48 cross $A_i B_{jk}$ and $B_{jk} A_i$ pairings:** `KITE` ($G_{4.5}$, **2PRR**; $24 \times \frac{1}{2} \times 4 = 48$),
- **12 paired $B_{ij} B_{ij}$ and $B_{ij} B_{\overline{ij}}$ pairings:** `AKS` ($G_{4.7}$, **2PRR**; $24 \times \frac{1}{4} \times 2 = 12$),
- **24 overlapping $B_{ij} B_{ik}$ ($|\{i,j\}\cap\{i,k\}|=1$) pairings:** $K_4$ open envelope ($G_{4.8}$, non-2PRR; $24 \times 1 \times 1 = 24$).

### 2.2. Proof of Theorem 1 (Model-Independent Unitarity Violation of Feynman-Graph 2PRR)

**Theorem 1 (Direct Unitarity Violation at Order $\lambda^4$).**  
Let $T_{\mathrm{Feyn\text{-}2PRR}}(s,t,u)$ be the perturbative sum of all 2PRR Feynman graphs with their $\frac{\lambda}{4!}\phi^4$ weights, and let $T_{\mathrm{Dress\text{-}2PRR}}(s,t,u)$ be the dressed-propagator crossing-symmetric parquet sum retaining `FROG` at weight $1$ and omitting only $K_4$ at three loops. Then at order $\lambda^4$:
1. As $s \to 16m^2$, both the $S$-wave inelasticity $\eta_0^{(3)}(s) = 1 - |S_0(s)|^2\big|_{O(\lambda^4)}$ and the forward four-particle discontinuity $2\operatorname{Im}_{4\text{-body}} T^{(3)}(s, t=0)$ satisfy the exact asymptotic ratios:
   $$\frac{\eta_{0,\mathrm{Feyn\text{-}2PRR}}^{(3)}(s)}{\eta_{0,\phi^4}^{(3)}(s)} \xrightarrow{s\to 16m^2} -\frac{9}{16} < 0, \qquad \frac{\eta_{0,\mathrm{Dress\text{-}2PRR}}^{(3)}(s)}{\eta_{0,\phi^4}^{(3)}(s)} \xrightarrow{s\to 16m^2} -\frac{1}{2} < 0,$$
   with the identical ratios $-\frac{9}{16}$ and $-\frac{1}{2}$ for $2\operatorname{Im}_{4\text{-body}} T^{(3)}(s, t=0)$.
2. Consequently, there exists $\delta > 0$ such that for all $s \in (16m^2, 16m^2+\delta)$, $|S_0(s)|^2 = 1 - \eta_0(s) > 1$ and $\operatorname{Im}_{4\text{-body}} T(s, t=0) < 0$ at leading inelastic order $O(\lambda^4)$ (numerically verified across the entire range $16.05\,m^2 \le s \le 3000\,m^2$ for $\eta_0$, and $16.05\,m^2 \le s \lesssim 430\,m^2$ for $\operatorname{Im}_{4\text{-body}} T(s,0)$).
3. **Model-Independent No-Go Corollary:** No unitary quantum field theory (and no probability ensemble of unitary quantum field theories) of *any* field content, spin, internal index structure, symmetry group, derivative/higher-point/auxiliary-field, or non-local interaction can have $T_{\mathrm{Feyn\text{-}2PRR}}$ or $T_{\mathrm{Dress\text{-}2PRR}}$ as its leading large-$N$ elastic $2\to 2$ amplitude in any physical two-particle scattering channel.

*Proof.*  
Step 1 (Identity of elastic two-particle cuts through 3 loops): Through two loops ($O(\lambda^3)$), every tadpole-free 1PI four-point graph of $\frac{\lambda}{4!}\phi^4$ is 2PRR ($G_{1.1}, G_{2.1}, G_{3.1}, G_{3.2}$). The only additional 2-loop diagram in full $\phi^4$ is the 2-loop sunset self-energy on external legs, which under on-shell renormalization at $p^2 = m^2$ and $T(4m^2/3, 4m^2/3) = c_0 = -\lambda$ produces no change in $T^{(0)}, T^{(1)}, T^{(2)}$. Hence $f_0^{(k)}$ agrees identically between full $\phi^4$ and Feynman-2PRR for $k = 0, 1, 2$. Therefore the elastic two-particle contribution to $2\operatorname{Im} f_0^{(3)}(s)$, namely $\sqrt{\frac{s-4m^2}{s}}\big(2\operatorname{Re}[f_0^{(0)}(f_0^{(2)})^*] + |f_0^{(1)}|^2\big)$, is identical in full $\phi^4$, Feynman-2PRR, and dressed-2PRR.

Step 2 (Exact subtraction of 3-loop non-2PRR graphs): At $O(\lambda^4)$, the on-shell renormalized difference between full $\phi^4$ and Feynman-2PRR is precisely $T_{\mathrm{FROG,ren}}^{(3)} + T_{K_4}^{(3)}$. Neither $T_{\mathrm{FROG,ren}}^{(3)}$ (whose 2-loop sunset insertion vanishes on shell at $k^2 = m^2$ with zero residue shift) nor $T_{K_4}^{(3)}$ (which is 2PI in all three channels) has a two-particle discontinuity in $4m^2 < s < 16m^2$; their sole $s$-channel discontinuities for $s > 16m^2$ are their four-particle Cutkosky cuts. Subtracting them from full $\phi^4$ gives identically
$$\eta_{0,\mathrm{Feyn\text{-}2PRR}}^{(3)}(s) = \eta_{\mathrm{EYE}}(s) + \eta_{\mathrm{KITE}}(s) + \eta_{\mathrm{AKS}}(s), \qquad \eta_{0,\mathrm{Dress\text{-}2PRR}}^{(3)}(s) = \eta_{\mathrm{FROG}}(s) + \eta_{\mathrm{EYE}}(s) + \eta_{\mathrm{KITE}}(s) + \eta_{\mathrm{AKS}}(s),$$
and identically for the forward four-body discontinuity $2\operatorname{Im}_{4\text{-body}} T^{(3)}(s, 0)$.

Step 3 (Exact threshold evaluation): At threshold $s = 16m^2$, all four final-state particles are at rest in the CM frame: $q_5 = q_6 = q_7 = q_8 = (m, \vec 0)$, while $p_1 = (2m, 0, 0, \sqrt{3}m)$, $p_2 = (2m, 0, 0, -\sqrt{3}m)$, and $p_3 = (2m, \sqrt{3}m\,\hat n)$, $p_4 = (2m, -\sqrt{3}m\,\hat n)$. Hence independently of the scattering angle $\hat n$:
$$P_{A_i}^2 - m^2 = (3m)^2 - m^2 = +8m^2 \implies f_{A_i} = +\frac{1}{8m^2},$$
$$P_{B_{ij}}^2 - m^2 = (0, \sqrt{3}m\,\hat e)^2 - m^2 = -4m^2 \implies f_{B_{ij}} = -\frac{1}{4m^2} = -2\,f_{A_i}.$$
Since all $f_\alpha$ are continuous and bounded on $\Phi_4(s)$ as $s \downarrow 16m^2$, the phase-space volume $\Phi_4(s) > 0$ factors out identically from every term, yielding the exact threshold integrand values (in units of $\frac{1}{64m^4}$):
- `FROG`: $4 \times (+1)^2 = +4$,
- `EYE`: $12 \times (+1)^2 = +12$,
- `KITE`: $48 \times (+1)(-2) = -96$,
- `AKS`: $12 \times (-2)^2 = +48$,
- $K_4$: $24 \times (-2)^2 = +96$.

Thus full $\phi^4$ gives $4 + 12 - 96 + 48 + 96 = +64 = (4\cdot 1 - 6\cdot 2)^2 > 0$, whereas:
$$\text{Feynman-2PRR}: \; 12 - 96 + 48 = -36 = -\frac{9}{16}\cdot 64 < 0, \qquad \text{Dressed-2PRR}: \; 4 + 12 - 96 + 48 = -32 = -\frac{1}{2}\cdot 64 < 0.$$
Since any unitary $S$-matrix in an elastic scattering channel $|C\rangle$ obeys $|S_0(s)|^2 \le 1$ (hence $\eta_0(s) \ge 0$, which persists under any convex probability mixture $\mathbb{E}_\mu[\eta_0] \ge 0$) and the optical theorem $\operatorname{Im}_{4\text{-body}} T(s, 0) \ge 0$ for all $s > 16m^2$ (at leading nonvanishing inelastic order $O(\lambda^4)$ as $\lambda \to 0$), no unitary microscopic theory or disorder ensemble thereof can realize either amplitude. $\square$

### 2.3. Proof of Theorem 2 (Discrepancy Between Feynman-Graph 2PRR and Dispersive AM-2PRR at 3 Loops)

**Theorem 2 (3-Loop Inequivalence of Feynman-2PRR and Atkinson–Mandelstam 2PRR).**  
Let $T_{\mathrm{AM\text{-}2PRR}}(s,t,u)$ denote the perturbative expansion of the dispersive Atkinson–Mandelstam 2PRR equations (`arXiv:2601.22145`, Eq. (2.23)), defined by $\rho(s,t) = \rho_{\mathrm{el}}(s,t) + \rho_{\mathrm{el}}(t,s)$ and $\eta_0(s) = \eta_{\mathrm{2PRR}}^{\mathrm{FG}}(s)$ (analytic continuation of $\rho_{\mathrm{el}}(t,s)$ via the $J=0$ Froissart–Gribov integral). Then $T_{\mathrm{AM\text{-}2PRR}}$ and $T_{\mathrm{Feyn\text{-}2PRR}}$ coincide at $O(\lambda), O(\lambda^2), O(\lambda^3)$, but **differ at $O(\lambda^4)$** by a crossing-symmetric sum of pure $S$-wave four-particle dispersive functions:
$$T_{\mathrm{AM\text{-}2PRR}}^{(3)}(s,t,u) - T_{\mathrm{Feyn\text{-}2PRR}}^{(3)}(s,t,u) = \Delta(s) + \Delta(t) + \Delta(u),$$
where $\Delta(s)$ is supported on $[16m^2,\infty)$ with strictly positive imaginary part (producing an effective $S$-wave multiparticle source)
$$\Delta\eta_0^{(3)}(s) \equiv \eta_{0,\mathrm{AM\text{-}2PRR}}^{(3)}(s) - \eta_{0,\mathrm{Feyn\text{-}2PRR}}^{(3)}(s) = -\big(\eta_{\mathrm{EYE}}(s) + \eta_{\mathrm{KITE}}(s)\big) > 0,$$
with exact threshold ratio $\Delta\eta_0^{(3)}(s)/\eta_{0,\phi^4}^{(3)}(s) \to +\frac{84}{64} = +\frac{21}{16}$ as $s \to 16m^2$.

*Proof.*  
In `EYE` ($G_{4.2}$), external legs $(p_1, p_2)$ meet at a single vertex and $(p_3, p_4)$ meet at another; in `KITE` ($G_{4.5}$, $s$-channel orientations), $(p_1, p_2)$ meet at a single vertex while $p_3, p_4$ are on-shell with $p_3 + p_4 = p_1 + p_2$. By Lorentz invariance, any scalar Feynman integral depending only on $(p_1+p_2, p_3, p_4)$ with $p_3^2 = p_4^2 = m^2$ is a function of $s = (p_1+p_2)^2$ alone—independent of $t$ and $u$. Therefore $\rho_{\mathrm{eye}}(s,t) = \rho_{\mathrm{kite}}(s,t) \equiv 0$, so `EYE` and `KITE` have zero double discontinuity and contribute **zero** to the Froissart–Gribov integral $\eta_{\mathrm{2PRR}}^{\mathrm{FG}}(s)$ in Eq. (2.20b) of `arXiv:2601.22145`. At $O(\lambda^4)$, $\rho_{\mathrm{el}}^{(4)}(s,t)$ receives contributions exclusively from the `AKS` graph ($G_{4.7}$), so $\eta_{0,\mathrm{AM\text{-}2PRR}}^{(3)}(s) = \eta_{\mathrm{AKS}}(s) > 0$. Subtracting $\eta_{0,\mathrm{Feyn\text{-}2PRR}}^{(3)}(s) = \eta_{\mathrm{EYE}}(s) + \eta_{\mathrm{KITE}}(s) + \eta_{\mathrm{AKS}}(s)$ gives $\Delta\eta_0^{(3)}(s) = -(\eta_{\mathrm{EYE}}(s) + \eta_{\mathrm{KITE}}(s))$. At threshold, $-(\eta_{\mathrm{EYE}}+\eta_{\mathrm{KITE}}) \propto -(12 - 96) = +84 > 0$, and numerical integration (`verify_all.py`, Check 3) confirms $\Delta\eta_0^{(3)}(s) > 0$ across all $s \in [16.05\,m^2, 3000\,m^2]$. $\square$

*(Numerical summary from `verify_all.py`, Check 3, validated against Tourkine–Zhiboedov `arXiv:2303.08839` Eq. (C.27) at $s = 30m^2$ with $\mathrm{MC}/\mathrm{TZ} = 1.00033$):*

| $s/m^2$ | Full $\phi^4$ $\eta_0^{(3)}/\lambda^4$ | Feynman-2PRR $\eta_0^{(3)}/\lambda^4$ | Dressed-2PRR $\eta_0^{(3)}/\lambda^4$ | AM-2PRR (`AKS`) $\eta_0^{(3)}/\lambda^4$ | $\Delta\eta_0^{(3)}/\lambda^4$ | Forward $2\operatorname{Im}_4 T_{\mathrm{2PRR}}^{(3)}(s,0)/\lambda^4$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16.05 | $+1.483\times 10^{-17}$ | $-8.344\times 10^{-18}$ | $-7.417\times 10^{-18}$ | $+1.113\times 10^{-17}$ | $+1.947\times 10^{-17}$ | $-4.840\times 10^{-16}$ |
| 20.00 | $+3.651\times 10^{-11}$ | $-2.050\times 10^{-11}$ | $-1.821\times 10^{-11}$ | $+2.736\times 10^{-11}$ | $+4.785\times 10^{-11}$ | $-1.144\times 10^{-9}$ |
| 50.00 | $+4.729\times 10^{-9}$ | $-2.610\times 10^{-9}$ | $-2.297\times 10^{-9}$ | $+3.516\times 10^{-9}$ | $+6.125\times 10^{-9}$ | $-1.172\times 10^{-7}$ |
| 200.00 | $+2.541\times 10^{-8}$ | $-1.436\times 10^{-8}$ | $-1.227\times 10^{-8}$ | $+1.901\times 10^{-8}$ | $+3.337\times 10^{-8}$ | $-2.885\times 10^{-7}$ |
| 500.00 | $+3.968\times 10^{-8}$ | $-2.263\times 10^{-8}$ | $-1.874\times 10^{-8}$ | $+2.987\times 10^{-8}$ | $+5.250\times 10^{-8}$ | $+9.059\times 10^{-8}$ |
| 3000.00 | $+5.768\times 10^{-8}$ | $-3.408\times 10^{-8}$ | $-2.591\times 10^{-8}$ | $+4.375\times 10^{-8}$ | $+7.783\times 10^{-8}$ | $+2.572\times 10^{-6}$ |

Moreover, the five normalized forward four-body discontinuity functions (`FROG`, `EYE`, `KITE`, `AKS`, $K_4$) are linearly independent across $s$ (SVD singular values $[2.204, 0.377, 0.0229, 0.00788, 1.79\times 10^{-4}]$, full rank $5$), so no kinematic cancellation between distinct three-loop topologies is possible.

---

## 3. Exact Algebraic Obstructions for General Unitary Multi-Index Quartic QFTs and Random-Coupling Ensembles (Theorems 3A, 3B, 3C)

Theorem 1 already rules out any unitary realization of Feynman-graph 2PRR or dressed-2PRR. We now prove **three stronger, finite-$N$ algebraic inequalities** that rule out **all** unitary local quartic scalar theories (and all quenched/annealed disorder ensembles thereof) even if one instead targets the **dispersive Atkinson–Mandelstam 2PRR amplitude** (which satisfies $|S_J|\le 1$) or **any** crossing-symmetric 2PRR/parquet rescaling!

### 3.1. General Unitary Microscopic Class

Consider the most general unitary local $\mathbb{Z}_2$-symmetric quartic scalar field theory with $D = D(N)$ equal-mass real scalar fields $\phi_1, \dots, \phi_D$ of mass $m > 0$ (this includes all complex scalar theories by splitting $\Phi = (\phi_R + i\phi_I)/\sqrt{2}$, all vector, matrix, multi-matrix, and rank-$r$ tensor theories, and all unitary Hubbard–Stratonovich auxiliary-field theories upon integrating out non-dynamical mediators):
$$\mathcal{L}[\lambda] = \frac{1}{2}\sum_{a=1}^D \big((\partial\phi_a)^2 - m^2\phi_a^2\big) - \frac{1}{4!}\sum_{a,b,c,d=1}^D \lambda_{abcd}\,\phi_a\phi_b\phi_c\phi_d, \qquad \lambda_{abcd} \in \mathrm{Sym}^4(\mathbb{R}^D).$$
*(Remark on heavier fields and higher-point vertices: Adding arbitrary heavier fields $\chi_\alpha$ of mass $M_\alpha > m$ does not alter the $s=4m^2$, $t=4m^2$, or $s=16m^2$ threshold discontinuities of mass-$m$ loops; adding local $\phi^6$ or higher-point vertices adds a constant pole-free vector $|v_0\rangle$ to $|\mathcal{M}_{C\to 4}^{\mathrm{tree}}\rangle$ without altering the principal $10\times 10$ pole-residue Gram block $G$.)*

Fix an arbitrary normalized two-particle scattering state $|C\rangle = \sum_{a,b=1}^D C_{ab}|a,b\rangle \in \mathcal{H}_1 \otimes \mathcal{H}_1$ with $\|C\|_F^2 = \operatorname{Tr}(C^\dagger C) = 1$ ($C \in \mathbb{C}^{D\times D}$ may be symmetric or non-symmetric, factorized or entangled). More generally, allow a probability measure $\mu$ on $\mathrm{Sym}^4(\mathbb{R}^D)$ (quenched or annealed random couplings), with expectation $\mathbb{E}[\cdot] \equiv \int (\cdot)\,d\mu(\lambda)$.

Define the linear operator $\mathbf{L}$ on $\mathbb{C}^{D\times D}$ by $(\mathbf{L}C)_{ab} = \sum_{c,d}\lambda_{abcd}C_{cd}$ (note $\mathbf{L}C$ is always symmetric), the real symmetric matrices $V^{(x,y)}_{ac} \equiv \lambda_{acxy}$, and the positive semidefinite **2-loop sunset (melon) self-energy matrix**
$$\mathcal{S}_{ab} \equiv \sum_{c,x,y=1}^D \lambda_{acxy}\lambda_{bcxy} = \left(\sum_{x,y=1}^D (V^{(x,y)})^2\right)_{ab} \succeq 0.$$
Define the average 2-loop sunset self-energy weights of the two external legs in channel $|C\rangle$:
$$w_{\mathrm{sunset},C}^{(1)} \equiv \operatorname{Tr}(C C^\dagger \mathcal{S}) \ge 0, \qquad w_{\mathrm{sunset},C}^{(2)} \equiv \operatorname{Tr}(C^\dagger C\,\mathcal{S}) \ge 0$$
(which coincide, $w_{\mathrm{sunset},C}^{(1)} = w_{\mathrm{sunset},C}^{(2)} \equiv w_{\mathrm{sunset},C}$, whenever $C^T = C$ is bosonic-symmetric). The channel weights of the 0-, 1-, and 2-loop Feynman graphs are:
$$\begin{aligned}
w_0 &= \langle C | \mathbf{L} | C \rangle = \sum_{a,b,c,d} C^*_{ab}\lambda_{abcd}C_{cd}, \\
w_{1,s} &= \|\mathbf{L}C\|_F^2 \ge |w_0|^2 \qquad\text{(Cauchy–Schwarz)}, \\
w_{1,t} &= \sum_{x,y} \operatorname{Tr}\!\big(C^T V^{(x,y)} C^* V^{(x,y)}\big), \qquad w_{1,u} = \sum_{x,y} \operatorname{Tr}\!\big(C V^{(x,y)} C^* V^{(x,y)}\big), \\
w_{\mathrm{wg}} &= \sum_{x,y} \operatorname{Tr}\!\big((\mathbf{L}C) V^{(x,y)} C^* V^{(x,y)}\big).
\end{aligned}$$

### 3.2. Theorem 3A (Exact 1-Loop Crossing–Sunset Inequality)

**Theorem 3A.** For every $\lambda \in \mathrm{Sym}^4(\mathbb{R}^D)$, every $C \in \mathbb{C}^{D\times D}$, and every probability measure $\mu$ on $\mathrm{Sym}^4(\mathbb{R}^D)$:
$$|\mathbb{E}[w_{1,t}]| \;\le\; \sqrt{\mathbb{E}\!\left[w_{\mathrm{sunset},C}^{(1)}\right]\,\mathbb{E}\!\left[w_{\mathrm{sunset},C}^{(2)}\right]} \;\le\; \frac{1}{2}\Big(\mathbb{E}\!\left[w_{\mathrm{sunset},C}^{(1)}\right] + \mathbb{E}\!\left[w_{\mathrm{sunset},C}^{(2)}\right]\Big),$$
and identically for $|\mathbb{E}[w_{1,u}]|$. When $C = C^T$ is symmetric, $|\mathbb{E}[w_{1,t}]| = |\mathbb{E}[w_{1,u}]| \le \mathbb{E}[w_{\mathrm{sunset},C}]$.

*Proof.* For each realization $\lambda$ and each internal pair $(x,y)$, write $V \equiv V^{(x,y)} = V^T = V^\dagger$ (real symmetric). Observe that $(C^T C^*)_{ij} = \sum_k C_{ki} C^*_{kj} = (C^\dagger C)^T_{ij}$ and $(C^* C^T)_{ij} = \sum_k C^*_{ik} C_{jk} = (C C^\dagger)^T_{ij}$; since $(V^2)^T = V^2$ is real symmetric, $\operatorname{Tr}(M^T V^2) = \operatorname{Tr}(M V^2)$ for every matrix $M$.

For the $t$-channel bubble, using $V_{bd} = V_{db}$:
$$w_{1,t} = \sum_{x,y}\sum_{a,b,c,d} (C^T)_{ba} V_{ac} C^*_{cd} V_{db} = \sum_{x,y}\operatorname{Tr}(C^T V C^* V) = \sum_{x,y}\operatorname{Tr}\!\big((V C^*)^\dagger (C^* V)\big).$$
In the Frobenius inner product $\langle X, Y \rangle_F = \operatorname{Tr}(X^\dagger Y)$, the two norms squared are
$$\|V C^*\|_F^2 = \operatorname{Tr}(C^T V^2 C^*) = \operatorname{Tr}(C^* C^T V^2) = \operatorname{Tr}\!\big((C C^\dagger)^T V^2\big) = \operatorname{Tr}(C C^\dagger V^2),$$
$$\|C^* V\|_F^2 = \operatorname{Tr}(V C^T C^* V) = \operatorname{Tr}(C^T C^* V^2) = \operatorname{Tr}\!\big((C^\dagger C)^T V^2\big) = \operatorname{Tr}(C^\dagger C\, V^2).$$
Summing over $(x,y)$ and using $\sum_{x,y} (V^{(x,y)})^2 = \mathcal{S}$, Cauchy–Schwarz over matrix entries, $(x,y)$, and $\mu(\lambda)$ yields
$$|\mathbb{E}[w_{1,t}]| \le \mathbb{E}\!\left[\sum_{x,y}\|V^{(x,y)}C^*\|_F \|C^* V^{(x,y)}\|_F\right] \le \mathbb{E}\!\left[\sqrt{w_{\mathrm{sunset},C}^{(1)}\, w_{\mathrm{sunset},C}^{(2)}}\right] \le \sqrt{\mathbb{E}\!\left[w_{\mathrm{sunset},C}^{(1)}\right]\mathbb{E}\!\left[w_{\mathrm{sunset},C}^{(2)}\right]}.$$

For the $u$-channel bubble, using $V_{ad} = V_{da}$:
$$w_{1,u} = \sum_{x,y}\sum_{a,b,c,d} C_{ab} V_{bc} C^*_{cd} V_{da} = \sum_{x,y}\operatorname{Tr}(C V C^* V) = \sum_{x,y}\operatorname{Tr}\!\big((V C^\dagger)^\dagger (C^* V)\big).$$
Here $\|V C^\dagger\|_F^2 = \operatorname{Tr}(C V^2 C^\dagger) = \operatorname{Tr}(C^\dagger C\, V^2)$ and $\|C^* V\|_F^2 = \operatorname{Tr}(C^\dagger C\, V^2)$, giving $|w_{1,u}| \le w_{\mathrm{sunset},C}^{(2)}$. Equivalently, transposing inside the trace gives $w_{1,u} = \sum_{x,y}\operatorname{Tr}(C^T V C^\dagger V) = \sum_{x,y}\operatorname{Tr}\!\big((V C^*)^\dagger (C^\dagger V)\big)$, where $\|V C^*\|_F^2 = \|C^\dagger V\|_F^2 = \operatorname{Tr}(C C^\dagger V^2)$, giving $|w_{1,u}| \le w_{\mathrm{sunset},C}^{(1)}$. Hence $|w_{1,u}| \le \min\!\big(w_{\mathrm{sunset},C}^{(1)}, w_{\mathrm{sunset},C}^{(2)}\big) \le \sqrt{w_{\mathrm{sunset},C}^{(1)} w_{\mathrm{sunset},C}^{(2)}}$, and averaging over $\mu(\lambda)$ yields the same bound for $|\mathbb{E}[w_{1,u}]|$ (verified with zero violations across 200 random complex non-symmetric $C$ and real symmetric $\lambda$ in `verify_all.py`, Check 5). $\square$

**Consequence:** Any unitary quartic theory (or random-coupling ensemble) with $O(1)$ crossed-channel 1-loop bubbles ($|\mathbb{E}[w_{1,t}]| = 1$) **must** possess an $O(1)$ 2-loop sunset self-energy ($\frac{1}{2}(\mathbb{E}[w_{\mathrm{sunset}}^{(1)}] + \mathbb{E}[w_{\mathrm{sunset}}^{(2)}]) \ge 1$) on the scattered particles' propagators. Bare-propagator 2PRR (whether Feynman-2PRR or dispersive AM-2PRR) is therefore obstructed already at one loop.

### 3.3. Theorem 3B (Exact 2-Loop Wineglass–Frog–Sunset Inequality)

**Theorem 3B.** Let $w_{\mathrm{frog},s} \equiv \operatorname{Tr}\!\big((\mathbf{L}C)^\dagger (\mathbf{L}C)\,\mathcal{S}\big) \ge 0$ be the weight of the 3-loop `FROG` diagram (a 2-loop sunset inserted on an internal line of the 1-loop $s$-channel bubble). Then for every $\lambda \in \mathrm{Sym}^4(\mathbb{R}^D)$, every $C \in \mathbb{C}^{D\times D}$, and every probability measure $\mu$:
$$|\mathbb{E}[w_{\mathrm{wg}}]|^2 \;\le\; \mathbb{E}[w_{\mathrm{frog},s}] \cdot \mathbb{E}\!\left[w_{\mathrm{sunset},C}^{(2)}\right].$$

*Proof.* Set $M \equiv \mathbf{L}C = M^T$. For each realization $\lambda$ and each $(x,y)$, write $V = V^{(x,y)} = V^T$. Then
$$w_{\mathrm{wg}} = \sum_{x,y} \operatorname{Tr}(M V C^* V) = \sum_{x,y} \operatorname{Tr}\!\big((V M^\dagger)^\dagger (C^* V)\big).$$
Since $\|V M^\dagger\|_F^2 = \operatorname{Tr}(M V^2 M^\dagger) = \operatorname{Tr}(M^\dagger M\, V^2)$ and $\|C^* V\|_F^2 = \operatorname{Tr}(V C^T C^* V) = \operatorname{Tr}((C^\dagger C)^T V^2) = \operatorname{Tr}(C^\dagger C\, V^2)$, Cauchy–Schwarz over matrix entries, $(x,y)$, and $\mu(\lambda)$ yields
$$|\mathbb{E}[w_{\mathrm{wg}}]| \le \mathbb{E}\!\left[\sqrt{\operatorname{Tr}(M^\dagger M\,\mathcal{S})\,\operatorname{Tr}(C^\dagger C\,\mathcal{S})}\right] \le \sqrt{\mathbb{E}[w_{\mathrm{frog},s}]\,\mathbb{E}\!\left[w_{\mathrm{sunset},C}^{(2)}\right]}. \quad \square$$

**Consequence:** Any unitary local quartic theory (or random-coupling ensemble) with finite 2-loop self-energy $\mathbb{E}[w_{\mathrm{sunset},C}^{(2)}] = O(1)$ and nonzero 2-loop wineglass $\mathbb{E}[w_{\mathrm{wg}}] = 1$ (required by **both** Feynman-2PRR and dispersive AM-2PRR!) necessarily generates a nonvanishing 3-loop `FROG` contribution $\mathbb{E}[w_{\mathrm{frog},s}] \ge 1/\mathbb{E}[w_{\mathrm{sunset},C}^{(2)}] > 0$. This rules out realizing even the **dispersive Atkinson–Mandelstam 2PRR amplitude** in any unitary local quartic QFT or random-coupling ensemble.

### 3.4. Theorem 3C (Exact $10 \times 10$ Four-Particle Unitarity Gram Matrix Positivity)

For each realization $\lambda \in \mathrm{Sym}^4(\mathbb{R}^D)$ and any normalized state $C \in \mathbb{C}^{D\times D}$, the tree-level $2\to 4$ amplitude vector in the internal four-particle Hilbert space $\mathcal{H}_4 = (\mathbb{C}^D)^{\otimes 4}$ expands in the 10 momentum-space pole functions $f_\alpha(p_1,p_2;q)$ as
$$|\mathcal{M}_{C\to 4}^{\mathrm{tree}}(p_1,p_2;q)\rangle = -\sum_{\alpha=1}^{10} f_\alpha(p_1,p_2;q)\,|v_\alpha\rangle,$$
where the 10 constant state vectors $|v_\alpha\rangle \in \mathcal{H}_4$ are:
$$\begin{aligned}
(v_{A_5})_{a_5 a_6 a_7 a_8} &= \sum_u (\mathbf{L}C)_{a_5 u}\,\lambda_{u a_6 a_7 a_8} \quad (\text{and } S_4\text{-permutations for } A_6, A_7, A_8), \\
(v_{B_{56}})_{a_5 a_6 a_7 a_8} &= \sum_{x,y,u} C_{xy}\,\lambda_{x a_5 a_6 u}\,\lambda_{y a_7 a_8 u} \quad (\text{and } S_4\text{-permutations for } B_{ij}).
\end{aligned}$$
Since the inner product on $\mathcal{H}_4$ is positive definite, the $10\times 10$ Gram matrix $G(\lambda)_{\alpha\beta} \equiv \langle v_\alpha | v_\beta \rangle$ is positive semidefinite for every realization $\lambda$, and hence its ensemble average $G \equiv \mathbb{E}[G(\lambda)] \succeq 0$ is positive semidefinite. Moreover, because the unitary permutation representation $U_\pi$ of $S_4$ on $\mathcal{H}_4 = (\mathbb{C}^D)^{\otimes 4}$ satisfies $U_\pi |v_\alpha\rangle = |v_{\pi(\alpha)}\rangle$, $G$ is automatically $S_4$-invariant: $G_{\pi(\alpha),\pi(\beta)} = G_{\alpha\beta}$ for all $\pi \in S_4$, so $G$ depends solely on the seven $S_4$-orbit weights
$$(w_{\mathrm{frog}},\, w_{\mathrm{eye}},\, w_{\mathrm{kite,in}},\, w_{\mathrm{kite,out}},\, w_{\mathrm{Aks},t},\, w_{\mathrm{Aks},u},\, w_{K_4})$$
corresponding respectively to $(A_i,A_i)$, $(A_i,A_j)_{i\ne j}$, $(A_i,B_{jk})_{i\in\{j,k\}}$, $(A_i,B_{jk})_{i\notin\{j,k\}}$, $(B_{ij},B_{ij})$, $(B_{ij},B_{\overline{ij}})$, and $(B_{ij},B_{ik})_{|\{i,j\}\cap\{i,k\}|=1}$.

**Theorem 3C (Exact $S_4$-Irrep Spectral Inequalities).**  
Under $S_4$, the 10-dimensional tree space decomposes as $(1_A \oplus 3_A) \oplus (1_B \oplus 3_B \oplus 2_B)$. In the explicit orthogonal basis $P = [u_{1A}, u_{1B}, a_1, b_1, a_2, b_2, a_3, b_3, c_1, c_2]$ (constructed and verified to $2.8\times 10^{-14}$ in `verify_all.py`, Check 4), $P^T G P$ is block-diagonal with:
1. One $2\times 2$ trivial block ($1_A \oplus 1_B$):
   $$B_1 = \begin{pmatrix} w_{\mathrm{frog}} + 3\,w_{\mathrm{eye}} & \sqrt{6}\,(w_{\mathrm{kite,in}} + w_{\mathrm{kite,out}}) \\ \sqrt{6}\,(w_{\mathrm{kite,in}} + w_{\mathrm{kite,out}}) & w_{\mathrm{Aks},t} + w_{\mathrm{Aks},u} + 4\,w_{K_4} \end{pmatrix} \succeq 0.$$
2. Three identical $2\times 2$ standard blocks ($3_A \oplus 3_B$):
   $$B_3 = \begin{pmatrix} w_{\mathrm{frog}} - w_{\mathrm{eye}} & \sqrt{2}\,(w_{\mathrm{kite,in}} - w_{\mathrm{kite,out}}) \\ \sqrt{2}\,(w_{\mathrm{kite,in}} - w_{\mathrm{kite,out}}) & w_{\mathrm{Aks},t} - w_{\mathrm{Aks},u} \end{pmatrix} \succeq 0.$$
3. Two identical $1\times 1$ blocks ($2_B$):
   $$B_2 = \big(w_{\mathrm{Aks},t} + w_{\mathrm{Aks},u} - 2\,w_{K_4}\big) \ge 0.$$

Therefore, **every** unitary local quartic QFT (and every probability ensemble thereof) in **every** normalized scattering channel $|C\rangle$ obeys all five sharp inequalities:
$$\begin{aligned}
\text{(i)}\quad & w_{\mathrm{frog}} \ge w_{\mathrm{eye}}, \\
\text{(ii)}\quad & w_{\mathrm{Aks},t} \ge w_{\mathrm{Aks},u}, \\
\text{(iii)}\quad & (w_{\mathrm{frog}} - w_{\mathrm{eye}})(w_{\mathrm{Aks},t} - w_{\mathrm{Aks},u}) \ge 2\,(w_{\mathrm{kite,in}} - w_{\mathrm{kite,out}})^2, \\
\text{(iv)}\quad & w_{\mathrm{Aks},t} + w_{\mathrm{Aks},u} \ge 2\,w_{K_4}, \\
\text{(v)}\quad & (w_{\mathrm{frog}} + 3\,w_{\mathrm{eye}})(w_{\mathrm{Aks},t} + w_{\mathrm{Aks},u} + 4\,w_{K_4}) \ge 6\,(w_{\mathrm{kite,in}} + w_{\mathrm{kite,out}})^2.
\end{aligned}$$

**Immediate Corollaries:**
1. **Pure 2PRR** $(0,1,1,1,1,1,0)$ has four negative eigenvalues: $\operatorname{spec}(G_{\mathrm{2PRR}}) = \big\{\frac{5-\sqrt{97}}{2},\, -1,\, -1,\, -1,\, 0,\, 0,\, 0,\, 2,\, 2,\, \frac{5+\sqrt{97}}{2}\big\}$ (with $\frac{5-\sqrt{97}}{2} \approx -2.424429$). It violates (i) ($0 < 1$) and (v) ($6 < 24$).
2. **Dressed-propagator crossing-symmetric parquet** $(1,1,1,1,1,1,w_{K_4})$: inequality (iv) forces $w_{K_4} \le 1$, while inequality (v) forces $4(2 + 4 w_{K_4}) \ge 24 \implies w_{K_4} \ge 1$. Hence **$w_{K_4} = 1$ is uniquely pinned**—no partial suppression of the open-envelope $K_4$ graph is possible! (Setting $w_{K_4} = 0$ gives minimum eigenvalue $-2$.)
3. **Arbitrary frog-enhanced crossing-symmetric parquet** $(w_{\mathrm{frog}}, 1, 1, 1, 1, 1, 0)$: inequality (v) requires $2(w_{\mathrm{frog}} + 3) \ge 24 \iff \mathbf{w_{\mathrm{frog}} \ge 9}$.
4. **Single-Flavor Decoupling Rigidity (Corollary 3D):** For elastic scattering of a single real scalar state $C = e_1 e_1^T$, define the positive semidefinite matrix $K_{cd} \equiv \sum_{a,b} \lambda_{1abc}\lambda_{1abd}$. Then $K_{11} = \sum_{a,b}\lambda_{11ab}^2 = w_{1,s} \ge w_0^2$, while $w_{\mathrm{Aks},t} = \operatorname{Tr}(K^2) = K_{11}^2 + 2\sum_{c\ne 1}K_{1c}^2 + \sum_{c,d\ne 1}K_{cd}^2 \ge K_{11}^2 = w_{1,s}^2 \ge w_0^4$. Thus matching merely $w_{1,s} = w_0^2 + o(1)$ and $w_{\mathrm{Aks},t} = w_0^4 + o(1)$ forces $K_{cc} = \sum_{a,b}\lambda_{1abc}^2 \to 0$ for all $c \ne 1$, i.e., $\sum_{(a,b,c)\ne(1,1,1)}\lambda_{1abc}^2 \to 0$, decoupling $\phi_1$ completely and pinning $w_{K_4} = w_{\mathrm{frog}} = w_0^4 + o(1)$.

---

## 4. Exact Accounting of Known Large-$N$ Constructions

Our theorems unify and explain the exact behavior of every microscopic large-$N$ construction cited in `PC-3705`:

1. **$O(N)$ Vector Models (Singlet Channel):**  
   For $\lambda_{abcd} = \frac{1}{N}(\delta_{ab}\delta_{cd}+\delta_{ac}\delta_{bd}+\delta_{ad}\delta_{bc})$ and $C = I_N/\sqrt{N}$, $w_{1,s}/w_0^2 = 1$ while $w_{1,t}/w_0^2 = w_{\mathrm{sunset}}/w_0^2 = \frac{3N+6}{(N+2)^2} = O(1/N) \to 0$. Only $s$-channel bubble chains survive; crossing symmetry fails.

2. **Large-$N$ Hermitian Matrix Models (`hep-th/9605005`, $\mathcal{L}_{\mathrm{int}} = -\frac{g}{4N}\operatorname{Tr}(M^4)$):**  
   In the planar limit ($N \to \infty$), each of the $4! = 24$ color-ordered four-particle sectors $(0\to \pi(5)\to \pi(6)\to \pi(7)\to \pi(8)\to 1)$ is asymptotically orthogonal.
   - For the **ordered adjoint channel** $|\Psi_{01}^{\mathrm{ord}}\rangle = \frac{1}{\sqrt{N}}\sum_k |M_{0k}, M_{k1}\rangle$ ($0\ne 1$), only three of the 10 trees are planar per color ordering ($A_{\pi(5)}, A_{\pi(8)}, B_{\pi(5)\pi(6)}$ with equal amplitude $1$). Summing over all 24 color orderings gives exact planar ratios (normalized to $w_{\mathrm{Aks},t} = 1$):
     $$(w_{\mathrm{frog}}, w_{\mathrm{eye}}, w_{\mathrm{kite,in}}, w_{\mathrm{kite,out}}, w_{\mathrm{Aks},t}, w_{\mathrm{Aks},u}, w_{K_4}) = \left(3,\; 1,\; \frac{1}{2},\; \frac{1}{2},\; 1,\; 0,\; 0\right).$$
     This satisfies all five inequalities of Theorem 3C and **exactly saturates** inequality (v): $(3+3)(1+0+0) = 6\cdot(1)^2$. Thus matrix models kill $K_4$ precisely by setting $w_{\mathrm{Aks},u} = 0$ (no $u$-channel) and enhancing `FROG` to $3\,w_{\mathrm{eye}}$, while retaining planar non-2PRR graphs (`FROG` at 3 loops, $W_4$ at 4 loops).
   - For the **boson-symmetrized adjoint channel** $C_{\mathrm{sym}} = (C_{\mathrm{ord}} + C_{\mathrm{ord}}^T)/\sqrt{2}$, $w_{1,s}/w_0^2 \to 1$ while $w_{1,t}/w_0^2 = w_{1,u}/w_0^2 \to \frac{1}{2}$ (breaking $s\leftrightarrow t\leftrightarrow u$ crossing!), and the exact large-$N$ 3-loop ratios (normalized to $w_{\mathrm{Aks},t} = 1$) are $(6, 2, 1, 1, 1, 1, 0)$, again **exactly saturating** inequality (v) ($(6+6)(2) = 24$) while keeping `FROG` and $W_4$.

3. **$O(N)^r$ Rank-$r$ Tensor Models (`arXiv:1611.08915`) — Exact Color-Loop Theorem (Including Non-Channel Invariant Extractions):**  
   **Theorem 4.** Let $V$ be any quartic $O(N)^r$-invariant interaction of a real rank-$r$ tensor field $\phi_{a_1\dots a_r}$ whose $r$ colors pair the four legs of the vertex as $k_s$ $s$-pairings $(12)(34)$, $k_t$ $t$-pairings $(13)(24)$, and $k_u$ $u$-pairings $(14)(23)$ ($k_s + k_t + k_u = r$). If $V$ is crossing-symmetric ($s\leftrightarrow t\leftrightarrow u$), then $k_s = k_t = k_u = k$ ($r = 3k$, e.g. $k=1$ is the $O(N)^3$ tetrahedron). Then:
   - The **2-loop melon (sunset)** obtained by gluing two copies of $V$ along three edges has exactly **$3k$ closed color loops** (scaling as $N^{3k}$).
   - The **1-loop $s$-channel bubble** obtained by gluing two copies of $V$ along two edges has only **$k$ closed color loops** (scaling as $N^k$), and its external color contraction has type **$(k, 2k, 0)$** (untwisted) or **$(k, 0, 2k)$** (twisted)—a crossing-asymmetric **pillow** invariant, never $(k,k,k)$.

   *Proof.* In the 2-loop melon, for every color $c \in \{1,\dots,3k\}$, the pair of internal edges not connected to the external leg on the left vertex matches the identical pair on the right vertex, forming one closed color loop per color ($3k$ total). In the 1-loop $s$-channel bubble connecting legs $(3,4)$ of $V_L$ to $(1',2')$ of $V_R$: each of the $k$ $s$-colors forms one closed internal loop and leaves an $s$-pairing $(1,2)(3',4')$; each of the $k$ $t$-colors and $k$ $u$-colors forms zero closed loops and maps both to $t$-pairings $(1,3')(2,4')$ (untwisted gluing $3\leftrightarrow 1', 4\leftrightarrow 2'$) or both to $u$-pairings $(1,4')(2,3')$ (twisted gluing $3\leftrightarrow 2', 4\leftrightarrow 1'$). Hence the bubble generates $(k,2k,0)$ or $(k,0,2k) \ne (k,k,k)$. $\square$

   Thus, at the melonic scaling $g/N^{3k/2}$ (where the 2-loop melon is $O(1)$), 1-loop bubbles in the $(k,k,k)$ invariant vanish as $O(N^{-2k})$, while pillow channels retain only single-channel ladders (no crossing symmetry). This obstructs even **non-channel** invariant-tensor coefficient extractions in all $O(N)^r$ tensor models.

4. **Hermitian Bosonic Kraichnan Random-Phase Models (`arXiv:2209.12200`):**  
   In Green & Ainsworth (`arXiv:2209.12200`), random phases $\varphi = 1 - (1-\sigma)(1-\tau)(1-\upsilon)$ attached to $N$ Fourier-transformed copies of a fermionic Hamiltonian generate the $\Phi$-derivable FLEX functional whose conserving response kernel $\Gamma' = \Gamma + \Gamma''$ breaks crossing symmetry. Adapting this construction to real scalars via any Hermitian $S_4$-symmetric random-phase tensor $\varphi_{\nu_1\nu_2\nu_3\nu_4}$ produces a probability ensemble of unitary local quartic Hamiltonians; by Theorems 1 and 3A–3C, the disorder-averaged amplitude still obeys $w_{\mathrm{sunset}} \ge |w_{1,t}|$, $w_{\mathrm{frog}}\,w_{\mathrm{sunset}} \ge |w_{\mathrm{wg}}|^2$, and $G \succeq 0$ (explicitly verified on $\mathbb{Z}_6$ ensembles in `verify_all.py`, Check 6).

5. **Conformal Fishnet Theory (`arXiv:1812.06997`):**  
   Bi-scalar fishnet theory evades Theorem 3A (achieving zero self-energies $\Sigma = 0$) precisely by being **non-Hermitian** (chiral $\operatorname{Tr}(\phi_1^\dagger \phi_2^\dagger \phi_1 \phi_2)$ without its Hermitian conjugate), and reaches only a chiral non-crossing-symmetric subclass of planar graphs.

---

## 5. Sharpness of Unitarity: Non-Unitary Complex and Single-Ghost Realizations

To confirm that **unitarity (positivity of the Hilbert-space metric)**—and not locality, Bose symmetry, coupling reality, or finite rank—is the exact algebraic obstruction at three loops, we drop metric positivity (`verify_all.py`, Check 7):

**Proposition 5 (Exact 3-Loop Solvability Without Unitarity).**  
1. For a non-Hermitian complex symmetric tensor $\lambda \in \mathrm{Sym}^4(\mathbb{C}^3)$ with $C \in \mathrm{Sym}^2(\mathbb{C}^3)$, all eleven 0–3 loop pure-2PRR contractions ($w_0 = w_{1,s} = w_{1,t} = w_{\mathrm{wg}} = w_{\mathrm{eye}} = w_{\mathrm{kite}} = w_{\mathrm{Aks},t} = w_{\mathrm{Aks},u} = 1$, $w_{\mathrm{sunset}} = w_{\mathrm{frog}} = w_{K_4} = 0$) admit an explicit solution at $D = 3$ with residual norm $2.99 \times 10^{-15}$.
2. Even restricting to **real** couplings $\lambda \in \mathrm{Sym}^4(\mathbb{R}^3)$ and **real** $C \in \mathrm{Sym}^2(\mathbb{R}^3)$ with a single negative-norm ghost field (indefinite metric $\eta = \mathrm{diag}(+1, +1, -1)$), all eleven 0–3 loop pure-2PRR contractions are solved simultaneously at $D = 3$ with residual norm $8.39 \times 10^{-15}$.

In both non-unitary witnesses, the indefinite inner product accommodates the four negative eigenvalues of $G_{\mathrm{2PRR}}$—precisely mirroring the unphysical negative $S$-wave inelasticity $\eta_{0,\mathrm{Feyn\text{-}2PRR}}^{(3)}(s) < 0$ (which corresponds to $|S_0(s)| > 1$, impossible in a positive-norm Hilbert space). Moreover, on the $D = 3$ complex witness the 4-loop planar cross $W_4 \approx +11.09 + 0.27i \ne 0$ remains unsuppressed.

---

## 6. Fate of Multiparticle Unitarity Cuts

The problem statement asks what happens to the cuts required by multiparticle unitarity in any candidate channel. Our analysis provides the exact, complete answer:

1. **Why Bose Symmetry Alone Is Not the Whole Story—and Why Crossing Closes the Escape Hatch:**  
   In single-scalar $\phi^4$, Bose symmetry of the 4-particle state forces the $K_4$ open-envelope graph to accompany the `AKS` graph (`arXiv:2601.22145`, Fig. 19). In a multi-index large-$N$ theory, intermediate 4-particle states carry distinguishable color indices, so the `AKS` Type-$B$ block $G^{(B)}_{\mathrm{2PRR}} = I_3 \otimes J_2$ is **by itself positive semidefinite** (eigenvalues $\{2,2,2,0,0,0\}$). This is why large-$N$ matrix models *can* suppress $K_4$ to zero without violating 4-particle unitarity: color distinguishability makes overlapping Type-$B$ trees asymptotically orthogonal!
2. **Where Unitarity Actually Breaks Under Crossing Symmetry:**  
   Full $s \leftrightarrow t \leftrightarrow u$ crossing symmetry forces not only `AKS` ($B\times B$), but also the 2PRR graphs `EYE` ($A\times A$, off-diagonal) and `KITE` ($A\times B$, negative interference) to survive at full weight $1$. Once the Type-$A$ trees $A_i$ are coupled to the Type-$B$ trees $B_{ij}$ through `KITE`, Cauchy–Schwarz positivity in the $10\times 10$ four-particle Hilbert space rigidly couples `FROG`, `EYE`, `KITE`, `AKS`, and $K_4$:
   - Killing `FROG` ($w_{\mathrm{frog}} = 0$) immediately violates $w_{\mathrm{frog}} \ge w_{\mathrm{eye}}$ (because the four Type-$A$ vectors $|v_{A_i}\rangle$ cannot have zero norm while having nonzero mutual overlap $w_{\mathrm{eye}} = 1$!).
   - Killing $K_4$ ($w_{K_4} = 0$) while keeping `FROG` $= 1$ immediately violates the trivial-irrep Cauchy–Schwarz bound $(w_{\mathrm{frog}}+3w_{\mathrm{eye}})(w_{\mathrm{Aks},t}+w_{\mathrm{Aks},u}+4w_{K_4}) \ge 6(w_{\mathrm{kite,in}}+w_{\mathrm{kite,out}})^2$ ($8 < 24$), because the six Type-$B$ vectors with $K_4=0$ have norm-squared sum $\big\|\sum B_{ij}\big\|^2 = 12$ instead of $36$, too small to sustain the inner product $\langle \sum A_i | \sum B_{jk} \rangle = 24$ with $\big\|\sum A_i\big\|^2 = 16$!
   - At the physical amplitude level, removing `FROG` and $K_4$ removes $+100$ of positive 4-body squared-amplitude weight at threshold while leaving the destructive interference `KITE` ($-96$) unmatched against `EYE` ($+12$) + `AKS` ($+48$), driving the total 4-body $S$-wave inelasticity strictly negative ($-36 < 0$).
3. **Implication for the Dispersive Atkinson–Mandelstam 2PRR Amplitude:**  
   The numerical solutions of `arXiv:2601.22145` satisfy $|S_J(s)| \le 1$ precisely because Eq. (2.23) does **not** sum the Feynman-graph 2PRR series beyond two loops: at three loops, replacing the true four-particle cuts of `EYE` + `KITE` + `AKS` by the Froissart–Gribov continuation $\eta_{\mathrm{AKS}}$ alone discards the negative `EYE + KITE` cut (implicitly adding $\Delta\eta_0^{(3)} > 0$). Nevertheless, Theorems 3A and 3B prove that even this unitary dispersive amplitude cannot arise from any unitary local quartic QFT or random-coupling ensemble, because matching just its 0-, 1-, and 2-loop amplitudes forces $w_{\mathrm{sunset}} \ge 1$ and $w_{\mathrm{frog}} > 0$.

---

## Verified Primary and Secondary Sources

1. M. A. Gümüş, D. Leflot, P. Tourkine, and A. Zhiboedov, *Neural S-matrix bootstrap II: solvable 4d amplitudes with particle production* (2026), https://arxiv.org/abs/2601.22145
2. P. Tourkine and A. Zhiboedov, *Scattering amplitudes from dispersive iterations of unitarity*, JHEP 11 (2023) 005, https://arxiv.org/abs/2303.08839
3. I. Ya. Aref'eva and A. P. Zubarev, *Parquet Approximation in Large N Matrix Theories* (1996), https://arxiv.org/abs/hep-th/9605005
4. F. Green and T. L. Ainsworth, *Hamiltonian perspective on parquet theory* (2022), https://arxiv.org/abs/2209.12200
5. I. R. Klebanov and G. Tarnopolsky, *Uncolored Random Tensors, Melon Diagrams, and the SYK Models*, Phys. Rev. D 95 (2017) 046004, https://arxiv.org/abs/1611.08915
6. G. P. Korchemsky, *Exact scattering amplitudes in conformal fishnet theory*, JHEP 08 (2019) 028, https://arxiv.org/abs/1812.06997
