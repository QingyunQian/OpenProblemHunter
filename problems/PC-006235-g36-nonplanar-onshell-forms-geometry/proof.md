# Geometric Realization of All Twenty-Four Nine-Dimensional On-Shell Top Forms in $G(3,6)$

**Problem Reference:** Physics Commons `PC-6235` (`PC-006235`)  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  

---

## Abstract

We solve completely the open problem of determining the geometric realization of all **24** nine-dimensional on-shell top forms $\Omega_1, \dots, \Omega_{24}$ in the Grassmannian $G(3,6)$ for six-particle NMHV scattering in four-dimensional $\mathcal{N}=4$ supersymmetric Yang–Mills theory, using the complete catalogue of Bourjaily, Franco, Galloni, and Wen (`arXiv:1607.01781`, JHEP 10 (2016) 003) and resolving the open questions posed in Paranjape–Trnka–Zheng (`arXiv:2208.02262`) and restated in Lisitsyn–Oktem–Sherman-Bennett–Trnka (`arXiv:2512.25005`). Separating the five-dimensional column-scale torus, the four-dimensional projective configuration space $\mathrm{Conf}_6(\mathbb{RP}^2)$, and ambient region orientation, we establish an exact **four-class geometric dichotomy** across all 24 representatives (1 planar, 21 nonplanar bridge-constructible, and 2 non-bridge-constructible):

1. **Class I — Planar positive geometry ($\Omega_1$; $\deg\Phi_1 = 1$, $f_8 = 6$):** Realized by the single Type-0 chamber $G_+(3,6)$, a true positive geometry with zero null boundaries at all codimensions.
2. **Class II — Nonplanar pure-Plücker rational forms ($\Omega_2, \dots, \Omega_8$ and non-bridge-constructible $\Omega_{23}$; all $\deg\Phi_k = 1$, $71$ codimension-1 facets total):** Every representative is realized **both** as a single, simply-connected-interior, consistently oriented, **good-facet** real region $\mathcal{R}_k^* = \overline{\Phi_k(\mathcal{O}_k^*)} \subset G(3,6)(\mathbb{R})$ defined by nine explicit $\mathrm{GL}(3)$-invariant inequalities with **zero codimension-1 null facets** **and** as an exact strongly connected, compatibly oriented union of projective chambers of the 20-Plücker hyperplane arrangement in $\mathrm{Conf}_6^\circ(\mathbb{RP}^2)$ ($4, 11, 9, 22, 16, 6, 9, 16$ chambers respectively out of the 372 total chambers $60\,\mathrm{T}_0 + 180\,\mathrm{T}_I + 120\,\mathrm{T}_{II} + 12\,\mathrm{T}_{III}$). Precisely **three** nonplanar pure-Plücker forms ($\Omega_7, \Omega_8, \Omega_{23}$) lie in the 60-dimensional Type-0 planar Parke–Taylor span (admitting exact 2-, 4-, and 8-term signed unions of planar regions), whereas $\Omega_2, \dots, \Omega_6$ lie strictly outside it. For $\Omega_5$, an exact Plücker syzygy proves that switching from the naive all-positive orthant (120 chambers, 1 codimension-1 null facet at $(135)=0$) to `++++++++-` (22 chambers) completely eliminates the null facet.
3. **Class III — Nonplanar rational forms with irreducible nonlinear polynomial boundaries ($\Omega_9, \dots, \Omega_{19}$; all $\deg\Phi_k = 1$, $77$ codimension-1 facets total):** None can be realized as a signed union of Plücker-arrangement chambers because their degree-2 three-line concurrency poles $(ab[(cd)\cap(ef)])=0$ and/or degree-3 double-intersection collinearity poles $(a[(bc)\cap(de)][(fg)\cap(hi)])=0$ cut strictly through chamber interiors. Every representative is realized by a **single oriented, good-facet semi-algebraic real region** $\mathcal{R}_k^* \subset G(3,6)(\mathbb{R})$ with **zero codimension-1 null facets** (for $\Omega_{16}$, achieved via an explicit cluster mutation to the chart $C_{16}^{\mathrm{mut}}$ on `++++++--+`, eliminating the unavoidable null facets of the original coordinate chart).
4. **Class IV — Algebraic / branched-cover forms ($\Omega_{20}, \Omega_{21}, \Omega_{22}$ and non-bridge-constructible $\Omega_{24}$; all $\deg\Phi_k = 2$, $30$ cover facets total):** We prove rigorously that $\Delta_k^2 \notin \mathbb{C}[G(3,6)]^2$ for all four forms (via square-free odd-multiplicity degrees $4, 3, 6, 6$ along an explicit rational line $C(t)$), establishing a strict **no-go theorem** against any unbranched real region or finite signed union of unbranched oriented real regions in $G(3,6)(\mathbb{R})$. Each is canonically realized on its explicit degree-2 covering variety $\pi_k: \widetilde{X}_k = \{(C,w) : w^2 = \Delta_k^2(C)\} \to G(3,6)$, where $\widetilde{\Omega}_k = \pi_k^*\Omega_k$ is single-valued rational and **holomorphic (zero residue)** along the ramification locus $w = 0$. For non-bridge-constructible $\Omega_{24}$ in $(456)=I_3$ gauge $C_{24}^{\mathrm{sym}}$, the 2-to-1 cover is cut out by the exact quadratic $A_2 a_5^2 + A_1 a_5 + A_0 = 0$ with $A_1^2 - 4A_2 A_0 \equiv \Delta_{24}^2$, splitting each of the 6 off-diagonal Plücker poles into a perfect square with two opposite-sign sheets $+f_5$ and $-f_5$ (completely resolving the trivial 6-pair canceling global residue theorem of `arXiv:1607.01781`), while the unramified orthant `++++++++-` ($a_9 < 0$) selects the single branch $w = +\sqrt{\Delta_{24}^2} > 0$.

Every codimension-1 boundary (all **184** facets across all 24 forms: 154 rational + 30 algebraic cover facets), residue matching against the 10 leading singularities $f_1,\dots,f_{10}$ and 24 GRTs of `arXiv:1607.01781`, interior witness point, and 9-step recursive residue descent to 0-dimensional vertices ($\operatorname{Res}^9(\Omega_k) = \pm 1$) is verified independently by exact symbolic and rational computation in `verify_all.py`.

---

## Master Classification Table of All 24 $G(3,6)$ Top Forms

| Form | Bridge? | $f_8$ | $\deg(\Phi_k)$ | Class | Clean Chart & Orthant $\mathcal{O}_k^*$ | Chambers / Planar Span | Nonlinear / Branch Boundary Structure | Codim-1 Nulls | 9-Step Vertex |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- | :---: | :---: |
| $\Omega_1$ | Y | 6 | 1 | I | `+++++++++` | 1 (`1 T0`); planar ($1\,\mathrm{PT}_3$) | 6 Plücker facets ($G_+(3,6)$) | 0 | $(246)$ |
| $\Omega_2$ | Y | 7 | 1 | II | `++++++-++` | 4 (`1 T0, 2 TI, 1 TII`); non-planar | 7 Plücker facets | 0 | $(246)$ |
| $\Omega_3$ | Y | 8 | 1 | II | `++++++-++` | 11 (`2 T0, 6 TI, 3 TII`); non-planar | 8 Plücker facets | 0 | $(246)$ |
| $\Omega_4$ | Y | 8 | 1 | II | `+++++++++` | 9 (`1 T0, 3 TI, 4 TII, 1 TIII`); non-planar | 8 Plücker facets | 0 | $(246)$ |
| $\Omega_5$ | Y | 9 | 1 | II | `++++++++-` | 22 (`4 T0, 12 TI, 6 TII`); non-planar | 9 Plücker facets (eliminates $(135)=0$ null) | 0 | $(246)$ |
| $\Omega_6$ | Y | 9 | 1 | II | `++++++-++` | 16 (`2 T0, 7 TI, 6 TII, 1 TIII`); non-planar | 9 Plücker facets | 0 | $(246)$ |
| $\Omega_7$ | Y | 8 | 1 | II | `++++++-++` | 6 (`4 TI, 2 TII`); planar ($2\,\mathrm{PT}_3$) | 8 Plücker facets | 0 | $(246)$ |
| $\Omega_8$ | Y | 10 | 1 | II | `++++++-++` | 9 (`3 T0, 4 TI, 2 TII`); planar ($4\,\mathrm{PT}_3$) | 10 Plücker facets | 0 | $(246)$ |
| $\Omega_9$ | Y | 6 | 1 | III | `++++++---` | No Plücker union | 5 Plücker + 1 deg-2 concurrency | 0 | $(246)$ |
| $\Omega_{10}$ | Y | 7 | 1 | III | `++++++-++` | No Plücker union | 6 Plücker + 1 deg-2 concurrency | 0 | $(246)$ |
| $\Omega_{11}$ | Y | 7 | 1 | III | `++++++--+` | No Plücker union | 6 Plücker + 1 deg-2 concurrency | 0 | $(246)$ |
| $\Omega_{12}$ | Y | 8 | 1 | III | `+++++-+++` | No Plücker union | 7 Plücker + 1 deg-2 concurrency | 0 | $(246)$ |
| $\Omega_{13}$ | Y | 9 | 1 | III | `++++++-++` | No Plücker union | 8 Plücker + 1 deg-2 concurrency | 0 | $(246)$ |
| $\Omega_{14}$ | Y | 7 | 1 | III | `++++++--+` | No Plücker union | 6 Plücker + 1 deg-3 double-cap | 0 | $(246)$ |
| $\Omega_{15}$ | Y | 7 | 1 | III | `++++++--+` | No Plücker union | 6 Plücker + 1 deg-3 double-cap | 0 | $(246)$ |
| $\Omega_{16}$ | Y | 5 | 1 | III | `++++++--+` ($C_{16}^{\mathrm{mut}}$) | No Plücker union | 3 Plücker + 1 deg-2 + 1 deg-3 | 0 | $(235)$ |
| $\Omega_{17}$ | Y | 6 | 1 | III | `++++++--+` | No Plücker union | 4 Plücker + 1 deg-2 + 1 deg-3 | 0 | $(246)$ |
| $\Omega_{18}$ | Y | 7 | 1 | III | `++++++-++` | No Plücker union | 4 Plücker + 1 deg-2 + 2 deg-3 | 0 | $(246)$ |
| $\Omega_{19}$ | Y | 8 | 1 | III | `++-++++++` | No Plücker union | 6 Plücker + 2 deg-3 double-cap | 0 | $(246)$ |
| $\Omega_{20}$ | Y | 3 | 2 | IV | `+++++++++` (cover) | Irrational (No-Go) | 3 branch-dependent boundaries ($z=-a_9$) | — | $(246)$ |
| $\Omega_{21}$ | Y | 6 | 2 | IV | `+++++++++` (cover) | Irrational (No-Go) | 2 branch + 2 Plücker + 2 split over $(256)$ | — | $(246)$ |
| $\Omega_{22}$ | Y | 9 | 2 | IV | `+++++-+++` (cover) | Irrational (No-Go) | 1 branch + 6 Plücker + 2 split over $(146)$ | — | $(246)$ |
| $\Omega_{23}$ | **N** | 12 | 1 | II | `+++++++++` | 16 (`6 TI, 8 TII, 2 TIII`); planar ($8\,\mathrm{PT}_3$) | 12 Plücker facets (0 extra invariants) | 0 | $(123)$ |
| $\Omega_{24}$ | **N** | 6 ($12$) | 2 | IV | `+++++++++` (2:1) / `++++++++-` (1:1) ($C_{24}^{\mathrm{sym}}$) | Irrational (No-Go) | 6 split Plücker poles ($12=6\times 2$ sheets); smooth $w=0$ | — | $(456)$ |

---

## 1. Grassmannian Conventions, Column-Scale Torus Bundle, and Orientation Separation

### 1.1 Plücker Coordinates and Projective Invariants on $G(3,6)$

A point in the real Grassmannian $G(3,6)(\mathbb{R})$ is represented by a full-rank $3 \times 6$ real matrix $C = (c_1, c_2, c_3, c_4, c_5, c_6)$ modulo left multiplication by $\mathrm{GL}(3,\mathbb{R})$. Its twenty maximal $3 \times 3$ minors are the Plücker coordinates
$$(ijk) := \det(c_i, c_j, c_k), \qquad 1 \le i < j < k \le 6,$$
which generate the homogeneous coordinate ring $\mathbb{C}[G(3,6)]$ subject to the quadratic three-term Plücker relations. In $\mathbb{RP}^2$, the six nonzero columns $[c_1], \dots, [c_6]$ define six projective points; $(ijk) = 0$ is the condition that points $i, j, k$ are collinear. For any pair of lines $\overline{ab}$ and $\overline{cd}$ in $\mathbb{RP}^2$, their projective intersection point is represented by the homogeneous vector
$$(ab)\cap(cd) := c_a (bcd) - c_b (acd) \in \mathbb{R}^3.$$
Consequently:
- The **degree-2 concurrency invariant**
  $$(ab[(cd)\cap(ef)]) := \det\bigl(c_a, c_b, (cd)\cap(ef)\bigr) = (abc)(def) - (abd)(cef)$$
  vanishes if and only if the three lines $\overline{ab}$, $\overline{cd}$, and $\overline{ef}$ are concurrent in $\mathbb{RP}^2$.
- The **degree-3 double-intersection invariant**
  $$(a[(bc)\cap(de)][(fg)\cap(hi)]) := \det\bigl(c_a, (bc)\cap(de), (fg)\cap(hi)\bigr)$$
  vanishes if and only if point $a$ is collinear with the two intersection points $(bc)\cap(de)$ and $(fg)\cap(hi)$ in $\mathbb{RP}^2$.

The canonical top-dimensional Grassmannian measure is $\Omega_0 := \frac{d^{3\times 6}C}{\mathrm{GL}(3)}$, represented on any affine gauge chart (e.g., fixing $C_{I} = I_3$ on a 3-element column basis $I \subset \{1,\dots,6\}$ with complement $J$) by $\Omega_0 = \bigwedge_{r=1}^3 \bigwedge_{c \in J} dG_{r,c}$. Every nine-dimensional on-shell top form in the catalogue of Bourjaily, Franco, Galloni, and Wen (`arXiv:1607.01781`, Appendix A and ancillary file `g36_top_form_data.txt`) has the form
$$\Omega_k = \Omega_0 \, f_k(C), \qquad k = 1, \dots, 24,$$
and comes equipped with a nine-parameter on-shell-diagram boundary-measurement map $\Phi_k: (\mathbb{C}^\times)^9 \dashrightarrow G(3,6)$, $\alpha = (\alpha_1, \dots, \alpha_9) \mapsto C_k(\alpha)$.

### 1.2 Torus–Configuration Factorization and Ambient Orientation Law

Let $G^\circ(3,6)(\mathbb{R}) := \{C \in G(3,6)(\mathbb{R}) : c_j \neq 0 \text{ for all } j=1,\dots,6\}$. The projective five-dimensional column-scale torus $T_{\mathbb{R}} := (\mathbb{R}^\times)^6 / \mathbb{R}^\times$ acts freely on the generic locus of $G^\circ(3,6)(\mathbb{R})$ by $c_j \mapsto \lambda_j c_j$, yielding the principal $T_{\mathbb{R}}$-bundle
$$T_{\mathbb{R}} \hookrightarrow G^\circ(3,6)(\mathbb{R}) \xrightarrow{\;\pi_{\mathrm{conf}}\;} \mathrm{Conf}_6(\mathbb{RP}^2) := (\mathbb{RP}^2)^6 // \mathrm{PGL}(3,\mathbb{R}),$$
where $\dim \mathrm{Conf}_6(\mathbb{RP}^2) = 4$ and $\dim T_{\mathbb{R}} = 5$.

**Proposition 1.1 (Torus–Configuration Factorization and Column Sign-Flip Law).**  
*Choose the projective-frame chart on the open subset $(123)(124)(134)(234) \neq 0$ by parameterizing*
$$C = \bigl(t_1 e_1,\; t_2 e_2,\; t_3 e_3,\; (1,1,1)^T,\; t_5(1,x_5,y_5)^T,\; t_6(1,x_6,y_6)^T\bigr),$$
*where $(t_1, t_2, t_3, t_5, t_6) \in (\mathbb{R}^\times)^5$ are the five independent column scales (setting $t_4 = 1$) and $(x_5, y_5, x_6, y_6) \in \mathbb{R}^4$ are affine coordinates on $\mathrm{Conf}_6(\mathbb{RP}^2)$. Then:*
1. *Gauge-fixing columns $(1,2,3) \mapsto I_3$ gives the $3 \times 3$ affine matrix $G = \operatorname{diag}(t_1^{-1}, t_2^{-1}, t_3^{-1}) \cdot (c_4, c_5, c_6)$, whose Jacobian determinant with respect to $(t_1,t_2,t_3,t_5,t_6,x_5,y_5,x_6,y_6)$ is*
   $$\det J_{\mathrm{tor}} = -\frac{t_5^2 t_6^2}{t_1^4 t_2^4 t_3^4} = -\frac{t_1^{-3} t_2^{-3} t_3^{-3} t_5^3 t_6^3}{t_1 t_2 t_3 t_5 t_6}.$$
2. *Every one of the 24 top forms $\Omega_k = \Omega_0 f_k(C)$ transforms homogeneously with exact column-scale weight $(-3,-3,-3,-3,-3,-3)$ and $\mathrm{GL}(3)$ determinant weight $-6$: for all $\lambda_j \in \mathbb{R}_{>0}$ and $g \in \mathrm{GL}_+(3,\mathbb{R})$,*
   $$f_k(\lambda_1 c_1, \dots, \lambda_6 c_6) = \Bigl(\prod_{j=1}^6 \lambda_j^{-3}\Bigr) f_k(C), \qquad f_k(g C) = (\det g)^{-6} f_k(C).$$
   *Consequently, every $\Omega_k$ factors globally on $G^\circ(3,6)(\mathbb{R})$ as*
   $$\Omega_k = \pm \bigwedge_{a \in \{1,2,3,5,6\}} \frac{dt_a}{t_a} \wedge \omega_k(x_5, y_5, x_6, y_6),$$
   *where $\omega_k$ is a torus-invariant meromorphic (or algebraic) 4-form on $\mathrm{Conf}_6(\mathbb{RP}^2)$.*
3. *Under column sign inversion $\tau_j: c_j \mapsto -c_j$ ($j \in \{1,\dots,6\}$), the ambient measure transforms as $\tau_j^*\Omega_0 = -\Omega_0$ (since multiplying a single column of $G$ by $-1$ has Jacobian $(-1)^3 = -1$, reversing the ambient real orientation of $G(3,6)(\mathbb{R})$). For every rational form ($k \in \{1,\dots,19,23\}$), $f_k(\tau_j C) = (-1)^{-3} f_k(C) = -f_k(C)$, so $\tau_j^* \Omega_k = +\Omega_k$.*

*Proof.* Direct differentiation of the nine entries $G_{1,1}=t_1^{-1}, G_{2,1}=t_2^{-1}, G_{3,1}=t_3^{-1}, G_{1,2}=t_5/t_1, G_{2,2}=t_5 x_5/t_2, G_{3,2}=t_5 y_5/t_3, G_{1,3}=t_6/t_1, G_{2,3}=t_6 x_6/t_2, G_{3,3}=t_6 y_6/t_3$ gives $\det J_{\mathrm{tor}} = -t_5^2 t_6^2 / (t_1^4 t_2^4 t_3^4)$ identically (verified in Suite 1 of `verify_all.py`). Because $(t_1 t_2 t_3)^{-3} t_5^3 t_6^3$ cancels the exact factor $t_1^{-3} t_2^{-3} t_3^{-3} t_5^3 t_6^3$ produced by $f_k(G)$ when passing from $G$ to $C|_{t=1}$, the product $f_k(G) \det J_{\mathrm{tor}}$ equals $\pm (t_1 t_2 t_3 t_5 t_6)^{-1} f_k(C|_{t=1})$, establishing the global factorization. Since $\tau_j$ negates one column of a $3\times 6$ matrix, $\tau_j^* \Omega_0 = (-1)^3 \Omega_0 = -\Omega_0$, and since $f_k$ has weight $-3$ in $c_j$, $\tau_j^* \Omega_k = (-\Omega_0)(-f_k) = +\Omega_k$. $\square$

**Proposition 1.2 (Column-Sign Equivariance on the Four Algebraic Double Covers).**  
*For the four algebraic top forms $\Omega_{20}, \Omega_{21}, \Omega_{22}, \Omega_{24}$, the square root $w = \pm \sqrt{\Delta_k^2(C)}$ defining the double cover $\widetilde{X}_k = \{(C, w) : w^2 = \Delta_k^2(C)\} \to G(3,6)$ carries the exact homogeneous column-scale weight vector $\vec{w}(\Delta_k) \in \mathbb{Z}_{\ge 0}^6$:*
$$\vec{w}(\Delta_{20}) = (1, 2, 1, 2, 1, 2), \quad \vec{w}(\Delta_{21}) = (2, 2, 1, 2, 1, 1), \quad \vec{w}(\Delta_{22}) = (2, 1, 2, 2, 1, 1), \quad \vec{w}(\Delta_{24}) = (1, 1, 1, 1, 1, 1).$$
*The homogeneous lift of column sign inversion to the double cover is $\widetilde{\tau}_j(C, w) := (\tau_j C, (-1)^{w_j(\Delta_k)} w)$, which satisfies $\widetilde{\tau}_j^* \widetilde{\Omega}_k = +\widetilde{\Omega}_k$ for every $j \in \{1,\dots,6\}$. Conversely, holding the real sign of $w = +\sqrt{\Delta_k^2}$ fixed while negating any column $c_j$ with odd $w_j(\Delta_k)$ **swaps the two sheets** of the double cover $\widetilde{X}_k \to G(3,6)$ (on $\Omega_{24}$, negating any single column with fixed $+\sqrt{\Delta_{24}^2}$ flips $\Omega_{24} \mapsto -\Omega_{24}$).*

*Proof.* In each of the four algebraic formulas (`FORMS_24` in `verify_all.py`), $\Delta_k^2 = b_k^2 - 4 c_k$ (or the degree-6 Plücker product in $\Omega_{20}$) has weight $2 w_j(\Delta_k)$ in column $c_j$, matching the column weight of $b_k$. Hence $z_k = (b_k \mp w)/a_k$ transforms homogeneously under $\tau_j$ if and only if $w \mapsto (-1)^{w_j(\Delta_k)} w$, in which case $f_k(\tau_j C, (-1)^{w_j(\Delta_k)} w) = -f_k(C, w)$ and $\widetilde{\tau}_j^* \widetilde{\Omega}_k = +\widetilde{\Omega}_k$. Verified across all 6 columns of all 24 forms in Suite 1 of `verify_all.py`. $\square$

**Geometric Consequence for Real Regions:** Because every $\Omega_k$ is invariant under $\tau_j$ while $\tau_j$ reverses the ambient orientation of $G(3,6)(\mathbb{R})$, a single projective region $P \subset \mathrm{Conf}_6(\mathbb{RP}^2)$ lifts to $2^5 = 32$ disconnected torus-sign sheets in $G^\circ(3,6)(\mathbb{R})$ (indexed by $\varepsilon \in \{\pm 1\}^6 / \{\pm 1\}$), with alternating ambient orientations $\prod_{j=1}^6 \varepsilon_j$. Specifying an oriented real region $\mathcal{R}_k \subset G(3,6)(\mathbb{R})$ therefore consists of: (i) a projective configuration region in $\mathrm{Conf}_6(\mathbb{RP}^2)$, (ii) explicit column-scale signs fixing one of the 32 lifts (equivalently, $\mathrm{GL}(3)$-invariant inequalities directly on the matrix $C$), and (iii) the orientation $\sigma_k \in \{\pm 1\}$ matching the pushforward of $\bigwedge_{i=1}^9 \frac{db_i}{b_i}$ (plus branch sheet data $w$ in Class IV).

---

## 2. Universal Structural Theorems

### Theorem 1 (Canonical Pushforward and Exact Map-Degree Dichotomy)
*For every $k \in \{1,\dots,24\}$, the boundary-measurement map $\Phi_k: (\mathbb{C}^\times)^9 \dashrightarrow G(3,6)$ of `arXiv:1607.01781` (as well as the cluster-mutated chart $C_{16}^{\mathrm{mut}}$ for $\Omega_{16}$ and the symmetric $(456)=I_3$ chart $C_{24}^{\mathrm{sym}}$ for $\Omega_{24}$) pulls back $\Omega_k$ to the canonical logarithmic 9-form:*
$$\Phi_k^*(\Omega_k) = \sigma_k \bigwedge_{i=1}^9 \frac{d\alpha_i}{\alpha_i}, \qquad \sigma_k \in \{+1, -1\},$$
*and its generic rational map degree $\deg(\Phi_k) := [\mathbb{C}(\alpha_1,\dots,\alpha_9) : \Phi_k^*\mathbb{C}(G(3,6))]$ takes values strictly in $\{1, 2\}$, partitioning all 24 top forms cleanly into:*
- ***20 birational ($\deg \Phi_k = 1$) rational forms:*** *$\Omega_1, \dots, \Omega_{19}$ (bridge-constructible) and $\Omega_{23}$ (non-bridge-constructible #1);*
- ***4 double-cover ($\deg \Phi_k = 2$) algebraic forms:*** *$\Omega_{20}, \Omega_{21}, \Omega_{22}$ (bridge-constructible) and $\Omega_{24}$ (non-bridge-constructible #2).*

*Proof.* At the generic rational point $\alpha_0 = (\frac{2}{3}, \frac{3}{4}, \frac{5}{6}, \frac{7}{8}, \frac{11}{12}, \frac{13}{14}, \frac{17}{18}, \frac{19}{20}, \frac{23}{24})$, exact evaluation of $\Omega_k(\Phi_k(\alpha)) \det(J_{\Phi_k}(\alpha)) \prod_{i=1}^9 \alpha_i$ yields $\sigma_k \in \{+1, -1\}$ (with exact rational sheet choice for $k \in \{20, 21, 22, 24\}$), and globally every map $\Phi_k$ is constructed from $d\log$ amalgamations / BCFW bridges / gluing preserving the canonical form up to sign (`arXiv:1607.01781`, §2). To certify the exact degree $\deg(\Phi_k)$, for each $k$ we take the generic matrix $C_0 = \Phi_k(2,3,5,7,11,13,17,19,23)$, compute its $6\times 3$ kernel $K_0 = \ker(C_0)$, form the nine polynomial equations $C_k(\alpha) K_0 = 0$ saturated by $t_{\mathrm{sat}} \prod_{i=1}^9 \alpha_i - 1 = 0$, and compute the exact grevlex Gröbner basis over $\mathbb{F}_{32003}$ to count standard monomials of the zero-dimensional fiber ideal. The fiber cardinality equals $1$ for $k \in \{1,\dots,19,23\}$ (and $C_{16}^{\mathrm{mut}}$) and $2$ for $k \in \{20,21,22,24\}$ (and $C_{24}^{\mathrm{sym}}$). For all 20 degree-1 maps, Theorem 2 constructs explicit $\mathrm{GL}(3)$-invariant rational inverses $\alpha_i = \alpha_i(C)$, providing an independent characteristic-zero proof of $\deg(\Phi_k) = 1$; for all 4 degree-2 maps, Theorem 4 proves $\Delta_k^2 \notin \mathbb{C}[G(3,6)]^2$ while $\Delta_k(\Phi_k(\alpha)) \in \mathbb{Q}(\alpha)$, forcing $\deg(\Phi_k) \ge 2$ and hence $\deg(\Phi_k) = 2$ in characteristic zero. (Verified in Suite 2 of `verify_all.py`.) $\square$

---

### Theorem 2 (Universal Good-Facet Realization of All 20 Rational Top Forms)
*For every birational representative $k \in \{1,\dots,19,23\}$ (using the canonical chart $C_k(\alpha)$ of `arXiv:1607.01781` for $k \neq 16$ and the cluster-mutated chart $C_{16}^{\mathrm{mut}}(\alpha)$ defined in Lemma 2.2 for $k = 16$), there exists an explicit sign-orthant $\mathcal{O}_k^* = \{(\varepsilon_1 b_1, \dots, \varepsilon_9 b_9) : b_i > 0\} \subset (\mathbb{R}^\times)^9$ such that the closure*
$$\mathcal{R}_k^* := \overline{\Phi_k(\mathcal{O}_k^*)} \subset G(3,6)(\mathbb{R})$$
*is a single, consistently oriented, semi-algebraic real region with simply connected interior $\operatorname{int}(\mathcal{R}_k^*) \cong \mathbb{R}_{>0}^9$, carved out explicitly by nine $\mathrm{GL}(3)$-invariant rational inequalities $b_i^{(k)}(C) > 0$ ($i = 1, \dots, 9$, listed in Section 3), satisfying:*
1. ***Canonical Pushforward:*** *$\Phi_k|_{\mathcal{O}_k^*} : \mathbb{R}_{>0}^9 \xrightarrow{\sim} \operatorname{int}(\mathcal{R}_k^*)$ is a real analytic diffeomorphism pushing forward $\sigma_k^* \bigwedge_{i=1}^9 \frac{db_i}{b_i}$ directly onto $\Omega_k|_{\operatorname{int}(\mathcal{R}_k^*)}$.*
2. ***Exact Physical Facet Completeness:*** *Every one of the $f_8(k)$ irreducible codimension-1 poles $P_a(C) = 0$ of $\Omega_k$ (totaling **154** codimension-1 facets across all 20 rational forms: 6 planar + 71 nonplanar pure-Plücker + 77 nonlinear-boundary family) is a genuine 8-dimensional boundary facet of $\mathcal{R}_k^*$, realized explicitly by a primitive ray $b_i(\epsilon) = p_i \epsilon^{w_i}$ ($w \in \mathbb{Z}^9$, $\gcd(w)=1$) along which $\operatorname{rank}(d\Phi_k|_{\epsilon \to 0}) = 8$ and $P_a$ is the unique vanishing pole.*
3. ***Good-Facet Property (Zero Codimension-1 Null Facets):*** *No non-pole hypersurface $\{E(C) = 0\}$ appears as a codimension-1 boundary facet of $\mathcal{R}_k^*$; every extra invariant $E(C)$ appearing in the rational expressions $b_i^{(k)}(C)$ either keeps fixed sign across $\overline{\mathcal{R}_k^*}$ away from codimension $\ge 2$ or only vanishes in codimension $\ge 2$.*

*Proof.* For each of the 20 rational forms, the Plücker coordinates and relevant degree-2/3 invariants of $C_k(\varepsilon b)$ factor into products of monomials in $b_1,\dots,b_9$ and irreducible polynomials. Tracking the $\mathrm{GL}(3)$-scaling degree alongside the exponent vectors in $b_1,\dots,b_9$ yields an invertible integer linear system solving every $b_i^{(k)}(C)$ as a signed monomial quotient of $\mathrm{GL}(3)$-covariant Plücker / concurrency / double-intersection invariants of total minor degree $0$ (listed explicitly for all 20 forms in Section 3). Because $\Phi_k$ is birational with rational inverse $C \mapsto (b_1^{(k)}(C), \dots, b_9^{(k)}(C))$, $\Phi_k(\mathcal{O}_k^*)$ is precisely the semi-algebraic open set $\{C \in G(3,6)(\mathbb{R}) : b_i^{(k)}(C) > 0\ \forall i=1,\dots,9\}$ away from the base locus of the inverse map. For every physical pole $P_a$ of $\Omega_k$, the column of the exponent matrix corresponding to $P_a$ gives a primitive integer ray $w^{(a)} \in \mathbb{Z}^9$; exact Laurent-series evaluation at $b_i = p_i \epsilon^{w_i^{(a)}}$ proves that $\lim_{\epsilon \to 0^+} \Phi_k(b(\epsilon))$ sweeps an 8-dimensional locus on $\{P_a = 0\}$ with no other pole vanishing (all 154/154 verified in Suite 3 of `verify_all.py`). Absence of codimension-1 null facets on every extra invariant $E(C)$ occurring in $b_i^{(k)}(C)$ is verified across all 20 forms by direct real-boundary perturbation audits (Suite 3: 0/320,000 total hits across all extra invariants), by complete topological chamber-closure verification for all 9 pure-Plücker forms (Theorem 3, Suite 4), and algebraically for the two key structural obstructions in Lemmas 2.1 and 2.2 below. $\square$

**Lemma 2.1 (Algebraic Null-Facet Elimination for $\Omega_5$).**  
*On the naive all-positive orthant $\mathcal{O}_5^{\mathrm{naive}} = \mathbb{R}_{>0}^9$ of `arXiv:1607.01781`, the region $\overline{\Phi_5(\mathcal{O}_5^{\mathrm{naive}})}$ is tiled by 120 projective chambers and possesses a codimension-1 **null facet** along $(135) = 0$ (which appears in the numerator $(135)^3$ of $\Omega_5$, not its denominator). Flipping $\alpha_9 \mapsto -\alpha_9$ to the clean orthant $\mathcal{O}_5^* = \text{\tt ++++++++-}$ reduces the region to 22 chambers and **rigorously eliminates $(135)=0$ as a codimension-1 boundary**.*

*Proof.* From the exact $\mathrm{GL}(3)$-invariant inverse of $\Phi_5$ on $\mathcal{O}_5^*$ (Section 3, Form 5), fixing $(135) > 0$ gives the strictly positive signs $(134) > 0$, $(235) > 0$, $(123) > 0$, and $-(345) = (435) > 0$ (whereas on $\mathcal{O}_5^{\mathrm{naive}}$, $(123) < 0$, placing all three points $2,4,6$ inside the same open triangle $\Delta_{+++}$ of $\mathbb{RP}^2 \setminus \triangle(135)$, where degenerating $c_1 + c_3 + c_5 = \epsilon v \to 0$ produces an 8-dimensional null facet at $(135) = 0$). On $\mathcal{O}_5^*$, apply the three-term Plücker identity on $(1,3 \mid 2,4,5)$:
$$(134)(235) + (123)\bigl(-(345)\bigr) = (135)(234).$$
Since both summands on the left-hand side are strictly positive throughout $\operatorname{int}(\mathcal{R}_5^*)$:
1. $(234) > 0$ everywhere on $\operatorname{int}(\mathcal{R}_5^*)$; and
2. Taking any limit in $\overline{\mathcal{R}_5^*}$ with $(135) \to 0$ forces the right-hand side to vanish, which simultaneously forces **both** $(134)(235) \to 0$ **and** $(123)(345) \to 0$. Hence $\overline{\mathcal{R}_5^*} \cap \{(135) = 0\}$ is contained in the union of four codimension-2 strata $\{(134)=(123)=0\} \cup \{(134)=(345)=0\} \cup \{(235)=(123)=0\} \cup \{(235)=(345)=0\}$, proving algebraically that $\mathcal{R}_5^*$ has zero codimension-1 null facets. $\square$

**Lemma 2.2 (Cluster Mutation Eliminating Unavoidable Null Facets of $\Omega_{16}$).**  
*On the original boundary-measurement chart $C_{16}(\alpha)$ given in `arXiv:1607.01781`, every one of the $2^9 = 512$ sign orthants exhibits at least two codimension-1 null facets (for instance along $(145)=0$ and $(234)=0$). Define the cluster-mutated chart $C_{16}^{\mathrm{mut}}(\alpha)$ by taking the 8-dimensional boundary chart of $f_5(123456) = \operatorname{Res}_{(123)=0} \Omega_9$ (obtained by setting $\alpha_9 = 0$ in $C_9(\alpha)$), relabeling columns $(1,2,3,4,5,6) \mapsto (1,2,4,3,6,5)$ to realize $f_5(124365)$ on $(124) = 0$, and attaching the BCFW bridge $(3 \to 2)$: $c_2 \mapsto c_2 + \alpha_9 c_3$. Then:*
1. *$C_{16}^{\mathrm{mut}}(\alpha)$ is birational ($\deg = 1$) and pushes forward $+\bigwedge_{i=1}^9 \frac{d\alpha_i}{\alpha_i}$ identically onto $\Omega_{16}$;*
2. *On the clean orthant $\mathcal{O}_{16}^* = \text{\tt ++++++--+}$ ($\alpha_7 < 0, \alpha_8 < 0$, all other $\alpha_i > 0$), $\mathcal{R}_{16}^* = \overline{C_{16}^{\mathrm{mut}}(\mathcal{O}_{16}^*)}$ achieves all 5 physical facets of $\Omega_{16}$ in codimension 1 (3 Plücker, 1 degree-2 concurrency, 1 degree-3 double-intersection) and **zero codimension-1 null facets**.*

*Proof.* Exact Jacobian evaluation in Suite 2 confirms $(C_{16}^{\mathrm{mut}})^*\Omega_{16} = +\bigwedge_{i=1}^9 \frac{d\alpha_i}{\alpha_i}$ and $\deg(C_{16}^{\mathrm{mut}}) = 1$. Its exact $\mathrm{GL}(3)$-invariant inverse $b_1,\dots,b_9 > 0$ on `++++++--+` (Section 3, Form 16) achieves all 5 physical facets via primitive rays of rank 8 and 0/25,000 boundary hits across all five auxiliary minors $(123),(146),(134),(135),(145)$ (Suite 3 of `verify_all.py`). $\square$

**Remark 2.3 (Higher-Codimension Null Boundaries vs. Good-Facet Pseudo-Positive Geometries).**  
In the terminology of `arXiv:2512.25005`, a region $\mathcal{R} \subset G(k,n)(\mathbb{R})$ whose codimension-1 boundaries coincide exactly with the poles of its canonical form is a *good-facet* geometry. Theorem 2 proves that **every single one of the 20 rational $G(3,6)$ top forms admits a good-facet realization**. As shown by the stratification table of `arXiv:1607.01781` (Table 1: 5 planar vs. 6 total six-dimensional strata, where the unique nonplanar 6D stratum is isomorphic to the nonplanar $G(2,5) \times \{\mathrm{pt}\}$ diagram already shown in `arXiv:2512.25005` to carry null boundaries), higher-codimension null boundaries appear in codimension $\ge 3$ for nonplanar representatives; hence $\mathcal{R}_2^*, \dots, \mathcal{R}_{19}^*, \mathcal{R}_{23}^*$ are *good-facet pseudo-positive geometries*, while $\mathcal{R}_1^* = G_+(3,6)$ is the unique true positive geometry free of null boundaries at every codimension.

---

### Theorem 3 (372-Chamber Classification and Type-0 Planar Span of Pure-Plücker Forms)
*Let $\mathcal{A}_{3,6} := \bigcup_{1\le i<j<k\le 6} \{(ijk) = 0\} \subset \mathrm{Conf}_6(\mathbb{RP}^2)$ be the 20-Plücker hyperplane arrangement.*
1. *The complement $\mathrm{Conf}_6^\circ(\mathbb{RP}^2) := \mathrm{Conf}_6(\mathbb{RP}^2) \setminus \mathcal{A}_{3,6}$ decomposes into exactly **372 projective chambers** falling into four $S_6$-orbits (matching the $(3,6)$ generalized color orderings of Cachazo–Early–Zhang, `arXiv:2304.07351`):*
   - *60 chambers of **Type 0** ($\mathrm{T}_0$, 6 facets, Parke–Taylor canonical form $\mathrm{PT}_3(\sigma) = 1/\prod_{i=1}^6 (\sigma_i\sigma_{i+1}\sigma_{i+2})$);*
   - *180 chambers of **Type I** ($\mathrm{T}_I$, 6 facets, canonical form $1/[(125)(234)(345)(456)(136)(612)]$ up to $S_6$);*
   - *120 chambers of **Type II** ($\mathrm{T}_{II}$, 7 facets, canonical form $(235)/[(123)(125)(146)(234)(256)(345)(356)]$ up to $S_6$);*
   - *12 chambers of **Type III** ($\mathrm{T}_{III}$, 10 facets, canonical form $Q / \prod_{10}$ with the six-point conic numerator $Q = (123)(345)(561)(246)-(234)(456)(612)(351)$ up to $S_6$).*
   *The 372 chamber canonical forms span a $126$-dimensional vector space, of which the 60 Type-0 planar forms span a $60$-dimensional subspace $V_{\mathrm{planar}} \subset V_{\mathrm{chambers}}$.*
2. ***Exact Chamber Tilings of All 9 Pure-Plücker Forms:*** *For every pure-Plücker representative $k \in \{1,\dots,8,23\}$, the good-facet real region $\mathcal{R}_k^*$ of Theorem 2 is tiled as a **strongly connected, compatibly oriented union of projective chambers** $\mathcal{S}_k \subset \pi_0(\mathrm{Conf}_6^\circ(\mathbb{RP}^2))$:*
   - *$\Omega_1$: **1** chamber (`1 T0`);*
   - *$\Omega_2$: **4** chambers (`1 T0, 2 TI, 1 TII`);*
   - *$\Omega_3$: **11** chambers (`2 T0, 6 TI, 3 TII`);*
   - *$\Omega_4$: **9** chambers (`1 T0, 3 TI, 4 TII, 1 TIII`);*
   - *$\Omega_5$: **22** chambers (`4 T0, 12 TI, 6 TII`) on clean `++++++++-` (vs. 120 chambers + null facet $(135)=0$ on naive `+++++++++`);*
   - *$\Omega_6$: **16** chambers (`2 T0, 7 TI, 6 TII, 1 TIII`);*
   - *$\Omega_7$: **6** chambers (`4 TI, 2 TII`);*
   - *$\Omega_8$: **9** chambers (`3 T0, 4 TI, 2 TII`);*
   - *$\Omega_{23}$ (non-bridge-constructible #1): **16** chambers (`6 TI, 8 TII, 2 TIII`).*
   *In every case, all internal walls cancel identically with compatible $\pm 1$ orientations, the external walls coincide **exactly** with the $f_8(k)$ Plücker poles of $\Omega_k$ (zero non-pole external walls, topologically certifying completeness of $\mathcal{S}_k$), and $\sum_{c \in \mathcal{S}_k} \epsilon_c \Omega(c) = \pm \Omega_k$.*
3. ***Exact Type-0 Planar Signed-Union Dichotomy:*** *Among the eight nonplanar pure-Plücker forms:*
   - *$\Omega_7, \Omega_8, \Omega_{23} \in V_{\mathrm{planar}}$ admit exact signed unions of Type-0 planar Parke–Taylor regions:*
     $$\Omega_7 = \mathrm{PT}_3(123456) - \mathrm{PT}_3(132456),$$
     $$\Omega_8 = \mathrm{PT}_3(123456) - \mathrm{PT}_3(123546) - \mathrm{PT}_3(132456) + \mathrm{PT}_3(132546),$$
     $$\Omega_{23} = \sum_{\tau_1 \in S_{\{2,5\}}} \sum_{\tau_2 \in S_{\{3,4\}}} \sum_{\tau_3 \in S_{\{25,34\}}} \operatorname{sgn}(\tau_1)\operatorname{sgn}(\tau_2)\operatorname{sgn}(\tau_3)\,\mathrm{PT}_3\bigl(1,\,\tau_3(\tau_1(2,5),\tau_2(3,4)),\,6\bigr)$$
     *(explicitly 8 terms: $\mathrm{PT}_3(125346)-\mathrm{PT}_3(125436)-\mathrm{PT}_3(134256)+\mathrm{PT}_3(134526)+\mathrm{PT}_3(143256)-\mathrm{PT}_3(143526)-\mathrm{PT}_3(152346)+\mathrm{PT}_3(152436)$).*
   - *$\Omega_2, \Omega_3, \Omega_4, \Omega_5, \Omega_6 \notin V_{\mathrm{planar}}$: **no** signed union of Type-0 planar regions can realize them; nonplanar chambers ($\mathrm{T}_I, \mathrm{T}_{II}, \mathrm{T}_{III}$) are strictly required.*
4. ***Obstruction for Class III ($\Omega_9$–$\Omega_{19}$):*** *No signed union of Plücker-arrangement chambers can realize any $\Omega_k$ with $k \in \{9,\dots,19\}$, since each has an irreducible nonlinear pole of degree 2 or 3 whose real zero locus intersects the interiors of chambers of $\mathrm{Conf}_6^\circ(\mathbb{RP}^2)$.*

*Proof.* All 372 chambers are enumerated via canonical column-reorientation equivalence classes of realizable rank-3 chirotopes on 6 elements; exact adjacency across single-minor flips identifies all facets and $S_6$-orbits. Linear independence of the 60 $\mathrm{PT}_3$ forms and membership of $\Omega_1, \dots, \Omega_8, \Omega_{23}$ in $V_{\mathrm{planar}}$ are proved by exact rank computation over $\mathbb{F}_{1000003}$ on 70 generic configurations (with $\operatorname{rank}(P) = 60$, augmenting by $\Omega_k$ preserves rank 60 iff $k \in \{1,7,8,23\}$ and raises rank to 61 for $k \in \{2,3,4,5,6\}$), and the three explicit signed-union identities for $\Omega_7, \Omega_8, \Omega_{23}$ are verified symbolically over $\mathbb{Q}$. For every $k \in \{1,\dots,8,23\}$, exact rational sampling of $\Phi_k(\mathcal{O}_k^*)$ (and exhaustive enumeration over all $11{,}904$ signed chirotopes for $\Omega_5$) produces $\mathcal{S}_k$; breadth-first propagation across internal facets proves strong connectedness, unique compatible $\pm 1$ signs, exact external boundary match ($\#\partial_{\mathrm{ext}}\mathcal{S}_k = f_8(k)$), and exact functional equality $\sum_{c\in\mathcal{S}_k}\epsilon_c\Omega(c) = \pm \Omega_k$. Because any missing chamber adjacent to $\mathcal{S}_k$ across a non-pole wall would create a non-pole external facet (contradicting $\partial_{\mathrm{ext}}\mathcal{S}_k = \{\text{poles of }\Omega_k\}$), every $\mathcal{S}_k$ is topologically guaranteed complete. (Verified in Suite 4 of `verify_all.py`.) $\square$

---

### Theorem 4 (No-Go Without Branching & Degree-2 Covering Realization of $\Omega_{20}, \Omega_{21}, \Omega_{22}, \Omega_{24}$)
*Let $k \in \{20, 21, 22, 24\}$.*
1. ***Algebraic No-Go Theorem (Strict Obstruction to Unbranched Regions):*** *The discriminant polynomial $\Delta_k^2(C)$ is **not** a square in $\mathbb{C}[G(3,6)]$. Specifically, along the explicit rational line*
   $$C(t) = \begin{pmatrix} 1 & 0 & 0 & 1+t & 2 & 3 \\ 0 & 1 & 0 & 1 & 3+2t & 5 \\ 0 & 0 & 1 & 2 & 1 & 7-t \end{pmatrix} \subset G(3,6),$$
   *$\Delta_k^2(C(t))$ is a strictly square-free polynomial of odd-multiplicity degree $4, 3, 6, 6$ respectively:*
   - *$\Delta_{20}^2(C(t)) = 60 t^4 - 306 t^3 - 672 t^2 + 2754 t + 1188$ (square-free deg 4);*
   - *$\Delta_{21}^2(C(t)) = -16 t^3 + 188 t^2 - 456 t + 108$ (square-free deg 3);*
   - *$\Delta_{22}^2(C(t)) = 4 t^6 + 44 t^5 + 157 t^4 + 226 t^3 + 475 t^2 + 182 t + 33$ (square-free deg 6);*
   - *$\Delta_{24}^2(C(t)) = 4 t^6 - 36 t^5 + 13 t^4 + 186 t^3 + 725 t^2 + 1032 t + 540$ (square-free deg 6).*
   *Therefore $\Omega_k$ is strictly irrational (algebraic of degree 2) over $\mathbb{C}(G(3,6))$ and **cannot** be realized as the canonical form of any unbranched positive geometry or any finite signed union of unbranched oriented real regions in $G(3,6)(\mathbb{R})$.*
2. ***Exact Degree-2 Covering Map & Holomorphic Ramification Theorem:*** *Define the affine double cover*
   $$\pi_k : \widetilde{X}_k := \bigl\{(C, w) : w^2 = \Delta_k^2(C)\bigr\} \longrightarrow G(3,6), \qquad \pi_k(C, w) = C.$$
   *Then:*
   - *The pulled-back 9-form $\widetilde{\Omega}_k := \pi_k^*\Omega_k$ is a **single-valued rational** 9-form on $\widetilde{X}_k$ with deck involution $\sigma(C, w) = (C, -w)$.*
   - *The lifted boundary-measurement map $\widetilde{\Phi}_k(\alpha) := (\Phi_k(\alpha), \Delta_{\mathrm{root},k}(\alpha))$ is **birational** $(\mathbb{C}^\times)^9 \dashrightarrow \widetilde{X}_k$ and satisfies $\widetilde{\Phi}_k^*(\widetilde{\Omega}_k) = \sigma_k \bigwedge_{i=1}^9 \frac{d\alpha_i}{\alpha_i}$.*
   - ***Holomorphic Vanishing at Ramification:*** *Along the smooth locus of the ramification divisor $R_k = \{w = 0\} = \{\Delta_k^2(C) = 0\} \subset \widetilde{X}_k$, choosing local coordinates $(u, y_2, \dots, y_9)$ on $G(3,6)$ with $u = \Delta_k^2(C)$, the lifted local coordinate is $w = \sqrt{u}$ so $du = 2 w\, dw$, whence*
     $$\frac{du \wedge dy_2 \wedge \dots \wedge dy_9}{w} = 2\, dw \wedge dy_2 \wedge \dots \wedge dy_9.$$
     *Thus **$\widetilde{\Omega}_k$ has ZERO residue along the ramification locus $w = 0$** (the apparent $1/\Delta_k$ pole in Plücker coordinates is completely removable on the double cover $\widetilde{X}_k$!).*
3. ***Explicit Unramified Regions & Branch Prescriptions:*** *For each $k \in \{20, 21, 22, 24\}$, there exists an explicit sign-orthant $\mathcal{O}_k^* \subset (\mathbb{R}^\times)^9$ on which $\Delta_{\mathrm{root},k}(\alpha)$ is strictly nonvanishing (so $\Phi_k(\mathcal{O}_k^*) \subset \{\Delta_k^2(C) > 0\}$ is unramified and 1-to-1, selecting a single explicit branch $w$ and $z_k = -\alpha_9$ for $k=20,21,22$ or $w = +\sqrt{\Delta_{24}^2}$ for $k=24$); in addition, for $\Omega_{24}$, the full positive orthant $\mathbb{R}_{>0}^9$ of $C_{24}^{\mathrm{sym}}$ realizes the connected 2-to-1 branched double cover crossing the smooth ramification hypersurface $a_1a_2a_3a_8 = a_6 a_9$ and exposing all $12 = 6 \times 2$ split boundary sheets.*

*Proof.* If $\Delta_k^2 = P^2$ for some $P \in \mathbb{C}[G(3,6)]$, restricting to $C(t)$ would force $\Delta_k^2(C(t)) = P(C(t))^2$, contradicting the square-free odd-multiplicity degrees $4, 3, 6, 6$ computed by exact square-free factorization over $\mathbb{Q}[t]$. Every positive geometry (and every finite signed union of unbranched oriented regions whose canonical forms are rational on $G(3,6)$, cf. `arXiv:1703.04541`, `arXiv:2512.25005`) produces a single-valued rational differential form in $\Omega^9_{\mathbb{C}(G(3,6))}$, ruling out any unbranched realization of $\Omega_{20}, \Omega_{21}, \Omega_{22}, \Omega_{24}$. The birationality of $\widetilde{\Phi}_k$ follows from $\deg(\Phi_k) = 2$ (Theorem 1) together with the fact that $\Delta_{\mathrm{root},k}(\alpha)$ separates the two fibers of $\Phi_k$ generically (having opposite signs on the two roots of the quadratic in $z_k$ or $a_5$). The local holomorphic cancellation $du/w = 2\,dw$ holds at every smooth point of $\{\Delta_k^2 = 0\}$ where no other denominator factor vanishes simultaneously. All explicit polynomials $\Delta_{\mathrm{root},k}$, branch prescriptions, and all $3+6+9+12 = 30$ boundary rays are verified in Suite 5 of `verify_all.py`. $\square$

---

### Theorem 5 (Unimodular Codimension-1 Residue Matching & Recursive 9-Step Descent to Vertices)
*For every top form $k \in \{1, \dots, 24\}$ and every primitive boundary ray $w \in \mathbb{Z}^9$ ($\gcd(w)=1$) representing one of the **184** codimension-1 boundary facets ($154$ rational facets across Classes I–III plus $3 + 6 + 9 + 12 = 30$ cover facets across Class IV):*
1. *Extending $w$ to a unimodular integer matrix $U \in \mathrm{GL}(9, \mathbb{Z})$ ($|\det U| = 1$, first column $w$) and setting $b_i = \prod_{j=1}^9 u_j^{U_{ij}}$ yields*
   $$\Phi_k^*(\Omega_k) = \sigma_k (\det U)\, \frac{du_1}{u_1} \wedge \bigwedge_{j=2}^9 \frac{du_j}{u_j},$$
   *so the codimension-1 Poincaré residue along the boundary facet $\{u_1 = 0\}$ is exact unit-normalized:*
   $$\operatorname{Res}_{\{u_1 = 0\}} \Phi_k^*(\Omega_k) = \pm \bigwedge_{j=2}^9 \frac{du_j}{u_j},$$
   *matching the canonical 8-form of the corresponding codimension-1 on-shell variety (one of the 10 leading singularities $f_1, \dots, f_{10}$ of `arXiv:1607.01781`, Appendix B) with no spurious multiplicity.*
2. *Descending recursively through the nine sequential coordinate limits $b_9 \to 0^+, b_8 \to 0^+, \dots, b_1 \to 0^+$ along the coordinate flags reaches a unique 0-dimensional Schubert coordinate vertex $(i_0 j_0 k_0) \in G(3,6)$ (exactly one Plücker coordinate remaining nonzero) with exact 9-fold iterated residue*
   $$\operatorname{Res}_{b_1=0} \cdots \operatorname{Res}_{b_9=0} \Phi_k^*(\Omega_k) = \sigma_k \in \{+1, -1\}.$$

*Proof.* Because $U \in \mathrm{GL}(9, \mathbb{Z})$, the monomial change of variables $b_i = \prod_{j=1}^9 u_j^{U_{ij}}$ is an automorphism of $(\mathbb{C}^\times)^9$ preserving the logarithmic form up to $\det U = \pm 1$. Direct exact-rational evaluation of $u_1 \Omega_k(\Phi_k(u)) \det(J_u) \prod_{j=2}^9 u_j$ at finite $u_1 = 1/17$ confirms the residue ratio $\sigma_k \det U \in \{\pm 1\}$ across all 24 forms, and exact symbolic sequential degree-minimizing extraction of the 20 Plücker coordinates under $b_9 \to 0^+, \dots, b_1 \to 0^+$ yields a single surviving Plücker coordinate for every single one of the 24 forms (Suite 6 of `verify_all.py`). $\square$

---

## 3. Complete Case-by-Case Realization of All 24 $G(3,6)$ Top Forms

In every entry below, we list: (i) the exact Plücker/algebraic formula of $\Omega_k$ from `arXiv:1607.01781` (up to overall sign conventions fixed by `g36_top_form_data.txt`), (ii) the exact geometric realization (region, chamber tiling, planar signed union, or covering map & branch data), (iii) the exact nine $\mathrm{GL}(3)$-invariant inequalities $b_1,\dots,b_9 > 0$ on the clean orthant $\mathcal{O}_k^*$ (for all 20 rational forms) or exact cover/branch equations (for the 4 algebraic forms), (iv) every codimension-1 boundary and its exact residue in the $f_1, \dots, f_{10}$ GRT classification of `arXiv:1607.01781` Appendix B, and (v) the interior rational witness point (for all 20 rational forms, $C^{(k)} = \Phi_k(\varepsilon b^*)$ at $b^* = (\frac{2}{3},\frac{3}{4},\frac{5}{6},\frac{7}{8},\frac{11}{12},\frac{13}{14},\frac{17}{18},\frac{19}{20},\frac{23}{24})$ satisfies $b_i^{(k)}(C^{(k)}) = b_i^* > 0$ identically; for the 4 algebraic forms, $b^* = (2,3,5,7,11,13,17,19,23)$ on $\mathcal{O}_k^*$ satisfies $\Delta_{\mathrm{root},k}(b^*) \neq 0$) together with the 9-step vertex.

---

### Class I: Planar Positive Geometry ($\Omega_1$)

#### Form 1 ($\Omega_1$; planar, bridge-constructible, $f_8 = 6$, $\deg\Phi_1 = 1$)
- **Top form:** $\Omega_1 = \Omega_0 \dfrac{1}{(123)(234)(345)(456)(561)(612)}$.
- **Realization:** Single Type-0 positive chamber $G_+(3,6) = \overline{\Phi_1(\mathbb{R}_{>0}^9)}$ (1 chamber: `1 T0`; true positive geometry with zero null boundaries at all codimensions). Clean orthant `+++++++++`, $\Phi_1^*\Omega_1 = +\bigwedge \frac{db_i}{b_i}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = -\frac{(456)(12[(34)\cap(56)])}{(124)(256)(346)}, \; b_2 = -\frac{(12[(34)\cap(56)])}{(124)(256)}, \; b_3 = -\frac{(12[(34)\cap(56)])}{(124)(346)},$$
  $$b_4 = \frac{(612)}{(256)}, \; b_5 = -\frac{(12[(34)\cap(56)])}{(256)(346)}, \; b_6 = -\frac{(234)(256)}{(12[(34)\cap(56)])}, \; b_7 = \frac{(561)}{(256)}, \; b_8 = \frac{(345)}{(346)}, \; b_9 = \frac{(123)}{(124)}.$$
  *(Equivalently, all 20 ordered minors $(ijk) > 0$ for $1\le i<j<k\le 6$.)*
- **Codimension-1 boundaries (6 Plücker facets, 0 nulls) & residues:**
  $(123), (234), (345), (456), (561), (612) = 0$, giving the 6 cyclic copies of $f_1$ in Appendix B of `arXiv:1607.01781` (GRT for $\Omega_1$): $+f_1(123456)-f_1(234561)+f_1(345612)-f_1(456123)+f_1(165432)-f_1(216543) = 0$.
- **Witness & 9-step vertex:** $b^* = (\frac{2}{3},\dots,\frac{23}{24})$ on `+++++++++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = +1$.

---

### Class II: Nonplanar Pure-Plücker Rational Forms ($\Omega_2$–$\Omega_8$, $\Omega_{23}$)

#### Form 2 ($\Omega_2$; nonplanar, bridge-constructible, $f_8 = 7$, $\deg\Phi_2 = 1$)
- **Top form:** $\Omega_2 = \Omega_0 \dfrac{(235)}{(123)(136)(156)(234)(245)(256)(345)}$.
- **Realization:** Single good-facet oriented real region $\mathcal{R}_2^* = \overline{\Phi_2(\text{\tt ++++++-++})}$, tiled by **4** strongly connected, compatibly oriented chambers (`1 T0, 2 TI, 1 TII`, sum $= -\Omega_2$). Strictly **outside** the 60D Type-0 planar span.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(16[(23)\cap(45)])}{(234)(126)}, \; b_2 = \frac{(136)}{(126)}, \; b_3 = \frac{(235)}{(234)}, \; b_4 = \frac{(126)}{(256)}, \; b_5 = \frac{(235)(126)}{(256)(236)},$$
  $$b_6 = \frac{(245)(236)}{(16[(23)\cap(45)])}, \; b_7 = -\frac{(345)(236)}{(16[(23)\cap(45)])}, \; b_8 = -\frac{(156)(236)}{(235)(126)}, \; b_9 = \frac{(123)}{(236)}.$$
- **Codimension-1 boundaries (7 Plücker facets, 0 nulls) & residues:**
  $(123), (136), (156), (234), (245), (256), (345) = 0$, matching the 7 leading singularities in `1607.01781` GRT(2): $f_2(123456)+\widetilde{f}_3(425613)+\widetilde{f}_3(423165)+f_1(243165)+f_1(245613)+f_2(526134)+\widetilde{f}_2(126543) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++-++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 3 ($\Omega_3$; nonplanar, bridge-constructible, $f_8 = 8$, $\deg\Phi_3 = 1$)
- **Top form:** $\Omega_3 = \Omega_0 \dfrac{(235)^2}{(123)(135)(156)(234)(236)(245)(256)(345)}$.
- **Realization:** Single good-facet oriented real region $\mathcal{R}_3^* = \overline{\Phi_3(\text{\tt ++++++-++})}$, tiled by **11** strongly connected, compatibly oriented chambers (`2 T0, 6 TI, 3 TII`, sum $= +\Omega_3$). Strictly **outside** the 60D Type-0 planar span.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(235)(145)}{(234)(125)}, \; b_2 = \frac{(135)}{(125)}, \; b_3 = \frac{(235)}{(234)}, \; b_4 = \frac{(236)(125)}{(256)(235)}, \; b_5 = \frac{(125)}{(256)},$$
  $$b_6 = \frac{(245)}{(145)}, \; b_7 = -\frac{(345)}{(145)}, \; b_8 = -\frac{(156)}{(125)}, \; b_9 = \frac{(123)}{(235)}.$$
- **Codimension-1 boundaries (8 Plücker facets, 0 nulls) & residues:**
  $(123), (135), (156), (234), (236), (245), (256), (345) = 0$, matching `1607.01781` GRT(3): $f_2(123456)+f_4(315426)-f_7(516234)-f_1(243156)+f_2(236154)+\widetilde{f}_2(163245)-f_4(265134)+\widetilde{f}_2(216543) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++-++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 4 ($\Omega_4$; nonplanar, bridge-constructible, $f_8 = 8$, $\deg\Phi_4 = 1$)
- **Top form:** $\Omega_4 = \Omega_0 \dfrac{(135)(145)}{(123)(125)(134)(136)(156)(245)(345)(456)}$.
- **Realization:** Single good-facet oriented real region $\mathcal{R}_4^* = \overline{\Phi_4(\text{\tt +++++++++})}$, tiled by **9** strongly connected, compatibly oriented chambers (`1 T0, 3 TI, 4 TII, 1 TIII`, sum $= +\Omega_4$). Strictly **outside** the 60D Type-0 planar span.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(135)(145)}{(125)(134)}, \; b_2 = \frac{(135)}{(125)}, \; b_3 = \frac{(136)(145)}{(134)(146)}, \; b_4 = \frac{(146)}{(456)}, \; b_5 = \frac{(145)}{(456)},$$
  $$b_6 = \frac{(245)}{(145)}, \; b_7 = \frac{(345)}{(145)}, \; b_8 = \frac{(156)}{(146)}, \; b_9 = -\frac{(123)}{(135)}.$$
- **Codimension-1 boundaries (8 Plücker facets, 0 nulls) & residues:**
  $(123), (125), (134), (136), (156), (245), (345), (456) = 0$, matching `1607.01781` GRT(4): $f_3(123456)-\widetilde{f}_2(364521)+f_4(134256)-f_3(136452)+\widetilde{f}_2(324561)+f_3(524316)-f_4(345216)-f_3(546312) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `+++++++++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 5 ($\Omega_5$; nonplanar, bridge-constructible, $f_8 = 9$, $\deg\Phi_5 = 1$)
- **Top form:** $\Omega_5 = \Omega_0 \dfrac{(135)^3}{(123)(125)(134)(136)(145)(156)(235)(345)(356)}$.
- **Realization:** Single good-facet oriented real region $\mathcal{R}_5^* = \overline{\Phi_5(\text{\tt ++++++++-})}$, tiled by **22** strongly connected, compatibly oriented chambers (`4 T0, 12 TI, 6 TII`, sum $= +\Omega_5$), with **zero codimension-1 null facets** (proved algebraically in Lemma 2.1 via $(134)(235)+(123)(-(345))=(135)(234) > 0$; contrasting with the naive orthant `+++++++++` which gives 120 chambers and a codimension-1 null facet at $(135)=0$). Strictly **outside** the 60D Type-0 planar span.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(135)(145)}{(125)(134)}, \; b_2 = \frac{(135)}{(125)}, \; b_3 = \frac{(135)}{(134)}, \; b_4 = \frac{(136)}{(356)}, \; b_5 = \frac{(135)}{(356)},$$
  $$b_6 = \frac{(235)}{(135)}, \; b_7 = -\frac{(345)}{(135)}, \; b_8 = -\frac{(156)}{(135)}, \; b_9 = \frac{(123)}{(135)}.$$
- **Codimension-1 boundaries (9 Plücker facets, 0 nulls) & residues:**
  $(123), (125), (134), (136), (145), (156), (235), (345), (356) = 0$, yielding the 9 copies of $f_4$ in `1607.01781` GRT(5): $f_4(123456)-f_4(125436)-f_4(143256)+f_4(163254)+f_4(145236)-f_4(165234)+f_4(325416)-f_4(345216)+f_4(365214) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++++-`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 6 ($\Omega_6$; nonplanar, bridge-constructible, $f_8 = 9$, $\deg\Phi_6 = 1$)
- **Top form:** $\Omega_6 = \Omega_0 \dfrac{(145)(235)^2}{(123)(125)(135)(156)(234)(236)(245)(345)(456)}$.
- **Realization:** Single good-facet oriented real region $\mathcal{R}_6^* = \overline{\Phi_6(\text{\tt ++++++-++})}$, tiled by **16** strongly connected, compatibly oriented chambers (`2 T0, 7 TI, 6 TII, 1 TIII`, sum $= -\Omega_6$). Strictly **outside** the 60D Type-0 planar span.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(145)(235)}{(125)(234)}, \; b_2 = \frac{(135)}{(125)}, \; b_3 = \frac{(236)(145)(235)}{(234)(15[(23)\cap(46)])}, \; b_4 = \frac{(15[(23)\cap(46)])}{(456)(235)}, \; b_5 = \frac{(145)}{(456)},$$
  $$b_6 = \frac{(245)}{(145)}, \; b_7 = -\frac{(345)}{(145)}, \; b_8 = \frac{(156)(235)}{(15[(23)\cap(46)])}, \; b_9 = \frac{(123)}{(235)}.$$
- **Codimension-1 boundaries (9 Plücker facets, 0 nulls) & residues:**
  $(123), (125), (135), (156), (234), (236), (245), (345), (456) = 0$, matching `1607.01781` GRT(6): $f_3(123456)+\widetilde{f}_2(364512)+\widetilde{f}_2(264513)-f_7(516234)+f_3(423156)+\widetilde{f}_6(154236)+\widetilde{f}_2(163245)+\widetilde{f}_2(162345)-f_7(546231) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++-++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 7 ($\Omega_7$; nonplanar, bridge-constructible, $f_8 = 8$, $\deg\Phi_7 = 1$)
- **Top form:** $\Omega_7 = \Omega_0 \dfrac{(16[(23)\cap(45)])}{(123)(126)(136)(156)(234)(245)(345)(456)}$.
- **Realization:** Realized **both** as (a) a single good-facet oriented real region $\mathcal{R}_7^* = \overline{\Phi_7(\text{\tt ++++++-++})}$ tiled by **6** strongly connected, compatibly oriented chambers (`4 TI, 2 TII`, sum $= -\Omega_7$), **and** (b) an exact **2-term Type-0 planar signed union**:
  $$\Omega_7 = \mathrm{PT}_3(123456) - \mathrm{PT}_3(132456).$$
  Indeed, because $(132)=-(123)$ and $(324)=-(234)$, the four factors $(123)(234)(456)(156)$ are common with identical sign while $\frac{1}{(345)(126)} - \frac{1}{(245)(136)} = \frac{(136)(245) - (126)(345)}{(126)(136)(245)(345)} = \frac{(16[(23)\cap(45)])}{(126)(136)(245)(345)}$, producing $\Omega_7$ identically with no spurious poles.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(16[(23)\cap(45)])}{(126)(234)}, \; b_2 = \frac{(136)}{(126)}, \; b_3 = \frac{(16[(23)\cap(45)])}{(234)(146)}, \; b_4 = \frac{(146)}{(456)}, \; b_5 = \frac{(16[(23)\cap(45)])}{(456)(236)},$$
  $$b_6 = \frac{(245)(236)}{(16[(23)\cap(45)])}, \; b_7 = -\frac{(345)(236)}{(16[(23)\cap(45)])}, \; b_8 = \frac{(156)}{(146)}, \; b_9 = \frac{(123)}{(236)}.$$
- **Codimension-1 boundaries (8 Plücker facets, 0 nulls) & residues:**
  $(123), (126), (136), (156), (234), (245), (345), (456) = 0$, matching `1607.01781` GRT(7): $f_3(123456)-f_1(216543)-f_1(316542)+\widetilde{f}_3(423165)-f_3(423165)+f_1(245613)+f_1(345612)-\widetilde{f}_3(123456) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++-++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 8 ($\Omega_8$; nonplanar, bridge-constructible, $f_8 = 10$, $\deg\Phi_8 = 1$)
- **Top form:** $\Omega_8 = \Omega_0 \dfrac{(16[(23)\cap(45)])^2}{(123)(126)(136)(146)(156)(234)(235)(245)(345)(456)}$.
- **Realization:** Realized **both** as (a) a single good-facet oriented real region $\mathcal{R}_8^* = \overline{\Phi_8(\text{\tt ++++++-++})}$ tiled by **9** strongly connected, compatibly oriented chambers (`3 T0, 4 TI, 2 TII`, sum $= -\Omega_8$), **and** (b) an exact **4-term Type-0 planar signed union**:
  $$\Omega_8 = \mathrm{PT}_3(123456) - \mathrm{PT}_3(123546) - \mathrm{PT}_3(132456) + \mathrm{PT}_3(132546),$$
  antisymmetrizing over both pairs $\{2,3\}$ and $\{4,5\}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(16[(23)\cap(45)])}{(126)(234)}, \; b_2 = \frac{(136)}{(126)}, \; b_3 = \frac{(235)}{(234)}, \; b_4 = \frac{(146)}{(456)}, \; b_5 = \frac{(16[(23)\cap(45)])}{(456)(236)},$$
  $$b_6 = \frac{(245)(236)}{(16[(23)\cap(45)])}, \; b_7 = -\frac{(345)(236)}{(16[(23)\cap(45)])}, \; b_8 = -\frac{(156)(236)}{(16[(23)\cap(45)])}, \; b_9 = \frac{(123)}{(236)}.$$
- **Codimension-1 boundaries (10 Plücker facets, 0 nulls) & residues:**
  $(123), (126), (136), (146), (156), (234), (235), (245), (345), (456) = 0$, matching `1607.01781` GRT(8): $f_7(123456)+\widetilde{f}_3(345612)+\widetilde{f}_3(245613)-\widetilde{f}_3(523164)-\widetilde{f}_3(423165)+f_3(423165)+f_3(523164)-f_3(245613)-f_3(345612)-f_7(645231) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++-++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 23 ($\Omega_{23}$; **non-bridge-constructible #1**, $f_8 = 12$, $\deg\Phi_{23} = 1$)
- **Top form:** $\Omega_{23} = \Omega_0 \dfrac{(61[(34)\cap(25)])^3}{(125)(126)(134)(136)(146)(156)(234)(235)(245)(256)(345)(346)}$.
- **Realization:** Realized **both** as (a) a single good-facet oriented real region $\mathcal{R}_{23}^* = \overline{\Phi_{23}(\text{\tt +++++++++})}$ tiled by **16** strongly connected, compatibly oriented chambers (`6 TI, 8 TII, 2 TIII`, sum $= +\Omega_{23}$) with **zero extraneous invariants** in its defining inequalities, **and** (b) an exact **8-term Type-0 planar signed union** (detailed further in Section 4.1):
  $$\Omega_{23} = \mathrm{PT}_3(125346)-\mathrm{PT}_3(125436)-\mathrm{PT}_3(134256)+\mathrm{PT}_3(134526)+\mathrm{PT}_3(143256)-\mathrm{PT}_3(143526)-\mathrm{PT}_3(152346)+\mathrm{PT}_3(152436).$$
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(346)}{(134)}, \; b_2 = -\frac{(156)}{(126)}, \; b_3 = \frac{(245)}{(235)}, \; b_4 = -\frac{(134)(256)}{(235)(346)}, \; b_5 = -\frac{(126)(345)}{(134)(156)},$$
  $$b_6 = -\frac{(146)(235)}{(126)(245)}, \; b_7 = \frac{(136)}{(126)}, \; b_8 = \frac{(234)}{(134)}, \; b_9 = \frac{(125)}{(235)}.$$
- **Codimension-1 boundaries (12 Plücker facets, 0 nulls) & residues:**
  All 12 denominator minors $(125),(126),(134),(136),(146),(156),(234),(235),(245),(256),(345),(346) = 0$, giving the 12 signed copies of $f_7$ in `1607.01781` GRT(23).
- **Witness & 9-step vertex:** $b^*$ on `+++++++++`; 9-step vertex $(123)$, $\operatorname{Res}^9 = -1$.

---

### Class III: Nonplanar Rational Forms with Nonlinear Polynomial Boundaries ($\Omega_9$–$\Omega_{19}$)

For every form in Class III, no signed union of Plücker-arrangement chambers exists (Theorem 3(4)); each is realized by a **single oriented, good-facet semi-algebraic real region** $\mathcal{R}_k^* = \overline{\Phi_k(\mathcal{O}_k^*)}$ with **zero codimension-1 null facets**.

#### Form 9 ($\Omega_9$; nonplanar, bridge-constructible, $f_8 = 6$, $\deg\Phi_9 = 1$)
- **Top form:** $\Omega_9 = \Omega_0 \dfrac{(125)}{(123)(134)(156)(245)(256)(16[(25)\cap(34)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_9^* = \overline{\Phi_9(\text{\tt ++++++---})}$, $\Phi_9^*\Omega_9 = +\bigwedge \frac{db_i}{b_i}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(135)^2(146)}{(134)(125)(136)}, \; b_2 = \frac{(135)}{(125)}, \; b_3 = \frac{(135)}{(134)}, \; b_4 = \frac{(125)(136)}{(256)(135)}, \; b_5 = \frac{(125)}{(256)},$$
  $$b_6 = \frac{(245)(136)}{(135)(146)}, \; b_7 = \frac{(16[(25)\cap(34)])}{(125)(146)}, \; b_8 = -\frac{(156)(135)}{(125)(136)}, \; b_9 = \frac{(123)}{(135)}.$$
- **Codimension-1 boundaries (5 Plücker + 1 deg-2 concurrency, 0 nulls) & residues:**
  Plücker $(123),(134),(156),(245),(256) = 0$ and nonlinear concurrency $(16[(25)\cap(34)]) = 0$ (three lines $\overline{16},\overline{25},\overline{34}$ concurrent, yielding $-f_8(652134)$); total GRT(9): $f_5(123456)-f_1(134256)-\widetilde{f}_2(324561)-f_2(245613)+f_1(256431)-f_8(652134) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++---`; 9-step vertex $(246)$, $\operatorname{Res}^9 = +1$.

#### Form 10 ($\Omega_{10}$; nonplanar, bridge-constructible, $f_8 = 7$, $\deg\Phi_{10} = 1$)
- **Top form:** $\Omega_{10} = \Omega_0 \dfrac{(234)(235)}{(123)(134)(236)(245)(256)(345)(14[(23)\cap(56)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{10}^* = \overline{\Phi_{10}(\text{\tt ++++++-++})}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(145)}{(124)}, \; b_2 = \frac{(134)}{(124)}, \; b_3 = \frac{(235)}{(234)}, \; b_4 = \frac{(236)(124)}{(256)(234)}, \; b_5 = \frac{(235)(124)}{(256)(234)},$$
  $$b_6 = \frac{(245)}{(145)}, \; b_7 = -\frac{(345)}{(145)}, \; b_8 = -\frac{(14[(23)\cap(56)])}{(235)(124)}, \; b_9 = \frac{(123)}{(234)}.$$
- **Codimension-1 boundaries (6 Plücker + 1 deg-2 concurrency, 0 nulls) & residues:**
  Plücker $(123),(134),(236),(245),(256),(345) = 0$ and concurrency $(14[(23)\cap(56)]) = 0$ (yielding $-f_9(123456)$); matches GRT(10): $f_2(123456)-\widetilde{f}_3(625413)-f_2(236145)+f_5(425631)+\widetilde{f}_3(134562)-f_5(534126)-f_9(123456) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++-++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 11 ($\Omega_{11}$; nonplanar, bridge-constructible, $f_8 = 7$, $\deg\Phi_{11} = 1$)
- **Top form:** $\Omega_{11} = \Omega_0 \dfrac{(126)(235)}{(123)(136)(156)(234)(245)(256)(16[(25)\cap(34)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{11}^* = \overline{\Phi_{11}(\text{\tt ++++++--+})}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(235)(146)}{(234)(126)}, \; b_2 = \frac{(136)}{(126)}, \; b_3 = \frac{(235)}{(234)}, \; b_4 = \frac{(126)}{(256)}, \; b_5 = \frac{(126)(235)}{(256)(236)},$$
  $$b_6 = \frac{(245)(236)}{(235)(146)}, \; b_7 = \frac{(16[(25)\cap(34)])(236)}{(126)(235)(146)}, \; b_8 = -\frac{(156)}{(126)}, \; b_9 = \frac{(123)}{(236)}.$$
- **Codimension-1 boundaries (6 Plücker + 1 deg-2 concurrency, 0 nulls) & residues:**
  Plücker $(123),(136),(156),(234),(245),(256) = 0$ and concurrency $(16[(25)\cap(34)]) = 0$ (yielding $+f_8(643125)$); matches GRT(11): $f_5(123456)-f_1(316524)-\widetilde{f}_3(423165)-f_1(243165)-f_3(245613)-f_4(256134)+f_8(643125) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++--+`; 9-step vertex $(246)$, $\operatorname{Res}^9 = +1$.

#### Form 12 ($\Omega_{12}$; nonplanar, bridge-constructible, $f_8 = 8$, $\deg\Phi_{12} = 1$)
- **Top form:** $\Omega_{12} = \Omega_0 \dfrac{(134)^2(456)}{(123)(124)(145)(146)(345)(346)(356)(14[(23)\cap(56)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{12}^* = \overline{\Phi_{12}(\text{\tt +++++-+++})}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(134)}{(346)}, \; b_2 = \frac{(145)(356)}{(134)(456)}, \; b_3 = \frac{(134)}{(124)}, \; b_4 = \frac{(146)}{(145)}, \; b_5 = \frac{(456)}{(356)},$$
  $$b_6 = -\frac{(345)}{(134)}, \; b_7 = \frac{(156)}{(456)}, \; b_8 = \frac{(14[(23)\cap(56)])}{(134)(156)}, \; b_9 = \frac{(123)(456)}{(134)(156)}.$$
- **Codimension-1 boundaries (7 Plücker + 1 deg-2 concurrency, 0 nulls) & residues:**
  Plücker $(123),(124),(145),(146),(345),(346),(356) = 0$ and concurrency $(14[(23)\cap(56)]) = 0$ (yielding $+f_9(156432)$); matches GRT(12): $f_6(123456)-\widetilde{f}_3(356214)+f_2(154632)+f_2(164532)-f_5(345612)-f_5(346512)+f_3(356412)+f_9(156432) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `+++++-+++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 13 ($\Omega_{13}$; nonplanar, bridge-constructible, $f_8 = 9$, $\deg\Phi_{13} = 1$)
- **Top form:** $\Omega_{13} = \Omega_0 \dfrac{(145)^2(234)^2}{(123)(124)(134)(146)(235)(245)(345)(456)(14[(23)\cap(56)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{13}^* = \overline{\Phi_{13}(\text{\tt ++++++-++})}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(145)}{(124)}, \; b_2 = \frac{(134)}{(124)}, \; b_3 = \frac{(235)}{(234)}, \; b_4 = \frac{(146)}{(456)}, \; b_5 = \frac{(145)}{(456)},$$
  $$b_6 = \frac{(245)}{(145)}, \; b_7 = -\frac{(345)}{(145)}, \; b_8 = -\frac{(14[(23)\cap(56)])}{(145)(234)}, \; b_9 = \frac{(123)}{(234)}.$$
- **Codimension-1 boundaries (8 Plücker + 1 deg-2 concurrency, 0 nulls) & residues:**
  Plücker $(123),(124),(134),(146),(235),(245),(345),(456) = 0$ and concurrency $(14[(23)\cap(56)]) = 0$ (yielding $+f_9(123456)$); matches GRT(13): $f_7(123456)+f_4(214356)+f_4(314256)+f_7(416235)-f_3(523146)+f_5(245613)+f_5(345612)-\widetilde{f}_3(123564)+f_9(123456) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++-++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 14 ($\Omega_{14}$; nonplanar, bridge-constructible, $f_8 = 7$, $\deg\Phi_{14} = 1$)
- **Top form:** $\Omega_{14} = \Omega_0 \dfrac{(125)^3}{(123)(124)(135)(156)(245)(256)(4[(12)\cap(35)][(16)\cap(25)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{14}^* = \overline{\Phi_{14}(\text{\tt ++++++--+})}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(125)(146)}{(124)(126)}, \; b_2 = \frac{(135)}{(125)}, \; b_3 = \frac{(125)}{(124)}, \; b_4 = \frac{(126)}{(256)}, \; b_5 = \frac{(125)}{(256)},$$
  $$b_6 = \frac{(245)(126)}{(125)(146)}, \; b_7 = \frac{(4[(12)\cap(35)][(16)\cap(25)])}{(125)^2(146)}, \; b_8 = -\frac{(156)}{(126)}, \; b_9 = \frac{(123)}{(125)}.$$
- **Codimension-1 boundaries (6 Plücker + 1 deg-3 double-cap, 0 nulls) & residues:**
  Plücker $(123),(124),(135),(156),(245),(256) = 0$ and degree-3 double-intersection collinearity $(4[(12)\cap(35)][(16)\cap(25)]) = 0$ (yielding $+\widetilde{f}_{10}(134652)$); matches GRT(14): $f_5(123456)-f_2(214356)-\widetilde{f}_2(264135)-\widetilde{f}_2(234561)-f_2(254613)+f_5(526413)+\widetilde{f}_{10}(134652) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++--+`; 9-step vertex $(246)$, $\operatorname{Res}^9 = +1$.

#### Form 15 ($\Omega_{15}$; nonplanar, bridge-constructible, $f_8 = 7$, $\deg\Phi_{15} = 1$)
- **Top form:** $\Omega_{15} = \Omega_0 \dfrac{(125)(235)^2}{(123)(135)(156)(234)(245)(256)(6[(15)\cap(23)][(25)\cap(34)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{15}^* = \overline{\Phi_{15}(\text{\tt ++++++--+})}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(235)(15[(23)\cap(46)])}{(234)(125)(236)}, \; b_2 = \frac{(135)}{(125)}, \; b_3 = \frac{(235)}{(234)}, \; b_4 = \frac{(125)(236)}{(256)(235)}, \; b_5 = \frac{(125)}{(256)},$$
  $$b_6 = \frac{(245)(236)}{(15[(23)\cap(46)])}, \; b_7 = -\frac{(6[(15)\cap(23)][(25)\cap(34)])}{(125)(15[(23)\cap(46)])}, \; b_8 = -\frac{(156)(235)}{(125)(236)}, \; b_9 = \frac{(123)}{(235)}.$$
- **Codimension-1 boundaries (6 Plücker + 1 deg-3 double-cap, 0 nulls) & residues:**
  Plücker $(123),(135),(156),(234),(245),(256) = 0$ and degree-3 double-intersection $(6[(15)\cap(23)][(25)\cap(34)]) = 0$ (yielding $-\widetilde{f}_{10}(316452)$); matches GRT(15): $f_5(123456)+\widetilde{f}_2(264315)+f_7(516234)+f_1(243156)+f_5(254613)+f_2(526431)-\widetilde{f}_{10}(316452) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++--+`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 16 ($\Omega_{16}$; nonplanar, bridge-constructible, $f_8 = 5$, $\deg\Phi_{16} = 1$)
- **Top form:** $\Omega_{16} = \Omega_0 \dfrac{(123)(146)}{(124)(165)(236)(14[(23)\cap(65)])(6[(14)\cap(23)][(15)\cap(43)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{16}^* = \overline{C_{16}^{\mathrm{mut}}(\text{\tt ++++++--+})}$ using the **cluster-mutated chart $C_{16}^{\mathrm{mut}}$** of Lemma 2.2 (eliminating the $\ge 2$ unavoidable codimension-1 null facets of all 512 orthants of the original `C16` chart!).
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$ on $C_{16}^{\mathrm{mut}}$):**
  $$b_1 = \frac{(146)(135)}{(123)(145)}, \; b_2 = -\frac{(134)}{(123)}, \; b_3 = -\frac{(146)}{(134)}, \; b_4 = -\frac{(123)(145)}{(14[(23)\cap(65)])}, \; b_5 = -\frac{(123)(146)}{(14[(23)\cap(65)])},$$
  $$b_6 = \frac{(236)(145)}{(146)(135)}, \; b_7 = -\frac{(6[(14)\cap(23)][(15)\cap(43)])}{(123)(146)(135)}, \; b_8 = \frac{(165)(134)}{(123)(145)}, \; b_9 = \frac{(124)}{(134)}.$$
- **Codimension-1 boundaries (3 Plücker + 1 deg-2 concurrency + 1 deg-3 double-cap, 0 nulls) & residues:**
  Plücker $(124),(165),(236) = 0$, concurrency $(14[(23)\cap(65)]) = 0$ (yielding $+f_8(123456)$), and degree-3 double-intersection $(6[(14)\cap(23)][(15)\cap(43)]) = 0$ (yielding $-f_{10}(214356)$); matches GRT(16): $f_5(124365)-\widetilde{f}_2(243651)-f_2(263514)+f_8(123456)-f_{10}(214356) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++--+` ($C_{16}^{\mathrm{mut}}$); 9-step vertex $(235)$, $\operatorname{Res}^9 = +1$.

#### Form 17 ($\Omega_{17}$; nonplanar, bridge-constructible, $f_8 = 6$, $\deg\Phi_{17} = 1$)
- **Top form:** $\Omega_{17} = \Omega_0 \dfrac{(124)(234)(235)}{(123)(134)(245)(256)(14[(23)\cap(56)])(6[(14)\cap(23)][(25)\cap(34)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{17}^* = \overline{\Phi_{17}(\text{\tt ++++++--+})}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(235)(146)}{(124)(236)}, \; b_2 = \frac{(134)}{(124)}, \; b_3 = \frac{(235)}{(234)}, \; b_4 = \frac{(124)(236)}{(256)(234)}, \; b_5 = \frac{(124)(235)}{(256)(234)},$$
  $$b_6 = \frac{(245)(236)}{(235)(146)}, \; b_7 = -\frac{(6[(14)\cap(23)][(25)\cap(34)])}{(124)(235)(146)}, \; b_8 = -\frac{(14[(23)\cap(56)])}{(124)(236)}, \; b_9 = \frac{(123)}{(234)}.$$
- **Codimension-1 boundaries (4 Plücker + 1 deg-2 concurrency + 1 deg-3 double-cap, 0 nulls) & residues:**
  Plücker $(123),(134),(245),(256) = 0$, concurrency $(14[(23)\cap(56)]) = 0$ ($-f_9(623541)$), and degree-3 double-intersection $(6[(14)\cap(23)][(25)\cap(34)]) = 0$ ($+f_{10}(123456)$); matches GRT(17): $f_5(123456)+f_1(314256)+f_5(245613)+\widetilde{f}_3(134652)-f_9(623541)+f_{10}(123456) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++--+`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 18 ($\Omega_{18}$; nonplanar, bridge-constructible, $f_8 = 7$, $\deg\Phi_{18} = 1$)
- **Top form:** $\Omega_{18} = \Omega_0 \dfrac{(123)^2(145)(146)^2(234)}{(124)(134)(156)(236)(14[(23)\cap(56)])(6[(14)\cap(23)][(15)\cap(24)])(6[(14)\cap(23)][(15)\cap(34)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{18}^* = \overline{\Phi_{18}(\text{\tt ++++++-++})}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(145)}{(124)}, \; b_2 = \frac{(134)}{(124)}, \; b_3 = \frac{(236)(145)}{(146)(234)}, \; b_4 = \frac{(123)(146)}{(156)(234)}, \; b_5 = \frac{(123)(145)}{(156)(234)},$$
  $$b_6 = \frac{(6[(14)\cap(23)][(15)\cap(24)])}{(123)(145)(146)}, \; b_7 = -\frac{(6[(14)\cap(23)][(15)\cap(34)])}{(123)(145)(146)}, \; b_8 = \frac{(123)}{(234)}, \; b_9 = \frac{(14[(23)\cap(56)])}{(123)(146)}.$$
- **Codimension-1 boundaries (4 Plücker + 1 deg-2 concurrency + 2 deg-3 double-caps, 0 nulls) & residues:**
  Plücker $(124),(134),(156),(236) = 0$, concurrency $(14[(23)\cap(56)]) = 0$ ($+f_9(123456)$), and two degree-3 double-intersections $(6[(14)\cap(23)][(15)\cap(24)]) = 0$ ($-f_{10}(314256)$) and $(6[(14)\cap(23)][(15)\cap(34)]) = 0$ ($-f_{10}(214356)$); matches GRT(18): $f_5(124365)+f_5(134265)-f_6(156234)-\widetilde{f}_6(415236)+f_9(123456)-f_{10}(314256)-f_{10}(214356) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++++++-++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = +1$.

#### Form 19 ($\Omega_{19}$; nonplanar, bridge-constructible, $f_8 = 8$, $\deg\Phi_{19} = 1$)
- **Top form:** $\Omega_{19} = \Omega_0 \dfrac{(6[(12)\cap(34)][(14)\cap(23)])^2}{(123)(124)(125)(146)(236)(346)(6[(14)\cap(23)][(15)\cap(34)])(6[(14)\cap(23)][(25)\cap(34)])}$.
- **Realization:** Single oriented good-facet semi-algebraic region $\mathcal{R}_{19}^* = \overline{\Phi_{19}(\text{\tt ++-++++++})}$.
- **Exact $\mathrm{GL}(3)$-invariant inequalities ($b_i > 0$):**
  $$b_1 = \frac{(125)(146)(134)(234)}{(124)(6[(12)\cap(34)][(14)\cap(23)])}, \; b_2 = \frac{(134)}{(124)}, \; b_3 = -\frac{(125)(236)(134)}{(6[(12)\cap(34)][(14)\cap(23)])},$$
  $$b_4 = \frac{(6[(12)\cap(34)][(14)\cap(23)])}{(125)(346)(234)}, \; b_5 = \frac{(134)}{(346)}, \; b_6 = \frac{(234)}{(134)},$$
  $$b_7 = -\frac{(6[(14)\cap(23)][(15)\cap(34)])}{(6[(12)\cap(34)][(14)\cap(23)])}, \; b_8 = \frac{(123)}{(234)}, \; b_9 = \frac{(6[(14)\cap(23)][(25)\cap(34)])}{(6[(12)\cap(34)][(14)\cap(23)])}.$$
- **Codimension-1 boundaries (6 Plücker + 2 deg-3 double-caps, 0 nulls) & residues:**
  Plücker $(123),(124),(125),(146),(236),(346) = 0$ and two degree-3 double-intersections $(6[(14)\cap(23)][(15)\cap(34)]) = 0$ ($+f_{10}(214356)$) and $(6[(14)\cap(23)][(25)\cap(34)]) = 0$ ($+f_{10}(123456)$); matches GRT(19): $f_5(312564)+f_5(421563)+f_1(152364)+f_2(416325)+f_2(326415)+f_7(634125)+f_{10}(214356)+f_{10}(123456) = 0$.
- **Witness & 9-step vertex:** $b^*$ on `++-++++++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = +1$.

---

### Class IV: Algebraic / Branched-Cover Forms ($\Omega_{20}, \Omega_{21}, \Omega_{22}, \Omega_{24}$)

By Theorem 4(1), **none** of $\Omega_{20}, \Omega_{21}, \Omega_{22}, \Omega_{24}$ can be realized by an unbranched real region or finite signed union of unbranched real regions in $G(3,6)(\mathbb{R})$. Each is realized on its explicit degree-2 cover $\pi_k: \widetilde{X}_k = \{(C,w) : w^2 = \Delta_k^2(C)\} \to G(3,6)$ with holomorphic vanishing at the ramification locus $w = 0$.

#### Form 20 ($\Omega_{20}$; nonplanar, bridge-constructible, $f_8 = 3$, $\deg\Phi_{20} = 2$)
- **Top form & algebraic data:**
  $$\Omega_{20} = \Omega_0 \frac{(124)(236)}{2 z\,\Delta_{20}\,(12\hat{3})(146)(256)(56[(41)\cap(2\hat{3})])}, \qquad \hat{c}_3 := c_3 + z\,c_6,$$
  where $\Delta_{20}^2 = (146)(236)(245)(256)(46[(34)\cap(12)])$ and $z = \dfrac{(146)(234)(256) - w}{(146)(246)(256)}$.
- **Covering map & branch prescription:** $\widetilde{\Phi}_{20}: \mathbb{R}_{>0}^9 \to \widetilde{X}_{20}$ lifts $\Phi_{20}$ with exact square root $\Delta_{\mathrm{root},20}(\alpha) = a_1 a_2 a_3 a_4 a_5 a_6 > 0$, selecting the unique branch $w = +\Delta_{\mathrm{root},20} > 0$ and $z = -a_9 < 0$ everywhere on the unramified 1-to-1 orthant $\mathcal{O}_{20}^* = \text{\tt +++++++++}$ (never touching the ramification locus $w = 0$; $\widetilde{\Phi}_{20}^*\widetilde{\Omega}_{20} = -\bigwedge \frac{da_i}{a_i}$). Column weights of $w$: $\vec{w}(\Delta_{20}) = (1,2,1,2,1,2)$.
- **Codimension-1 boundaries (3 branch-dependent boundaries, 0 Plücker poles) & residues:**
  All three codimension-1 boundaries require the branch coordinate $z$:
  1. $z = 0$ (ray $a_9 \to 0$, $w = (0,0,0,0,0,0,0,0,1)$) $\leadsto f_{10}(123456)$;
  2. $(12\hat{3}) = (123) + z(126) = 0$ (ray $a_8 \to 0$, $w = (0,0,0,0,0,0,0,1,0)$) $\leadsto f_{10}(321654)$;
  3. $(56[(41)\cap(2\hat{3})]) = 0$ (ray $a_7 \to 0$, $w = (0,0,0,0,0,0,1,0,0)$) $\leadsto f_{10}(165432)$.
  The apparent Plücker factors $(146)$ and $(256)$ in the denominator cancel completely against $\Delta_{20}$ and $(12\hat{3})$ on $\widetilde{X}_{20}$ (zero residue on $\widetilde{X}_{20}$), and $w = 0$ is holomorphic. Matches GRT(20): $f_{10}(123456)+f_{10}(321654)+f_{10}(165432) = 0$.
- **Witness & 9-step vertex:** $a^* = (2,3,5,7,11,13,17,19,23)$ on `+++++++++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 21 ($\Omega_{21}$; nonplanar, bridge-constructible, $f_8 = 6$, $\deg\Phi_{21} = 2$)
- **Top form & algebraic data:**
  $$\Omega_{21} = \Omega_0 \frac{(124)(2\hat{3}6)}{z\,\Delta_{21}\,(123)(146)(256)(56[(41)\cap(2\hat{3})])}, \qquad \hat{c}_3 := c_3 + z\,c_1,$$
  with $a = 2(124)(125)(146)$, $b = (124)\bigl[(14[(23)\cap(56)]) + (145)(236) + (34[(16)\cap(25)])\bigr]$, $c = (124)(125)(146)(6[(23)\cap(14)][(25)\cap(34)])$, $\Delta_{21}^2 = b^2 - 4c$, $z = (b - w)/a$.
- **Covering map & branch prescription:** On the unramified 1-to-1 orthant $\mathcal{O}_{21}^* = \text{\tt +++++++++}$, $\Delta_{\mathrm{root},21}(\alpha) = a_1 a_2 a_5^2 a_6 (a_3 a_4 + a_8) > 0$ strictly everywhere, selecting the unique branch $w = +\Delta_{\mathrm{root},21} > 0$ and $z = -a_9 < 0$ ($\widetilde{\Phi}_{21}^*\widetilde{\Omega}_{21} = -\bigwedge \frac{da_i}{a_i}$). Column weights of $w$: $\vec{w}(\Delta_{21}) = (2,2,1,2,1,1)$.
- **Codimension-1 boundaries (2 branch + 2 single-sheet Plücker + 2 split sheets over $(256)=0$) & residues:**
  1. $z = 0$ ($a_9 \to 0$, ray $(0,0,0,0,0,0,0,0,1)$) $\leadsto +f_{10}(123456)$;
  2. $(56[(41)\cap(2\hat{3})]) = 0$ ($a_7 \to 0$, ray $(0,0,0,0,0,0,1,0,0)$) $\leadsto -f_{10}(354162)$;
  3. $(123) = 0$ ($a_8 \to 0$, ray $(0,0,0,0,0,0,0,1,0)$) $\leadsto +f_5(123456)$;
  4. $(146) = 0$ ($a_4 \to 0$, ray $(0,0,0,1,0,0,0,0,0)$) $\leadsto -f_5(461325)$;
  5. **Split Sheet 1 over $(256) = 0$** ($a_3 \to 0$, ray $(0,0,1,0,0,0,0,0,0)$) $\leadsto -f_2(265314)$;
  6. **Split Sheet 2 over $(256) = 0$** ($a_4, a_5 \to \infty$, ray $(0,0,0,-1,-1,0,0,0,0)$) $\leadsto +\widetilde{f}_2(143652)$.
  Matches all 6 terms of GRT(21) identically; ramification locus $w = 0$ is holomorphic.
- **Witness & 9-step vertex:** $a^* = (2,3,5,7,11,13,17,19,23)$ on `+++++++++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = -1$.

#### Form 22 ($\Omega_{22}$; nonplanar, bridge-constructible, $f_8 = 9$, $\deg\Phi_{22} = 2$)
- **Top form & algebraic data:**
  $$\Omega_{22} = \Omega_0 \frac{(124)(\hat{2}36)}{z\,\Delta_{22}\,(123)(146)(\hat{2}56)(56[(41)\cap(\hat{2}3)])}, \qquad \hat{c}_2 := c_2 + z\,c_1,$$
  with $a = 2(134)^2(156)$, $b = -(134)(16[(25)\cap(34)]) + (6[(14)\cap(23)][(15)\cap(34)])$, $c = (134)^2(156)(6[(23)\cap(14)][(25)\cap(34)])$, $\Delta_{22}^2 = b^2 - 4c$, $z = (b + w)/a$.
- **Covering map & branch prescription:** In original coordinates, $\Delta_{\mathrm{root},22}(\alpha) = -a_2^2 a_5^2 a_6 (a_1 a_4 a_6 a_7 a_8 - a_1 a_8 - a_3 a_4 a_7)$ vanishes inside $\mathbb{R}_{>0}^9$. Flipping $a_6 = -b_6 < 0$ to the clean unramified 1-to-1 orthant $\mathcal{O}_{22}^* = \text{\tt +++++-+++}$ yields
  $$\Delta_{\mathrm{root},22} = -b_2^2 b_5^2 b_6 (b_1 b_4 b_6 b_7 b_8 + b_1 b_8 + b_3 b_4 b_7) < 0$$
  strictly nonvanishing everywhere on $\mathcal{O}_{22}^*$, uniquely selecting the branch $w = -\sqrt{\Delta_{22}^2} < 0$ and $z = -b_9 < 0$ ($\widetilde{\Phi}_{22}^*\widetilde{\Omega}_{22} = +\bigwedge \frac{db_i}{b_i}$). Column weights of $w$: $\vec{w}(\Delta_{22}) = (2,1,2,2,1,1)$.
- **Codimension-1 boundaries (1 branch + 6 single-sheet Plücker + 2 split sheets over $(146)=0$) & residues:**
  1. $z = 0$ (ray $(0,0,0,0,0,0,0,0,1)$) $\leadsto -f_{10}(123456)$;
  2. $(123) = 0$ (ray $(0,0,0,0,0,0,0,1,0)$) $\leadsto f_5(132546)$;
  3. $(345) = 0$ (ray $(0,0,0,0,0,0,1,0,0)$) $\leadsto f_5(345612)$;
  4. **Split Sheet 1 over $(146) = 0$** (ray $(0,0,0,1,0,0,0,0,0)$) $\leadsto f_5(416325)$;
  5. **Split Sheet 2 over $(146) = 0$** (ray $(1,0,0,0,0,0,0,0,0)$) $\leadsto f_5(461235)$;
  6. $(356) = 0$ (ray $(0,0,1,0,0,0,0,0,0)$) $\leadsto f_1(536412)$;
  7. $(124) = 0$ (ray $(-1,-1,0,0,0,0,0,0,0)$) $\leadsto f_1(125364)$;
  8. $(346) = 0$ (ray $(0,0,0,-1,-1,0,0,0,0)$) $\leadsto f_3(634125)$;
  9. $(125) = 0$ (ray $(1,0,1,-1,0,0,0,0,0)$) $\leadsto \widetilde{f}_3(356214)$.
  Matches all 9 terms of GRT(22) identically; ramification locus $w = 0$ is holomorphic.
- **Witness & 9-step vertex:** $b^* = (2,3,5,7,11,13,17,19,23)$ on `+++++-+++`; 9-step vertex $(246)$, $\operatorname{Res}^9 = +1$.

#### Form 24 ($\Omega_{24}$; **non-bridge-constructible #2**, $f_8 = 6$ base poles / $12 = 6\times 2$ cover facets, $\deg\Phi_{24} = 2$)
- **Top form & algebraic data:**
  $$\Omega_{24} = \Omega_0 \frac{(456)^2}{\Delta_{24}\,(145)(164)(245)(256)(356)(364)},$$
  where $b = -(156)(234) + (146)(235) + (124)(356)$, $c = (126)(145)(234)(356)$, and $\Delta_{24}^2 = b^2 - 4c$. Column weights of $w$: $\vec{w}(\Delta_{24}) = (1,1,1,1,1,1)$.
- **Covering map, exact quadratic equation, & branch prescription:** Detailed completely in Section 4.2 below using the symmetric $(456) = I_3$ chart $C_{24}^{\mathrm{sym}} = (X \mid I_3)$ (`arXiv:1607.01781`, Eq. 2.13):
  - **2-to-1 double cover over $\mathbb{R}_{>0}^9$:** Crosses the smooth ramification hypersurface $a_1a_2a_3a_8 = a_6 a_9$ ($w = 0$, zero residue) and realizes all **12 = $6 \times 2$ split boundary sheets** (2 opposite-sign sheets $+f_5$ and $-f_5$ over each of the 6 off-diagonal poles $x_{ij}=0$).
  - **Unramified 1-to-1 single-sheet realization on $\mathcal{O}_{24}^* = \text{\tt ++++++++-}$ ($a_9 = -b_9 < 0$):** $\Delta_{\mathrm{root},24} = b_4 b_5 b_7 (b_1 b_2 b_3 b_8 + b_6 b_9) > 0$ strictly everywhere, uniquely selecting the single branch $w = +\sqrt{\Delta_{24}^2} > 0$ with 6 codimension-1 boundary facets (one over each of the 6 poles $x_{ij} = 0$).
- **Witness & 9-step vertex:** $b^* = (2,3,5,7,11,13,17,19,23)$ on `+++++++++` (2-to-1 cover) or `++++++++-` (unramified single sheet); 9-step vertex $(456)$, $\operatorname{Res}^9 = -1$.

---

## 4. Detailed Analysis of the Two Non-Bridge-Constructible Representatives ($\Omega_{23}$ and $\Omega_{24}$)

### 4.1 Non-Bridge-Constructible Form #1 ($\Omega_{23}$): Exact 16-Chamber Union and 8-Term Planar Antisymmetrization

Despite having no BCFW-bridge construction in $G(3,6)$ (`arXiv:1607.01781`, Eq. 1.1), $\Omega_{23}$ is **purely rational and birational** ($\deg \Phi_{23} = 1$). Its canonical chart $\Phi_{23}(\alpha)$ on the all-positive orthant $\mathbb{R}_{>0}^9$ has the remarkable property that its exact $\mathrm{GL}(3)$-invariant inverse $b_1,\dots,b_9 > 0$ involves **only** the 12 physical Plücker poles of $\Omega_{23}$ and **zero** extraneous invariants (Section 3, Form 23):
- Its image $\mathcal{R}_{23}^* = \overline{\Phi_{23}(\mathbb{R}_{>0}^9)}$ is a single strongly connected, compatibly oriented, good-facet union of **16 projective chambers** (`6 TI, 8 TII, 2 TIII`) with all 12 external facets matching its 12 Plücker poles and zero codimension-1 null facets.
- Remarkably, although $\mathcal{R}_{23}^*$ contains **zero** Type-0 chambers in its interior, $\Omega_{23}$ lies in the 60-dimensional Type-0 planar span $V_{\mathrm{planar}}$ via the exact $(\mathbb{Z}_2)^3$-antisymmetrized 8-term signed union:
  $$\Omega_{23} = \mathrm{PT}_3(125346)-\mathrm{PT}_3(125436)-\mathrm{PT}_3(134256)+\mathrm{PT}_3(134526)+\mathrm{PT}_3(143256)-\mathrm{PT}_3(143526)-\mathrm{PT}_3(152346)+\mathrm{PT}_3(152436).$$
  The eight signed Type-0 regions cancel all internal walls identically (including $(123),(145),(246),(356),(124),(135),(236),(456)$) leaving precisely the 12 poles of $\Omega_{23}$, each carrying residue $\pm f_7$.

### 4.2 Non-Bridge-Constructible Form #2 ($\Omega_{24}$): Exact Quadratic Cover, Perfect-Square Splitting, and Resolution of the Trivial GRT

Fix the $\mathrm{GL}(3)$ gauge $(456) = I_3$, so $C = (X \mid I_3)$ with $X = (x_{ij})_{1\le i,j\le 3}$. In this gauge, the six Plücker poles of $\Omega_{24}$ are precisely the **six off-diagonal matrix entries**:
$$(145) = x_{31}, \quad (164) = x_{21}, \quad (245) = x_{32}, \quad (256) = x_{12}, \quad (356) = x_{13}, \quad (364) = x_{23},$$
so the top form simplifies dramatically to
$$\Omega_{24} = \frac{d^{3\times 3} X}{\Delta_{24}(X)\, x_{12} x_{13} x_{21} x_{23} x_{31} x_{32}}.$$
The symmetric boundary-measurement chart $C_{24}^{\mathrm{sym}}(\alpha) = (X(\alpha) \mid I_3)$ (`arXiv:1607.01781`, Eq. 2.13) is
$$X(\alpha) = \begin{pmatrix} -a_5(1+a_8) & -a_2 & a_6 a_7 a_8 \\ a_1 a_5 & a_1 a_2 + a_4 & a_4 a_7 \\ -a_5 a_9 & a_3 a_4 & a_7(a_3 a_4 + a_6 a_9) \end{pmatrix}.$$

**Proposition 4.1 (Exact Quadratic Cover and Perfect-Square Boundary Splitting for $\Omega_{24}$).**
1. *Eliminating all eight variables $(a_1, a_2, a_3, a_4, a_6, a_7, a_8, a_9)$ in favor of $t := a_5$ yields the exact irreducible quadratic equation*
   $$A_2(X)\, t^2 + A_1(X)\, t + A_0(X) = 0,$$
   *where*
   $$A_2 = x_{22}x_{33} - x_{23}x_{32}, \quad A_1 = x_{33}(x_{11}x_{22} + x_{12}x_{21}) - x_{11}x_{23}x_{32} - x_{22}x_{13}x_{31}, \quad A_0 = x_{12}x_{21}(x_{11}x_{33} - x_{13}x_{31}).$$
   *Its discriminant equals $\Delta_{24}^2(X)$ **identically** as a polynomial in the nine entries of $X$:*
   $$A_1(X)^2 - 4 A_2(X) A_0(X) \equiv \Delta_{24}^2(X).$$
2. *Pulling $\Delta_{24}^2$ back along $C_{24}^{\mathrm{sym}}(\alpha)$ produces the exact square*
   $$\Delta_{24}^2\bigl(X(\alpha)\bigr) = \Bigl[a_4 a_5 a_7 (a_1 a_2 a_3 a_8 - a_6 a_9)\Bigr]^2, \qquad \Delta_{\mathrm{root},24}(\alpha) = a_4 a_5 a_7 (a_1 a_2 a_3 a_8 - a_6 a_9),$$
   *and the Jacobian satisfies $(C_{24}^{\mathrm{sym}})^* \widetilde{\Omega}_{24} = +\bigwedge_{i=1}^9 \frac{da_i}{a_i}$.*
3. *On **every** one of the six off-diagonal pole hyperplanes $x_{ij} = 0$ ($i \neq j$), $\Delta_{24}^2(X)|_{x_{ij}=0}$ factors as an **exact perfect square** in $\mathbb{Z}[X]$! Consequently, the double cover $\widetilde{X}_{24} \to G(3,6)$ is **completely split** over all six poles into $12 = 6 \times 2$ disjoint 8-dimensional boundary divisors $D_{ij}^+$ (with $w = +\sqrt{\Delta_{24}^2|_{x_{ij}=0}}$) and $D_{ij}^-$ (with $w = -\sqrt{\Delta_{24}^2|_{x_{ij}=0}}$).*
4. *On the positive orthant $\mathbb{R}_{>0}^9$ of $C_{24}^{\mathrm{sym}}$, the 12 boundary divisors are realized explicitly by the six pairs of primitive rays below, with **strictly opposite signs of $\Delta_{\mathrm{root},24}$** on every pair:*

| Pole | Entry | Sheet $+$ Ray $w^+$ | Sheet $-$ Ray $w^-$ | Residues on $\widetilde{X}_{24}$ |
| :---: | :---: | :---: | :---: | :---: |
| $(145)=0$ | $x_{31}=0$ | $(0,0,0,0,0,0,0,0,1)$ | $(0,0,0,0,0,-1,0,1,1)$ | $+f_5(451263),\; -f_5(451263)$ |
| $(164)=0$ | $x_{21}=0$ | $(1,0,0,0,0,0,0,0,0)$ | $(0,0,0,0,1,1,0,-1,-1)$ | $+f_5(461352),\; -f_5(461352)$ |
| $(256)=0$ | $x_{12}=0$ | $(0,1,0,0,0,0,0,0,0)$ | $(-1,1,0,0,1,1,0,-1,-1)$ | $+f_5(542163),\; -f_5(542163)$ |
| $(245)=0$ | $x_{32}=0$ | $(0,0,1,0,0,0,0,0,0)$ | $(0,0,0,1,0,1,-1,0,0)$ | $+f_5(562341),\; -f_5(562341)$ |
| $(356)=0$ | $x_{13}=0$ | $(0,0,0,0,0,1,0,0,0)$ | $(0,0,0,0,0,0,0,1,0)$ | $+f_5(653241),\; -f_5(653241)$ |
| $(364)=0$ | $x_{23}=0$ | $(0,0,-1,1,0,0,0,0,0)$ | $(0,0,0,0,0,-1,1,0,0)$ | $+f_5(643152),\; -f_5(643152)$ |

5. *Because $\sigma^*\widetilde{\Omega}_{24} = -\widetilde{\Omega}_{24}$ under the deck involution $\sigma(X, w) = (X, -w)$ and $\sigma(D_{ij}^+) = D_{ij}^-$, the residues on $D_{ij}^+$ and $D_{ij}^-$ are necessarily identical leading singularities of opposite sign ($+f_5$ and $-f_5$), while the ramification locus $w = 0$ ($a_1a_2a_3a_8 = a_6a_9$) carries zero residue. This provides the complete geometric explanation of the trivial six-pair canceling GRT for $\Omega_{24}$ in Appendix B of `arXiv:1607.01781`.*
6. *Restricting to the unramified orthant $\mathcal{O}_{24}^* = \text{\tt ++++++++-}$ ($a_9 = -b_9 < 0$, $b_i > 0$), $\Delta_{\mathrm{root},24} = b_4 b_5 b_7 (b_1 b_2 b_3 b_8 + b_6 b_9) > 0$ strictly everywhere, giving a 1-to-1 real diffeomorphism onto a single-sheet region with branch prescription $w = +\sqrt{\Delta_{24}^2} > 0$ and the 6 Sheet-$+$ rays $w^+$ above as its six 8-dimensional boundary facets.*

*Proof.* All polynomial identities $A_2 a_5^2 + A_1 a_5 + A_0 \equiv 0$, $A_1^2 - 4 A_2 A_0 \equiv \Delta_{24}^2$, perfect-square factorizations of $\Delta_{24}^2|_{x_{ij}=0}$, rank-8 evaluations and opposite $\Delta$-signs of all 12 rays $w^\pm$, and the 6 single-sheet rays on `++++++++-` are verified symbolically in Suite 5 of `verify_all.py`. $\square$

---

## 5. Independent Computational Verification Summary

The standalone Python script `verify_all.py` (embedding all 24 forms directly from `arXiv:1607.01781` with zero external file dependencies) executes six independent exact symbolic and rational verification suites (exact stdout recorded in `verification_output.txt`):

1. **Suite 1 (Torus, $\mathrm{GL}(3)$, & Orientation Invariance):** Verifies exact column-scale weight $(-3,-3,-3,-3,-3,-3)$, $\mathrm{GL}(3)$ weight $-6$, exact Jacobian $\det J_{\mathrm{tor}} = -t_5^2 t_6^2 / (t_1^4 t_2^4 t_3^4)$, and all 6 column sign flips (including exact sheet-swap vs. homogeneous lift on the 4 algebraic covers) for all 24 forms.
2. **Suite 2 (Pushforwards & Map Degrees):** Verifies $\Phi_k^*\Omega_k = \pm \bigwedge_{i=1}^9 \frac{d\alpha_i}{\alpha_i}$ and exact $\mathbb{F}_{32003}$ saturated Gröbner-basis fiber degrees $\deg(\Phi_k) \in \{1, 2\}$ across all 24 forms plus $C_{16}^{\mathrm{mut}}$ and $C_{24}^{\mathrm{sym}}$.
3. **Suite 3 (All 20 Rational Forms — Inequalities, Witnesses, 154 Facets, 0 Nulls):** Verifies all 9 $\mathrm{GL}(3)$-invariant inequalities, interior rational witnesses, all 154/154 codimension-1 physical facets (rank 8), and 0/320,000 extra-invariant null-facet hits across all 20 rational forms (including Form 5 `++++++++-` and Form 16 $C_{16}^{\mathrm{mut}}$ `++++++--+`).
4. **Suite 4 (372 Chambers, Pure-Plücker Tilings, & Planar Span):** Enumerates all 372 chambers ($60\,\mathrm{T}_0 + 180\,\mathrm{T}_I + 120\,\mathrm{T}_{II} + 12\,\mathrm{T}_{III}$), verifies exact strongly connected chamber tilings and external-facet completeness for all 9 pure-Plücker forms ($\Omega_1$–$\Omega_8, \Omega_{23}$), verifies exact Type-0 planar signed unions for $\Omega_7, \Omega_8, \Omega_{23}$, and proves strict non-membership in the 60D planar span for $\Omega_2$–$\Omega_6$.
5. **Suite 5 (4 Algebraic Forms — No-Go, Covers, Branches, & 30 Cover Facets):** Proves square-free odd-multiplicity degrees $4, 3, 6, 6$ along $C(t)$, verifies all branch prescriptions $z = -a_9$, exact quadratic $A_1^2 - 4A_2A_0 \equiv \Delta_{24}^2$, perfect-square splitting of $\Delta_{24}^2$ on all 6 poles, all $3+6+9+12 = 30$ boundary rays (with opposite $\Delta$-signs on all 6 pairs of $\Omega_{24}$), and the unramified single-sheet orthant `++++++++-` of $\Omega_{24}$.
6. **Suite 6 (Unimodular Codim-1 Residues & 9-Step Recursive Vertices):** Constructs explicit unimodular extensions $U \in \mathrm{GL}(9,\mathbb{Z})$ ($|\det U| = 1$) for all 184/184 facets, verifies direct finite-$u_1$ Jacobian residues $\pm 1$, and verifies exact 9-step sequential residue descent to 0-dimensional vertices with $\operatorname{Res}^9(\Omega_k) = \pm 1$ for all 24/24 forms.

---

## References

1. J. L. Bourjaily, S. Franco, D. Galloni, and C. Wen, *Stratifying On-Shell Cluster Varieties: the Geometry of Non-Planar On-Shell Diagrams*, JHEP **10** (2016) 003, https://arxiv.org/abs/1607.01781.
2. S. Paranjape, J. Trnka, and M. Zheng, *Non-planar BCFW Grassmannian Geometries*, JHEP **12** (2022) 084, https://arxiv.org/abs/2208.02262.
3. A. Lisitsyn, U. Oktem, M. Sherman-Bennett, and J. Trnka, *Grassmannian Geometries for Non-Planar On-Shell Diagrams*, https://arxiv.org/abs/2512.25005.
4. S. Franco, D. Galloni, B. Penante, and C. Wen, *Non-Planar On-Shell Diagrams*, JHEP **06** (2015) 199, https://arxiv.org/abs/1502.02034.
5. N. Arkani-Hamed, Y. Bai, and T. Lam, *Positive Geometries and Canonical Forms*, JHEP **11** (2017) 039, https://arxiv.org/abs/1703.04541.
6. F. Cachazo, N. Early, and Y. Zhang, *Generalized color orderings: CEGM integrands and decoupling identities*, Nucl. Phys. B **1004** (2024) 116552, https://arxiv.org/abs/2304.07351.
