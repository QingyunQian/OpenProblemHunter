# Timelike Subregion Volume Complexity at Carrollian Null Infinity: Exact Symmetry Obstruction and Complete Classification of Regulated Prescriptions (PC-005383)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem ID:** PC-005383 (`PC-5383`)  
**Status:** Complete analytical proof and independent symbolic/50-digit numerical verification (`verify_all.py`).

---

## Executive Summary and Main Verdict

Consider 2+1-dimensional Minkowski spacetime $\mathbb{R}^{1,2}$ in a fixed Bondi frame on future null infinity $\mathscr{I}^+$, and let $p_1 = (u_1, \phi_0)$ and $p_2 = (u_2, \phi_0)$ be two points on the **same null generator** of $\mathscr{I}^+$ with fixed angular coordinate $\phi = \phi_0$ ($\Delta\phi = 0$) and retarded-time separation $\Delta u = u_2 - u_1 > 0$.

**Answer to PC-005383:**

1. **Exact Obstruction for Intrinsic $\mathscr{I}^+$ Boundary Data (Theorem 1):**
   **No.** Using only the stated boundary data — the two points $p_1, p_2 \in \mathscr{I}^+$ and the fixed Bondi conformal frame $(q_{ab} = d\phi^2, n^a = \partial_u)$ — there is a **strict, multi-layered geometric and symmetry obstruction** to assigning a well-defined, non-degenerate, regulator-independent holographic counterpart of timelike subregion volume complexity (the 2D Lorentzian bulk volume bounded by spacelike and timelike extremal curves, as defined in AdS by Alishahiha [arXiv:2510.25700] and studied in dS by Bhattacharyya et al. [arXiv:2607.29662]):
   - **Geodesic and parallel null-hyperplane obstruction:** No spacelike or timelike geodesic in $\mathbb{R}^{1,2}$ reaches $\mathscr{I}^+$. Only null geodesics terminate on $\mathscr{I}^+$, generating the past null hyperplanes $\mathcal{N}(p_k) = \{T - X\cos\phi_0 - Y\sin\phi_0 = u_k\}$. At $\Delta\phi = 0, \Delta u > 0$, $\mathcal{N}(p_1)$ and $\mathcal{N}(p_2)$ are **strictly parallel and disjoint** ($\mathcal{N}(p_1) \cap \mathcal{N}(p_2) = \emptyset$), destroying the unique spacelike intersection line $\gamma_{st} = \mathcal{N}(p_1) \cap \mathcal{N}(p_2)$ that anchors flat-space entanglement and pseudoentropy curves whenever $\Delta\phi \neq 0 \pmod{2\pi}$.
   - **Residual Bondi-frame-preserving translation obstruction ($H_{\mathrm{trans}} \cong \mathbb{R}^2$):** Even after fixing the Bondi frame on $\mathscr{I}^+$ (which breaks Lorentz boosts and fixes the numerical value of $\Delta u$), the two-parameter abelian translation subgroup $H_{\mathrm{trans}} = \mathrm{span}\{P_V, P_Y\} \subset \mathrm{ISO}(2,1)$ preserves the bulk Minkowski metric, preserves the Bondi frame globally ($\Omega(\phi) \equiv 1$), and fixes every point on the generator $\phi = \phi_0$ pointwise. Because every $H_{\mathrm{trans}}$-orbit in $\mathbb{R}^{1,2}$ is a 2D null hyperplane $U = \mathrm{const}$ with degenerate induced metric ($\det g_{\mathrm{ind}} \equiv 0$), **no bulk point and no 1D bulk curve (spacelike, timelike, or null) is $H_{\mathrm{trans}}$-invariant**, and **every $H_{\mathrm{trans}}$-invariant 2D bulk surface has identically vanishing 2D volume** ($V = 0$). Any non-null 2D slice intersecting the invariant null slab $\mathcal{S} = \{u_1 \le U \le u_2\}$ must break $P_Y$, and if left $P_V$-invariant has infinite 2D volume.
   - **Scale / dimensional obstruction for dimensionless complexity:** Even if a finite bulk 2D volume $V$ (dimension $L^2$) is produced by a regulator, 3D Newton's constant has dimension $[G] = L^1$ and Minkowski space lacks a curvature radius $\ell$, so forming a dimensionless complexity $\mathcal{C}_V = V/(G L_*)$ requires introducing an external length scale $L_*$. (Moreover, without fixing a Bondi frame, the bulk boost $K_X$ maps $\Delta u \mapsto e^{-\eta}\Delta u$ while preserving bulk areas, whereas homothety scales $V \mapsto \lambda^2 V$, uniquely forcing $V \equiv 0$.)
   - **Zero-curvature variational degeneracy at finite cutoff $r = R$:** Even after breaking $H_{\mathrm{trans}}$ by fixing a bulk origin $r = 0$ and anchoring at regulated points $p_\pm(R) = (\pm\Delta u/2, R, \phi_0)$ on the timelike cylinder $r = R$, flat geodesics are straight lines with no bulk turning points. The unique geodesic connecting $p_-(R)$ and $p_+(R)$ lies inside $r = R$ (enclosing zero bulk volume), while shooting symmetric spacelike straight rays inward from $p_\pm(R)$ and joining them with a timelike straight line leaves an unfixed 2-parameter continuum of bulk polygons with arbitrary volume $V(v_s, X_0) = (R - X_0)\Delta u + v_s(R - X_0)^2$.

2. **Exact Flat-Space Timelike Subregion Volume for $\Delta\phi = \delta > 0$ from Pseudoentropy Curves and Its Exact $\delta \to 0^+$ Collapse (Theorem 2):**
   Starting from the 3D flat-space pseudoentropy curves of Fareghbal–Hassani Majoulan [arXiv:2511.04398] and Hakami Shalamzari–Paygozar–Zangeneh [arXiv:2610.17165, arXiv:2610.17239] with a nonzero angular regulator $\Delta\phi = \delta \in (0, 2\pi)$:
   - We prove that **Alishahiha's exact 2D AdS$_3$ timelike subregion bulk surface** $\Sigma_{\mathrm{AdS}_3}$ has a smooth, exact flat-space limit ($\ell \to \infty$): it converges to the flat 1+1D totally geodesic timelike plane $\Pi(\Delta u, \delta) = \{Y = -\Delta u / (2\sin(\delta/2))\}$, on which the bulk domain converges to the exact double wedge $\mathcal{W}(\Delta u, \delta) = \{|U| \le \tan^2(\delta/4)|V|\}$ bounded by the orthogonal spacelike and timelike flat-space pseudoentropy geodesics $\gamma_{st}$ and $\gamma_{tt}$.
   - Applying the exact $\Delta_I$ cutoff ($z \ge z_I = 2\ell^2/\Delta_I$) used for flat-space pseudoentropy, **four independent derivations** — (i) the $\mathrm{AdS}_3 \to \mathrm{Flat}_3$ tail-volume limit, (ii) the $\mathrm{dS}_3 \to \mathrm{Flat}_3$ BMS limit, (iii) direct integration of the flat-space wedge over $|V| \le \Delta_I^f$, and (iv) on the plane, direct integration inside the dual Flat-Space Cosmology (FSC) Rindler frame of [arXiv:2610.17239] (manifestly independent of the FSC parameters $\tilde M, \tilde J$) — yield the exact finite, real, positive 2D bulk volumes
     $$V_{\Delta_I}^{\mathrm{cyl}}(\Delta u, \delta) = \frac{(\Delta u)^2}{4}\cot^2\!\left(\frac{\delta}{2}\right), \qquad V_{r_I}^{\mathrm{cyl}}(\Delta u, \delta) = \frac{(\Delta u)^2\cos(\delta/2)}{4\sin^2(\delta/2)} = \frac{1}{4}L_{st}^f |L_{tt}^f|, \qquad V^{\mathrm{plane}}(\Delta u, \delta) = V_{\mathrm{FSC}}(\Delta u, \delta) = \frac{(\Delta u)^2}{\delta^2}.$$
   - Taking the **same-generator limit $\delta \to 0^+$** at fixed $\Delta u > 0$, the supporting plane and intersection radii escape to infinity ($|Y_*| = r_{\min}^f \sim \Delta u/\delta \to \infty$, $r_I^f \sim 2\Delta u/\delta^2 \to \infty$), the wedge pinches to zero opening angle so $\gamma_{st}$ and $\gamma_{tt}$ collapse onto the same null line, both bulk modular flows degenerate after rescaling to the **same fixed-point-free null translation** ($\lim_{\delta\to 0}(\delta/2)^2\zeta_{st,tt}^B = 2\pi\Delta u\,P_V$ on the cylinder; $\lim_{\delta\to 0}\delta^2\zeta_{st,tt}^B = 4\pi\Delta u\,\partial_{V_M}$ on the plane), and all regulated volumes diverge quadratically in $\Delta u$ with a universal $1/\delta^2$ pole and scheme-dependent finite part:
     $$V_{\Delta_I}^{\mathrm{cyl}}(\Delta u, \delta) = \frac{(\Delta u)^2}{\delta^2} - \frac{(\Delta u)^2}{6} + O(\delta^2), \qquad V_{r_I}^{\mathrm{cyl}}(\Delta u, \delta) = \frac{(\Delta u)^2}{\delta^2} - \frac{(\Delta u)^2}{24} + O(\delta^2), \qquad V^{\mathrm{plane}}(\Delta u, \delta) = \frac{(\Delta u)^2}{\delta^2}.$$

3. **Complete Exact Phase Diagram of the Direct Fixed-$\phi$ Global Bondi $\mathrm{AdS}_3 \to \mathrm{Flat}_3$ Limit (Theorem 3) and Finite-$R$ / $\mathrm{dS}_3$ Comparisons (Theorem 4):**
   Keeping $\Delta\phi = 0$ strictly in Global Bondi $\mathrm{AdS}_3$ ($ds^2 = -(1+r^2/\ell^2)du^2 - 2\,du\,dr + r^2\,d\phi^2$) at radial cutoff $r = R$, we derive the **exact closed-form 2D bulk volume** $V_{\mathrm{AdS}_3}(R, \Delta u, \ell)$ on both sides of the timelike turning point $r_t = \ell\cot(\Delta u/(2\ell))$ and classify all five $\ell \to \infty$ scaling regimes:
   - Fixed Bondi cutoff $R$: $V_{\mathrm{AdS}_3} = \frac{R^2(\Delta u)^2}{4\ell^2} + O(\ell^{-4}) \to 0$ (both past branches pinch onto the null ray $u = 0$ while future branches escape to $u \sim \pi\ell - 2r$).
   - Fixed conformal angle $R = \kappa\ell$: $V_{\mathrm{AdS}_3} \to \frac{1}{4}\kappa^2(\Delta u)^2$ (finite, quadratic in $\Delta u$, arbitrarily dependent on $\kappa$, while $\mathcal{C}_T = V/(G\ell) \to 0$).
   - Intermediate $R = \ell^\alpha$ ($1 < \alpha < 2$): $V_{\mathrm{AdS}_3} \sim \frac{1}{4}(\Delta u)^2\ell^{2(\alpha-1)} \to \infty$.
   - Critical turning-point scaling $R = \lambda\ell^2/\Delta u$: $V_{\mathrm{AdS}_3} \sim \ell^2 f(\lambda) \to \infty$ ($\Delta u$-independent).
   - UV-first / Poincaré cutoff $R = \ell^2/\epsilon$: $V_{\mathrm{AdS}_3} = R\,\Delta u - \frac{2\ell^4}{R\,\Delta u} + \dots \to \infty$ (linear in $\Delta u$).
   - Similarly, anchoring directly on a flat Bondi cylinder $r = R$ with bulk origin $r = 0$ and antipodal/orthogonal symmetry gives $V_{\mathrm{cyl}}(R, \Delta u) = R\,\Delta u$ (linear in $\Delta u$, shifting by $\frac{v_0}{2}\Delta u$ under the Bondi-frame-preserving null translation $P_V$), while the stretched-horizon $\mathrm{dS}_3$ volume of [arXiv:2607.29662] diverges as $V_{\mathrm{dS}_3} = L^2\ln\frac{2R+\Delta u}{2R-\Delta u} - R\,\Delta u - \frac{R(\Delta u)^3}{3(4R^2-(\Delta u)^2)} + O(L^{-1})$ for $\Delta u < 2R$ with maximal time $T_{\max} \to R$.

4. **Sharp Dichotomy in Regulated $\Delta u$-Dependence (Theorem 5):**
   Even when additional anchoring/regulator data are supplied, the $\Delta u$-scaling in the 2+1D Minkowski vacuum is **not unique**: dimensionless regulators ($\Delta\phi = \delta \to 0$, or fixed $\kappa = R/\ell$) force **quadratic** dependence $V \propto (\Delta u)^2$, whereas a dimensionful radial cutoff $R$ (UV-first $\mathrm{AdS}_3$ or antipodal/orthogonal flat cylinder $r = R$) yields **linear** dependence $V = R\,\Delta u$ with zero intrinsic finite part.

---

## 1. Geometric Setup and Coordinates in 2+1D Minkowski Spacetime

### 1.1 Global Bondi Coordinates, Cartesian Embedding, and Adapted Double-Null Frame

In global Bondi coordinates $(u, r, \phi)$ with $u \in \mathbb{R}$, $r \ge 0$, and $\phi \sim \phi + 2\pi$, the 2+1-dimensional Minkowski metric is
$$ds^2 = -du^2 - 2\,du\,dr + r^2\,d\phi^2.$$
Future null infinity $\mathscr{I}^+ \cong \mathbb{R}_u \times S^1_\phi$ is reached as $r \to \infty$ at fixed $(u, \phi)$. A **Bondi conformal frame** on $\mathscr{I}^+$ consists of the degenerate Carrollian metric and null generator
$$q_{ab}\,dx^a dx^b = 0\cdot du^2 + d\phi^2, \qquad n^a\partial_a = \partial_u.$$
The standard Cartesian coordinates $(T, X, Y)$ on $\mathbb{R}^{1,2}$ are given by
$$T = u + r, \qquad X = r\cos\phi, \qquad Y = r\sin\phi, \qquad ds^2 = -dT^2 + dX^2 + dY^2.$$

Fix two points $p_1 = (u_1, \phi_0)$ and $p_2 = (u_2, \phi_0)$ on the same null generator of $\mathscr{I}^+$ with $\Delta u = u_2 - u_1 > 0$ and $\Delta\phi = 0$. Rigid angular rotation $\phi \mapsto \phi - \phi_0$ and retarded-time translation $u \mapsto u - \frac{1}{2}(u_1 + u_2)$ are exact bulk isometries preserving the Bondi frame globally; without loss of generality we set
$$\phi_0 = 0, \qquad p_- = \left(-\frac{\Delta u}{2}, 0\right), \qquad p_+ = \left(+\frac{\Delta u}{2}, 0\right).$$
It is convenient to introduce double-null Cartesian coordinates $(U, V, Y)$ adapted to the generator $\phi = 0$:
$$U = T - X = u + r(1 - \cos\phi), \qquad V = T + X = u + r(1 + \cos\phi), \qquad Y = r\sin\phi,$$
in which the Minkowski metric takes the exact form
$$ds^2 = -dU\,dV + dY^2.$$

### 1.2 Planar Bondi Patch

In the planar CCFT$_2$ formulation of [arXiv:2610.17239], 2+1D flat spacetime is written in planar Bondi coordinates $(u, r, \phi)$ ($\phi \in \mathbb{R}$) as
$$ds^2 = -2\,du\,dr + r^2\,d\phi^2.$$
Defining null-Cartesian coordinates
$$U_M = u + \frac{1}{2}r\phi^2, \qquad V_M = r, \qquad X_M = r\phi,$$
one verifies directly that $dU_M = du + \frac{1}{2}\phi^2 dr + r\phi\,d\phi$, $dV_M = dr$, $dX_M = \phi\,dr + r\,d\phi$, and therefore
$$-2\,dU_M\,dV_M + dX_M^2 = -2\,du\,dr + r^2\,d\phi^2.$$
Thus the planar Bondi chart is locally isometric to $\mathbb{R}^{1,2}$, with null infinity at $r = V_M \to \infty$ at fixed $(u, \phi)$.

---

## 2. Theorem 1: Exact Geometric and Symmetry Obstruction for Intrinsic $\mathscr{I}^+$ Data

**Theorem 1 (No-Go Obstruction for Same-Generator Data on $\mathscr{I}^+$).**
*In 2+1D Minkowski spacetime $\mathbb{R}^{1,2}$ with a fixed Bondi frame on $\mathscr{I}^+$, let $\mathcal{A} = \{(u, 0) : -\frac{\Delta u}{2} \le u \le \frac{\Delta u}{2}\} \subset \mathscr{I}^+$ with $\Delta u > 0$. Then no bulk configuration of spacelike and timelike extremal curves enclosing a non-degenerate, finite 2D bulk volume can be canonically assigned from the bulk metric, the fixed Bondi frame, and the boundary data $(p_-, p_+)$ (or $\mathcal{A}$) alone. Specifically, four distinct obstructions hold:*

### 2.1 Part (a): Geodesic and Parallel Null-Hyperplane Obstruction

*Proof.* Every geodesic in $\mathbb{R}^{1,2}$ is a straight line $\gamma(\lambda) = x_0 + \lambda k$, with constant tangent $k^\mu = (k^T, k^X, k^Y)$. Its Bondi radial coordinate grows as $r(\lambda) = \sqrt{(X_0 + \lambda k^X)^2 + (Y_0 + \lambda k^Y)^2} \sim |\lambda|\sqrt{(k^X)^2 + (k^Y)^2}$, so its retarded time behaves as
$$u(\lambda) = T(\lambda) - r(\lambda) = \lambda\left(k^T - \mathrm{sgn}(\lambda)\sqrt{(k^X)^2 + (k^Y)^2}\right) + O(1).$$
For a geodesic to reach $\mathscr{I}^+$ (i.e., $r \to \infty$ with **finite** $u$), the coefficient of $\lambda$ must vanish, which requires
$$(k^T)^2 = (k^X)^2 + (k^Y)^2, \qquad \mathrm{sgn}(\lambda)\,k^T > 0.$$
Hence:
- **No spacelike geodesic** ($(k^T)^2 < (k^X)^2 + (k^Y)^2$) reaches $\mathscr{I}^+$; every spacelike geodesic begins and ends at spatial infinity $i^0$ ($u \to \pm\infty$).
- **No timelike geodesic** ($(k^T)^2 > (k^X)^2 + (k^Y)^2$) reaches $\mathscr{I}^+$; every timelike geodesic runs between $i^-$ and $i^+$.
- **Only null geodesics** reach $\mathscr{I}^+$. For a boundary point $p = (u_*, \phi_*) \in \mathscr{I}^+$, the future-directed null rays terminating at $p$ have direction $k^\mu \propto (1, \cos\phi_*, \sin\phi_*)$ and satisfy $u_* = \lim_{\lambda\to+\infty}(T - r) = T_0 - X_0\cos\phi_* - Y_0\sin\phi_*$. Thus they rule the **bulk past null hyperplane**
$$\mathcal{N}(u_*, \phi_*) = \left\{ (T, X, Y) \in \mathbb{R}^{1,2} : T - X\cos\phi_* - Y\sin\phi_* = u_* \right\}.$$

For two points $p_\pm = (\pm\frac{\Delta u}{2}, \pm\frac{\delta}{2})$ with **nonzero** angular separation $\delta \in (0, 2\pi)$, the two null hyperplanes $\mathcal{N}(p_+)$ and $\mathcal{N}(p_-)$ are non-parallel and intersect along a unique spacelike straight line:
$$\mathcal{N}(p_+) \cap \mathcal{N}(p_-) = \left\{ (T, X, Y) : T = X\cos\frac{\delta}{2},\; Y = -\frac{\Delta u}{2\sin(\delta/2)} \right\} = \gamma_{st},$$
which is precisely the flat-space holographic entanglement / spacelike pseudoentropy curve of [arXiv:1706.07552, arXiv:2511.04398, arXiv:2610.17165].

In contrast, for two points on the **same generator** ($\delta = 0$, $\phi_0 = 0$, $\Delta u > 0$),
$$\mathcal{N}(p_-) = \left\{ U = -\frac{\Delta u}{2} \right\}, \qquad \mathcal{N}(p_+) = \left\{ U = +\frac{\Delta u}{2} \right\}.$$
Because $U(p_+) - U(p_-) = \Delta u \neq 0$, these two null hyperplanes are **strictly parallel and disjoint**:
$$\mathcal{N}(p_-) \cap \mathcal{N}(p_+) = \emptyset.$$
Consequently, no bulk intersection curve exists to anchor spacelike or timelike extremal geodesics from the boundary endpoints on $\mathscr{I}^+$. $\square$

### 2.2 Part (b): Residual Bondi-Frame-Preserving Translation Obstruction ($H_{\mathrm{trans}} \cong \mathbb{R}^2$)

*Proof.* The exact bulk isometry group $\mathrm{ISO}(2,1)$ of $\mathbb{R}^{1,2}$ is 6-dimensional. Adapting a basis to the null generator $\phi = 0$ (via $U = T - X, V = T + X, Y$), the six Killing vector fields are:
$$P_U = \partial_U = \frac{1}{2}(\partial_T - \partial_X), \qquad P_V = \partial_V = \frac{1}{2}(\partial_T + \partial_X), \qquad P_Y = \partial_Y,$$
$$K_X = V\partial_V - U\partial_U = X\partial_T + T\partial_X, \qquad N_{\mathrm{fix}} = 2Y\partial_V + U\partial_Y = K_Y - J_{XY}, \qquad N_{\mathrm{mov}} = 2Y\partial_U + V\partial_Y = K_Y + J_{XY}.$$
Pushing each Killing vector forward to global Bondi coordinates $(u, r, \phi)$ and evaluating its asymptotic action on $\mathscr{I}^+$ ($r \to \infty$) together with the Bondi conformal-frame weight $\dot\Omega(\phi) := \lim_{r\to\infty}(\xi^r/r)$ gives (verified symbolically in Suite 1 of `verify_all.py`):

| Killing vector $\xi$ | $\lim_{r\to\infty}\xi^u$ | $\lim_{r\to\infty}\xi^\phi$ | $\dot\Omega(\phi) = \lim_{r\to\infty}\xi^r/r$ | Action at $\phi = 0$: $(\xi^u, \xi^\phi, \dot\Omega)$ |
|---|---|---|---|---|
| $P_U$ | $\frac{1}{2}(1 + \cos\phi)$ | $0$ | $0$ | $(1, 0, 0)$ |
| $P_V$ | $\frac{1}{2}(1 - \cos\phi)$ | $0$ | $0$ | $(0, 0, 0)$ |
| $P_Y$ | $-\sin\phi$ | $0$ | $0$ | $(0, 0, 0)$ |
| $K_X$ | $-u\cos\phi$ | $-\sin\phi$ | $\cos\phi$ | $(-u, 0, 1)$ |
| $N_{\mathrm{fix}}$ | $-u\sin\phi$ | $\cos\phi - 1$ | $\sin\phi$ | $(0, 0, 0)$ |
| $N_{\mathrm{mov}}$ | $-u\sin\phi$ | $\cos\phi + 1$ | $\sin\phi$ | $(0, 2, 0)$ |

Crucially, **fixing the Bondi frame** $(q_{ab} = d\phi^2, n^a = \partial_u)$ on $\mathscr{I}^+$ requires $\dot\Omega(\phi) \equiv 0$ and $\xi^\phi \equiv 0$, which breaks $K_X$, $N_{\mathrm{fix}}$, and $N_{\mathrm{mov}}$, while **preserving all three bulk translations** $\{P_U, P_V, P_Y\}$ (since they act on $\mathscr{I}^+$ as $\ell = 0, \pm 1$ supertranslations with conformal factor $\Omega(\phi) \equiv 1$). Among these, the **two-dimensional abelian translation subgroup**
$$H_{\mathrm{trans}} = \mathrm{span}\{P_V, P_Y\} = \left\{ (U, V, Y) \longmapsto (U,\, V + v_0,\, Y + y_0) : (v_0, y_0) \in \mathbb{R}^2 \right\} \subset \mathrm{ISO}(2,1)$$
simultaneously:
1. acts by exact bulk isometries of $(\mathbb{R}^{1,2}, g)$,
2. preserves the fixed Bondi conformal frame $(q_{ab}, n^a)$ globally everywhere on $\mathscr{I}^+$, and
3. **fixes every single point $(u, 0)$ of the generator $\phi = 0$ — and hence $p_-$, $p_+$, and $\mathcal{A}$ — pointwise.**

(In the planar Bondi patch $ds^2 = -2\,du\,dr + r^2\,d\phi^2 = -2\,dU_M\,dV_M + dX_M^2$, the exact same 2D subgroup $H_{\mathrm{trans}}^{\mathrm{plane}} = \mathrm{span}\{\partial_{V_M}, \partial_{X_M}\}$ preserves the planar Bondi frame globally and fixes every point on $\phi = 0$ pointwise; verified in Suite 2 of `verify_all.py`.)

Now suppose a covariant geometric prescription assigns bulk curves or a 2D bulk region $\Sigma$ solely from the Minkowski metric, the fixed Bondi frame, and $(p_-, p_+)$. Then every such bulk object must be invariant under $H_{\mathrm{trans}}$. However, the orbit of any bulk point $(U_0, V_0, Y_0) \in \mathbb{R}^{1,2}$ under $H_{\mathrm{trans}}$ is the entire 2D null hyperplane $\{U = U_0\}$. Therefore:
1. **No bulk point and no 1D bulk curve** (spacelike, timelike, or null) can be $H_{\mathrm{trans}}$-invariant, because every nonempty $H_{\mathrm{trans}}$-invariant subset of $\mathbb{R}^{1,2}$ is a union of 2D hyperplanes $U = \mathrm{const}$ and thus has dimension $\ge 2$.
2. **Every $H_{\mathrm{trans}}$-invariant 2D surface $\Sigma$** is a union of null hyperplanes $U = U_k$. On any such surface $dU = 0$, the induced metric is $ds^2|_{U=\mathrm{const}} = 0\cdot dV^2 + dY^2$, which is **degenerate** ($\det g_{\mathrm{ind}} \equiv 0$), giving identically zero Lorentzian 2D volume:
   $$V(\Sigma) = \int_\Sigma \sqrt{|\det g_{\mathrm{ind}}|}\,dV\,dY = 0.$$
3. **The unique $H_{\mathrm{trans}}$-invariant 3D bulk slab** bounded by $\mathcal{N}(p_-)$ and $\mathcal{N}(p_+)$ is $\mathcal{S} = \{ (U, V, Y) : -\frac{\Delta u}{2} \le U \le \frac{\Delta u}{2} \}$. Any non-null (timelike or spacelike) 2D cross-section $\Sigma \subset \mathcal{S}$ — for instance a constant-$Y$ slice $Y = Y_0$ with $ds^2 = -dU\,dV$ — must break $P_Y$; if left invariant under $P_V$, its 2D volume is strictly infinite:
   $$V(\mathcal{S} \cap \{Y = Y_0\}) = \frac{1}{2}\int_{-\Delta u/2}^{+\Delta u/2} dU \int_{-\infty}^{+\infty} dV = \infty.$$
   To obtain a finite 2D volume, **both** $P_Y$ and $P_V$ must be explicitly broken by external bulk/regulator data. $\square$

### 2.3 Part (c): Boost-Homothety and Dimensional-Scale Obstructions

*Proof.*
1. **Without fixing a Bondi frame:** The Lorentz boost $K_X = V\partial_V - U\partial_U$ is an exact bulk isometry mapping $p_\pm = (\pm\Delta u/2, 0)$ to $p'_\pm = (\pm e^{-\eta}\Delta u/2, 0)$ while preserving all bulk 2D areas, so any Bondi-frame-independent bulk volume observable must satisfy $V(e^{-\eta}\Delta u) = V(\Delta u)$ for all $\eta \in \mathbb{R}$ (hence $V(\Delta u) = \text{const}$). On the other hand, the Minkowski homothety $(U, V, Y) \mapsto \lambda(U, V, Y)$ ($\lambda > 0$) rescales $g_{\mu\nu} \mapsto \lambda^2 g_{\mu\nu}$, $\Delta u \mapsto \lambda\Delta u$, and every 2D bulk area $V \mapsto \lambda^2 V$, requiring $V(\lambda\Delta u) = \lambda^2 V(\Delta u)$. Combining both conditions forces $V(\Delta u) \equiv 0$ (or $\infty$).
2. **Dimensionless complexity normalization:** In 2+1D gravity, Newton's constant $G$ has dimension $[G] = L^1$ (so $S = L/(4G)$ is dimensionless), while a 2D bulk volume $V$ has dimension $[V] = L^2$. In AdS$_3$, the Complexity=Volume observable $\mathcal{C}_V = V / (G\ell)$ uses the AdS curvature radius $\ell$ to form a dimensionless quantity. In 2+1D Minkowski spacetime there is no intrinsic length scale $\ell$, so even if a regulated 2D bulk volume $V$ is defined, converting $V$ into a dimensionless complexity $\mathcal{C}_V = V/(G L_*)$ requires introducing an external length scale $L_*$. (Equivalently, as we show in Sections 3 and 4, whenever $V$ has a finite $\ell \to \infty$ limit, the AdS ratio $V/(G\ell)$ vanishes as $O(1/\ell)$.) $\square$

### 2.4 Part (d): Zero-Curvature Variational Degeneracy at Finite Radial Cutoff $r = R$

*Proof.* Suppose one breaks $H_{\mathrm{trans}}$ by fixing a full Bondi coordinate chart $(u, r, \phi)$ with origin worldline $r = 0$, introducing a timelike cutoff cylinder $\mathcal{B}_R = \{r = R\}$, and anchoring at the two regulated points on $\phi = 0$:
$$p_\pm(R) = \left(u = \pm\frac{\Delta u}{2},\, r = R,\, \phi = 0\right) \;\Longleftrightarrow\; (T, X, Y) = \left(R \pm \frac{\Delta u}{2},\, R,\, 0\right).$$
By $\phi$-reflection symmetry ($Y \mapsto -Y$), extremal curves anchored at $p_\pm(R)$ lie in the totally geodesic flat 1+1D plane $Y = 0$ ($ds^2 = -dT^2 + dX^2$).
1. **Direct geodesic:** Because $\mathbb{R}^{1,2}$ is flat, there is a unique geodesic connecting $p_-(R)$ and $p_+(R)$, namely the vertical timelike segment $X = R$, $T \in [R - \frac{\Delta u}{2}, R + \frac{\Delta u}{2}]$, which lies entirely inside $\mathcal{B}_R$ and encloses zero bulk volume.
2. **Piecewise spacelike + timelike geodesic polygons:** Attempting to replicate the AdS$_3$/dS$_3$ timelike complexity construction by firing symmetric spacelike geodesics into the bulk ($X < R$) from $p_\pm(R)$ and connecting them with a vertical timelike geodesic $X = X_0 < R$ yields straight lines of arbitrary slope $v_s \in (-1, 1)$:
   $$T_\pm(X) = R \pm \left[\frac{\Delta u}{2} + v_s(R - X)\right], \qquad |v_s| < 1.$$
   Because flat-space geodesics have zero curvature, they possess **no bulk turning points** (unlike global dS$_3$ [arXiv:2607.29662]) and **no asymptotic lightcone-tangency condition** (unlike Poincaré AdS$_3$ [arXiv:2510.25700]). Both the slope $v_s \in (-1, 1)$ and the interior timelike-segment location $X_0 < R$ (subject only to $R - X_0 \le \frac{\Delta u}{2|v_s|}$ when $v_s < 0$) remain completely unfixed by the geodesic Euler–Lagrange equations and the anchoring points $p_\pm(R)$. The resulting enclosed 2D Lorentzian volume is the arbitrary 2-parameter function
   $$V(v_s, X_0) = \int_{X_0}^{R} \bigl(T_+(X) - T_-(X)\bigr)\,dX = (R - X_0)\,\Delta u + v_s\,(R - X_0)^2,$$
   which ranges over $(0, \infty)$ as $(v_s, X_0)$ vary. (For $v_s < 0$, the two spacelike rays even intersect at $X_* = R - \frac{\Delta u}{2|v_s|}$ without any timelike segment at all, enclosing a triangle of arbitrary area $\frac{(\Delta u)^2}{4|v_s|} \in (\frac{(\Delta u)^2}{4}, \infty)$.) Thus even a finite radial cutoff $r = R$ does not fix the bulk curves or volume without an additional boundary/anchoring condition. $\square$

---

## 3. Theorem 2: Exact Flat-Space Timelike Subregion Volume from the 3D Pseudoentropy Curves ($\Delta\phi = \delta > 0$) and Its Exact $\delta \to 0^+$ Collapse

We now take up the direct starting point suggested by PC-5383: the 3D flat-space pseudoentropy curves of [arXiv:2511.04398, arXiv:2610.17165, arXiv:2610.17239]. Regulate the same-generator segment by giving the boundary endpoints a small angular separation $\Delta\phi = \delta \in (0, 2\pi)$:
$$p_- = \left(-\frac{\Delta u}{2}, -\frac{\delta}{2}\right), \qquad p_+ = \left(+\frac{\Delta u}{2}, +\frac{\delta}{2}\right).$$

### 3.1 Exact Flat-Space Limit of Alishahiha's 2D Bulk Surface and Double-Wedge Domain

In Global Bondi $\mathrm{AdS}_3$,
$$ds^2 = -\left(1 + \frac{r^2}{\ell^2}\right)du^2 - 2\,du\,dr + r^2\,d\phi^2,$$
the Poincaré coordinates $(t_P, x_P, z_P)$ of [arXiv:2511.04398] are given by
$$z_P = \frac{2\ell^2}{\Delta}, \qquad t_P = \frac{2\ell\left(r\sin\frac{u}{\ell} - \ell\cos\frac{u}{\ell}\right)}{\Delta}, \qquad x_P = \frac{2\ell r\sin\phi}{\Delta}, \qquad \Delta = \ell\sin\frac{u}{\ell} + r\cos\frac{u}{\ell} + r\cos\phi.$$
The AdS$_3$ parent of the flat-space pseudoentropy curves is the boosted timelike boundary interval $-\frac{l_x}{2} < t_P < \frac{l_x}{2}$, $-\frac{l_t}{2} < x_P < \frac{l_t}{2}$ ($l_x > l_t$), with
$$l_x = \frac{4\ell\sin\frac{\delta}{2}}{\cos\frac{\delta}{2} + \cos\frac{\Delta u}{2\ell}}, \qquad l_t = \frac{4\ell\sin\frac{\Delta u}{2\ell}}{\cos\frac{\delta}{2} + \cos\frac{\Delta u}{2\ell}}, \qquad A := \frac{\sqrt{l_x^2 - l_t^2}}{2}.$$
In the rest frame $(t, x, z_P)$ obtained by boosting $(t_P, x_P)$ with rapidity $\tanh\eta = l_t/l_x$, the timelike interval is $-A < t < A$, $x = 0$. By Alishahiha's prescription [arXiv:2510.25700], the 2D bulk hypersurface $\Sigma_{\mathrm{AdS}_3}$ is the totally geodesic $\mathrm{AdS}_2$ slice $x = 0$, equivalently
$$l_x x_P - l_t t_P = 0,$$
and the enclosed bulk domain is bounded by the spacelike extremal curve $t^2 - z_P^2 = A^2$ and the timelike extremal curve $z_P^2 - t^2 = A^2$, i.e.
$$-A^2 \le t_P^2 - x_P^2 - z_P^2 \le +A^2.$$

**Proposition 2.1 (Exact Flat-Space Limit of $\Sigma_{\mathrm{AdS}_3}$ and the Alishahiha Domain).**
1. *In Global Bondi $\mathrm{AdS}_3$, $\Sigma_{\mathrm{AdS}_3}$ has the exact equation*
   $$r\sin\phi\sin\frac{\delta}{2} + \left(\ell\cos\frac{u}{\ell} - r\sin\frac{u}{\ell}\right)\sin\frac{\Delta u}{2\ell} = 0.$$
   *In the flat-space limit $\ell \to \infty$ (at fixed $\Delta u > 0$, $\delta \in (0, 2\pi)$), $\Sigma_{\mathrm{AdS}_3}$ converges smoothly to the totally geodesic flat 1+1D timelike plane*
   $$\Pi(\Delta u, \delta) : \qquad Y = r\sin\phi = Y_* := -\frac{\Delta u}{2\sin(\delta/2)}, \qquad ds^2|_{\Pi} = -dT^2 + dX^2 = -dU\,dV.$$
2. *In the flat-space limit $\ell \to \infty$, $\Delta \to T + X = V$, and the Alishahiha bulk invariants satisfy*
   $$\lim_{\ell\to\infty}\frac{t_P^2 - x_P^2 - z_P^2}{\ell^2} = -4\,\frac{T - X}{T + X} = -4\,\frac{U}{V}, \qquad \lim_{\ell\to\infty}\frac{A^2}{\ell^2} = 4\tan^2\!\left(\frac{\delta}{4}\right).$$
   *Hence the Alishahiha domain $|t_P^2 - x_P^2 - z_P^2| \le A^2$ converges identically to the flat double wedge*
   $$\mathcal{W}(\Delta u, \delta) = \left\{ (U, V) \in \Pi(\Delta u, \delta) : |U| \le \tan^2\!\left(\frac{\delta}{4}\right)|V| \right\},$$
   *whose two boundary lines are precisely the orthogonal flat-space spacelike and timelike pseudoentropy curves of [arXiv:2511.04398, arXiv:2610.17165]:*
   $$\gamma_{st}: \; U = -\tan^2\!\left(\frac{\delta}{4}\right)V \;\Longleftrightarrow\; T = X\cos\frac{\delta}{2}, \qquad \gamma_{tt}: \; U = +\tan^2\!\left(\frac{\delta}{4}\right)V \;\Longleftrightarrow\; X = T\cos\frac{\delta}{2},$$
   *meeting orthogonally at the single point $(T, X, Y) = (0, 0, Y_*)$ (radial minimum $r_{\min}^f = |Y_*| = \frac{\Delta u}{2}\csc\frac{\delta}{2}$).*

*Proof.* Substituting $x_P, t_P, l_x, l_t$ into $l_x x_P - l_t t_P = 0$ and cancelling the nonzero factor $8\ell^2 / [\Delta(\cos\frac{\delta}{2} + \cos\frac{\Delta u}{2\ell})]$ yields the exact surface equation immediately; taking $\ell \to \infty$ gives $r\sin\phi\sin(\delta/2) + \Delta u/2 = 0$, i.e. $Y = Y_*$. Writing $r = \sqrt{X^2 + Y^2}$ and $u = T - r$, one expands $\Delta = (u+r) + X + O(\ell^{-2}) = T + X + O(\ell^{-2})$, $t_P - z_P = -4\ell^2/(T+X) + O(1)$, and $t_P + z_P = (T^2 - X^2 - Y^2)/(T+X) + O(\ell^{-2})$, whence
$$\frac{t_P^2 - x_P^2 - z_P^2}{\ell^2} = \frac{(t_P - z_P)(t_P + z_P) - x_P^2}{\ell^2} \xrightarrow{\ell\to\infty} \frac{-4(T^2 - X^2 - Y^2) - 4Y^2}{(T+X)^2} = -4\,\frac{T - X}{T + X}.$$
Meanwhile, $\frac{A^2}{\ell^2} \to \frac{4\sin^2(\delta/2)}{(1 + \cos(\delta/2))^2} = 4\tan^2(\delta/4)$. Using $\tan^2(\delta/4) = \frac{1-\cos(\delta/2)}{1+\cos(\delta/2)}$, the inequalities $|U/V| \le \tan^2(\delta/4)$ immediately rewrite as $T = X\cos(\delta/2)$ ($\gamma_{st}$) and $X = T\cos(\delta/2)$ ($\gamma_{tt}$), whose tangent vectors $v_{st} = (\cos\frac{\delta}{2}, 1, 0)$ and $v_{tt} = (1, \cos\frac{\delta}{2}, 0)$ satisfy $\eta(v_{st}, v_{tt}) = 0$. (Verified symbolically in Suite 4 of `verify_all.py`.) $\square$

### 3.2 Exact Flat-Space Regulated Bulk Volumes: Four-Way Equivalence ($\delta > 0$)

Because $\mathcal{W}(\Delta u, \delta)$ is an unbounded sector in $\Pi(\Delta u, \delta)$, its total 2D area diverges unless cut off — just as the full AdS$_3$ curve lengths diverge in the flat limit. In [arXiv:2511.04398, arXiv:2610.17165, arXiv:2610.17239], the finite flat-space pseudoentropy is extracted by restricting the extremal curves to the segment from the junction $r = r_{\min}$ ($\Delta = 0$, $z_P = \infty$) out to the null-ray intersection point $r = r_I$ ($\Delta = \Delta_I$, $z_P = z_I = 2\ell^2/\Delta_I$). Remarkably, **the exact same cutoff yields a finite, real, positive flat-space timelike subregion bulk volume across all four independent derivations:**

**Proposition 2.2 (Four-Way Equivalence of Regulated Flat-Space Bulk Volume at $\delta > 0$).**

1. **Exact $\mathrm{AdS}_3$ tail volume and $\ell \to \infty$ limit ($\Delta_I$ cutoff):**
   In the Poincaré rest frame $(t, x=0, z)$ of $\mathrm{AdS}_3$, the cutoff $z_I = 2\ell^2/\Delta_I$ satisfies $z_I / A = O(\ell) \to \infty$, so $z_I > A$ for all sufficiently large $\ell$. For any $z_c > A$, the exact Alishahiha 2D bulk volume on $z \ge z_c$ (where both spacelike and timelike branches exist) is
   $$V_{\mathrm{AdS}_3}(z \ge z_c) = 2\ell^2\int_{z_c}^\infty \frac{\sqrt{z^2 + A^2} - \sqrt{z^2 - A^2}}{z^2}\,dz = 2\ell^2\,F(w), \qquad w := \frac{A}{z_c} \in (0, 1),$$
   where
   $$F(w) := \sqrt{1 + w^2} - \sqrt{1 - w^2} + \ln\!\left(\frac{1 + \sqrt{1 - w^2}}{1 + \sqrt{1 + w^2}}\right) = \frac{w^2}{2} + \frac{w^6}{48} + O(w^{10}).$$
   (Notably, the $O(w^4)$ term cancels identically.) At the intersection cutoff $z_c = z_I$ of [arXiv:2511.04398],
   $$w_I = \frac{A\Delta_I}{2\ell^2} = \frac{\sin\frac{\Delta u}{2\ell}\cos\frac{\delta}{2}}{\sqrt{\cos^2\frac{\Delta u}{2\ell} - \cos^2\frac{\delta}{2}}} = \frac{\Delta u}{2\ell}\cot\!\left(\frac{\delta}{2}\right) + O(\ell^{-3}),$$
   and hence
   $$V_{\Delta_I}^{\mathrm{cyl}}(\Delta u, \delta) := \lim_{\ell\to\infty} V_{\mathrm{AdS}_3}(z \ge z_I) = \lim_{\ell\to\infty} \ell^2 w_I^2 = \frac{(\Delta u)^2}{4}\cot^2\!\left(\frac{\delta}{2}\right).$$

2. **Exact $\mathrm{dS}_3$ Global-BMS flat-space limit ($\ell \to i\ell$):**
   Applying the analytic continuation $\ell \to i\ell$ of [arXiv:2511.04398, Sec. 4] sends $w_I \to i w_I^{\mathrm{dS}}$ with $w_I^{\mathrm{dS}} = \frac{\sinh(\Delta u/(2\ell))\cos(\delta/2)}{\sqrt{\sinh^2(\Delta u/(2\ell)) + \sin^2(\delta/2)}} = \frac{\Delta u}{2\ell}\cot\frac{\delta}{2} + O(\ell^{-3})$, giving
   $$\lim_{\ell\to\infty} V_{\mathrm{dS}_3}(r_{\min} \le r \le r_I) = \lim_{\ell\to\infty}\bigl(-2\ell^2 F(i w_I^{\mathrm{dS}})\bigr) = \lim_{\ell\to\infty}\ell^2(w_I^{\mathrm{dS}})^2 = \frac{(\Delta u)^2}{4}\cot^2\!\left(\frac{\delta}{2}\right).$$

3. **Direct flat-space wedge integration ($|V| \le \Delta_I^f$ vs. $r \le r_I^f$):**
   On $\Pi(\Delta u, \delta)$ with $ds^2 = -dU\,dV$ ($\sqrt{-\det g_{\mathrm{ind}}} = \frac{1}{2}$):
   - Cutting off $\mathcal{W}(\Delta u, \delta)$ at $|V| \le \Delta_I^f = \lim_{\ell\to\infty}\Delta_I = \frac{\Delta u\cos(\delta/2)}{4\sin^2(\delta/4)}$ gives
     $$V_{\Delta_I}^{\mathrm{cyl}}(\Delta u, \delta) = 2\cdot\frac{1}{2}\int_0^{\Delta_I^f} 2\tan^2\!\left(\frac{\delta}{4}\right)V\,dV = \tan^2\!\left(\frac{\delta}{4}\right)(\Delta_I^f)^2 = \frac{(\Delta u)^2}{4}\cot^2\!\left(\frac{\delta}{2}\right),$$
     matching both the $\mathrm{AdS}_3$ and $\mathrm{dS}_3$ flat limits identically!
   - Cutting off $\mathcal{W}(\Delta u, \delta)$ instead at the flat radial intersection cutoff $r \le r_I^f = \frac{\Delta u}{2}\csc^2(\delta/2)$ of [arXiv:2610.17165] (equivalently $|X| \le X_I = \sqrt{(r_I^f)^2 - Y_*^2} = \frac{\Delta u\cos(\delta/2)}{2\sin^2(\delta/2)}$, where the null rays from $p_\pm$ meet $\gamma_{st}$ and the null rays from $(0, \pm\delta/2)$ meet $\gamma_{tt}$ at the **exact same** $|X| = X_I$!) gives
     $$V_{r_I}^{\mathrm{cyl}}(\Delta u, \delta) = 2\int_0^{X_I}\left(X\sec\frac{\delta}{2} - X\cos\frac{\delta}{2}\right)dX = \frac{(\Delta u)^2\cos(\delta/2)}{4\sin^2(\delta/2)} = \frac{1}{4}\,L_{st}^f\,|L_{tt}^f|,$$
     where $L_{st}^f = \Delta u\cot(\delta/2)$ and $L_{tt}^f = i\,\Delta u\csc(\delta/2)$ are the exact real and imaginary pseudoentropy lengths of [arXiv:2610.17165].

4. **Planar Bondi and Rindler Flat-Space Cosmology (FSC) equivalence ([arXiv:2610.17239]):**
   In the planar Bondi patch $ds^2 = -2\,du\,dr + r^2\,d\phi^2 = -2\,dU_M\,dV_M + dX_M^2$, the AdS$_3$ surface converges to the flat plane $X_M = r\phi = -\Delta u/\delta$ (with $\sqrt{-\det g_{U_M, V_M}} = 1$), the pseudoentropy curves [arXiv:2610.17239, Eqs. (14)–(15)] become the straight rays $U_M = \mp\frac{\delta^2}{8}V_M$, and integrating over $0 \le V_M = r \le r_I^f = 2\Delta u/\delta^2$ (both branches) matches the planar $\mathrm{AdS}_3$ limit:
   $$V^{\mathrm{plane}}(\Delta u, \delta) = 2\int_0^{2\Delta u/\delta^2} \frac{\delta^2}{4}r\,dr = \frac{(\Delta u)^2}{\delta^2} = \lim_{\ell\to\infty} V_{\mathrm{AdS}_3}^{\mathrm{plane}}(z \ge z_I).$$
   Moreover, under the flat-space Rindler transformation [arXiv:2610.17239, Sec. 3.2] to a Flat-Space Cosmology (FSC) with metric $ds^2 = \tilde M\,d\tilde u^2 - 2\,d\tilde u\,d\tilde r + \tilde J\,d\tilde u\,d\tilde\phi + \tilde r^2\,d\tilde\phi^2$ and cosmological horizon $\tilde r_c = |\tilde J|/(2\sqrt{\tilde M})$, the plane $X_M = -\Delta u/\delta$ maps **identically** to the timelike FSC hypersurface
   $$\Sigma_{\mathrm{FSC}} : \qquad \tilde\phi(\tilde r) = \frac{1}{2\sqrt{\tilde M}}\ln\!\left(\frac{2\sqrt{\tilde M}\tilde r + \tilde J}{2\sqrt{\tilde M}\tilde r - \tilde J}\right), \qquad \tilde r > \tilde r_c,$$
   with induced metric determinant $\det g_{\mathrm{ind}} = -\frac{4\tilde M\tilde r^2}{4\tilde M\tilde r^2 - \tilde J^2}$, hence $\sqrt{-\det g_{\mathrm{ind}}} = \frac{2\sqrt{\tilde M}\tilde r}{\sqrt{4\tilde M\tilde r^2 - \tilde J^2}}$. Setting $S := \sqrt{4\tilde M\tilde r^2 - \tilde J^2}$ and $W := 2\tilde M\tilde u - 2\tilde r + \tilde J\tilde\phi$, we have $V_M = (S - \sqrt{\tilde M}W)/(\delta\tilde M)$ and $U_M = \delta(S + \sqrt{\tilde M}W)/(8\tilde M)$ on $\Sigma_{\mathrm{FSC}}$, so:
   - $\gamma_{st}$ is precisely the **cosmological horizon** $S = 0$ ($\tilde r = \tilde r_c$),
   - $\gamma_{tt}$ is precisely the **timelike extremal curve** $W = 0$ ([arXiv:2610.17239, Eq. (51)]),
   - the intersection cutoff $r \le r_I^f$ is $S - \sqrt{\tilde M}W \le 2\tilde M\Delta u/\delta$ (hence $\tilde r_c \le \tilde r \le \tilde r_I^f = \sqrt{\tilde M(\Delta u/\delta)^2 + \tilde J^2/(4\tilde M)}$).
   Direct integration over $\Sigma_{\mathrm{FSC}}$ yields
   $$V_{\mathrm{FSC}}(\Delta u, \delta) = 2\int_{\tilde r_c}^{\tilde r_I^f} \frac{2\sqrt{\tilde M}\,\tilde r}{\sqrt{4\tilde M\tilde r^2 - \tilde J^2}}\,\frac{2\tilde M(\Delta u/\delta) - \sqrt{4\tilde M\tilde r^2 - \tilde J^2}}{2\tilde M^{3/2}}\,d\tilde r = \frac{(\Delta u)^2}{\delta^2},$$
   completely independent of the auxiliary FSC parameters $(\tilde M, \tilde J)$. (Verified symbolically and to 50 digits in Suites 5 and 6 of `verify_all.py`.) $\square$

### 3.3 Exact Same-Generator Limit $\delta \to 0^+$: Modular-Flow Collapse and Quadratic Divergence

**Theorem 2 (Exact Collapse and Divergence of the Pseudoentropy Prescription as $\delta \to 0^+$).**
*Taking the same-generator limit $\delta \to 0^+$ at fixed $\Delta u > 0$ in Proposition 2.2 produces a complete geometric and dynamical degeneration:*
1. *The supporting plane and radial scales run off to infinity:*
   $$|Y_*| = r_{\min}^f = \frac{\Delta u}{2}\csc\frac{\delta}{2} = \frac{\Delta u}{\delta} + O(\delta) \longrightarrow \infty, \qquad r_I^f = \frac{\Delta u}{2}\csc^2\frac{\delta}{2} = \frac{2\Delta u}{\delta^2} + O(1) \longrightarrow \infty.$$
2. *The double wedge $\mathcal{W}(\Delta u, \delta)$ collapses to zero opening angle:* $\tan^2(\delta/4) = \delta^2/16 + O(\delta^4) \to 0$, so both $\gamma_{st}$ ($T = X\cos\frac{\delta}{2}$) and $\gamma_{tt}$ ($X = T\cos\frac{\delta}{2}$) pinch onto the same null line $T = X$ at $Y \to -\infty$.
3. *Both bulk modular flows diverge as $O(\delta^{-2})$ and degenerate to the exact same fixed-point-free null translation:* Using the explicit bulk modular flows $\zeta_{st}^B, \zeta_{tt}^B$ of [arXiv:2610.17165, Eqs. (21), (23)] (cylinder) and [arXiv:2610.17239, Eqs. (12)–(13)] (plane),
   $$\lim_{\delta\to 0}\left(\frac{\delta}{2}\right)^2\zeta_{st}^B = \lim_{\delta\to 0}\left(\frac{\delta}{2}\right)^2\zeta_{tt}^B = \pi\Delta u\,(\partial_T + \partial_X) = 2\pi\Delta u\,P_V \qquad (\text{global cylinder}),$$
   $$\lim_{\delta\to 0}\delta^2\zeta_{st}^B = \lim_{\delta\to 0}\delta^2\zeta_{tt}^B = 4\pi\Delta u\,\partial_{V_M} \qquad (\text{planar Bondi}).$$
   Because a nonzero constant translation in $\mathbb{R}^{1,2}$ has **no fixed points anywhere in spacetime**, the modular-flow fixed-point construction of both spacelike and timelike extremal curves ceases to exist at $\delta = 0$.
4. *All regulated 2D bulk volumes diverge quadratically in both $\Delta u$ and $1/\delta$, with a universal leading pole and a scheme-dependent finite part:*
   $$V_{\Delta_I}^{\mathrm{cyl}}(\Delta u, \delta) = \frac{(\Delta u)^2}{\delta^2} - \frac{(\Delta u)^2}{6} + O(\delta^2), \qquad V_{r_I}^{\mathrm{cyl}}(\Delta u, \delta) = \frac{(\Delta u)^2}{\delta^2} - \frac{(\Delta u)^2}{24} + O(\delta^2), \qquad V^{\mathrm{plane}}(\Delta u, \delta) = \frac{(\Delta u)^2}{\delta^2}.$$
   In particular, even after subtracting the universal $(\Delta u)^2/\delta^2$ pole, the remaining $O(\delta^0)$ term is neither positive nor prescription-independent ($-\frac{1}{6}(\Delta u)^2$ vs. $-\frac{1}{24}(\Delta u)^2$ vs. $0$). Finally, for the AdS$_3$ dimensionless complexity $\mathcal{C}_T = V_{\mathrm{AdS}_3}/(G\ell)$, holding $\delta > 0$ fixed sends $\mathcal{C}_T \sim \frac{(\Delta u)^2\cot^2(\delta/2)}{4G\ell} \to 0$ as $\ell \to \infty$. $\square$

*(All four statements are verified symbolically in Suite 7 of `verify_all.py`.)*

---

## 4. Theorem 3: Direct Fixed-$\phi$ Global Bondi $\mathrm{AdS}_3 \to \mathrm{Flat}_3$ Limit and Complete 5-Regime Phase Diagram

Instead of regulating with $\Delta\phi = \delta > 0$, one may keep $\Delta\phi = 0$ strictly in Global Bondi $\mathrm{AdS}_3$ before taking $\ell \to \infty$.

### 4.1 Exact Extremal Curves and Exact Closed-Form Volume at Finite $\ell$ and Radial Cutoff $r = R$

In Global Bondi $\mathrm{AdS}_3$, $ds^2 = -(1 + r^2/\ell^2)du^2 - 2\,du\,dr + r^2\,d\phi^2$, introduce shifted global static time
$$\tilde\tau := u + \ell\arctan\!\left(\frac{r}{\ell}\right) - \frac{\pi\ell}{2} = \tau - \frac{\pi\ell}{2},$$
so that at the conformal boundary $r \to \infty$, $\tilde\tau = u$, and the metric becomes $ds^2 = -(1+r^2/\ell^2)d\tilde\tau^2 + (1+r^2/\ell^2)^{-1}dr^2 + r^2 d\phi^2$. The boundary timelike interval is $-\frac{\Delta u}{2} < \tilde\tau < \frac{\Delta u}{2}$ at fixed $\phi = \phi_0 = 0$ (with $a := \frac{\Delta u}{2\ell} \in (0, \frac{\pi}{2})$).

By $\phi$-reflection symmetry, the extremal curves and Alishahiha 2D bulk surface lie in the totally geodesic $\mathrm{AdS}_2$ slice $\phi = 0$. On $\phi = 0$, the exact induced 2D volume element is identically unity for every $\ell$:
$$\det g_{u,r} = \det\begin{pmatrix} -(1 + r^2/\ell^2) & -1 \\ -1 & 0 \end{pmatrix} = -1 \quad\Longrightarrow\quad \sqrt{-\det g_{\mathrm{ind}}}\,du\,dr = du\,dr = d\tilde\tau\,dr.$$
Mapping the Poincaré $\mathrm{AdS}_2$ extremal curves $t_P^2 - z_P^2 = \pm\tan^2(a/2)$ via $t_P = \frac{\sin(\tilde\tau/\ell)}{\cos(\tilde\tau/\ell)+\sin\rho}$, $z_P = \frac{\cos\rho}{\cos(\tilde\tau/\ell)+\sin\rho}$ ($\tan\rho = r/\ell$) yields the exact Global $\mathrm{AdS}_3$ curves:
- **Spacelike branches ($r \ge 0$):**
  $$\cos\!\left(\frac{\tilde\tau}{\ell}\right) = \cos a\,\frac{r}{\sqrt{r^2 + \ell^2}} \quad\Longleftrightarrow\quad |\tilde\tau| = \tau_s(r) := \ell\arccos\!\left(\frac{r\cos a}{\sqrt{r^2 + \ell^2}}\right),$$
  running from $\tilde\tau = \pm\frac{\Delta u}{2}$ at $r = \infty$ to $\tilde\tau = \pm\frac{\pi\ell}{2}$ at $r = 0$.
- **Timelike branch ($0 \le r \le r_t$):**
  $$\cos\!\left(\frac{\tilde\tau}{\ell}\right)\cos a = \frac{r}{\sqrt{r^2 + \ell^2}} \quad\Longleftrightarrow\quad |\tilde\tau| = \tau_t(r) := \ell\arccos\!\left(\frac{r}{\cos a\sqrt{r^2 + \ell^2}}\right),$$
  which joins the two spacelike branches at $(r = 0, \tilde\tau = \pm\frac{\pi\ell}{2})$ and attains its maximum radial turning point at $\tilde\tau = 0$:
  $$r_t = \ell\cot\!\left(\frac{\Delta u}{2\ell}\right) = \frac{2\ell^2}{\Delta u} - \frac{\Delta u}{6} + O(\ell^{-2}).$$

Setting $x := r/\ell$, $X := R/\ell$, $c := \cos a$, $s := \sin a$, direct differentiation verifies the exact elementary antiderivatives (Suite 8 of `verify_all.py`):
$$F_s(x) := x\arccos\!\left(\frac{cx}{\sqrt{1+x^2}}\right) + \frac{1}{2}\ln\!\left(\frac{\sqrt{1+s^2x^2}-c}{\sqrt{1+s^2x^2}+c}\right), \qquad F_s'(x) = \frac{\tau_s(\ell x)}{\ell},$$
$$F_t(x) := x\arccos\!\left(\frac{x}{c\sqrt{1+x^2}}\right) - \frac{1}{2}\ln\!\left(\frac{1+\sqrt{c^2-s^2x^2}}{1-\sqrt{c^2-s^2x^2}}\right), \qquad F_t'(x) = \frac{\tau_t(\ell x)}{\ell}.$$
Notice that at $x = 0$, the constant terms $-\frac{1}{2}\ln\frac{1-c}{1+c}$ in $F_s(0)$ and $+\frac{1}{2}\ln\frac{1+c}{1-c}$ in $F_t(0)$ cancel identically! Evaluating $V_{\mathrm{AdS}_3}(R, \Delta u, \ell) = 2\ell^2\left(\int_0^X \frac{\tau_s}{\ell}\,dx - \int_0^{\min(X, \cot a)} \frac{\tau_t}{\ell}\,dx\right)$ gives the **exact closed-form 2D bulk volume** in both regimes (verified to $< 10^{-48}$ against 50-digit quadrature in Suite 8):

- **Regime I ($R \ge r_t = \ell\cot a$, UV-boundary regime containing the turning point $r_t$):**
  $$V_{\mathrm{AdS}_3}^{(\mathrm{I})}(R, \Delta u, \ell) = 2\ell R\arccos\!\left(\frac{R\cos a}{\sqrt{R^2 + \ell^2}}\right) + \ell^2\ln\!\left(\frac{\sqrt{1 + \frac{R^2}{\ell^2}\sin^2 a} - \cos a}{\sqrt{1 + \frac{R^2}{\ell^2}\sin^2 a} + \cos a}\right).$$
- **Regime II ($0 < R \le r_t = \ell\cot a$, interior regime inside the turning point $r_t$):**
  $$V_{\mathrm{AdS}_3}^{(\mathrm{II})}(R, \Delta u, \ell) = 2\ell R\left[\arccos\!\left(\frac{R\cos a}{\sqrt{R^2+\ell^2}}\right) - \arccos\!\left(\frac{R}{\cos a\sqrt{R^2+\ell^2}}\right)\right]$$
  $$\qquad\qquad\qquad\quad + \ell^2\ln\!\left(\frac{\sqrt{1+\frac{R^2}{\ell^2}\sin^2 a} - \cos a}{\sqrt{1+\frac{R^2}{\ell^2}\sin^2 a} + \cos a}\right) + \ell^2\ln\!\left(\frac{1 + \sqrt{\cos^2 a - \frac{R^2}{\ell^2}\sin^2 a}}{1 - \sqrt{\cos^2 a - \frac{R^2}{\ell^2}\sin^2 a}}\right).$$

The two branches join continuously at $R = r_t$ (where $v_X = \sqrt{\cos^2 a - X^2\sin^2 a} = 0$ and $\arccos(1) = 0$).

### 4.2 Complete Five-Regime Phase Diagram as $\ell \to \infty$

**Theorem 3 (Complete $\ell \to \infty$ Scaling Classification at Fixed $\Delta\phi = 0, \Delta u > 0$).**
*Because the timelike turning point $r_t \sim 2\ell^2/\Delta u$ diverges quadratically with $\ell$, the flat-space limit $\ell \to \infty$ of $V_{\mathrm{AdS}_3}(R, \Delta u, \ell)$ depends critically on how the radial cutoff $R(\ell)$ scales with $\ell$:*

| Cutoff scaling $R(\ell)$ as $\ell \to \infty$ | Regime ($R$ vs. $r_t$) | Exact asymptotic bulk volume $V_{\mathrm{AdS}_3}(R, \Delta u, \ell)$ | $\Delta u$-dependence | $\mathcal{C}_T = V_{\mathrm{AdS}_3}/(G\ell)$ |
|---|---|---|---|---|
| **1. Fixed Bondi radius $R = \mathrm{const}$** | II ($R \ll r_t$) | $\displaystyle \frac{R^2(\Delta u)^2}{4\ell^2} + \frac{R^2(\Delta u)^4}{96\ell^4} + O(\ell^{-6}) \to 0$ | **Vanishes ($0$)** | $O(\ell^{-3}) \to 0$ |
| **2. Fixed conformal angle $R = \kappa\ell$** ($\kappa > 0$) | II ($R \ll r_t$) | $\displaystyle \frac{\kappa^2(\Delta u)^2}{4} + \frac{\kappa^2(\Delta u)^4}{96\ell^2} + O(\ell^{-4})$ | **Finite, quadratic $\frac{\kappa^2}{4}(\Delta u)^2$** (depends arbitrarily on $\kappa$) | $O(\ell^{-1}) \to 0$ |
| **3. Intermediate $R = \ell^\alpha$** ($1 < \alpha < 2$) | II ($R \ll r_t$) | $\displaystyle \frac{(\Delta u)^2}{4}\ell^{2(\alpha - 1)} \to +\infty$ | **Diverges ($\propto (\Delta u)^2$)** | $\to 0$ ($\alpha<\frac{3}{2}$), finite ($\alpha=\frac{3}{2}$), $\to\infty$ ($\alpha>\frac{3}{2}$) |
| **4. Critical scaling $R = \lambda\ell^2/\Delta u$** ($\lambda > 0$) | II ($\lambda < 2$), I ($\lambda \ge 2$) | $\displaystyle \ell^2 f(\lambda) \to +\infty$ | **Diverges ($\Delta u$-independent)** | $O(\ell) \to +\infty$ |
| **5. UV-first / Poincaré $R = \ell^2/\epsilon$** | I ($R \gg r_t$) | $\displaystyle R\,\Delta u - \frac{2\ell^4}{R\,\Delta u} + \dots = \frac{\ell^2\Delta u}{\epsilon} + O(\ell^0) \to +\infty$ | **Diverges ($\propto R\,\Delta u$, linear in $\Delta u$)** | $\displaystyle \frac{\ell\,\Delta u}{G\epsilon} \to +\infty$ |

Here the critical scaling function $f(\lambda)$ in Regime 4 (with $q := \lambda/2$) is
$$f(\lambda) = \begin{cases}
2\left[\sqrt{1+q^2} - \sqrt{1-q^2} + \ln\dfrac{1+\sqrt{1-q^2}}{1+\sqrt{1+q^2}}\right] = 2F(q), & 0 < \lambda < 2, \\[10pt]
2\left[\sqrt{1+q^2} + \dfrac{1}{2}\ln\dfrac{\sqrt{1+q^2}-1}{\sqrt{1+q^2}+1}\right], & \lambda \ge 2.
\end{cases}$$

*Geometric mechanism of Regimes 1 and 2:* Expressing the past ($\tilde\tau < 0$) and future ($\tilde\tau > 0$) branches of the Global $\mathrm{AdS}_3$ curves in Bondi retarded time $u = \tilde\tau + \frac{\pi\ell}{2} - \ell\arctan(r/\ell)$ and expanding as $\ell \to \infty$ at fixed $r$ gives (Suite 9 of `verify_all.py`):
$$u_s^-(r) = -\frac{(\Delta u)^2 r}{8\ell^2} + O(\ell^{-4}), \qquad u_t^-(r) = +\frac{(\Delta u)^2 r}{8\ell^2} + O(\ell^{-4}), \qquad u_t^-(r) - u_s^-(r) = \frac{(\Delta u)^2 r}{4\ell^2} + \frac{(\Delta u)^4 r}{96\ell^4} + O(\ell^{-6}),$$
$$u_s^+(r) = \pi\ell - 2r + \frac{(\Delta u)^2 r}{8\ell^2} + \dots, \qquad u_t^+(r) = \pi\ell - 2r - \frac{(\Delta u)^2 r}{8\ell^2} + \dots, \qquad u_s^+(r) - u_t^+(r) = \frac{(\Delta u)^2 r}{4\ell^2} + \frac{(\Delta u)^4 r}{96\ell^4} + O(\ell^{-6}).$$
Thus at any fixed Bondi cutoff $R$, **both past branches pinch onto the same outgoing null ray $u = 0$**, while **both future branches escape to $u \sim \pi\ell - 2r \to +\infty$**, causing the enclosed volume $2\int_0^R \frac{(\Delta u)^2 r}{4\ell^2}\,dr = \frac{R^2(\Delta u)^2}{4\ell^2}$ to collapse to zero! Even in Regime 2 ($R = \kappa\ell$), the finite limit $\frac{1}{4}\kappa^2(\Delta u)^2$ arises from an asymptotically divergent radius $R \propto \ell \to \infty$ (with the future branches completely outside any finite Minkowski chart) and depends arbitrarily on $\kappa$, while $\mathcal{C}_T = V/(G\ell) \to 0$. In Regime 5 ($R \to \infty$ before $\ell \to \infty$), one recovers Alishahiha's exact UV term $V = R\,\Delta u = \ell^2\Delta u/\epsilon$, which diverges linearly in $R$ (and quadratically in $\ell$ at fixed $\epsilon$) with zero finite $O(R^0)$ part. $\square$

---

## 5. Theorem 4: Finite-Radius Bondi Cylinder with Antipodal/Orthogonal Anchoring and Comparison with Stretched-Horizon $\mathrm{dS}_3$

### 5.1 Antipodal/Orthogonal Prescription on a Flat Bondi Cylinder $r = R$

To break both the $H_{\mathrm{trans}}$ translation obstruction (Theorem 1(b)) and the 2-parameter slope/cutoff degeneracy (Theorem 1(d)) directly in flat 2+1D Minkowski spacetime without introducing $\Delta\phi \neq 0$, one must supply **three** pieces of extra bulk anchoring data beyond $(p_1, p_2)$ and the Bondi frame:
1. a fixed **bulk origin worldline** $\gamma_0 = \{r = 0\}$ (fixing the full Bondi chart $(u, r, \phi)$ and breaking $P_V, P_Y$),
2. a **finite-radius timelike cutoff cylinder** $\mathcal{B}_R = \{r = R\}$ anchored at $p_\pm(R) = (\pm\frac{\Delta u}{2}, R, 0)$, and
3. the **antipodal reflection symmetry** $X \mapsto -X$ across $r = 0$ (equivalently, requiring the spacelike geodesics from $p_\pm(R)$ to meet $\mathcal{B}_R$ orthogonally, directly mirroring the antipodal stretched-horizon construction of [arXiv:2607.29662] in $\mathrm{dS}_3$).

Under these three conditions, $(v_s, X_0)$ in Theorem 1(d) are uniquely fixed to $v_s = 0$ and $X_0 = 0$:
- The two spacelike extremal curves are the horizontal constant-$T$ segments $T = R \pm \frac{\Delta u}{2}$, $0 \le r \le R$, $\phi = 0$ (proper length $R$ each).
- The timelike extremal curve connecting their symmetry turning points at $r = 0$ is the origin worldline segment $r = 0$, $R - \frac{\Delta u}{2} \le T \le R + \frac{\Delta u}{2}$ (proper length $i\Delta u$).
- The enclosed 2D Lorentzian bulk volume on the $\phi = 0$ half-plane is
  $$V_{\mathrm{cyl}}(R, \Delta u) = R\,\Delta u,$$
  which is **strictly linear in $\Delta u$**, linearly divergent as $R \to \infty$, and has **identically zero $O(R^0)$ finite part**.

**Explicit check of non-intrinsicality:** Applying the Bondi-frame-preserving null translation $P_V : V \mapsto V + v_0$ (which leaves $p_-, p_+ \in \mathscr{I}^+$ and the Bondi frame strictly unchanged) translates the bulk origin radially by $\Delta X = -v_0/2$ relative to the cutoff radius $R$, shifting
$$V_{\mathrm{cyl}}(R, \Delta u) \longmapsto \left(R + \frac{v_0}{2}\right)\Delta u = V_{\mathrm{cyl}}(R, \Delta u) + \frac{v_0}{2}\,\Delta u.$$
Thus even after subtracting $R\,\Delta u$, any putative finite term is pure gauge with respect to the $\mathscr{I}^+$-preserving symmetry $P_V$. (Verified in Suite 3 of `verify_all.py`.)

### 5.2 Comparison with the Flat-Space Limit of Stretched-Horizon $\mathrm{dS}_3$ ([arXiv:2607.29662])

In pure $\mathrm{dS}_3$ of radius $L$ with stretched horizon at $r_{\mathrm{st}} = L(1 - \epsilon) = R$ ($\epsilon = 1 - R/L$) and physical boundary duration $\Delta u = 2 L T$, the exact timelike subregion volume of [arXiv:2607.29662, Eq. (45)] (multiplying $G_N C_s$ by $L^2$ to restore units of area) is
$$V_{\mathrm{dS}_3}(R, \Delta u, L) = L^2\left[2T\epsilon + 2\ln\!\left(\frac{2 - \epsilon - \epsilon e^{-2T}}{2\sqrt{(1-\epsilon)^2 - (2-\epsilon)\epsilon\sinh^2 T}}\right)\right],$$
with maximal physical time $T_{\max}^{\mathrm{phys}} = \frac{L}{2}\ln\frac{2-\epsilon}{\epsilon} = \frac{L}{2}\ln\frac{L+R}{L-R}$. Taking the flat-space limit $L \to \infty$ at fixed $R$ and $\Delta u$ gives (verified symbolically and to 50 digits in Suite 10 of `verify_all.py`):
1. The maximal duration converges to the flat light-crossing time of the cutoff sphere:
   $$T_{\max}^{\mathrm{phys}} = R + \frac{R^3}{3L^2} + O(L^{-4}) \xrightarrow{L\to\infty} R \qquad (\text{requiring } \Delta u < 2R).$$
2. For $\Delta u < 2R$, the $\mathrm{dS}_3$ bulk volume diverges quadratically with $L$:
   $$V_{\mathrm{dS}_3}(R, \Delta u, L) = L^2\ln\!\left(\frac{2R + \Delta u}{2R - \Delta u}\right) - R\,\Delta u - \frac{R\,(\Delta u)^3}{3\left(4R^2 - (\Delta u)^2\right)} + O(L^{-1}) \longrightarrow +\infty,$$
   because in static-patch $\mathrm{dS}_3$ the extremal curves extend beyond the cosmological horizon $r = L \to \infty$ into the inflating region II rather than remaining inside the flat ball $r \le R$.

---

## 6. Theorem 5: Synthesis — Sharp Dichotomy of Regulated $\Delta u$-Dependences

Combining Theorems 1–4 establishes a complete resolution of PC-005383:

1. **Obstruction (Intrinsic $\mathscr{I}^+$ data):** With only two points $p_1, p_2$ on the same null generator of $\mathscr{I}^+$ ($\Delta\phi = 0, \Delta u > 0$) in a fixed Bondi frame of 2+1D Minkowski spacetime, **no intrinsic holographic timelike subregion volume complexity exists**. Parallel null hyperplanes $\mathcal{N}(p_1) \cap \mathcal{N}(p_2) = \emptyset$, the Bondi-frame-preserving translation stabilizer $H_{\mathrm{trans}} = \mathrm{span}\{P_V, P_Y\}$ (whose orbits are null hyperplanes of zero 2D volume), the lack of a bulk length scale $L_*$, and zero-curvature geodesic degeneracy jointly obstruct any canonical bulk curves or finite non-degenerate 2D bulk volume.

2. **Non-uniqueness of regulated $\Delta u$-dependence (Dimensionless vs. Dimensionful Regulators):** Once $H_{\mathrm{trans}}$ is explicitly broken by additional anchoring/regulator data, the regulated bulk 2D volume $V$ in the Minkowski vacuum exhibits **two mutually incompatible power laws in $\Delta u$**, fixed completely by whether the regulator is dimensionless or dimensionful:
   - **Quadratic scaling $V \propto (\Delta u)^2$** (dimensionless regulator):
     - Angular regulator $\Delta\phi = \delta \to 0^+$ via 3D flat-space pseudoentropy curves, $\mathrm{AdS}_3$/$\mathrm{dS}_3$ $\Delta_I$-limits, planar Bondi, or Rindler-FSC:
       $$V(\Delta u, \delta) = \frac{(\Delta u)^2}{\delta^2} + c_{\mathrm{scheme}}\,(\Delta u)^2 + O(\delta^2), \qquad c_{\mathrm{scheme}} \in \left\{-\frac{1}{6},\, -\frac{1}{24},\, 0\right\}.$$
     - Fixed conformal-angle Global $\mathrm{AdS}_3$ flat limit ($R = \kappa\ell$, $\ell \to \infty$):
       $$V(\Delta u; \kappa) = \frac{\kappa^2}{4}\,(\Delta u)^2.$$
   - **Linear scaling $V \propto R\,\Delta u$** (dimensionful radial cutoff $R$):
     - Flat Bondi cutoff cylinder $r = R$ with bulk origin $r = 0$ and antipodal/orthogonal anchoring:
       $$V_{\mathrm{cyl}}(R, \Delta u) = R\,\Delta u \qquad (\text{shifting by } \tfrac{v_0}{2}\Delta u \text{ under } P_V).$$
     - UV-first Global $\mathrm{AdS}_3$ limit ($R \gg \ell^2/\Delta u$, reproducing Alishahiha's $V = \ell^2\Delta u/\epsilon = R\,\Delta u$):
       $$V_{\mathrm{AdS}_3}(R, \Delta u, \ell) = R\,\Delta u + O(\ell^4 / (R\,\Delta u)).$$

This sharp dichotomy between $V \propto (\Delta u)^2$ and $V \propto R\,\Delta u$ — together with the exact vanishing $V \to 0$ at fixed $R$ as $\ell \to \infty$ and the exact modular-flow collapse to a fixed-point-free null translation as $\Delta\phi \to 0^+$ — confirms from every geometric, symmetric, and limiting vantage point that a same-generator segment on $\mathscr{I}^+$ admits no intrinsic holographic timelike subregion volume complexity without specifying additional bulk anchoring structure.

---

## References

1. A. Bhattacharyya, M. K. Hossain, S. Parihar, and S. R. Roy, *Holographic timelike complexity for de Sitter*, https://arxiv.org/abs/2607.29662 (2026).
2. M. Hakami Shalamzari, Z. Paygozar, and M. K. Zangeneh, *Holographic Pseudo Entropy from the Rindler Method in AdS and Flat Space*, https://arxiv.org/abs/2610.17239 (2026).
3. M. Alishahiha, *Timelike Holographic Complexity*, https://arxiv.org/abs/2510.25700 (2025/2026).
4. M. Hakami Shalamzari, Z. Paygozar, and M. K. Zangeneh, *Modular flow and holographic timelike entanglement entropy in AdS and flat holography*, https://arxiv.org/abs/2610.17165 (2026).
5. R. Fareghbal and A. Hassani Majoulan, *Holographic Carrollian conformal field theories pseudoentropy*, Phys. Rev. D **113**, 046006 (2026), https://arxiv.org/abs/2511.04398.
6. H. Jiang, W. Song, and Q. Wen, *Entanglement entropy in flat holography*, JHEP **07** (2017) 142, https://arxiv.org/abs/1706.07552.
7. K. Doi, J. Harper, A. Mollabashi, T. Takayanagi, and Y. Taki, *Pseudoentropy in dS/CFT and timelike entanglement entropy*, Phys. Rev. Lett. **130**, 031601 (2023), https://arxiv.org/abs/2210.09457.
