# Derivation and Verification Log — PC-90312 ($d \ge 75, 73, 44, 42$)

## 1. Diagnosis of Prior Thresholds (#3127, #3997, #5192)

- Reviewed the problem statement (#2889), official calibration/candidate checker, and prior accepted submissions #3127 ($d \ge 140$), #3997 ($d \ge 104$), and #5192 ($d \ge 88$, restricted-span cutoffs $86, 46, 44$).
- Identified the three structural bottlenecks in #5192:
  1. The isotropic energy $\frac{1}{3}\|Z_X - I_{3r}\|_F^2 + l\sum_{j=1}^p \ell_j(X)^2$ allows non-scalar diagonal blocks $G = X^* X$, capping the pair-cone ball at $b = r/(3r-2) = 2/5$ ($r=4$) instead of the scalar-diagonal threshold $c^2 = 1/2$ ($b_{\mathrm{eff}} = 4/9$ at $\alpha = 1$, $1/2$ as $\alpha \to \infty$).
  2. The rank-1 tangent replacement bound $y^* M y \ge -L(s)$ bounded $\langle Z_X, Z_D/3 \rangle$ independently of the separating witness $Y \in \mathcal{K}_{\mathrm{pair}}(r)^*$.
  3. The #5192 verification script only exercised a $6 \times 6$ proxy rather than actual orthogonal unitary frames and end-to-end separable LOCC POVM construction.

## 2. Exploratory Investigations & Negative Results Checked

- Investigated larger Gram cones ($\mathcal{K}_{\perp}(r)$ for two-message orthogonal-triple protocols, $\mathcal{K}_{\mathrm{II}}(r)$ and $\mathcal{K}_{\mathrm{MUB}}(r)$ for three-message zero-diagonal protocols, and $\mathcal{K}_{\mathrm{pair}}(r) + \mathcal{K}_{\mathrm{cyc}}(r)$).
  - Numerically observed substantially larger PSD-intersected balls ($b_{\perp}(4) \approx 2.57$, $b_{\mathrm{pair}+\mathrm{cyc}}(4) \approx 0.90$), and proved exact structural results (including the Weingarten $(2,1,1)$ twirl $Z + \frac{1}{2}\operatorname{tr}(G) I_{12} \in \mathcal{K}_{\perp}(4)$ and rank-1-diagonal positivity), while confirming that every sub-cone of $\mathrm{PSD}_{3r}$ contains $Y_{-1} = J_3 \otimes |0\rangle\langle 0|$ in its dual cone so no sub-cone can beat $b = r/(3r-2)$ without explicitly using $Z \succeq 0$.
  - Because an elementary global spectral certificate for $\mathcal{K}_{\perp}(4)^*$ remains open, we focused on completely rigorous, gap-free improvements within the exact two-message pair-reduction framework.
- Explicitly refuted several invalid shortcuts (dropping the separator $H$ via a linear penalty, naive Stiefel-manifold Lagrange multipliers, lowering $r$ to $3$ at $p \in \{6, 7\}$, and uniform MUB/Schur-product averages) before locking in the airtight proof.

## 3. Airtight Analytical Breakthrough (Lemmas 1–5)

1. **Lemma 1 (Grassmannian Balanced-Isometry Existence):** Proved in 6 lines via second variation on $\mathrm{Gr}(r, d)$ that an exact balanced isometry $X_0 \in \mathrm{St}(d, r)$ exists whenever $p < 2r$ and $d \ge r(1 + \lfloor p/2 \rfloor)$ ($d \ge 16$ for $r=4, p=7$; $d \ge 9$ for $r=3, p=5$).
2. **Anisotropic Energy $\Phi_{\alpha, l}$:** Weighting $\|X^* X - I_r\|_F^2$ by $\alpha > 2r$ gives $\Phi_{\alpha, l}(X_{\alpha, l}) \le \Phi_{\alpha, l}(X_0) \le 2r < \alpha$, automatically forcing full rank $r$ and driving $X_\alpha^* X_\alpha \to I_r$ as $\alpha \to \infty$.
3. **Lemma 2 (Ky Fan Spectral-Gap Elimination):** Derived exact second-variation trace identities on the bottom-$k$ eigenbundles $\mathcal{V}_k$ of $H_{\alpha, l, y}$ ($k = 1, r-1, r$). Taking the explicit nonnegative combination $(1, \theta_1, \theta_{r-1})$ cancels $e_{1,\alpha}$ and $e_{r-1,\alpha}$ identically at every finite $\alpha > 2r$ before taking $\alpha \to \infty$, yielding
   $$d\, c^2 \le 2 r^2 + \frac{p(d-r)}{2(d-r)-p}\big(1 + M_{\mathrm{off}}(Z)\big).$$
4. **Lemmas 3–5 (Joint $(Y, Y_0)$ Separation Coupling & Golden Weighted AM–GM):**
   - Kept both exterior-square invariants $Q = \sum_{i<j}\operatorname{tr}(A_i A_j)$ and $\Gamma = \sum_{i<j}|\operatorname{tr}(B_{ij})|^2$, unifying both regimes via $q = \max(Q, \Gamma) \in [0, P]$.
   - Introduced the exact sum-of-squares weights $w_i = (4 - 3t_i)/(6t_i + 1)$ satisfying $w_i t_i = \frac{1}{3} - \frac{(3t_i-1)^2}{3(6t_i+1)} \le \frac{1}{3}$ together with Weyl's inequality on $(\widetilde{A}_i^{1/2}\widetilde{A}_j^{1/2})_{i,j=1}^3$ and exact monotonicity $g'(u) > 0$ on $s \le 1/6$.
   - Coupled $-Y_{\mathrm{off}}$ and $(Y_0)_{\mathrm{off}}$ via 2D Cauchy–Schwarz and solved the maximization over $c^2$ in exact closed form, reducing every row to a 2-variable bound on $[0, 1/6] \times [0, 1/\sqrt{3}]$.

## 4. Verification Summary

- Executed the 6-pillar verification suite `verify.py` (without `-O`):
  - **Pillar 1:** Outward-rounded `mpmath.iv` (`dps=30`) global certification passed all 4 cutoffs: $d \ge 75$ (33 boxes, 0.017 s), $d \ge 73$ (95 boxes, 0.052 s), $d \ge 44$ (31 boxes, 0.017 s), $d \ge 42$ (5,637 boxes, 3.059 s), with sharpness checks at $d - 1$.
  - **Pillar 2:** Exact balanced isometries constructed to $< 10^{-14}$ on Nathanson and Haar-random triples across $d \in \{16, 20, 42, 44, 73, 75\}$.
  - **Pillar 3:** All $\Phi_{\alpha, l}$ stationarity, scaling, skew-compression, $\mathcal{V}_k$ trace, Ky Fan concavity, and exact $(e_1, e_{r-1})$ cancellation identities verified on actual minimizers for concrete unitary triples.
  - **Pillar 4:** 5,000 adversarial random/structured trials at $r = 3, 4$ verified Lemmas 3–5 with zero violations.
  - **Pillar 5:** Complete end-to-end two-message LOCC separable POVMs assembled and verified to $< 10^{-14}$ on a $d = 8$ singular-support quaternionic triple (108 product leaves) and a $d = 6$ Haar-conjugated non-Bell triple (48 product leaves, also passing the official PC-90312 `--check-json` checker with `Candidate ACCEPTED`), plus 3 negative controls rejected.
  - **Pillar 6:** PC-90312 Nathanson (2013) PPT reference bounds and $d = 3$ NPT negative control passed.
- Total runtime of `verify.py`: `9.11 s`, 0 failures.
