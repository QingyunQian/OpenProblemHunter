# Research and Verification Log — PC-006235

## Overview

This log summarizes the research milestones, mathematical discoveries, error corrections, and independent exact verifications conducted to resolve Physics Commons problem `PC-6235` (*Geometric realization of the nine-dimensional on-shell forms in $G(3,6)$*).

---

## Milestone Log

1. **Primary Literature Verification:**
   - Opened and analyzed `arXiv:2208.02262` (Paranjape–Trnka–Zheng) and `arXiv:2512.25005` (Lisitsyn–Oktem–Sherman-Bennett–Trnka), which pose and restate the $G(3,6)$ nonplanar geometric realization problem.
   - Verified the true Bourjaily–Franco–Galloni–Wen reference (`arXiv:1607.01781`, JHEP 10 (2016) 003) and extracted its complete machine-readable 24-form catalogue `g36_top_form_data.txt`, along with the 10 codimension-1 leading singularities $f_1,\dots,f_{10}$ and 24 global residue theorems (Appendix B).
   - Also opened and verified `arXiv:1502.02034`, `arXiv:1703.04541`, and `arXiv:2304.07351` (four-type classification of $(3,6)$ generalized color orderings / projective chambers).

2. **Column-Scale Torus Bundle, $\mathrm{GL}(3)$ Invariance, and Branch-Lift Equivariance:**
   - Derived and symbolically verified the exact 5D torus $\times$ 4D $\mathrm{Conf}_6(\mathbb{RP}^2)$ Jacobian $\det J_{\mathrm{tor}} = -t_5^2 t_6^2 / (t_1^4 t_2^4 t_3^4)$ and exact column-scale weight $(-3,-3,-3,-3,-3,-3)$ and $\mathrm{GL}(3)$ weight $-6$ across all 24 forms.
   - Discovered and proved the exact column-sign branch-weight law on the 4 algebraic double covers: $\vec{w}(\Delta_{20})=(1,2,1,2,1,2)$, $\vec{w}(\Delta_{21})=(2,2,1,2,1,1)$, $\vec{w}(\Delta_{22})=(2,1,2,2,1,1)$, $\vec{w}(\Delta_{24})=(1,1,1,1,1,1)$; negating any column with odd $w_j(\Delta_k)$ while holding the square-root sign fixed swaps sheets, whereas the homogeneous lift $\widetilde{\tau}_j(C,w) = (\tau_j C, (-1)^{w_j(\Delta_k)}w)$ preserves $\widetilde{\Omega}_k$.

3. **Canonical Pushforwards & Exact Map-Degree Dichotomy:**
   - Verified $\Phi_k^*\Omega_k = \pm \bigwedge_{i=1}^9 \frac{d\alpha_i}{\alpha_i}$ for all 24 canonical charts, the cluster-mutated chart $C_{16}^{\mathrm{mut}}$, and the symmetric gauge chart $C_{24}^{\mathrm{sym}}$.
   - Computed exact generic fiber cardinalities via saturated grevlex Gröbner bases over $\mathbb{F}_{32003}$, establishing the exact dichotomy: 20 birational ($\deg = 1$) forms ($\Omega_1$–$\Omega_{19}, \Omega_{23}$) and 4 double-cover ($\deg = 2$) forms ($\Omega_{20}, \Omega_{21}, \Omega_{22}, \Omega_{24}$).

4. **Exact $\mathrm{GL}(3)$-Invariant Inequalities & Elimination of Hidden Codimension-1 Null Facets:**
   - Solved exact $\mathrm{GL}(3)$-invariant rational inverses $b_1,\dots,b_9 > 0$ for all 20 birational forms (ensuring strict homogeneity of minor degree 0 by adding a $\mathrm{GL}(3)$ scaling constraint to the exponent linear system).
   - Conducted an exhaustive boundary-perturbation audit across all 512 sign orthants for hidden codimension-1 null facets on every auxiliary invariant:
     - **Form 5 discovery:** Discovered that the naive all-positive orthant `+++++++++` (120 chambers) has a codimension-1 null facet at $(135)=0$, whereas `++++++++-` (22 chambers) has **zero** codimension-1 null facets; proved this algebraically via the exact Plücker syzygy $(134)(235) + (123)(-(345)) = (135)(234) > 0$.
     - **Form 16 cluster mutation:** Found that all 512 orthants of the original `C16` chart have $\ge 2$ codimension-1 null facets; constructed the cluster-mutated chart $C_{16}^{\mathrm{mut}}$ (from $f_5(124365)$ on $(124)=0$ plus BCFW bridge $(3\to 2)$), which achieves 5/5 physical facets and **0 codimension-1 null facets** on `++++++--+`.
   - Verified all 154/154 codimension-1 physical facets (rank 8) and 0/320,000 extra-invariant null-facet hits across all 20 rational forms.

5. **372-Chamber Classification of $\mathrm{Conf}_6^\circ(\mathbb{RP}^2)$ and Planar Span:**
   - Classified all 372 projective chambers into $60\,\mathrm{T}_0 + 180\,\mathrm{T}_I + 120\,\mathrm{T}_{II} + 12\,\mathrm{T}_{III}$ (span rank 126, Type-0 planar subspace rank 60).
   - Verified exact strongly connected, compatibly oriented chamber tilings and external-facet completeness for all 9 pure-Plücker forms ($\Omega_1$–$\Omega_8, \Omega_{23}$: $1, 4, 11, 9, 22, 16, 6, 9, 16$ chambers).
   - Proved $\Omega_7, \Omega_8, \Omega_{23} \in V_{\mathrm{planar}}$ (with exact 2-, 4-, and 8-term Parke–Taylor signed unions) and $\Omega_2, \dots, \Omega_6 \notin V_{\mathrm{planar}}$.

6. **Four Algebraic Double Covers ($\Omega_{20}, \Omega_{21}, \Omega_{22}, \Omega_{24}$):**
   - Proved $\Delta_k^2 \notin \mathbb{C}[G(3,6)]^2$ via square-free odd-multiplicity degrees $4, 3, 6, 6$ along an explicit rational line $C(t)$, ruling out any unbranched real realization.
   - Constructed unramified 1-to-1 orthants, exact branch prescriptions ($z = -a_9$ for Forms 20–22; $w = +\sqrt{\Delta_{24}^2}$ on `++++++++-` for Form 24), proved holomorphic vanishing along $w = 0$, and verified all $3+6+9+12 = 30$ boundary rays.
   - For non-bridge-constructible $\Omega_{24}$ on $C_{24}^{\mathrm{sym}}$, proved $A_1^2 - 4 A_2 A_0 \equiv \Delta_{24}^2$ identically, perfect-square splitting of $\Delta_{24}^2$ on all 6 off-diagonal poles $x_{ij}=0$, and opposite $\Delta$-signs on all 6 pairs of split sheets, fully resolving the trivial 6-pair canceling GRT of `arXiv:1607.01781`.

7. **Complete Independent Verification (`verify_all.py`):**
   - Consolidated all six exact symbolic/rational checks into the standalone script `verify_all.py`.
   - Fixed a Suite-1 algebraic branch-parity check for column sign inversions, a Suite-3 `**` parser split bug, and corrected the total rational facet count ($77 + 77 = 154$, total $154 + 30 = 184$).
   - Executed `python3 verify_all.py` cleanly to exit status `0`, confirming `ALL 6 VERIFICATION SUITES PASSED — 24/24 G(3,6) TOP FORMS COMPLETELY VERIFIED`.
