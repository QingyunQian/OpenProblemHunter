# PC-006235: Geometric Realization of the Nine-Dimensional On-Shell Forms in $G(3,6)$

**Problem:** Physics Commons `PC-6235` (`PC-006235`) — *"Geometric realization of the nine-dimensional on-shell forms in $G(3,6)$"*  
**Author:** Qingyun Qian (`QingyunQian`, The Hong Kong University of Science and Technology (Guangzhou))  
**Status:** Complete classification, explicit geometric realizations, proofs, and independent exact symbolic/rational verification across all 24 representatives ($\Omega_1$–$\Omega_{24}$).

---

## Executive Summary

Using the complete catalogue of all **24** nine-dimensional $G(3,6)$ on-shell top forms $\Omega_1, \dots, \Omega_{24}$ of Bourjaily, Franco, Galloni, and Wen (`arXiv:1607.01781`, JHEP 10 (2016) 003) — comprising 1 planar form ($\Omega_1$), 21 nonplanar bridge-constructible forms ($\Omega_2$–$\Omega_{22}$), and 2 non-bridge-constructible forms ($\Omega_{23}, \Omega_{24}$) — we resolve the open geometric realization problem posed in `arXiv:2208.02262` and restated in `arXiv:2512.25005` for every single nonplanar representative with zero omissions.

### Main Results

1. **Column-Scale Torus Bundle & Orientation Separation:**  
   Every $\Omega_k = \Omega_0 f_k(C)$ has exact column-scale torus weight $(-3,-3,-3,-3,-3,-3)$ and $\mathrm{GL}(3)$ determinant weight $-6$, factoring globally on the open torus bundle $G^\circ(3,6)(\mathbb{R}) \to \mathrm{Conf}_6(\mathbb{RP}^2)$ via $\det J_{\mathrm{tor}} = -t_5^2 t_6^2 / (t_1^4 t_2^4 t_3^4)$ as $\Omega_k = \pm \bigwedge_{a\in\{1,2,3,5,6\}} \frac{dt_a}{t_a} \wedge \omega_k(x_5,y_5,x_6,y_6)$. Column sign inversion $\tau_j: c_j \mapsto -c_j$ reverses the ambient orientation of $G(3,6)(\mathbb{R})$ while preserving $\Omega_k$; on the four algebraic double covers $\widetilde{X}_k$, $\tau_j$ preserves the sheet iff lifted homogeneously via $w \mapsto (-1)^{w_j(\Delta_k)} w$ (with exact column weights $\vec{w}(\Delta_{20})=(1,2,1,2,1,2)$, $\vec{w}(\Delta_{21})=(2,2,1,2,1,1)$, $\vec{w}(\Delta_{22})=(2,1,2,2,1,1)$, $\vec{w}(\Delta_{24})=(1,1,1,1,1,1)$).

2. **Exact Four-Class Geometric Dichotomy of All 24 Top Forms:**
   - **Class I — Planar Positive Geometry (1 form: $\Omega_1$, $\deg(\Phi_1)=1$, $f_8=6$):**  
     Single Type-0 chamber $G_+(3,6) = \overline{\Phi_1(\mathbb{R}_{>0}^9)}$; true positive geometry with zero null boundaries at all codimensions.
   - **Class II — Nonplanar Pure-Plücker Rational Forms (8 forms: $\Omega_2$–$\Omega_8$ and non-bridge-constructible $\Omega_{23}$; all $\deg(\Phi_k)=1$, $71$ facets total):**  
     Every one is realized **both** as a single strongly connected, consistently oriented, **good-facet** real region $\mathcal{R}_k^* = \overline{\Phi_k(\mathcal{O}_k^*)} \subset G(3,6)(\mathbb{R})$ (defined by 9 explicit $\mathrm{GL}(3)$-invariant inequalities with **0 codimension-1 null facets** and all $f_8(k)$ physical facets) **and** as an exact compatibly oriented union of projective chambers of the 20-Plücker arrangement ($4, 11, 9, 22, 16, 6, 9, 16$ chambers respectively, out of the 372 total chambers $60\,\mathrm{T}_0 + 180\,\mathrm{T}_I + 120\,\mathrm{T}_{II} + 12\,\mathrm{T}_{III}$). For $\Omega_5$, an exact Plücker syzygy $(134)(235) + (123)(-(345)) = (135)(234) > 0$ proves that switching from the naive orthant `+++++++++` (120 chambers, 1 null facet at $(135)=0$) to `++++++++-` (22 chambers) completely eliminates the codimension-1 null facet. Precisely **three** nonplanar pure-Plücker forms ($\Omega_7, \Omega_8, \Omega_{23}$) lie in the 60-dimensional Type-0 planar span (admitting 2-, 4-, and 8-term Parke–Taylor signed unions), while $\Omega_2$–$\Omega_6$ lie strictly outside it.
   - **Class III — Nonplanar Rational Forms with Irreducible Nonlinear Polynomial Boundaries (11 forms: $\Omega_9$–$\Omega_{19}$; all $\deg(\Phi_k)=1$, $77$ facets total):**  
     No signed union of Plücker-arrangement chambers can realize them because their degree-2 concurrency poles $(ab[(cd)\cap(ef)])=0$ and/or degree-3 double-intersection collinearity poles $(a[(bc)\cap(de)][(fg)\cap(hi)])=0$ slice strictly through chamber interiors. Every one is realized by a **single oriented, good-facet semi-algebraic real region** $\mathcal{R}_k^* \subset G(3,6)(\mathbb{R})$ with **0 codimension-1 null facets** and all $f_8(k)$ physical facets (including $\Omega_{16}$ via the cluster-mutated chart $C_{16}^{\mathrm{mut}}$ on `++++++--+`, which eliminates the unavoidable codimension-1 null facets of the original `C16` chart).
   - **Class IV — Algebraic / Branched-Cover Forms (4 forms: $\Omega_{20}, \Omega_{21}, \Omega_{22}$ and non-bridge-constructible $\Omega_{24}$; all $\deg(\Phi_k)=2$, $30$ cover facets total):**  
     We prove rigorously (via square-free odd-multiplicity degrees $4, 3, 6, 6$ along an explicit rational line $C(t)$) that $\Delta_k^2$ is not a square in $\mathbb{C}[G(3,6)]$, so **no** unbranched real region or finite signed union of unbranched oriented real regions can realize $\Omega_{20}, \Omega_{21}, \Omega_{22}, \Omega_{24}$. Each is realized canonically on its explicit degree-2 covering variety $\pi_k: \widetilde{X}_k = \{(C,w) : w^2 = \Delta_k^2(C)\} \to G(3,6)$, where $\widetilde{\Omega}_k = \pi_k^*\Omega_k$ is single-valued rational and **completely holomorphic (zero residue)** along the ramification locus $w = 0$. For $\Omega_{24}$ in $(456)=I_3$ gauge $C_{24}^{\mathrm{sym}}$, the 2-to-1 covering is given by the exact quadratic $A_2 a_5^2 + A_1 a_5 + A_0 = 0$ with $A_1^2 - 4 A_2 A_0 \equiv \Delta_{24}^2$, splitting each of the 6 off-diagonal poles $x_{ij} = 0$ into a perfect square with two opposite-sign sheets $+f_5$ and $-f_5$ (completely explaining the trivial 6-pair canceling GRT of `arXiv:1607.01781`), while the unramified orthant `++++++++-` ($a_9 < 0$) selects the single branch $w = +\sqrt{\Delta_{24}^2} > 0$.

3. **Complete Boundary, Residue, & 9-Step Vertex Verification:**  
   All **184** codimension-1 boundary facets across all 24 forms ($154$ rational facets + $3+6+9+12=30$ algebraic cover facets, including every nonlinear concurrency/double-intersection boundary, branch-dependent boundary, and split sheet) are verified via primitive unimodular boundary rays $U \in \mathrm{GL}(9,\mathbb{Z})$, direct Laurent-series residues, matching against the 10 leading singularities $f_1,\dots,f_{10}$ and 24 GRTs of `arXiv:1607.01781`, and complete 9-step sequential residue descent to 0-dimensional vertices verifying $\operatorname{Res}^9(\Omega_k) = \pm 1$.

---

## Repository Contents

| File | Description |
| :--- | :--- |
| `README.md` | Overview, classification summary, and reproducibility instructions |
| `proof.md` | Complete self-contained mathematical proof and case-by-case catalogue of all 24 forms ($\Omega_1$–$\Omega_{24}$) |
| `verify_all.py` | Standalone exact symbolic/rational Python verification script (6 suites, zero external data dependencies) |
| `verification_output.txt` | Exact captured stdout from running `python3 verify_all.py` |
| `log.md` | Concise research and verification log |
| `trace/session_trajectory_redacted.jsonl` | Redacted milestone trajectory of the investigation and verification |
| `SHA256SUMS` | SHA-256 checksums of all tracked files in this directory |

---

## Reproducing the Verification

Requirements: Python 3.10+ with `sympy` (standard library otherwise).

```bash
python3 verify_all.py
```

Expected exit status `0` and final banner:
```text
ALL 6 VERIFICATION SUITES PASSED — 24/24 G(3,6) TOP FORMS COMPLETELY VERIFIED
```
