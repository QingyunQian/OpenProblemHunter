# Research and Verification Log — PC-004386

## Problem Statement Check
- **Problem ID:** `PC-004386` (*Physical origin or weakening of the six-point scalar-parity projection*)
- **Source paper:** Y.-t. Huang, S.-L. Wan, Z.-H. Wang, and S.-Y. Zhou, *Infrared Consistency and the Uniqueness of String Amplitudes*, `arXiv:2610.02124` (2026); closely related to H. Elvang, A. Herderschee, and R. Morales, `arXiv:2601.11705` (2026) and J. Berman et al., `arXiv:2607.14230` (2026).
- **Existing submissions checked:** 0 issues matching `PC-004386` or `PC-4386` on `OpenRSI-Foundation/physics-commons`.

## Investigation Milestones
1. **Ward-Space & Collinear Geometry:** Implemented exact $\mathbb{F}_P$ ($P = 10^9 + 7$) non-chiral 6-point NMHV Ward space for both SYM (dim 16: 12 $\mathsf{R}$-even, 4 $\mathsf{R}$-odd) and SUGRA (dim 256: 160 $\mathsf{R}_g$-even, 96 $\mathsf{R}_g$-odd). Confirmed all four collinear identities (`2610.02124` Eq. (33)) and established that $\mathscr{P}|_{\mathcal{C}}$ and $\mathscr{P}_g|_{\mathcal{C}}$ have exact rank 1 (kernel dimensions $15/16$ and $255/256$).
2. **Physical Origin (No-Go + Positive Principles):**
   - Constructed explicit local polynomial witnesses $\mathcal{O}_6^{\mathrm{SYM}}$ ($D^2 F^6$, full $\mathrm{SU}(4)_R$, exact $CP$) and $\mathcal{O}_6^{\mathrm{SUGRA}}$ ($D^4 R^6$, full $\mathrm{SU}(8)_R$, $S$, exact $CP$, matching the $\mathcal{O}(s^8)$ threshold of Table 2 in `2607.14230`), ruling out any derivation of $\mathscr{P} = 0$ from 4D super-Poincaré + $\mathrm{SU}(4)_R$/$\mathrm{SU}(8)_R$ + $CP$ + $S$ + 10D $\mathrm{SO}^+(1,9)$.
   - Identified exact $D \ge 11$ proper Lorentz uplift ($\mathrm{SO}^+(1,10)$ / internal $\mathrm{SO}(7)$ rotation $R_7 = \mathrm{diag}(1,-1,-1,1,1,-1,-1)$ with $\det R_7 = +1$, contrasting with $\det R_6' = -1$ in $D = 10$; and Weyl rank bound $4 + 6 = 10 < D$ killing $\varepsilon_D$), plus 10D bosonic $\mathrm{O}(1,9)$ parity and 6-pt KLT double copy.
3. **Three-Tier Weakening Hierarchy & Exact All-Orders Codimension-6 Proofs:**
   - **W1 ($\mathscr{P}|_{\mathcal{C}} = 0$):** Strictly separated from full scalar parity via $\mathcal{O}_6^{\mathrm{SYM}}$, $\mathcal{O}_6^{\mathrm{SUGRA}}$, and the $\mathrm{SU}(8)$ $w_{4,1} = -\frac{6}{5}\kappa^2 g_0$ mechanism of `2607.14230` Sec. 4.4.
   - **W2 ($\mathscr{P}^{(-)}|_{\mathcal{C}} = 0$):** Proved exact $CP$–$P_{4D}$ identity $\mathscr{P}(CP(\mathcal{A})) = -P_{4D}(\mathscr{P}(\mathcal{A}))$, certified strict 4D-parity-oddness of all 6 finite pole channels (`2610.02124` Eqs. (42), (149)–(151)) directly via exact $\mathbb{F}_P[t]/(t^2)$ $0/0$ limits, and constructed explicit cyclic/$S_6$-Bose $CP$-odd local witnesses $\mathcal{W}_-^{\mathrm{SYM}}$, $\mathcal{W}_-^{\mathrm{SUGRA}}$ separating W1 from W2.
   - **W3 (Codimension-6 All-Orders Reduction):**
     - Proved SUGRA single 1st-order forward-pair jet $\mathcal{C}_0^{(1)}$ yields the Euler PDE $(x_2\partial_2 - x_1\partial_1)\Delta = 0$, forcing $B^g = \exp[H(s)+H(t)+H(-s-t)]$ and the full 3-variable master equation (92) to all orders (reproducing all 7 nonlinear relations of `2607.14230` Sec. 5.1 through $\mathcal{O}(s^{13})$).
     - Proved SYM codimension-6 union $\mathcal{S}_1 \cup \mathcal{S}_2 \cup \mathcal{C}_0^{(1)}$ yields $(s+u)B_{\mathrm{even}}^2 = u D(s) + s D(u)$ directly from $\mathcal{S}_2$ and the exact perfect-square ODE $\bigl(s^2 D'' - 2(D-1)(D-sD')\bigr)^2 / \bigl(32 s^2 (D-sD')\bigr) = 0$ at $O(\varepsilon^3)$ on $\mathcal{C}_0^{(1)}$, uniquely forcing $D(s) = \pi\alpha' s\cot(\pi\alpha' s)$ (verified to degree $s^{20}$ via Bernoulli numbers), Eq. (47)/(67), and the full 3-variable master equation (45) to all orders.
     - Proved exact $S_6$-invariant Mandelstam identities $E_4(s_{\mathbf{T}})|_{\mathcal{C}} = 16 x_1 x_2 x_3 x_4$ and $E_{14}(s_{ij})|_{\mathcal{C}} = -x_1^2 x_2^2 x_3^2 x_4^2 (x_1+x_2)^2(x_1+x_3)^2(x_2+x_3)^2$ to construct explicit local $CP$-even Witness 3 ($\mathcal{W}_3^{\mathrm{SYM}}, \mathcal{W}_3^{\mathrm{SUGRA}}$) separating W2 from W3, verified directly on $\mathcal{S}_1$, $\mathcal{S}_2$, and $\mathcal{C}_0$ using the Appendix B spinor chart (`2610.02124` Eqs. (128)–(131)).

## Verification Summary
- Ran standalone pure-Python-3-stdlib script `verify_all.py` under `python3 -IS` on remote compute server (Python 3.12.3).
- Result: `ALL 6 STAGES PASSED (0 failures) in 0.25s`, exit code `0`, saved verbatim to `verification_output.txt`.
