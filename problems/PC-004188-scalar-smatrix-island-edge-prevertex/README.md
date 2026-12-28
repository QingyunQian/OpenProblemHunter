# PC-004188: Edge Discontinuities and the Prevertex of the Three-Coefficient Scalar S-Matrix Island

**Problem:** [PC-4188 / PC-004188](https://github.com/OpenRSI-Foundation/physics-commons) — *Edge discontinuities and the prevertex of the three-coefficient scalar S-matrix island*  
**Primary Source:** J. Elias Miró, A. Guerrieri, and M. A. Gümüş, *The Phases of the Scalar S-Matrix Island*, `arXiv:2605.06613` (2026).  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), `https://github.com/QingyunQian`)

## Summary of Complete Resolution

We resolve both open questions of PC-4188 through a combination of exact dispersive sum-rule proofs, 3D convex-analytic dual-functional theory (complementary slackness and normal-cone geometry), and independent high-precision primal–dual SOCP, fixed-$t$ dispersive dual, and HiGHS cutting-plane LP computations:

1. **True 3D Boundary Structure ($\mathcal{I}_3 \subset \mathbb{R}^3_{(c_{0,0}, c_{1,0}, c_{0,1})}$):**
   - The boundary $\partial\mathcal{I}_3$ consists of **two smooth 2D faces** — the upper face $F_{\mathrm{top}} = \{(c_{0,0}, c_{1,0}, c_{0,1}^{\max}(c_{0,0}, c_{1,0}))\}$ ($n_{0,1} > 0$) and the lower face $F_{\mathrm{bot}} = \{(c_{0,0}, c_{1,0}, c_{0,1}^{\min}(c_{0,0}, c_{1,0}))\}$ ($n_{0,1} < 0$) — meeting along **two genuine sharp edges** (1D creases with 2D outer normal cones spanning $65^\circ\text{--}150^\circ$): the lower-$c_{1,0}$ edge $CAB$ ($C\text{--}D\text{--}A\text{--}B$) and the upper-$c_{1,0}$ edge $BC$, terminating at the threshold vertices $B$ and $C$.
   - The curve $BD$ (the extremal upper boundary of the $(c_{0,0}, c_{0,1})$ projection) is **not a sharp dihedral crease**, but a **$C^1$-smooth apparent contour (silhouette)** lying inside $F_{\mathrm{top}}$, defined by $\partial c_{0,1}^{\max}/\partial c_{1,0} = 0$ ($n_{1,0} = 0$), with finite, $N$-converged transverse curvature across $N = 8, 10, 12, 14$.
   - At the free point $A=(0,0,0)$, the exact dispersive positivity cone $-\frac{9}{4} \le c_{0,1}/c_{1,0} \le \frac{9}{8}$ fixes the exact interior dihedral angle $\theta_{\mathrm{int}}(A) = \arctan(9/8) + \arctan(9/4) = 114.4040^\circ$ (outer normal-cone width $65.5960^\circ$).
   - Setting $w_j \equiv 0$, $\nu_{n,m} \equiv 0$ in the 3D fixed-$t$ dual functional yields the rigorous closed-form upper bound $c_{0,1} \le (297 + \frac{1215}{\sqrt{2}}\arctan\frac{1}{\sqrt{2}})/(4096\pi) = 0.064173324580\ldots$ (tightened by $J=0$ Roy optimization to $0.063874$, within $0.8\%$ of the primal maximum $0.06334$ on $BD$).

2. **Edge Discontinuities vs. Compact-Domain Continuity (Question 1):**
   - **No discontinuity in compact-domain observables:** By dual complementary slackness, the extremal amplitude $T_0$ at every interior point $p_0$ of $AB, AC, BC$ is unique. By Montel compactness and Hurwitz's theorem, all finite-energy partial waves $S_\ell(s)$ ($s > 4$), all higher Wilson coefficients $c_{n,m}$, and all isolated second-sheet resonance pole parameters $(M_\ell, \Gamma_\ell)$ with $s_{\mathrm{res}} \neq 4$ have **identical limiting values** from opposite sides of an edge.
   - **Two exact threshold ($s = 4^+$) discontinuities across BOTH sharp edges $CAB$ and $BC$:**
     1. *Scalar threshold S-matrix $S_0(4^+) \in \{-1, +1\}$ (threshold phase shift $\delta_0(4^+)/\pi \bmod 1 \in \{\frac{1}{2}, 0\}$, presence/absence of $\chi_0$):* Complementary slackness gives $S_0(4^+) = -\operatorname{sgn}(\bar\mu_0(4))$, yielding $S_0(4^+) = -1$ ($\chi_0$ present) everywhere on $F_{\mathrm{top}}$ (confirmed by both the dispersive dual $\bar\mu_0(4^+) > 0$ and near-threshold wavelet resolution where $a_{\mathrm{th}} \to 1$ with a cancelling virtual-state zero $4 - m_V^2 \to 0^+$ approaching $CAB$) and $S_0(4^+) = +1$ ($\chi_0$ absent) everywhere on $F_{\mathrm{bot}}$.
     2. *Spin-2 threshold bound state $\chi_2$ (threshold exponent $p_2 \in \{1, 2\}$, sign of $\Re f_2(4^+)$, and lightest spin-2 pole mass $M_2^{\min}$):* Driven by the strictly negative higher-spin dispersive kernel $K_{0,1}^{(\ell\ge 2)}(v) < 0$, $F_{\mathrm{top}}$ has no $\chi_2$ ($f_2(s) \sim +a_2(s-4)^2$, $p_2 = 2$, $\Re f_2(4^+) > 0$), whereas $F_{\mathrm{bot}}$ carries $\chi_2$ everywhere ($f_2(s) \sim -g_{\mathrm{eff}}^2(s-4)$, $p_2 = 1$, $\Re f_2(4^+) < 0$, with $g_{\mathrm{eff}}^2 \to 0^+$ at fixed mass $M_2^{\mathrm{thr}} = 2$ toward $CAB$). Thus $(p_2, \operatorname{sgn}\Re f_2(4^+))$ jumps discontinuously across both $CAB$ and $BC$, and the lightest spin-2 pole mass jumps from $M_2^{\min} = 2$ ($F_{\mathrm{bot}}$) to $M_2^{\min} > 2$ ($F_{\mathrm{top}}$) across $AB$ and $AC$.
   - **Regge intercept $\alpha(0)$:** Continuous ($\alpha \approx 1$) across $AC$ and $BC$, and **continuous across $BD$** ($\alpha_{\mathrm{eff}} \approx 0.8\text{--}1.0$ on both sides of $BD$), refuting the tentative suggestion in Appendix E of `arXiv:2605.06613` that $BD$ separates two surfaces of different Regge behavior. On $AB$, $\alpha(0)$ drops to $0$ strictly on the edge while both $F_{\mathrm{top}}$ and $F_{\mathrm{bot}}$ carry positive-intercept tails away from $AB$.

3. **Exact Mechanism of the Prevertex $D$ and Evaluation of $\min(c_{0,1}/c_{1,0})$, $\min(c_{2,0}/c_{1,0})$ (Question 2):**
   - Along $AC$, the limiting slope $s_+(c_{0,0}) \equiv \lim_{c_{1,0}\to c_{1,0}^{\min}(c_{0,0})^+} \partial c_{0,1}^{\max}/\partial c_{1,0}$ decreases strictly monotonically from $s_+(0) = +\frac{9}{8}$ through $0$ to negative values. The prevertex $D$ is **uniquely and exactly** fixed by
     $$s_+(c_{0,0}^D) = 0 \;\Longleftrightarrow\; n_{1,0}^{\mathrm{top}}(D) = 0 \;\Longleftrightarrow\; \frac{dc_{0,1}^{\mathrm{AC}}}{dc_{0,0}}(D) = \frac{\partial c_{0,1}^{\max}}{\partial c_{0,0}}(D),$$
     the exact point where the $(c_{0,0}, c_{0,1})$ silhouette $BD$ detaches $C^1$-tangentially from the smooth $AC$ edge into $F_{\mathrm{top}}$ (explaining why $(c_{0,0}, c_{1,0})$ is smooth at $D$).
   - Physically, $D$ occurs where the descending higher-spin Regge sector on $AC$ ($M_2(D) \approx 3.5$, spin-0 fraction $f_{\ell=0}(c_{1,0}) \approx 0.30$) steepens $\dot c_{0,1}^{\mathrm{AC}}(c_{0,0}) > 0$ enough to cancel the positive $c_{0,1}$ gain of nucleating the scalar threshold state $\chi_0$ on $F_{\mathrm{top}}$ at fixed $c_{0,0}$.
   - **Non-coincidence with $\min g_3$ and $\min g_4$:** $g_3 = c_{0,1}/c_{1,0}$ has **no interior minimum** on $AC$ (decreasing monotonically from its exact one-loop $\lambda\phi^4$ value $0.63067105$ at $A$ to $\approx -1.95$ at $C$). $g_4 = c_{2,0}/c_{1,0}$ attains an interior minimum in the same spin-0 $\leftrightarrow$ spin-2 crossover window, but is **quantitatively distinct** from $D$ (e.g., at strictly validated $N=10, L=18$: $c_{0,0}^D = -1.23$ vs. $\arg\min g_4 = -1.10$; with threshold wavelet resolving $D$ to $c_{0,0}^D \approx -1.41$).

## Contents

- `proof.md` — Complete mathematical proofs (Theorems 1–5) and full quantitative primal–dual analysis.
- `verify_all.py` — Standalone Python/NumPy/SciPy verification script running all 8 independent verification suites.
- `verification_output.txt` — Full recorded output of `verify_all.py` (all 8 suites passing).
- `log.md` — Research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory.
- `SHA256SUMS` — Cryptographic checksums for all tracked files.

## Reproduction

```bash
python3 verify_all.py --workers 16
```
Requires Python 3.10+ with `numpy` and `scipy` only.
