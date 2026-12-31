# Research & Verification Log — PC-014364

Chronological summary of theoretical derivations, computational experiments, failed intermediate approaches, and final verification for the 3D paraboloid billiard ($a = 1.04$, $b = 1.12$).

## Phase 1: Literature Verification & Exact Multi-Bounce Billiard Map

- Opened and verified the full source texts and figures of the three primary references:
  - M. Firmbach, S. Lange, R. Ketzmerick, A. Bäcker, Phys. Rev. E **98**, 022214 (2018) (`arXiv:1805.06823`), confirming the exact cavity definition $z = 0$ and $z = 1 - \frac{1}{2}[(x/a)^2 + (y/b)^2]$ at $(a, b) = (1.04, 1.12)$ and inspecting the bowtie-shaped 2D regular island (Fig. 2a), frequency space (Fig. 5), and sticky transitions among `22:0:7`, `14:2:5`, `24:-2:7`, `4:-1:1` (Figs. 7, 8, 11).
  - M. Firmbach, A. Bäcker, R. Ketzmerick, Chaos **33**, 013125 (2023) (`arXiv:2210.09863`), confirming the 4D symplectic flux theory, iterated single-turnstile dividing surface construction, and the open problem in Sec. IV A and Sec. VII regarding partial barriers in non-product 4D systems with coupled resonances and billiards.
  - M. Firmbach, TU Dresden PhD dissertation (2020/2021, `d-nb.info/1231917393/34`), checking Chapters 1, 4 and Appendices A–B.
- Implemented the exact multi-bounce 3D ray-tracing return map $P$ and exact analytical $4\times 4$ tangent map $DP$ in C++17. Discovered that $27.35\%$ of random interior states undergo $m \ge 2$ curved paraboloid reflections before returning to $z = 0$ (up to $m = 5$), proving that a single-bounce approximation would be grossly invalid.
- **Numerical bug caught & fixed (catastrophic cancellation):** An initial quadratic root solver using $(-B + \sqrt{B^2 - 4AC})/(2A)$ lost accuracy on near-vertical rays ($A \sim 10^{-6}$, causing a `1.6e-7` finite-difference discrepancy and a failure inside `eval_Pn` on `3:0:1`). Replacing the first flight with the cancellation-free Citardauq formula $-2C_0 / (B_0 + \sqrt{B_0^2 - 4A_0 C_0})$ and subsequent wall-to-wall flights with exact $t_{\mathrm{par}} = -B/A$ (exploiting $C \equiv 0$ on the paraboloid) reduced symplectic error to $2.84 \times 10^{-14}$, time-reversal error to $9.99 \times 10^{-15}$, and 4th-order Richardson generating-identity error to $9.61 \times 10^{-11}$.

## Phase 2: Discovery of the 4D Symplectic Routhian Flux Term & Failed Dividing Surfaces

- Developed an exact Fourier–Newton continuation solver for 1D whiskered invariant tori (NHITs) emanating from $\Sigma_x = \{y = p_y = 0\}$, continuing `3:0:1` (`HE` and `EE` to $A_y > 0.32$), `10:0:3`, and the primary sticky backbone `22:0:7` (`HE` through $r_y = 0.20$, $A_y = 0.19633$, $\exp(\chi) = 1.8432$).
- **Key theoretical breakthrough:** Attempting to integrate $\int \Delta L(A_y)\,\mathrm{d}A_y$ directly over bounded 2D NHIM disks gave values $+10.9\%$ to $+21.2\%$ too large compared to direct 4D volume crossing counts! Tracing the discrepancy via exterior calculus ($\alpha = \frac{1}{2}\theta \wedge \omega$) uncovered the exact lateral-boundary integral over the invariant-torus tube wall, which performs a Legendre (Routhian) reduction $W_{\mathrm{Routh}}(A) = \langle L_n \rangle - n\nu(A)A$ satisfying $\mathrm{d}W_{\mathrm{Routh}}/\mathrm{d}A = -n\nu(A)$ (verified numerically to $1.53 \times 10^{-6}$ on `3:0:1` and $9.57 \times 10^{-9}$ on `2:1:1`).
- **Failed dividing-surface constructions (and exact fix):**
  1. *Attempt 1 (12-gon chord dividing surface for `3:0:1`):* Failed Hypothesis (H2) with 4 crossings per chord because the 2D regular island has an hourglass/bowtie waist.
  2. *Attempt 2 (polar spline):* Still violated Hypothesis (H2) (15 crossings instead of 12).
  3. *Attempt 3 (iterated single-turnstile quadratic Lagrange patches $U_0, V_0$ with fixed-aspect ellipse lateral wall):* $V_0$ achieved 0 extra crossings (`0.0005%` 2D error), while fixed-ellipse lateral walls had `-1.7%` 4D mismatch and $U_0$ had 1 spurious extra crossing near $s = 0$ (`+1.9%` excess in $\mathrm{I} \to \mathrm{II}$).
  4. *Final strictly H2-clean construction:* Fitted exact sheetwise action polynomials $A_y^{(i)}(y, p_y)$ to define an exact invariant-torus-bounded 4D tube and added a zero-endpoint cubic normal-tangent shift $\delta_{U_0} s(s - \tfrac{1}{2})(s - 1)$ ($\delta_{U_0} = -0.24$) on $U_0$. Both $U_0$ and $V_0$ achieved **0 extra crossings**, and 12M-point direct 4D Monte Carlo matched the Exact Routhian Theorem to **`+0.090%`** ($A_y^* = 0.10$) and **`+0.095%`** ($A_y^* = 0.20$).

## Phase 3: 4D Cantorus-NHIM Convergence & Primary Homoclinic Turnstile

- Explored continued-fraction convergents inside the chaotic shell between `10:0:3` ($\nu_x = 0.300$) and the outer boundary circle ($\nu_{\mathrm{BC}} \approx 0.30659$), identifying Cantorus-NHIM A ($\nu_x^* = [0; 3, 3, 1, 1, \dots] \approx 0.30519616$, $x \approx 0.5398$) and Cantorus-NHIM B ($\nu_x^{*B} \approx 0.3027051$).
- **Even-period symmetry discovery:** Searching only $\mathrm{Fix}(R_0)$ and $\mathrm{Fix}(R_x)$ found only one orbit for `11:36` ($n = 36 = 2 \times 18$). Adding the remaining two reversing involution fixed sets $\mathrm{Fix}(P\circ R_0)$ and $\mathrm{Fix}(P\circ R_x)$ immediately located the exact minimizing partner of `11:36` on $\mathrm{Fix}(P\circ R_x)$ (`(x0=+0.78544212, px0=-0.61768920)`, $\mathrm{tr}_x = +9.4686$, $\Delta W(0) = 1.4857 \times 10^{-4}$).
- **High-period continuation fix:** Binary contraction failed on periods $33, 59, 95$ because the initial half-width exceeded their tiny linear basins ($\sim 10^{-4}$). Switching to adaptive small-step Fourier–Newton (`dr = 0.002`) successfully continued both-HE periodic NHIM pairs (`18:59`, `29:95`, `10:33`) into 4D ($A_y > 0$), demonstrating a $> 10^3\times$ monotone collapse in 1-step 4D flux from `3:10` to `29:95`.
- **Homoclinic turnstile drift fix:** Initial shooting from $s_{\mathrm{base}} = 10^{-6}$ padded backward by $\lambda^{-3}$ without re-refining drifted off $W^u$ by $O(10^{-3})$. Starting directly at $s_{\mathrm{base}} = 10^{-9}$ with 58-step bisection eliminated drift and yielded exact primary homoclinic lobe areas for `10:0:3_HE` (inner $\Delta W_{\mathrm{hom,in}} = 9.2813 \times 10^{-5}$, $103\times$ smaller than the periodic-orbit bound; outer $\Delta W_{\mathrm{hom,out}} = 1.8279 \times 10^{-2}$).

## Phase 4: Non-Product Diagonal Coupled-Resonance 2D NHIM (`2:1:1`)

- Directly targeted the non-product coupled-resonance open question (`arXiv:2210.09863` Sec. VII) on `2:1:1` ($2\nu_x + \nu_y = 1$).
- **Three obstacles overcome:**
  1. Identifying the exact reversing-symmetry pairing of the two stability branches: `HE` in $\mathrm{Fix}(R_0)$ (even cosines in $y$, even sines in $p_y$) vs. `EE` in $\mathrm{Fix}(R_y)$ (even sines in $y$, even cosines in $p_y$), including the non-zero DC offset allowed because a single `2:1:1` torus is not $S_y$-self-invariant (its $S_y$-image forms the paired channel).
  2. Avoiding Nyquist aliasing via oversampled collocation $N_h = 3M + 6$ with $M = 36$.
  3. Replacing fixed-$\omega$ continuation (which suffered extreme stiffness $\mathrm{d}A_\parallel/\mathrm{d}\omega \sim 2000$) with amplitude-parameterized continuation (fixing $a_{y,1}$ near $\Sigma_x$ and switching to $a_{x,1}$ toward $\Sigma_y$ with $\omega$ free), plus lowering the linear-solver pivot threshold from $10^{-18}$ to $10^{-28}$ for normal-equation matrices.
- Swept 46 `HE` and 46 `EE` tori across $A_\parallel \in [-1.694, +0.868]$, verifying the coupled Routhian identity to $9.57 \times 10^{-9}$ and computing the cutoff-free global 4D channel flux $\Phi^{4\mathrm{D}}_{2:1:1,\mathrm{full}} = 1.18351 \times 10^{-3}$.

## Phase 5: Dynamical Escape Verification & Final Reproducible Suite

- Measured 2D and 4D escape statistics for $N = 1{,}600$ chaotic orbits placed strictly inside vs. strictly outside Cantorus-NHIM A ($x \approx 0.5398$), confirming a $78.1\times$ jump in 2D mean escape time and a $32.0\times$ jump in 4D median escape time ($18.1\times$ in 4D mean).
- Consolidated all seven verification components into `paraboloid_flux_suite.cpp` and `verify_all.py`, executed end-to-end on the remote compute cluster, and verified **16/16 automated assertions passing** in `verification_output.txt`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15349#issuecomment-8230398344) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/c14f84c6e9b105b290ca0201930465ae01d543e7/problems/nonlinear-dynamics/PC-014364-paraboloid-billiard-partial-barriers). I remove the extra half integral in the earlier check, specify the extra cap hypotheses, and withdraw the cutoff-independent and observed-transport claims. The junction mechanism and former Theorem 2 remain conjectural.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
