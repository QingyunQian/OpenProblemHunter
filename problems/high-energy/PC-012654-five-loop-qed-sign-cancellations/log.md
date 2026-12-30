# Research and Verification Log — PC-012654

## 1. Initial Analysis & First-Principles Derivations
- Extracted Volkov's subtraction definitions and published 2–5 loop datasets (`arXiv:2404.00649`, `arXiv:2308.11560`, `arXiv:1909.08015` including all 9 `class_*_aver.txt` files and `sets_for_comparison_aver.txt`, `arXiv:2202.03642`, `arXiv:1807.05281`, `arXiv:1705.05800`, `arXiv:2111.00291`).
- Derived the exact 1-loop $R_\xi$ spectral form of $(1-U)\Sigma_1$, exact rational shift $\Delta_s(-1;\xi) = +\xi/2$, IR–UV duality sum rule $c_{\mathrm{IR}}(\xi) + 2c_{\mathrm{UV}}(\xi) = 3/2$, exact 2-loop Class $(1,1,0)$ and Class $(2,0,0)$ general-$R_\xi$ amplitudes (including independent 4D Euclidean verification of $a_4^{(2)}(\xi)$), and first-principles vertical-contour Cauchy evaluations of 8 pure SE-chain graphs (2–5 loops) matching Volkov to $0.004\%$–$0.09\%$.

## 2. Revision 1 (Addressing Review Comments 1–3)
- **Point 1 (Real domain of $\operatorname{sgn}(a_G) = -(-1)^{\mathrm{cr}(G)}$):** Re-evaluated $\mathrm{cr}(G)$ across all 9 `class_*_aver.txt` ancillary files of `arXiv:1909.08015` (all 3,213 Set V graphs). Confirmed exact class-by-class match rates: `55.95%` (395/706) in `(1,4,0)`, `71.62%` (106/148) in `(1,3,1)`, `83.64%` (46/55) in `(1,2,2)`, failing across the $k \ge 2$ classes (where the largest graphs in `V(4)`, `V(6)`, `V(8)`, `V(9)` predominantly have the opposite sign $+(-1)^{\mathrm{cr}}$ due to nested $-L_g$ subtractions), giving `50.30%` (1,616/3,213) overall. Withdrew any general five-loop sign-rule claim, noted that even 2-loop Graph 1 (`cr=1`, $a_1 = -0.0640$) violates $-(-1)^{\mathrm{cr}}$ because non-IR constants outweigh $+\frac{\pi^2}{18}$, and stated explicitly that a general sign law across $k \ge 2$ classes remains open.
- **Point 2 (Withdrawal of `~1.17` theorem status):** Withdrew former Theorem 4.2 and downgraded `~1.17^r` explicitly to a rough empirical class-sum heuristic only, noting that $\langle\ln(1/\delta)\rangle \sim 3.0$ is not computed analytically and citing our own exact Section 5.1 table where individual $+m^2/-m^2$ ratios span `0.541×` (`2L #2`) to `4.814×` (`5L #602`) and do not follow $1.17^r$.
- **Point 3 (Strict separation of proved theorems vs. numerical/empirical observations, multi-constant polynomial fix, and reclassification to `partial result`):**
  - Reorganized `proof.md` strictly into Proved Theorems 1–3 (1-loop $R_\xi$ spectral theorem; 2-loop $R_\xi$ exact benchmarks + exact $2\times 2$ soft-$\delta$ induction for pure 1-loop SE chains; exact multi-constant polynomial $M^2$-shift law in $\{\Delta_s(\rho), \Delta U_2(\rho), \dots\}$ + exact 2–3 loop off-shell lower bound and cross-topology incompatibility) versus explicitly labeled Section 5 Numerical Evaluations & Empirical Observations (8 pure SE chains, three-tier hierarchy, 5-loop $(-1)^{n_{vI}}$ sector sums, crossing-sign table, rough `~1.17` heuristic, Sets I–VI hierarchy).
  - Fixed the issue summary and theorem statement so it explicitly includes the higher-loop subtraction constants $\Delta U_k(\rho)$ for general graphs containing $k \ge 2$ UV subgraphs.
  - Reclassified `Claim` cleanly from `full solution` to `partial result` across `proof.md`, `README.md`, `new_title.txt`, `new_issue_body.md`, and `recheck_comment.txt`, and updated `verify_all.py` + `verification_output.txt` to match 100%.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13169#issuecomment-8205209054) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/742804f4b21ad992f095488dc696275cc28d233f/problems/high-energy/PC-012654-five-loop-qed-sign-cancellations). I distinguish changed subgraph operations, give all three reference amplitudes with their source, and replace the grid minimum by a global candidate calculation for the surrogate.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
