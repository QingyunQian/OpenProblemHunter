# Research and Verification Log — PC-90950

## 2026-12-26

1. **Problem & Literature Intake:**
   - Read PC-90950 statement verbatim and confirmed zero existing solution submissions on GitHub.
   - Inspected Wang (2026) pinned manuscripts (`odd-order-stabilizers/paper.tex`, `semi-local-two-factor/paper.tex`, `fixed-weyl-twirl/paper.tex`, `large-three-primary/paper.tex`, `weighted-fiber-variance/paper.tex`, `coprime-kernel-collapse/r269.tex`, and repository overview).
   - Opened and inspected primary references: Appleby (2005, `quant-ph/0412001`), Zhu (2010, `1003.3591`), Zhu–Teo–Englert (2010, `1008.1138`), and Appleby–Flammia–Kopp (2025, `2501.03970`, §3.3.2 & stability groups).

2. **Exploratory Diagnostics & Breakthroughs:**
   - Tested $C_3 \times C_3$ feasibility in $d = 18 = 9 \cdot 2$ ($\dim V_\chi = 4$): observed hard frame-potential barrier ($\text{min loss} \approx 0.2594$), whereas Zauner $C_3$ in $d = 18$ ($\dim = 7$) and cyclic $C_9$ in $d = 19$ ($\dim = 3$) converged to $< 10^{-14}$ (and $< 10^{-29}$ under Levenberg–Marquardt).
   - Tested balanced 3-factor prime-to-3 cases: on cyclic $d = 140 = 4 \cdot 5 \cdot 7$ ($\dim V_\chi = 18$), Levenberg–Marquardt remained bounded above $0.414$; on non-cyclic $(2, 5, 5)$ ($d = 50$, $\dim = 8$), LM reached loss $0.0576$.
   - **Key structural discovery (Theorem E):** Tested the exact local diagonal group $E = \langle U_2 \otimes U_2^\dagger \otimes I_2,\, I_2 \otimes U_2 \otimes U_2^\dagger \rangle \cong C_3 \times C_3 \le \mathrm{SL}(2, \mathbb{F}_2)^3$ on the three-qubit space $\mathbb{C}^2 \otimes \mathbb{C}^2 \otimes \mathbb{C}^2$ with $\mathrm{WH}(2)^{\otimes 3}$ and found an exact WH-SIC fiducial (Hoggar SIC), simplifying cleanly to the Gaussian-integer vector $\psi_{\mathrm{Hoggar}} = \frac{1}{\sqrt{12}}(2, 1+i, 1+i, 0, 1+i, 0, 0, -1+i)^\top$.
   - **Key analytic breakthrough (Theorems A–D):** Derived the **Cross-Factor Weyl-Contracted Norm Identity** $\operatorname{Tr}(\sigma_M(u)^\dagger \sigma_M(u)) = \frac{M}{AM+1}$ ($u \neq 0$) for coprime $d = AM$. Applying this to $D_u = Z_A^t$ ($A = 3^e, t = 3^{e-1}$) for any rank-one principal order-$3$ element $(P_A, U_M)$ yielded the exact positive-operator identity
     $$\operatorname{Tr}(\rho_{M,0}^2) + \operatorname{Tr}\bigl((\rho_{M,1} - \rho_{M,2})^2\bigr) = \frac{3M - A}{3(AM+1)},$$
     proving $3^e < 3M$ unconditionally (Theorem B) and, together with fixed-Weyl twirling of $(U_A, I_b)$, yielding $3^e < 3b < 3^e$ — completely proving odd-order cyclicity for **every two-prime-power dimension** $d = p_1^{e_1} p_2^{e_2} \ge 4$ with zero exceptions (Theorem C).
   - Generalized the same contraction average over $T = p^{e-1}(\mathbb{Z}/p^e\mathbb{Z})^2$ to obtain the 4-line principal fiber-collision bound $(p^2 - k_{\max})L \le (k_{\max}-1)p^2 D$ for any odd prime $p$ (Theorem D).

3. **Self-Contained Proof & Independent Verification:**
   - Wrote complete self-contained proof (`proof.md`) covering all foundational lemmas and Theorems A–E.
   - Executed `verify_all.py`: all 7 verification suites passed cleanly on CPU (exact integer/modular checks, explicit $d = 6, 12, 15, 18$ WH-SIC verification of Theorem A to $< 10^{-15}$, all 4,097 two-prime-power dimensions $4 \le d \le 10{,}000$ including all 71 dominant $3$-primary cases, and exact $\mathbb{Q}(i)$ arithmetic check of the Hoggar-SIC witness).
   - Conducted full zero-leak audit and `SHA256SUMS` verification prior to committing and publishing.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9161#issuecomment-8106318381). Partial progress on PC-90950. The numerical exclusions in B, B.1 and B.2 and the closing step in C are consequences of Wang's prior bounds. Theorems A and B supply an alternative derivation. Cyclicity in general composite dimension remains open. The noncoprime three-qubit example and three cyclic purity tests suggest a heuristic about the limitations of these particular tests. No impossibility theorem for second-moment arguments in coprime dimensions is claimed.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
