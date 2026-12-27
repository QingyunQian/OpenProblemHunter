# Research & Verification Log — PC-13375 (PC-013375)

**Problem:** Reuse of enrollment challenges in entanglement-based PUF authentication (`PC-13375` / `PC-013375`).  
**Contributor:** Qingyun Qian (`https://github.com/QingyunQian`).

## Chronological Summary

1. **Duplicate Check & Primary Literature Retrieval:**
   - Verified zero existing submissions or competing issues on `OpenRSI-Foundation/physics-commons` for both `PC-13375` and `PC-013375`.
   - Downloaded and inspected the full LaTeX sources of all three referenced papers:
     - Goswami, Doosti, and Kashefi, *Hybrid Authentication Protocols for Advanced Quantum Networks* (`arXiv:2504.11552`, v2 Feb 2026) — exact specifications of Protocol 1 (Offline Bell-pair), Protocol 2 (Online HEPUF), Definitions 1–3, Lemma 1, and Theorems 1–4.
     - Chakraborty, Doosti, Shen, and Kashefi, *Quantum Lock: A Provable Quantum Communication Advantage* (`arXiv:2110.09469`, *Quantum* 7, 1014 (2023)) — HLPUF challenge-reusability definition and proof (`ap:reusability` and `ap:ch-reusability`, Theorem 2).
     - Battarbee, Goswami, Kashefi, and Doosti, *Authentication in Quantum Networks* (`arXiv:2606.30636`, June 2026) — Section 5 (`sec:identification`) noting challenge reusability of the entanglement-based protocols remains open.

2. **Exact Reduction of Protocol 2 (Online HEPUF) & Discovery of $r = 1$ Replay and Optimal Causal Qutrit Attack:**
   - Derived the exact HEPUF collapse: after $\mathtt{mode} = 2$ announces $b^{(s)}$, $V_j^{(s)}$ collapses to $H^{y_j^1}|y_j^2 \oplus b_j^{(s)}\rangle$, and Pauli-$Y^{b_j^{(s)}}$ deterministically removes $b_j^{(s)}$ simultaneously in both $Z$ and $X$ bases.
   - Immediately obtained the exact $r = 1$ verbatim replay attack ($P_{\mathrm{imp}} = 1$) for a single rejected session or off-band prover query (since Protocol 2 omits a quantum lock).
   - Formulated the all-$k$-accepted active network adversary problem as a causal $k \to k+1$ BB84 quantum comb.
   - Numerical comb duality and Cayley-unitary primal optimization revealed exact rational optima $3/4, 5/6, 7/8, 9/10, 11/12, 13/14 = \frac{2k+1}{2k+2}$ for $k = 1, \dots, 6$, along with the exact $k = 2$ Jucys–Murphy dual certificate $Z_2 = \frac{5}{48}(I + \mathrm{SWAP}_{A_1 A_2} + \mathrm{SWAP}_{B_1 A_2})$.
   - Discovered the explicit closed-form qutrit rotation $R(\theta_s) = \exp(\frac{\theta_s}{\sqrt{2}} G)$ with $N = (k+1)(2k+1)$ and $\tan(\theta_s/2) = \frac{\sqrt{2}}{\sqrt{N-s(s-1)}+\sqrt{N-s(s+1)}}$, proving exact achievability $\big(\frac{2k+1}{2k+2}\big)^m$ for all $k \ge 1$, $m \ge 1$, and all $\delta$.
   - Discovered the matching exact upper bound via coherent $D_4$-twirling, closed-form Bellman dual recursion on canonical triples $(a, b, g)$, Möbius fixed-ratio solution $\tilde{\gamma}_j = 1 + \frac{1}{k-j}$, convex bias decomposition, and tensor-power quantum-comb duality, proving $\max P_{\mathrm{joint}} \le \big(1 - \frac{(1-2\delta)^2}{2(k+1)}\big)^m$ (zero gap at $\delta = 0$) against all coherent $m$-qubit causal quantum adversaries.
   - Analyzed the receipt-before-$\mathtt{mode} = 2$ causality barrier (Order B): discovered the explicit **Pairwise Phase-Kickback Attack** canceling $(-1)^{y^2}$ with zero rejection on even sessions, achieving $\big(\frac{\lfloor (k-1)/2 \rfloor}{\lfloor (k-1)/2 \rfloor + 1}\big)^m$ and proving the $\Theta(m)$ linear reuse threshold persists even under Order B.

3. **Complete Analysis of Protocol 1 (Offline Bell-Pair Protocol) Across All Entanglement Assumptions:**
   - Ideal session-bound $|\Phi^+\rangle^{\otimes m}$: proved zero transcript/verdict leakage under active classical tampering and exact $P_{\mathrm{imp}} = 2^{-m}$ for arbitrary $k, r, \delta$ (Theorem 1A), while identifying the $r = 1$ pre-query desynchronization attack on unauthenticated pre-shared pools (Proposition 1B).
   - Imperfect product-fidelity Bell pairs ($F(\rho_{V_j P_j}, \Phi^+) \ge 1-\epsilon$): proved the exact tight monogamy bound $\big(\frac{1}{2} + \sqrt{\epsilon(1-\epsilon)}\big)^m$ via Tomamichel–Renner + classical $H_{\max}$ factorization + Jensen concavity (and elementary anticommuting-Pauli proof for $m=1$), rigorously sharpening Theorem 2 of `arXiv:2504.11552` (Theorem 1C). Constructed explicit correlated marginal-fidelity attacks achieving $P_{\mathrm{imp}} \ge \frac{4}{3}\epsilon$ ($r=1$) and $P_{\mathrm{imp}} \ge 2\epsilon$ (known $y$) (Proposition 1D).
   - Completely untrusted entanglement channel: proved $r = 1 \implies P_{\mathrm{imp}} = 1$ (Theorem 1E), and for $r = 0$ ($k$ all-accepted sessions) discovered the **Zero-Rejection Exponential Amplifier** achieving $\big(\frac{2^k}{2^k + 2 - \sqrt{2}}\big)^m$ together with the matching Bures-distance recursion + parallel comb duality upper bound $\big(1 - \frac{1-2\delta}{(3+2\sqrt{2})(2^{k+1}-1)+1}\big)^m$, establishing the sharp logarithmic reuse threshold $k = \Theta(\log m)$ (Theorem 1F).

4. **Independent Verification & Packaging:**
   - Built standalone script `verify_all.py` covering end-to-end quantum circuit simulations of every attack, direct PSD eigenvalue checks of all dual certificates, 10,000-trial complex stress tests of every step lemma, and $k = 0$ baseline checks.
   - Executed `verify_all.py` cleanly (`ALL VERIFICATION CHECKS PASSED.`), recorded `verification_output.txt`, generated redacted session trajectory and `SHA256SUMS`, verified `scripts/check_repo.py` (`ALL CHECKS PASSED`), and ran strict zero-leak audit.
