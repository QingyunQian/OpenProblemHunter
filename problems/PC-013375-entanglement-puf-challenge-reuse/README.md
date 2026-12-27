# PC-13375 (PC-013375): Reuse of Enrollment Challenges in Entanglement-Based PUF Authentication

**Contributor:** Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)  
**Problem:** [Physics Commons PC-13375](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13375)  
**Primary Sources:** `arXiv:2504.11552` (DOI `10.1088/2058-9565/aea927`), `arXiv:2110.09469`, `arXiv:2606.30636`  
**Result:** **Complete Resolution (Both Offline and Online Variants Settled with Sharp Matching Bounds and Explicit Quantum Attacks).**

## Overview

We completely resolve enrollment-challenge reusability for both Goswami–Doosti–Kashefi entanglement-based hybrid PUF authentication protocols (`arXiv:2504.11552`) when the verifier reuses the same enrolled challenge $x$ (fixed CPUF response $y = f(x)$, bias $\delta \in [0, 1/2)$, $m$ bipartite pairs per session) across $k$ accepted and $r$ rejected (or adversary-initiated) earlier sessions, with fresh entanglement per session:

1. **Offline Bell-Pair Protocol (Protocol 1):**
   - **Trusted ideal $|\Phi^+\rangle^{\otimes m}$ with session-bound allocation (Theorem 1A):** Unlimited reuse ($k, r \ge 0$ arbitrary, any bias $\delta \in [0, 1/2]$); zero information about $y$ leaks from classical transcripts or verdicts, and $P_{\mathrm{imp}} = 2^{-m}$ holds even if $y$ is public. Conversely, on an unauthenticated pre-shared pool without session-bound allocation, a single pre-query ($r = 1$) yields $P_{\mathrm{imp}} = 1$ (Proposition 1B).
   - **Imperfect Bell pairs with product per-pair fidelity $F(\rho_{V_j P_j}, \Phi^+) \ge 1 - \epsilon$ (Theorem 1C):** Unlimited reuse with the **exact tight monogamy bound** $P_{\mathrm{imp}} \le (\frac{1}{2} + \sqrt{\epsilon(1-\epsilon)})^m$ for all $k, r \ge 0$, all $\epsilon \in [0, 1/2]$, and arbitrary coherent purification $E$ — strictly sharpening and closing the continuity-bound step of Theorem 2 in `arXiv:2504.11552`. Under **correlated marginal fidelity** only (Proposition 1D), exponential decay in $m$ breaks once $x$ is reused ($P_{\mathrm{imp}} \ge \frac{4}{3}\epsilon$ after $r = 1$ rejected session; $P_{\mathrm{imp}} \ge 2\epsilon$ once $y$ is learned).
   - **Untrusted entanglement channel (Theorems 1E & 1F):** A single rejected/fake-$\mathcal{V}$ session ($r = 1$) breaks the protocol completely ($P_{\mathrm{imp}} = 1$ via $|\Phi^+\rangle_{EP}$ intercept-replay). Under strict abort-on-rejection ($r = 0$, $k$ accepted sessions), reuse exhibits a **sharp logarithmic threshold $k = \Theta(\log m)$**:
     $$
     \left(\frac{2^k}{2^k + 2 - \sqrt{2}}\right)^m \;\le\; \max_{\mathcal{A}} P_{\mathrm{joint}}^{\mathrm{off,untr}}(k, m, \delta) \;\le\; \left(1 - \frac{1 - 2\delta}{(3 + 2\sqrt{2})(2^{k+1} - 1) + 1}\right)^m \qquad (k \ge 1),
     $$
     established by an explicit **Zero-Rejection Exponential Amplifier** (lower bound) and a matching Bures-distance recursion lifted by parallel quantum-comb duality (upper bound).

2. **Online HEPUF Protocol (Protocol 2):**
   - **Pauli-$Y$ collapse reduction & $r = 1$ break (Lemma 3.1 & Theorem 2A):** After $\mathcal{P}$'s $\mathtt{mode} = 2$ measurement announces $b^{(s)}$, $V_j^{(s)}$ collapses to $H^{y_j^1}|y_j^2 \oplus b_j^{(s)}\rangle$, and $Y^{b_j^{(s)}}$ deterministically removes $b_j^{(s)}$ simultaneously in both $Z$ and $X$ bases. Because Protocol 2 has no quantum lock authenticating $\mathcal{V} \to \mathcal{P}$, a single rejected session or a single off-band query to $\mathcal{P}$ yields $P_{\mathrm{imp}} = 1$ via verbatim replay $(V^{(1)}, b^{(1)})$. Against a purely passive classical eavesdropper (Proposition 2B), unlimited reuse holds with the exact single-session bound $\big(\frac{1}{2}+\delta\sqrt{\frac{1+4\delta^2}{2}}\big)^m$.
   - **Active quantum adversary with $k$ accepted sessions ($r = 0$, no off-band queries) — Exact Zero-Gap Theorem (Theorem 2C):** Under verbatim Protocol 2 (Order A), we prove the **exact zero-gap formula** at $\delta = 0$ and matching general-bias bounds against arbitrary coherent multi-qubit quantum adversaries:
     $$
     \left(\frac{2k + 1}{2k + 2}\right)^m \;\le\; \max_{\mathcal{A}} P_{\mathrm{joint}}^{\mathrm{on}}(k, m, \delta) \;\le\; \left(1 - \frac{(1 - 2\delta)^2}{2(k+1)}\right)^m,
     $$
     with **exact equality** $\big(\frac{2k+1}{2k+2}\big)^m$ at $\delta = 0$, establishing a **sharp linear reuse threshold $k = \Theta(m)$** (secure for $k = o((1-2\delta)^2 m)$, broken with probability $\to 1$ for $k = \omega(m)$). The lower bound is realized by an explicit 1-qutrit-per-qubit coherent rotation attack; the matching upper bound is proved via coherent $D_4$-twirling, a closed-form Möbius Bellman dual recursion, and tensor-power quantum-comb duality.
   - **Modified Protocol 2 with receipt-before-$\mathtt{mode} = 2$ causality barrier (Theorem 2D, Order B):** Even when $\mathcal{A}$ must deliver $\tilde{V}^{(s)}$ before $\mathcal{P}$ runs $\mathtt{mode} = 2$ and announces $b^{(s)}$ on an authenticated classical channel, an explicit **Pairwise Phase-Kickback Attack** achieves $\big(\frac{\lfloor (k-1)/2 \rfloor}{\lfloor (k-1)/2 \rfloor + 1}\big)^m \ge \big(1 - \frac{2}{k}\big)^m$ for all $k \ge 3$, proving that the sharp threshold remains $k = \Theta(m)$.

## Contents

- [proof.md](proof.md): Complete self-contained mathematical proof of Theorems 1A–1F, Propositions 1B, 1D, 2B, Lemma 3.1, and Theorems 2A–2D.
- [verify_all.py](verify_all.py): Independent Python/NumPy verification suite simulating all quantum attacks, verifying all PSD dual certificates, stress-testing all inequalities, and checking $k = 0$ paper baselines.
- [verification_output.txt](verification_output.txt): Recorded output from running `verify_all.py` (`ALL VERIFICATION CHECKS PASSED.`).
- [log.md](log.md): Chronological research, proof-development, and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Redacted timestamped session trajectory (`pc-trace/1-redacted`).
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for all committed files in this directory.
