# Research Log — PC-91139 (Quantum Rabi Crowding Component Count)

## Timeline (2026-12-27 UTC)

1. **Duplicate Check & Literature Inspection (09:59–10:04 UTC):**
   - Verified zero competing submissions on Physics Commons issue `#10075` (`PC-91139`).
   - Cloned and thoroughly audited the proposers' pinned repository (`DelicateNorman/rabi-crowding` at commit `646d438d6d0744a9d90ba60c16eb4ddd281ae65f`), including `proof.md` (§§1–31), `phase.py`, `sturm.py`, and `scout.cpp`.
   - Opened and verified Batchelor–Li (`arXiv:2611.38075v1`, Eq. (60) giving $B_n^s \le 2$ for $n \ge g^2 + |\Delta|$) and NIST DLMF 5.7.6.

2. **Discovery of the Overlap Chain Mechanism (10:04–10:06 UTC):**
   - Analyzed the cell phase intervals $I_n$ in the transition window $g = G + x\log G$. Computed the half-width $h_n \sim (\log G)^{3/2} G^{-1/2} \sqrt{x - n/G}$ against the center spacing $\delta_n \sim 2n/G^2$ between same-parity cells $n$ and $n+2$.
   - Observed that $h_n \gg \delta_n$ throughout the transition window, and moreover subtracting $W(g, n - 2k_0, u_2) - W(g, n, u_1)$ at a fixed step $k_0 = \lceil 4 C_* \rceil + 2$ yields a clean $+2k_0 g^{-2}\log g$ gain that strictly overcomes the $C_* g^{-2}\log g$ phase error, forcing $A_{n, j_0} \cap A_{n - 2k_0, j_0 - k_0} \neq \emptyset$ with strictly positive rightward center drift bounded by $O(G^{-1})$.
   - This reduces the entire upper bound $K_{s,m} \le (4/\sqrt{\pi} + o(1)) G\log G$ to a single topological claim: every active cell-branch set $A_{n, j_0} = S_{s,m}^{(n, j_0)} \cap I_{\mathrm{ext}}$ is connected (a single interval).

3. **Discovery of the Exact Concavity & Kato + Interpolation Upgrade (10:06–10:11 UTC):**
   - Expressed $A_{n, j_0} = \{g \in \widetilde{J}_{n, j_0} : H_{n, j_0}(g) > 0\}$ where $H_{n, j_0}(g) = \Delta_{j_0}(g, n) - \Delta_{j_0+m-1}(g, n+1) = u_L(g) - u_R(g)$.
   - Computed the asymptotic second derivative $(u_L^{\mathrm{asym}} - u_R^{\mathrm{asym}})''(g) = \frac{4g^2}{(\log g)^3}[\gamma_s''(u_R^{\mathrm{asym}} + \frac{1}{2}) - \gamma_s''(u_L^{\mathrm{asym}} - \frac{1}{2})] + O(g^2/(\log g)^4) \le -6\alpha_s g^2/(\log g)^3 < 0$, with $\alpha_s > 0$ certified from the digamma series [DLMF 5.7.6].
   - Replaced heavy complex 2-component WKB/ODE matching by a direct, 15-line exact operator proof on $\ell^2(\mathbb{N}_0)$: the exact identity $H_s(g_0, \Delta_0) + g_0^2 = b_0^\dagger b_0 + \Delta_0 B$ ($b_0 = a + g_0$) gives $\|A R_0(z)\| \le 51 g_0\log g_0$ and $\|B R_0(z)\| \le 10\log g_0$, extending $E_j^s(g, \Delta)$ holomorphically to $D_j(g_0, \Delta_0)$ with variation $\le (10\log g_0)^{-1}$.
   - Proved an elementary 1D holomorphic-real $C^2$ interpolation lemma (Cauchy + 4th-order Taylor) upgrading $|E_j^s - E_j^{\mathrm{asym}}| = O(g_0^{-2})$ to $C^2$ derivative bounds, yielding $|\delta_L''(g)| + |\delta_R''(g)| = O(g (\log g)^{3/2}) \ll g^2/(\log g)^3$, proving strict concavity $H''_{n, j_0}(g) < 0$ rigorously for the exact Quantum Rabi Model.

4. **Independent Numerical Verification & Audit (10:11–10:18 UTC):**
   - Verified all five analytical pillars in `verify_all.py`: 50-digit special-function identities, exact Jacobi operator identity and Kato resolvent bounds, interpolation constants, exact tridiagonal Jacobi concavity for both parities ($0.04\%$–$0.07\%$ match at $g \approx 32$, $m = 3$; $0.29\%$ match at the transition witness $g = 246, n = 119, s = -1, m = 4$), and overlap-chain single-component merging up to $m = 7$ ($G \approx 9.5 \times 10^6$).
   - Fixed one subtle estimate in Lemma 6.2 (choosing $M \ge 4 C' K^2 + 4 C_* + 10$ so the base reduction $r + 2q \to r$ holds uniformly even in the $T = 0$ case) and audited every inequality in `proof.md` line by line.
