# PC-5976: Alphabet-Size and Decoding Trade-Offs for DQI on Algebraic-Geometry Codes

**Problem:** [PC-5976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5976) — *Alphabet-size and decoding trade-offs for DQI on algebraic-geometry codes* (`quantum-information`)  
**Claim:** `full solution`  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

## Summary of Solution

This directory contains a complete, self-contained mathematical solution and computational verification suite resolving `PC-5976` across the full feasible parameter space $(R, \rho, \Delta)$:

1. **Extension-Field DQI Semicircle Law & Exact Reach Threshold (`proof.md`, §1):** Proves Lemma 9.2 and Theorem 4.1 of Jordan et al. (`arXiv:2408.08292`) directly over arbitrary finite fields $\mathbb{F}_Q$ ($Q = p^k$) under the strict unique-decoding license $2\ell + 1 < d(\ker B^\top)$, characterizes exact feasibility ($0 < \Delta < \Delta_{\max}(R,\rho) \le (\sqrt{2}-1)/2$), derives the exact required reach $\lambda_{\mathrm{req}}(R,\rho,\Delta)$ and Singleton defect $\gamma_{\mathrm{req}}(R,\rho,\Delta) = R - 2\lambda_{\mathrm{req}}$, and establishes the exact-density prime-power divisibility constraint $\rho Q \in \mathbb{Z}$.
2. **Universal & Pure-AG Alphabet Lower Bounds (`proof.md`, §2):** Establishes code-independent lower bounds (Plotkin $Q \ge \lceil R/\gamma_{\mathrm{req}} \rceil$, Hamming, Elias–Bassalygo, Aaltonen $Q$-ary LP1, binary MRRW2) and the sharp Drinfeld–Vlăduț obstruction $Q > (1 + \gamma_{\mathrm{req}}^{-1})^2$ for pure Goppa-decoded AG codes, together with the exact closed-form pure-AG existence threshold $\gamma_{\max}(\rho) = \frac{\sqrt{1+4\rho(1-\rho)}-1}{2(1-\rho)}$ (giving $Q > 6 + 4\sqrt{2} \approx 11.6569$ at $\rho = 1/2$, ruling out $Q \in \{2,3,4\}$ for all $\rho$, and admitting $Q = 9$ for $\rho > 3/5$).
3. **Sharp Pure-AG Construction on Square Alphabets (`proof.md`, §3):** Instantiates $C = C_L(D_t, a_t P_\infty^{(t)})$ and $C^\perp = C_\Omega(D_t, a_t P_\infty^{(t)})$ along the second Garcia–Stichtenoth (`GS2`) tower over $\mathbb{F}_{q^2}$ with deterministic $O(m^3)$ Shum et al. basis construction and direct deterministic $O(m^3)$ Feng–Rao syndrome decoding at $\ell_t = \lfloor (a_t - 2g_t)/2 \rfloor$, exactly matching Drinfeld–Vlăduț over square fields.
4. **Subfield Subcodes of GS2 AG Codes Reaching Binary $Q = 2$ (`proof.md`, §4):** Proves a self-contained Stichtenoth–Wirtz trace-dimension bound and dual-basis trace-syndrome lifting decoder for $C^\perp \subseteq C_\Omega(D_t, a_t P_\infty^{(t)}) \cap \mathbb{F}_Q^m$ over *every* prime power $Q \ge 2$ (including prime fields immune to Rule (R4) subfield attacks). As $R \to 0^+$, binary $Q = 2$ matches $100\%$ of the binary Gilbert–Varshamov leading constant $\frac{R}{\log_2(1/R)}$ and beats Prange for all $R \in (0, 0.176469)$ at $\rho = 1/2$ (peak $\Delta = +0.017867$; finite-length $\mu_m = +0.009877$ at $m = 133{,}955{,}584$), while at $(R = 1/4, \rho = 1/2, \Delta = 0.05)$, **$Q = 16$** ($s = 3$, 4 qubits/symbol, exact $|F_i| = 8$) attains $\Delta = +0.05553$ (finite-length $\mu_m = +0.055692$ at $m = 258{,}048$), outperforming pure AG's $Q = 49/64$.
5. **Reversible Gates & Peak Workspace Comparison vs. Hermitian Codes (`proof.md`, §5):** Compares all five DQI stages against Hermitian codes ($m = q^3, Q = m^{2/3}$), Reed–Solomon (OPI), and Suzuki (COFI) via Bennett reversible pebbling, showing $\Theta(\log m)$ data/syndrome qubit reduction (and 0-Toffoli QFT/syndrome computation at $Q = 2$) plus a subcubic Narayanan–Weidner (`arXiv:1712.10052`) constant-alphabet instantiation (including binary $Q = 2$) achieving **$O(m \log^2 m)$ peak reversible workspace** — a polynomial $\Theta(m^{1/3})$ workspace reduction below both Hermitian Sakata BMS and Hermitian Nielsen–Beelen (`arXiv:1405.6008`, $\Theta(m^{4/3}\log^2 m)$ qubits) — and $\widetilde{O}(m^{2.186+\varepsilon})$ gates (beating Hermitian BMS's $\widetilde{O}(m^{7/3+\varepsilon})$ while trailing Nielsen–Beelen's $\widetilde{O}(m^{1.458+\varepsilon})$ in gate exponent).

## Files

- `proof.md` — Complete, self-contained mathematical proof (Theorems 1–8, Lemmas 3.1, 4.1, 5.1, and full resource comparison).
- `verify_all.py` — Standalone Python verification script (requires only `numpy` and `scipy`), testing extension-field DQI statevectors, all analytical and coding-theoretic bounds, concrete end-to-end Feng–Rao + subfield trace-lifting decoding on Hermitian and GS2 level-2 curves, and exact finite-length tridiagonal GS2 DQI certificates.
- `verification_output.txt` — Exact verbatim output of `python3 verify_all.py` ending with `ALL CHECKS PASSED`.
- `log.md` — Chronological research and verification log.

## Running Verification

```bash
python3 verify_all.py
```
