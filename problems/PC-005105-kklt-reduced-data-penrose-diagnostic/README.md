# PC-005105: Predicting Spherical AdS Penrose Safety from Reduced Data for Nonsupersymmetric KKLT Vacua

**Problem ID:** `PC-005105` (short ID `PC-5105`)
**Source Problem:** Engelhardt & Nally, *Cosmic Censorship in the Landscape of SUSY-Broken AdS Vacua*, `https://arxiv.org/abs/2611.21722` (2026).

---

## Executive Summary

We give a complete, self-contained resolution of `PC-005105` establishing the exact structural boundary between what local vacuum data cannot decide and what a minimal reduced dataset (local vacuum parameters paired with 1-Lipschitz shell/path geometry and global depth ratio $\Lambda = V_{\min}/V_0$) rigorously certifies — **without solving the full multi-field weak fake superpotential PDE inequality** $V(\phi) \ge 2|\nabla_G P(\phi)|^2 - 3P(\phi)^2$:

1. **Theorem 0 (Non-Sufficiency of Purely Local Data & Depth Ratio Alone):** No finite or all-order $C^\infty$ local jet of $(G_{IJ}, V)$ at $\phi_0$ — even supplemented by the global depth ratio $\Lambda = V_{\min}/V_0 > 1$ — suffices to decide spherical AdS Penrose safety or violation. We prove this constructively via an explicit $C^\infty$ identical-jet counterexample pair at $\Lambda = 1.15$ and identify a direct empirical realization in Compactification 4 of `arXiv:2611.21722` (vacua `4i` vs `4j`).
2. **Theorem 1 (Lipschitz Monotonicity, 1-Lipschitz Multi-Field Reduction & Closed-Form Safety Criteria Beyond Global Minima):**
   - We extend the spherical AdS Penrose safety theorem of `arXiv:2611.21722` to **locally Lipschitz** weak fake superpotentials $P$ (removing cut-locus and Calabi–Yau flop-wall smoothness obstructions).
   - Pulling back along **any** 1-Lipschitz coordinate $s : \mathcal{M} \to [0, \infty)$ ($s(\phi_0)=0$, $|\nabla_G s|_{\mathrm{lip}} \le 1$ — canonically geodesic distance $d_G(\cdot, \phi_0)$, the exact tree-level no-scale CY3 Kähler volume coordinate $\chi = \sqrt{2/3}|\ln(\mathcal{V}/\mathcal{V}_0)|$ which satisfies $|\nabla_G \chi|_G \equiv 1$ for every $h^{1,1} \ge 1$, or the DGKT Cayley radius $s_R = \sqrt{R}$) reduces the multi-field PDE inequality to a 1D scalar bound on the lower envelope $\underline{U}(s) = L^2 \inf_{s(\phi)=s}(V - V_0)$.
   - Using the **exact constant-shell propagator** $\Phi(p; u, \Delta s) = p\cosh(\sqrt{3/2}\,\Delta s) + \sqrt{p^2 - 1 + u/3}\sinh(\sqrt{3/2}\,\Delta s)$ (satisfying $2(\partial_{\Delta s}\Phi)^2 - 3(\Phi^2 - 1) \equiv u$ identically for all $u \in \mathbb{R}$), we derive five explicit testable sufficient safety criteria strictly beyond global minima ($\Lambda > 1$): pure geodesic radius (**S1**, $\cosh(\sqrt{3/2}\,s_1) \ge \sqrt{\Lambda}$), barrier-shell rectangle (**S2**), the **Pythagorean AdS–CdL barrier-tension bound** (**S3**, $\sqrt{T_{\mathrm{AdS}}(s_1)^2 + \underline{T}_{\mathrm{barrier}}^2} \ge T_{\mathrm{crit}}(\Lambda)$), the **hyperbolic/quadratic core bound** covering both massive and BF-safe tachyonic false vacua (**S4**), and piecewise-analytic multi-shell propagation (**S5**).
3. **Theorem 2 (Exact Hamilton–Jacobi–Bellman Path Duality, Closed-Form Violation Criteria & Perturbative Anti-D3 Uplift Instability Theorem):**
   - **Part 2A (Exact Path Duality):** Along any unit-speed path $\gamma : [0, s_*] \to \mathcal{M}$ reaching $V(\phi_*) < V_0$, smooth compactly supported (standard-BC), untrapped-exterior ($F(r) > 0$) spherical initial data violating both the Positive Mass Theorem ($M < 0$) and the AdS Penrose Inequality with arbitrarily large positive-mass ratio $\mathcal{R} \in (1, \infty)$ exist **if and only if** the 1D maximal weak fake superpotential along $\gamma$ fails to reach $\sqrt{\Lambda_*}$. The proof derives an exact AM–GM Bellman reduction of the 4D Hamiltonian constraint in logarithmic bubble-wall coordinates $r = R e^x$ that reproduces $2(p')^2 - 3p^2 = L^2 v(s)$ identically.
   - **Part 2B (Closed-Form Violation Criteria):** Upper-bounding $p_{\max}$ via $\Phi$ yields closed-form zero-ODE sufficient criteria for PI violation (**V1** downhill/tachyonic, **V2** two-zone barrier–well box, **V3** exponential barrier tension, **V4** multi-shell supersolution).
   - **Part 2C (Exact Perturbative KKLT Uplift Instability Theorem):** For any massive ($m_0^2 L_0^2 > 0$, $\alpha = 3/\Delta_+ < 1$) supersymmetric AdS precursor connected by a monotone BPS wall ($W \ne 0$, $P_0' > 0$) to a deeper vacuum along which the uplift ratio $\mathcal{U}/P_0$ decreases (such as anti-D3 uplift $\mathcal{U} = \mathcal{V}^{-4/3}$ along increasing volume), the exact $O(Z)$ weak fake superpotential deficit is strictly negative ($\eta(s_*) < 0$), certifying immediate PI violation for every sufficiently small $Z > 0$. Conversely, either a zero crossing of $W$ along the barrier ($\sigma_* < \sigma_{\mathrm{pole}} = \frac{\ln 2A}{2\pi}$) or a tachyonic precursor ($m_0^2 < 0$, $\alpha > 1$) yields an $O(1)$ or $O(Z)$ safety protection.
4. **Theorem 3 (Comprehensive Evaluation Across Four Explicit String Landscapes):**
   - **Two-Instanton Uplifted KKLT (`arXiv:2611.21722` Sec. 4):** Reproduces all published benchmarks and **rigorously resolves BOTH yellow "unresolved" regions** of Figure 6(b) of Engelhardt & Nally (2026) — certifying global 2D PI safety across both the left high-mass false-vacuum band ($\sigma_* \in [0.896, 0.903]$, up to $500\times$ above the global minimum) and the middle single/double-tachyonic band ($\sigma_* \in [0.994, 1.006]$), matching the exact Theorem 2C phase boundaries $\sigma_{\mathrm{pole}} = 0.903483$ and $\sigma_{\mathrm{tach}} = 0.993211$, and constructing explicit smooth compactly supported violating slices with $M < 0$ and positive-mass $\mathcal{R} = 26.8937 \gg 1$.
   - **4-Real-Field $\mathcal{N}=1$ SUGRA + Anti-D3 KKLT on $\mathbb{H}^2 \times \mathbb{C}$:** Explicitly certifies globally bounded 4-field false AdS vacua as globally 4D PI-safe via Criterion S3 without solving any 4D PDE ($p_{\mathrm{Mink}} = 2.8532 > 1.2103$ and $3.6160 > 2.2766$), and certifies both massive and tachyonic 4-field vacua as PI-violating via Theorem 2A with explicit verified bubbles.
   - **8-Field Skew-Whiffed DGKT (`arXiv:2611.21722` Sec. 6):** Applying Criterion S4 on the 1-Lipschitz Cayley radius $s_R = \sqrt{R}$ produces $P_{\mathrm{cosh}} = L^{-1}\min(\cosh\sqrt{R}, \sqrt{25\sqrt{5}/48})$, strictly dominating Engelhardt–Nally's $L^{-1}(1 + R/4)$ by at least $+\frac{7}{48} R^2 > 0$ everywhere and shrinking the compact check ball from $R \le 0.500$ to $R \le 0.156304$ (a $104.7\times$ reduction in 8D Euclidean volume).
   - **All 66 Genuine Calabi–Yau Threefold KKLT Vacua (`arXiv:2611.21722` Tables 1 & 2, Figs. 8a–8c):** Complete census and correlation audit (0/33 violations in single-vacuum compactifications vs 10/33 in multi-vacuum clusters with $N_{\mathrm{vac}} \ge 4$; 2/2 tachyonic vs 8/64 massive), exact necessary upper bounds $s_1 < s_{\mathrm{crit}}(\Lambda)$ and $L\underline{T}_{\mathrm{barrier}} < L T_{\mathrm{crit}}(\Lambda)$ across all 10 explicit violating channels, and the `4i`/`4j` local-degeneracy witness.

---

## Files

- `proof.md` — Complete self-contained mathematical proof and landscape evaluation tables.
- `verify_all.py` — Deterministic 7-suite verification script (NumPy/SciPy, zero warnings).
- `verification_output.txt` — Exact captured stdout from running `verify_all.py`.
- `log.md` — Chronological derivation and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted research trace.
- `SHA256SUMS` — Cryptographic integrity manifest.

## Quick Reproduction

```bash
python3 -B -I -W error verify_all.py
```

*(Uses standard NumPy and SciPy; all 7 suites complete deterministically with exit code 0 and zero warnings.)*
