# Work Log: PC-91154

- **Problem:** PC-91154 — *How do rare mergers between growing drops shift the first large drop's arrival time?* (Physics Commons issue #10088)
- **Date:** 2026-12-27 UTC
- **Contributor:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

## Chronological Summary

1. **Duplicate Check & Literature Inspection (11:21–11:24 UTC):**
   - Verified zero competing solutions on `OpenRSI-Foundation/physics-commons` for `PC-91154` / `91154`.
   - Inspected GitHub issue #10088 and fetched the proposer's pinned materials at `DelicateNorman/rain-seeds` commit `681bf3258961aee374c49fe106b8b953c002dd57` (`README.md`, `proof.md`, `coefficients.py`, `histories.py`, `cloud.py`), as well as the submission template `.github/ISSUE_TEMPLATE/submit-solution.yml`.
   - Opened Wilkinson's preprint (`arXiv:2207.14084v1`) to verify the sedimentation kernel citation.

2. **Threshold Reduction & Large-Deviation Diagnosis (11:24–11:30 UTC):**
   - Established that at the saddle-point tilt $s \sim a_\infty L^{4/3}$ ($a_\infty = (\sqrt{8}/\pi)^{4/3}$), the remaining collector time above $b_1 = \lceil L^5 \rceil$ has untilted mean $O(L^{-5/3}) = o(1/s)$, yielding $F_{b_1}(t + h/s) \sim F_b(t + h/s)$ and reducing the mesoscopic threshold $b = \lceil \sqrt{N} \rceil$ to $b_1 = \lceil L^5 \rceil$ once monomer depletion $1 - f = O_{\mathbb{P}}(L^{-5/3})$ is controlled.
   - Tested numerically whether macroscopic two-drop mergers $(\alpha L, \beta L)$ at intermediate time $\theta t$ could beat the single-collector large-deviation cost $I_\infty(t) = 1$; confirmed strict positivity of excess cost across all $(\alpha, \beta, \theta)$ and diagnosed the exact cause of free-history divergence above $L^{4/3}$ (missing nonmonomer loss terms create spurious $e^{\eta b}$ growth, whereas keeping survival cancels $\eta$ to leave $\sum_{i \ge J} 2 \eta s / k_i = O(J^{-1/3})$).

3. **Proof Construction & Gap Closure (11:30–11:42 UTC):**
   - Developed the truncated-time Chernoff envelope $P_j(\sigma) = \inf_{\gamma \in [\sigma, s]} e^{(\gamma - \sigma) T} p_j(\gamma)$ and two-stage uniform bound up to $2 b_* = 2 \lceil C_* L \rceil$: Stage 1 ($j \le 10^{-8} L$) uses $\gamma_0(j) \ge 10 k_j$ with the gamma-moment bound, and Stage 2 ($c_0 L < j \le 2 C_* L$) uses exact Laplace splitting $(\frac{i}{j}\gamma, \frac{l}{j}\gamma)$ with explicitly negative continuum exponent $E_2 < 0$.
   - Discovered the strict concavity of $\beta \mapsto I_\beta(t_0)$ via the envelope theorem and constructed the monotone static-bath dominating chain $\overline{M}$ on $\{b_*, \dots, b_1\}$ ($C_* \ge 500$), proving $\overline{p}_{j, b_1}(s)/p_{j, b_1}(s) \to 1$ via a two-line backward induction and deriving the exact Dynkin Master Inequality for both the $b_1$-removed and $b$-removed systems.
   - Caught and fixed two subtle technical points during internal referee audit:
     1. Avoiding any $\sqrt{L}$ Markov loss or truncation-bias bug on Zone-1 arrival histories by decomposing Zone-1 canonical spines into four exact cases (Main $Q_{\le J}$, Case A with $F_{j_1, b_*}$, Case B with $F_{\lfloor b_*/4 \rfloor, j_2 - 2}$, and Case C where weight is $O(L^{-2/3})$ so plain Markov loses only $\sqrt{L}$ to yield $O(L^{-1/6}) \to 0$).
     2. Avoiding any $L^2$ union-bound inflation on $\bar{\rho}_3, \dots, \bar{\rho}_{15}$ by using an $L^{1/6}$ Markov multiplier on $3 \le l \le 15$ and $L^2$ on $16 \le l < b_*$.
     3. Using purely analytic bounds in Lemma 4.1(2) ($I_{C_*}(t_0) \ge 1 - 3 a_\infty C_*^{-1/3} > 0.67$) and confirming $N \bar{\rho}_{b_* - 1} \ge N^{\varepsilon(C_*)/2} \to \infty$ for every fixed $C_* \ge 500$.
   - Constructed the canonical-spine token coupling $\underline{X}_J^{\mathrm{spine}}(T \wedge \sigma_{\mathrm{bulk}}) \le X_{\mathrm{hit}}^{(b_1)}(T \wedge \sigma_{\mathrm{bulk}})$ and deterministic potential bounds $\Phi_{\mathrm{mid}}, \Phi_{\mathrm{high}}$, completing the first-moment sandwich and physical-time passage to $b = \lceil \sqrt{N} \rceil$.

4. **Independent Verification & Packaging (11:42–11:50 UTC):**
   - Wrote `verify_all.py` (7 independent verification suites covering kernel bounds, saddle-point integrals and threshold equivalence, genealogy recursion $D_{250}^{(r\le 6)}(a_\infty) \in (4.28212, 4.28213)$, Lemma 3.1/4.1 analytic inequalities, exact Zone-2 backward-equation matrix verification, exact CTMC generator check matching `(50, 4, 8)` and verifying the Dynkin Master Inequality to machine precision, and 20,000 exact Gillespie trajectories confirming canonical-spine dominance and both deterministic potential bounds).
   - Executed `verify_all.py` with zero warnings and 7/7 checks passing in ~3.9s.
   - Ran repository CI (`scripts/check_repo.py`), SHA-256 checksum validation, zero-leak privacy audit, and live duplicate check before pushing and submitting.
