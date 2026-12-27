# Research & Verification Log — PC-15468 (Quantum Composable Coin-Toss Extension)

## 1. Problem Identification & Literature Inspection
- **Problem:** Physics Commons `PC-15468` (`PC-015468`), posed in Portmann and Renner, *Security in Quantum Cryptography*, Rev. Mod. Phys. **94**, 025008 (2022), `arXiv:2102.00021`, Section IV.C.2 (*Coin flipping*).
- **Primary sources opened and examined:**
  - Portmann & Renner (2022), `arXiv:2102.00021` (full LaTeX source: `other_tasks.tex` lines 470–620, 690–800; `security.tex` lines 1–250, 600–1281; `open.tex`; `bibliography.tex`).
  - Seiler & Maurer (2016), *On the Impossibility of Information-Theoretic Composable Coin Toss Extension*, ISIT 2016, pp. 3058–3061 (full 4-page PDF).
  - Demay & Maurer (2012), *Common Randomness Amplification: A Constructive View*, ITW 2012, pp. 35–39 (full 5-page PDF).
  - Demay & Maurer (2013), *Unfair Coin Tossing*, ISIT 2013, pp. 1556–1560 (full 5-page PDF).
  - Vilasini, Portmann & del Rio (2019), *Composable Security in Relativistic Quantum Cryptography*, New J. Phys. **21**, 043057, `arXiv:1708.00433` (LaTeX source: `results.tex`, `appendix_proofs.tex`).
  - Hofheinz, Müller-Quade & Unruh (2006 / 2018), *On the (Im-)Possibility of Extending Coin Toss* (author publication pages & abstracts).
- **Live duplicate check:** Unfiltered GitHub search on `OpenRSI-Foundation/physics-commons` confirmed zero existing issues for `"PC-15468"` or `"PC-015468"`.

## 2. Mathematical Development & Adversarial Self-Audit
1. **Lifting Seiler–Maurer (2016) to Arbitrary Quantum Interactive Systems (Theorem 1):**
   - Identified the exact classicality assumptions in Seiler & Maurer (2016): classical random systems with conditional probability distributions over message histories and classical sampling of conditioned simulator instances.
   - Observed that in the Constructive Cryptography model $[CT_m \mid \leftrightarrow_Q]$, querying `get_seed` occurs prior to any quantum channel input and yields a classical outcome $X \in \{0, 1\}^m \cup \{\bot\}$, while buffering any initial quantum message $M_0$ (resp. $N_0$) preserves full quantum coherence.
   - Formulated the four-distinguisher chain $(D, D', D_{\mathrm{seed}}, D'')$ directly in terms of quantum combs / causal boxes and density operators $\rho^{(x)}_{Y_{\mathrm{box}}, F_{\mathrm{out}}, M_0, R_\sigma}$:
     - $D'$ confirms $\sum_{x \in \{0,1\}^m} p_X(x) q(x) \ge 1 - \varepsilon_{\mathrm{corr}} - \varepsilon_B$, absorbing any stall/abort event $X = \bot$ cleanly without extra error.
     - $D_{\mathrm{seed}}$ reweights $p_X$ to uniform $2^{-m}$, giving $2^{-m}\sum_x q(x) \ge 1 - \varepsilon_{\mathrm{corr}} - 2\varepsilon_B$.
     - $D''$ prepares $\rho^{(x')}$ locally as a CPTP map (no cloning or rewinding of $T$), interacts $\mathcal{M}_{\mathrm{rem}}^{(x')}$ coherently with $T$, and uses immutability of the classical registers $(Y_{\mathrm{box}}, Y'_{\mathrm{box}})$ under arbitrary post-seed quantum interactions to prove $\Pr[D''(\tau CT'_n \phi) = 1] \le 2^{-(n-m)}$.
   - Derived the asymmetric trade-off $\varepsilon_{\mathrm{corr}} + 2\varepsilon_B + \varepsilon_A \ge 1 - 2^{-(n-m)}$ (and symmetric counterpart), yielding $\varepsilon \ge \frac{1 - 2^{-(n-m)}}{4} \ge \frac{1}{8}$, plus Corollaries 1a (unfair $CT'_m$), 1b ($p$-biased $CT'_{n,p}$), 1c (general min-entropy amplification), and Proposition 1 (tightness bracket $\frac{\Delta}{4} \le \varepsilon^*(m, n) \le \frac{\Delta}{2}$ via the 1-message split-seed protocol and its honest-abort improvement).
2. **Adversarial Attack Testing — Synchronized / Delayed Coin Toss $CT_m^{\mathrm{sync}}$ (Theorems 2 & 3):**
   - Tested candidate quantum counterexamples using pre-seed entanglement distribution (Protocol Q1: EPR basis switching; Protocol Q2: EPR blocks + classical XOR mask; cut-and-choose BB84 testing).
   - Discovered that while EPR basis switching achieves $\varepsilon_{\mathrm{corr}} = \varepsilon_B = 0$ (and EPR + XOR mask achieves $\varepsilon_{\mathrm{corr}} = \varepsilon_A = 0$), the opposite simulator always fails by at least $1 - 2^{-(n-m)}$ due to quantum no-signaling.
   - Proved **Theorem 2** for arbitrary multi-round quantum pre- and post-communication in $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ via the unconditioned distinguisher $D_{\mathrm{post}}$: $\varepsilon \ge \frac{1 - 2^{-(n-m)}}{2^m + 2} > 0$ ($\ge \frac{1}{8}$ at $m = 1$).
   - Proved **Theorem 3** for arbitrary one-sided quantum pre-communication in $[CT_m^{\mathrm{sync}} \mid \leftrightarrow_Q]$ via Uhlmann's theorem (constructing local isometries $V_x : E_0 \to E_2'$ with global pure-state trace distance $\le \sqrt{2\varepsilon_B - \varepsilon_B^2}$) combined with quantum no-signaling operator dominance ($\sigma_{E_0}^{(y', x')} \le \rho^{\mathrm{real}}_{E_0}$), giving the $(m, n)$- and round-independent universal floor $\varepsilon \ge \frac{5 - \sqrt{15}}{20} \approx 0.05635$.
   - Audited multi-round comb-Uhlmann attempts for two-sided pre-communication in $CT_m^{\mathrm{sync}}$, caught the $y'$-dependence of $\rho^{\tau, (y')}_{E_0}$ (which would introduce a $2^m\sqrt{2\varepsilon}$ factor), and documented the exact scope transparently.

## 3. Standalone Verification
- Wrote `verify_all.py` covering 6 independent test suites (analytical identities & tightness, negative control at $n = m$, exact density-matrix audits of Protocols Q1 & Q2, 100-trial randomized entangled quantum-comb audit of Theorem 1's four-distinguisher chain, and 60-trial SVD Uhlmann-isometry + no-signaling audit of Theorem 3).
- Executed `verify_all.py` with single-threaded BLAS; all 6 suites passed cleanly with machine-precision agreement (`verification_output.txt`).
