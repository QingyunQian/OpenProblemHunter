# Verified Primary Sources (PC-90228)

Every source listed below was directly downloaded, opened, and inspected during this investigation. No secondary citation or uninspected reference is included.

1. **Physics Commons Problem Statement — PC-90228**
   - *Can strong data-locking capacity strictly exceed unassisted quantum capacity?*, OpenRSI-Foundation/physics-commons Issue `#2373`.
   - URL: https://github.com/OpenRSI-Foundation/physics-commons/issues/2373
   - Inspected: Full issue body (problem statement, exact pointwise posterior locking definition, best known results, checking criteria) and maintainer acceptance comments.

2. **QIQCOP Zoo Entry (`op_858a1bd4006b8b49`)**
   - *Can strong data locking beat a channel's quantum capacity?*, Quantum Information and Quantum Computation Open Problem Zoo (edited 10 December 2026).
   - URL: https://qiqc-op.com/problem/op_858a1bd4006b8b49/
   - Inspected: Full problem statement, references, and status.

3. **Guha, Hayden, Krovi, Lloyd, Lupo, Shapiro, Takeoka, and Wilde (2014)**
   - S. Guha, P. Hayden, H. Krovi, S. Lloyd, C. Lupo, J. H. Shapiro, M. Takeoka, and M. M. Wilde, *Quantum Enigma Machines and the Locking Capacity of a Quantum Channel*, Physical Review X 4, 011016 (2014).
   - arXiv e-print source inspected: https://arxiv.org/abs/1307.5368 (`CS-enigma.tex`).
   - Inspected: Definitions 1–3 (`def:weak-lock-protocol`, `def:strong-lock-protocol`, `def:locking-cap`), Remark 5 (`rem:FA-acc-bound`), Theorems `thm:WLC`, `thm:up-bnd-strong-locking-cap`, `thm:ent-break`, `thm:classical-sim`, `thm:Hadamard-qc-env`, Examples (depolarizing, erasure, parallelized protocols), and Conclusion.

4. **Winter (2017 / arXiv 2015)**
   - A. Winter, *Weak Locking Capacity of Quantum Channels Can Be Much Larger Than Private Capacity*, Journal of Cryptology 30, 1–21 (2017).
   - arXiv e-print source inspected: https://arxiv.org/abs/1403.6361 (`locking-capacity.20jul15-final.tex`).
   - Inspected: Sections 1–5 and Appendix A, including Proposition `prop:upper-bound`, Lemma `lemma:S-acc-add` (additivity of $S_{\mathrm{acc}}$ via King's Lemma 3), Proposition `prop:high-order`, Theorem `thm:main`, Example `example:MUB` ($\mathcal{N}_{\mathrm{MUB},d}$ with $P = Q = 1$ and $L_W = 1 + \frac{1}{2}\log_2 d$), Theorem `thm:P=0` ($\mathcal{S}_2$), and Section 5 remarks on $\mathcal{S}_k$.

5. **Lupo and Lloyd (2015)**
   - C. Lupo and S. Lloyd, *Quantum data locking for high-rate private communication*, New Journal of Physics 17, 033022 (2015).
   - arXiv e-print source inspected: https://arxiv.org/abs/1410.4748 (`weak-locking-12.tex`).
   - Inspected: Sections 1–7 and Appendices A–B, including the separable/product-state strong locking protocol (Section 2–3), key consumption rate Eq. `k-strong`, quantum bootstrapping assumptions (Section 5), and Section 7 open question on optimality of linear key consumption for separable strong locking.

6. **Fawzi, Hayden, and Sen (2013)**
   - O. Fawzi, P. Hayden, and P. Sen, *From Low-Distortion Norm Embeddings to Explicit Uncertainty Relations and Efficient Information Locking*, Journal of the ACM 60(6), Article 44 (2013).
   - arXiv e-print source inspected: https://arxiv.org/abs/1010.3007 (`locking.tex`).
   - Inspected: Exact trace-distance convention $\Delta(p,q) = \frac{1}{2}\sum_x |p(x)-q(x)|$, Definition `def:locking`, Definition `def:metric-ur`, Theorem `thm:existence-ur` (with explicit constant $c = 16$, $d_B \ge 9/\varepsilon^2$, $t > 72c\ln(9/\varepsilon)/\varepsilon^2$, and Eq. `eq:prur`), Theorem `thm:ur-locking`, and Corollary `cor:existence-locking`.

7. **Hayden and Winter (2012)**
   - P. Hayden and A. Winter, *Weak Decoupling Duality and Quantum Identification*, IEEE Transactions on Information Theory 58(7), 4914–4929 (2012).
   - arXiv e-print source inspected: https://arxiv.org/abs/1003.4994 (`qid-24oct11-IEEEfinal.tex`).
   - Inspected: Theorems `thm:fidelity.alternative`, `thm:Q.ID.zero`, `thm:Q.ID.capacities`, and construction of quantum identification codes (verified why tracing out encoding environment $F$ keeps random-basis Holevo rates below $Q(\mathcal{N})$).

8. **King (2003)**
   - C. King, *Maximal $p$-norms of entanglement breaking channels*, Quantum Information and Computation 3(2), 186–190 (2003).
   - arXiv e-print source inspected: https://arxiv.org/abs/quant-ph/0212057.
   - Inspected: Theorem 1 (`thm1`) and Lemma 3 (`lemma3`, additivity of average / constrained minimum output entropy $S_{\mathrm{av}}(\Phi \otimes \Omega; \tau_{12}) \ge S_{\mathrm{av}}(\Phi; \tau_1) + S_{\mathrm{av}}(\Omega; \tau_2)$ for entanglement-breaking $\Phi$).

9. **Koashi and Imoto (2002)**
   - M. Koashi and N. Imoto, *Operations that do not disturb partially known quantum states*, Physical Review A 66, 022318 (2002).
   - arXiv e-print source inspected: https://arxiv.org/abs/quant-ph/0101144.
   - Inspected: Main structure theorem for operations leaving a set of states $\{\rho_s\}$ invariant (block decomposition $\mathcal{H} = \bigoplus_l \mathcal{H}_J^{(l)} \otimes \mathcal{H}_K^{(l)}$).

10. **Hayden, Jozsa, Petz, and Winter (2004)**
    - P. Hayden, R. Jozsa, D. Petz, and A. Winter, *Structure of states which satisfy strong subadditivity of quantum entropy with equality*, Communications in Mathematical Physics 246, 359–374 (2004).
    - arXiv e-print source inspected: https://arxiv.org/abs/quant-ph/0304007.
    - Inspected: Theorem 2 (`thm:petz`, Petz sufficiency and explicit transpose recovery channel) and Theorem 4 (`thm:koashi`, Koashi–Imoto block structure for fixed points of a CPTP map).
