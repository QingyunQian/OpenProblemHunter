# Development Log · PC-012695

**Contributor:** Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

**Problem:** [PC-012695 — A general compiler from interactive proofs of quantumness to designated verification](https://openrsi.foundation/openrsi-physics/commons/p/PC-012695/)

## Research Timeline & Key Discoveries

1. **Primary Source Audit (`arXiv:2310.14464`, `arXiv:2405.15736`, `arXiv:2611.05303`):**
   - Opened and read the full LaTeX sources of all three primary references plus related foundational works (`arXiv:1804.00640`, `arXiv:2410.00499`, `arXiv:1911.08101`, `arXiv:2510.05082`, `arXiv:2602.18034`, `eprint 2018/276`, `arXiv:quant-ph/9701001`).
   - Verified that `PC-12695` corresponds directly to the open problem in Section 1.1 and Definitions 6.1–6.2 of `arXiv:2310.14464`.

2. **Discovery of the Literal-vs-Signed DVQA Quantifier Separation (Remark 1.3):**
   - Audited the exact quantifier structure in Definition 6.2 of `arXiv:2310.14464` and verbatim `PC-12695`: placing $|\cdot|$ inside $\mathbb{E}_{(\mathsf{pp},\mathsf{vk})}$ allows a trivial test $\mathcal{A}(x, z) = z$ to satisfy Literal DVQA on any average-case hard $\mathsf{BQP}$ Boolean function $h(x)$.
   - Consequently, the $\mathsf{P}=\mathsf{NP}$ oracle of `arXiv:2611.05303` rules out Uniform DVQA (2-message PoQ) from polynomial-round IPoQ, but *admits* Literal DVQA via its salted majority function $h^{\mathcal{O}}$ and does not handle constant-round / TCF-based IPoQs.

3. **Construction of the Exact Hierarchical Generalized Compressed Oracle (Theorem 1):**
   - Recognized that separating 4-message IPoQ from *all* DVQA (including Literal DVQA with unbounded $\mathcal{A}$) requires a classical oracle collapsing $\mathsf{SampBQP} = \mathsf{SampBPP}$ while preserving interactive 4-message post-quantum soundness.
   - Constructed the inductive quantum-sampling hierarchy $\mathcal{S} = \{\mathcal{S}_k\}_{k \ge 64}$ with $L_k = \lfloor k^{1/3} \rfloor$, $w(k) = 3 L_k$, $g(k) = L_k$, and seed length $k$.
   - Proved exact (zero-error) QPT unitary simulation of coherent superposition queries to $\mathcal{S}$ via level-wise conjugation $W_{\le L} = W_{64} \cdots W_L$, proving commutation $W_j U_{\mathrm{query}, k} W_j^\dagger = U_{\mathrm{query}, k}$ ($j > k$) and exact quadratic recursive query bounds $N(k) \le k^2$, $F(k) \le k^2$.
   - Proved exact (TV = 0) classical rewinding simulation when the answer register $B$ is measured after each classical query of a classical PPT prover $P_C$.

4. **Total Collapse of DVQA and Unconditional 4-Message IPoQ Separation (Theorems 2 & 3):**
   - Established empirical TV concentration $\mathsf{TV}(\widehat{D}_c, D_c) \le 2 \cdot 2^{-k/3}$ with Borel–Cantelli tail $< 10^{-1000000}$ via McDiarmid's inequality, eliminating Uniform, Signed, and Literal DVQA simultaneously.
   - Designed the classical base oracle $\mathcal{F} = (\mathsf{PK}, H, \mathsf{Inv})$ with uniformly random functions $H_{\lambda, k}: \{0,1\}^\lambda \to \{0,1\}^{\lambda-1}$ and the $3/4$-compensation 4-message verification rule, which causes the adversary's 2-preimage probability $p_{\mathrm{two}}$ to cancel identically in $\Delta(\mathcal{O}) \ge 4(p(\mathcal{O}) - 3/4)$.
   - Proved a completely self-contained Post-Quantum AHCB theorem ($\Delta \le 30 Q^{3/2} / 2^{\lambda/2}$) via Zhandry's `CStO` Householder reflection $V_x$, explicit one-query collision bound $\le 3 Q^{3/2} / \sqrt{M}$, exact $\ket{\beta_u}$ projection identity, and BBBV trapdoor hiding.
   - Designed the Hoeffding estimator-and-rewinding reduction to eliminate negative-cancellation issues and lift average-over-oracle soundness to probability $1$ over $\mathcal{O}$ via Borel–Cantelli.

5. **Plain-Model TCF-Based IPoQ White-Box Barrier (Theorem 4):**
   - Applied $\mathcal{S}$ with $\mathcal{F} = \varnothing$ directly to Brakerski et al.'s plain-model LWE-based 4-message TCF-PoQ (`arXiv:1804.00640`), proving that all post-quantum falsifiable assumptions and the plain-model TCF-PoQ survive $\mathcal{S}$ while all plain-model DVQAs fail.

6. **Independent Numerical Verification (`verify_all.py`):**
   - Built a 6-part deterministic numerical verification suite testing the exact 2-level hierarchical compressed oracle (both coherent superposition queries and classical rewinding to $10^{-15}$), `CStO` collision and AHCB identities (including end-to-end 256-function exact enumeration), BBBV trapdoor hiding, $3/4$-compensation completeness and $p_{\mathrm{two}}$-cancellation algebra, encoding/recurrence/Borel–Cantelli bounds up to $k = 500{,}000$, and Literal-vs-Signed DVQA separation.
   - Full redacted real session trajectory archived in `trace/session_trajectory_redacted.jsonl`.
