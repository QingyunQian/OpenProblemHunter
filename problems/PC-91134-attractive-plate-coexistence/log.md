# Research and Verification Log — PC-91134

## 1. Problem Intake and Source Audit

- Read Physics Commons problem PC-91134 (GitHub issue `#9886`), asking whether at the exact coexistence field $h = h_*(x)$ of Heilmann–Lieb Model III on $\mathbb{Z}^3$, for all sufficiently small $x > 0$, the periodic Gibbs measures form precisely the convex hull of thirteen distinct periodic extremal Gibbs measures converging locally to $\delta_{G_\emptyset}$ and $\delta_{T_{o,p}}$ ($(o,p) \in \mathcal{O} \times \mathcal{P}$).
- Verified zero existing competing solutions on `OpenRSI-Foundation/physics-commons`.
- Downloaded and inspected the proposer's pinned materials (`DelicateNorman/plate-coexistence` at commit `89013d30c9b917796b33f8238a6ff6028db098b5`: `README.md`, `proof.md`, `sheets.py`, `geometry.py`, `trace.jsonl`). Confirmed the pressure envelope $p_x(h) = P(h) + O(x^4)$, unique minimizer $h_*(x) = 11 x^2 + 22 x^3 + O(x^4)$, coverage-boundary exponential moment $\log\mathbb{E}^{\mathrm{per}}_L e^{x^2 B/8} \le C_{\mathrm{pr}} V x^4 + 12 L \log 2$, and existence of low- and high-density $\mathbb{Z}^3$-invariant Gibbs measures at $h_*(x)$.
- Downloaded and read the full LaTeX source of Q. He, *Discotic columnar phase in a three-dimensional monomer-tetramer model of Heilmann and Lieb with side-to-side attraction* (`arXiv:2611.34796v2`, Sections 1–6 and Appendix A).

## 2. Structural Diagnosis of the Coexistence Obstruction

- Audited every appearance of $\mu + 2a$ in He (2026) under the coexistence scaling $\beta(\mu + 2a) = h_*(x) = 11 x^2 + 22 x^3 + O(x^4) \to 0^+$.
- **What survives verbatim:**
  1. Because $h_*(x) > 0$, the shifted Hamiltonian relative to any tiled ground state has non-negative vacancy energy and retains the uniform broken-link chessboard seminorm $\|e \text{ broken}\|_{R_e} \le 2^{33} x^{1/2}$ (Lemma 1.1).
  2. For finite transverse defect components above a layered ground state, the minimum energy $\beta E_0 = 6|\log x| + h_*(x)$ (single transverse plate, weight $e^{-h_*} x^6$; $4$ per aligned cell vs. $2$ per $1$-shifted cell vs. $0$ per diagonally shifted cell) retains a uniform spectral gap $\beta\kappa = |\log x|$ independent of $h_*(x) \downarrow 0$ (Proposition 4.1).
  3. He's repair-map synchronization estimate (Section 5.2), dense sealed-box disagreement percolation (Section 6.1, with constant height $\mathfrak{m} = 16000$), and microscopic probability bounds (Section 6.2) depend only on broken-link seminorms, $h_*(x) > 0$, and a fixed constant chain cutoff $r = 2000$.
- **What fails and must be replaced:**
  1. He's Section 4 (Heilmann–Lieb orientational order on $2\times 2\times 2$ cubes and orientation-regularity on $2\ell \times 2\ell \times 2$ slabs) relies on the vacancy penalty $e^{-h/4}$, which tends to $1$ at $h = h_*(x)$.
  2. Gas-phase uniqueness, extremality, and local convergence to $\delta_{G_\emptyset}$ are absent from both He (2026) and Zhang–Cui (2026).

## 3. New Proof Components Developed

1. **Five-color slice dichotomy (Proposition 3.2):** Labeling each vertex of $L = \mathrm{R}_{2\ell\times 2\ell\times 1}$ by $\mathcal{P} \cup \{\mathrm{else}\}$ ensures that every disagreeing grid edge in $\mathscr{E}_{2\ell}$ has at least one $x_1x_2$-covered endpoint and maps (at most $2$-to-$1$) to an $L$-local broken link, yielding the dichotomy between $G^{\mathrm{dom}}_p$ ($p \in \mathcal{P}$) and $G^{\mathrm{non}\text{-}x_1x_2}$ with zero vacancy penalty.
2. **Vertical interface suppression (Proposition 3.3):** On $S = \mathrm{R}_{2\ell\times 2\ell\times 2}$, an interface between $G^{\mathrm{dom}}$ ($z=0$) and $G^{\mathrm{non}\text{-}x_1x_2}$ ($z=1$) forces either $\ge \frac{7}{4}\ell^2$ vertical coverage-boundary edges (chessboard seminorm $\le \exp(-\frac{1}{8} x^2 \ell^2)$ via the exponential moment of $B$) or $\ge \frac{5}{8}\ell^2$ $S$-local vertical broken links between $x_3 = -\frac{1}{2}$ and $x_3 = \frac{3}{2}$ (chessboard seminorm $\le \exp(-c \ell^2 |\log x|)$ via Lemma 1.1).
3. **Thirteen-label classification (Theorem 5.1):** Setting $R_0 = 2\lfloor c_0 x^{-2}/2\rfloor$ and $\ell = 24 R_0 \lceil x^{-49/8}/(24 R_0)\rceil$ ensures $\ell\mathbb{Z}^3 \subseteq (R_0/2)\mathbb{Z}^3$. Reconciling the cubic $R_0$-scale gas/dense split ($\bar{\rho} \le 1/32$ vs. $\ge 31/32$) with the three five-way orientation splits ($\bar{\rho}_o \ge 7/8$ vs. $\le 1/8$) assigns every $\ell\mathbb{Z}^3$-ergodic Gibbs measure a unique label in $\{\emptyset\} \cup (\mathcal{O} \times \mathcal{P})$.
4. **Gas Sealing Theorem (Section 6):** On $3K = \mathrm{R}_{3R_0\times 3R_0\times 3R_0}$, under $\Sigma^{\mathrm{gas}}_0$ (sparsity $\rho \le 1/64$ on all $27$ subcubes, $B_{3K} < R_0^2$, and broken-link chains $< r_1 = 6000$ on every 2D sheet grid $\mathscr{G}_{H,p}$), rectangular edge planarity forces every sheet's crossing component to be identically $0$ (an all-$1$ crossing component forces $B_{3K} > 7 R_0^2$). Hence every occupied plaquette in $3K$ lies within $\ell_\infty$-distance $2r_1 + 2$ of a $3K$-local broken link, suppressing escaping disagreement paths by $\exp(-c_4 x^{-2}|\log x|)$ and proving uniqueness, extremality, exponential decay, and $\mathbb{P}_\emptyset(\sigma(t)=1) = O(x^{1/2})$.

## 4. Audits and Refinements

- Caught an exponent tightness issue during review of Lemma 6.1 and Theorem 6.4: with $r_1 = 2000$, after taking the $27$th root (Lemma A.5(iv)) and cube root (Lemma A.4), the rare-set exponent for $\Sigma^{\mathrm{gas}}_0$ was $89/486 < 1/2$, which would not have been $o(x^{1/2})$ for the $\mathbb{P}_\emptyset((\Sigma^{\mathrm{gas}}_0)^c)$ term. Increased the universal constant to $r_1 = 6000$, raising the exponent to $113/162 > 1/2$.
- Verified in `verify_all.py` that on finite periodic tori, all side lengths must be $\ge 6$ to prevent wraparound collisions between $+2$ and $-2$ links; all 7 computational suites passed cleanly.
- Included self-contained proofs of all seven $\mathbb{Z}^3$ strong-percolation lemmas (Appendix A) and the self-contained Peierls step $|R_\gamma| + |I_\gamma| \le 2r |\partial R_\gamma|$ in Theorem 4.3, eliminating external proof gaps.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10609#issuecomment-8135699527). The joint estimate (1.3a) counts one or two directions per tile and deduplicates links within each copy before applying the chessboard bound. I applied it to the slice and path arguments in Sections 3 and 6, moved the gas boundary test inside $3K$ and updated the citations to He v2.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
